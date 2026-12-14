"""Stateless API (gbm_drm_gen.api) against DRMGen and the golden matrices."""

import json
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pytest

GOLDEN = Path(__file__).resolve().parents[2] / "docs" / "audit" / "golden"

if not (GOLDEN / "manifest.json").exists():  # pragma: no cover
    pytest.skip("golden files live in the repository, not the wheel", allow_module_level=True)

MANIFEST = json.loads((GOLDEN / "manifest.json").read_text())
CASES = [c for c in MANIFEST["cases"] if "raises" not in c and c["mat_type"] in (0, 2)]
POSHIST = str(GOLDEN / "inputs" / "posthist.fit")
T0 = MANIFEST["T0"]


def _interp():
    import gbmgeometry

    return gbmgeometry.PositionInterpolator.from_poshist(POSHIST, T0=T0)


def _edges_out(det):
    with np.load(GOLDEN / "golden.npz") as z:
        return z[f"edges_out_{det}"]


def _api_case(case, geometry):
    from gbm_drm_gen.api import drm

    return drm(case["det"], case["time"], case["ra"], case["dec"], case["mat_type"],
               case["occult"], geometry=geometry, out_edges=_edges_out(case["det"]))


def _worker(case_ids):
    geometry = _interp()
    by_id = {c["id"]: c for c in CASES}
    return [_api_case(by_id[i], geometry) for i in case_ids]


@pytest.fixture(scope="module")
def geometry():
    return _interp()


@pytest.fixture(scope="module")
def golden():
    with np.load(GOLDEN / "golden.npz") as z:
        return {k: z[k] for k in z.files}


def _rel(actual, ref):
    assert actual.shape == ref.shape
    nz = ref != 0
    assert np.all(actual[~nz] == 0)
    return float(np.max(np.abs(actual[nz] - ref[nz]) / np.abs(ref[nz]))) if nz.any() else 0.0


def _stateful(case, geometry, golden):
    from gbm_drm_gen.drmgen import DRMGen, lu
    from gbm_drm_gen.input_edges import tte_edges

    n = lu.index(case["det"])
    g = DRMGen(position_interpolator=geometry, det_number=n,
               ebin_edge_in=tte_edges["bgo" if n > 11 else "nai"],
               mat_type=case["mat_type"], ebin_edge_out=golden[f"edges_out_{case['det']}"],
               occult=case["occult"], time=case["time"])
    g.set_time(case["time"])
    g.set_location(case["ra"], case["dec"])
    return np.array(g.matrix, dtype=np.float64, copy=True)


MAX_REL = [0.0]


@pytest.mark.parametrize("case", CASES, ids=[c["id"] for c in CASES])
def test_drm_matches_stateful_and_golden(case, geometry, golden):
    out = _api_case(case, geometry)
    assert out.flags.c_contiguous and out.dtype == np.float64
    rel = _rel(out, _stateful(case, geometry, golden))
    MAX_REL[0] = max(MAX_REL[0], rel)
    assert rel <= 1e-12
    assert _rel(out, golden[case["id"]]) <= 1e-10


def test_zz_report_max_rel():
    print(f"\nMAX_REL_DRM_VS_STATEFUL={MAX_REL[0]:.3e}")


def test_batch_equals_stacked_drm(geometry):
    from gbm_drm_gen.api import drm, drm_batch

    cs = [c for c in CASES if c["det"] == "n3" and c["mat_type"] == 2 and not c["occult"]]
    assert cs
    edges = _edges_out("n3")
    t = np.array([c["time"] for c in cs])
    ra = np.array([c["ra"] for c in cs])
    dec = np.array([c["dec"] for c in cs])
    b = drm_batch("n3", t, ra, dec, 2, False, geometry=geometry, out_edges=edges)
    s = np.array([drm("n3", c["time"], c["ra"], c["dec"], 2, False, geometry=geometry,
                      out_edges=edges) for c in cs])
    assert b.shape == (len(cs),) + s.shape[1:]
    assert np.array_equal(b, s)


def test_database_loaded_once(geometry):
    from gbm_drm_gen.basersp_numba import get_database

    case = CASES[0]
    _api_case(case, geometry)
    misses = get_database.cache_info().misses
    for _ in range(3):
        _api_case(case, geometry)
    assert get_database.cache_info().misses == misses


def test_process_safety(geometry):
    ids = [c["id"] for c in CASES[:8]]
    by_id = {c["id"]: c for c in CASES}
    ref = [_api_case(by_id[i], geometry) for i in ids]
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=4, mp_context=ctx) as ex:
        results = [f.result() for f in [ex.submit(_worker, ids) for _ in range(4)]]
    for res in results:
        for a, b in zip(res, ref):
            assert np.array_equal(a, b)
