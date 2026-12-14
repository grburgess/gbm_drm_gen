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
    # declared change T3: golden is compared per test_golden.golden_error
    # (all but the last input-bin column at 1e-10; last column checked apart);
    # declared change T4: with both phi columns, as the golden was made
    from gbm_drm_gen.test.test_golden import golden_error, v110_phi_columns

    with v110_phi_columns():
        out = _api_case(case, geometry)
    g_rel, zero_ok = golden_error(out, golden[case["id"]])
    assert g_rel <= 1e-10 and zero_ok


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


@pytest.mark.parametrize("occult", [False, True])
def test_batch_64_random_positions_equals_stacked_drm(geometry, occult):
    """One time, 64 random sky positions, mat_type 2, n5 (>= 20 so the
    parallel batch kernel is used): batch equals stacked drm()."""
    from gbm_drm_gen.api import drm, drm_batch

    rng = np.random.default_rng(7)
    t = next(c["time"] for c in CASES if c["det"] == "n5")
    ra = rng.uniform(0, 360, 64)
    dec = np.degrees(np.arcsin(rng.uniform(-1, 1, 64)))
    edges = _edges_out("n5")
    b = drm_batch("n5", np.full(64, t), ra, dec, 2, occult, geometry=geometry,
                  out_edges=edges)
    s = np.array([drm("n5", t, r, d, 2, occult, geometry=geometry, out_edges=edges)
                  for r, d in zip(ra, dec)])
    nz = s != 0
    assert nz.any()
    assert np.all(b[~nz] == 0)
    rel = np.max(np.abs(b[nz] - s[nz]) / np.abs(s[nz]))
    assert rel <= 1e-12, rel


def test_closest_dot_selects_same_grid_point_as_closest():
    from gbm_drm_gen.basersp_numba import get_database
    from gbm_drm_gen.drmgen import lu
    from gbm_drm_gen.matrix_functions import closest, closest_dot

    grid = get_database(lu[0]).grid_points_list
    rng = np.random.default_rng(11)
    v = rng.normal(size=(100_000, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    for p in v:
        assert closest_dot(p, grid) == closest(p, grid)


@pytest.mark.parametrize("occult", [False, True])
def test_drm_detectors_equals_drm(geometry, occult):
    from gbm_drm_gen.api import drm, drm_detectors
    from gbm_drm_gen.drmgen import lu

    c = next(c for c in CASES if c["mat_type"] == 2)
    edges = {d: _edges_out(d) for d in lu}
    got = drm_detectors(lu, c["time"], c["ra"], c["dec"], 2, occult,
                        geometry=geometry, out_edges=edges)
    assert list(got) == list(lu)
    for d in lu:
        ref = drm(d, c["time"], c["ra"], c["dec"], 2, occult, geometry=geometry,
                  out_edges=edges[d])
        assert np.array_equal(got[d], ref), d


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
