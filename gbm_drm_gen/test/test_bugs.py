"""Regression tests for confirmed bugs (see docs/audit/bug_tests.md)."""

import json
from pathlib import Path

import numpy as np
import pytest

GOLDEN = Path(__file__).resolve().parents[2] / "docs" / "audit" / "golden"

if not (GOLDEN / "manifest.json").exists():  # pragma: no cover - repo checkout only
    pytest.skip("golden files live in the repository, not the wheel", allow_module_level=True)

MANIFEST = json.loads((GOLDEN / "manifest.json").read_text())
M1_CASES = [c for c in MANIFEST["cases"] if c["mat_type"] == 1]


@pytest.fixture(scope="module")
def golden():
    with np.load(GOLDEN / "golden.npz") as z:
        yield {k: z[k] for k in z.files}


@pytest.fixture(scope="module")
def interpolator():
    import gbmgeometry

    return gbmgeometry.PositionInterpolator.from_poshist(
        str(GOLDEN / "inputs" / "posthist.fit"), T0=MANIFEST["T0"]
    )


def _companion_id(case, mat_type):
    for c in MANIFEST["cases"]:
        if (
            c["mat_type"] == mat_type
            and c["det"] == case["det"]
            and c["time"] == case["time"]
            and c["ra"] == case["ra"]
            and c["dec"] == case["dec"]
            and c["occult"] == case["occult"]
        ):
            return c["id"]
    raise AssertionError(f"no mat_type {mat_type} companion for {case['id']}")


def test_there_are_14_mat_type_1_cases():
    assert len(M1_CASES) == 14


@pytest.mark.parametrize("case", M1_CASES, ids=[c["id"] for c in M1_CASES])
def test_b1_scattered_only_matrix_builds_and_equals_m2_minus_m0(case, golden, interpolator):
    """B1: matrix_type=1 raised ValueError; the trapezoid step is linear so m1 == m2 - m0."""
    from gbm_drm_gen.drmgen import DRMGen, lu
    from gbm_drm_gen.input_edges import tte_edges

    n = lu.index(case["det"])
    g = DRMGen(
        position_interpolator=interpolator,
        det_number=n,
        ebin_edge_in=tte_edges["bgo" if n > 11 else "nai"],
        mat_type=1,
        ebin_edge_out=golden[f"edges_out_{case['det']}"],
        occult=case["occult"],
        time=case["time"],
    )
    g.set_location(case["ra"], case["dec"])
    m1 = np.array(g.matrix, dtype=np.float64)
    m0 = golden[_companion_id(case, 0)]
    m2 = golden[_companion_id(case, 2)]
    assert m1.shape == m2.shape
    err = np.abs(m1 - (m2 - m0)).max() / np.abs(m2).max()
    print(f"B1 {case['id']} max|m1-(m2-m0)|/max|m2| = {err:.3e}")
    assert err <= 1e-12


def test_b2_bgo_custom_input_edges(golden, tmp_path):
    """B2: BGO branch assigned self._in_edge, leaving in_edge unbound (UnboundLocalError)."""
    from astropy.io import fits

    from gbm_drm_gen.drmgen_tte import DRMGenTTE
    from gbm_drm_gen.input_edges import BgoTTEEdges

    e = golden["edges_out_b0"]
    cols = fits.ColDefs(
        [
            fits.Column(name="E_MIN", format="E", array=e[:-1].astype(np.float32)),
            fits.Column(name="E_MAX", format="E", array=e[1:].astype(np.float32)),
        ]
    )
    cspec = tmp_path / "b0.pha"
    fits.HDUList(
        [fits.PrimaryHDU(), fits.BinTableHDU.from_columns(cols, name="EBOUNDS")]
    ).writeto(cspec)

    custom = BgoTTEEdges.from_log_bins(100)
    drm = DRMGenTTE(
        det_name="b0",
        poshist=str(GOLDEN / "inputs" / "posthist.fit"),
        T0=MANIFEST["T0"],
        time=1.0,
        cspecfile=str(cspec),
        mat_type=0,
        custom_input_edges=custom,
    )
    np.testing.assert_array_equal(drm.monte_carlo_energies, custom.edges)
