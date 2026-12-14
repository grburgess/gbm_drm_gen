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

    def head(mat_type):
        g = DRMGen(
            position_interpolator=interpolator,
            det_number=n,
            ebin_edge_in=tte_edges["bgo" if n > 11 else "nai"],
            mat_type=mat_type,
            ebin_edge_out=golden[f"edges_out_{case['det']}"],
            occult=case["occult"],
            time=case["time"],
        )
        g.set_location(case["ra"], case["dec"])
        return np.array(g.matrix, dtype=np.float64)

    m1, m2, m0 = head(1), head(2), head(0)
    assert m1.shape == m2.shape
    # HEAD against HEAD: the full matrix, last input bin included
    err = np.abs(m1 - (m2 - m0)).max() / np.abs(m2).max()
    print(f"B1 {case['id']} max|m1-(m2-m0)|/max|m2| = {err:.3e}")
    assert err <= 1e-12
    # HEAD m1 against golden m2 - m0: all but the last input-bin column
    # (declared change T3; the golden last column is 0), with both phi
    # columns as the golden was made (declared change T4)
    from gbm_drm_gen.test.test_golden import v110_phi_columns

    with v110_phi_columns():
        m1 = head(1)
    g2, g0 = golden[_companion_id(case, 2)], golden[_companion_id(case, 0)]
    assert np.all(g2[:, -1] == 0) and np.all(g0[:, -1] == 0)
    assert np.all(np.isfinite(m1[:, -1])) and np.all(m1[:, -1] >= 0)
    gerr = np.abs(m1[:, :-1] - (g2 - g0)[:, :-1]).max() / np.abs(g2).max()
    assert gerr <= 1e-12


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


@pytest.mark.parametrize("det", ["n0", "b0"])
@pytest.mark.parametrize("mat_type", [0, 2])
def test_b3_no_zero_division_on_degenerate_triangle(det, mat_type, golden, interpolator):
    """B3: nearest-3 grid points on one great circle gave zero weights -> ZeroDivisionError."""
    from gbm_drm_gen.drmgen import DRMGen, lu
    from gbm_drm_gen.input_edges import tte_edges

    n = lu.index(det)
    edges_in = tte_edges["bgo" if n > 11 else "nai"]
    g = DRMGen(
        position_interpolator=interpolator,
        det_number=n,
        ebin_edge_in=edges_in,
        mat_type=mat_type,
        ebin_edge_out=golden[f"edges_out_{det}"],
        occult=False,
        time=30000.5,
    )
    row = int(np.searchsorted(edges_in, 100.0, side="right") - 1)

    def area(az):
        g.set_location_direct_sat_coord(az, 0.0)
        m = np.array(g.matrix, dtype=np.float64)
        assert np.all(np.isfinite(m)) and m.any()
        return m[row].sum() if m.shape[0] == len(edges_in) - 1 else m[:, row].sum()

    for az in (34, 46, 133, 214, 313):
        a = area(az)
        ref = 0.5 * (area(az - 0.5) + area(az + 0.5))
        # 20 % of the neighbour mean, with a 1 cm^2 floor for the near-shadowed back side
        assert abs(a - ref) < 0.2 * max(ref, 1.0), (az, a, ref)


def _v105_at_scat(db, rsps_all, at_scat_t, out_edge, gx, gy, gz, il_low, il_high, l_frac):
    """Plain-NumPy scattering sum with the gbm_drm_gen v1.0.5 (a9ed330) phi loop:
    ``for k in range(1)``, i.e. only ``double_phi_cent[:, 0]`` (the +phi column).
    The latitude pair (D6 T2) and the closest-grid-point rule (D6 T5) are the
    current ones, so the phi loop is the only difference from the kernel."""
    from gbm_drm_gen.matrix_functions import echan_integrator, geo_to_space

    sf = np.arctan(1.0) / 45.0
    grid = db.grid_points_list
    phi0 = np.asarray(db.double_phi_cent)[:, 0]
    out = np.zeros((at_scat_t.shape[3], len(out_edge) - 1))
    for i, theta in enumerate(db.theta_cent):
        for j, phi in enumerate(phi0):
            _, _, _, az, el = geo_to_space(theta, phi, gx, gy, gz)
            plat, plon = el * sf, az * sf
            P = np.array([np.cos(plat) * np.cos(plon), np.cos(plat) * np.sin(plon), np.sin(plat)])
            g = int(np.argmax(grid @ P))
            D = echan_integrator(rsps_all[g], db.epx_lo, db.epx_hi, db.ichan, out_edge)
            lo = at_scat_t[il_low, i, j].astype(np.float64)
            hi = at_scat_t[il_high, i, j].astype(np.float64)
            blend = lo * l_frac + hi * (1 - l_frac)
            out += blend @ D
    return out


@pytest.mark.parametrize("det", ["n0", "b0"])
@pytest.mark.parametrize(
    "geo",
    [(120.0, 40.0, 30.0, 200.0, 3, 4, 0.3), (150.0, 300.0, 80.0, 10.0, 8, 9, 0.75)],
    ids=["g1", "g2"],
)
def test_t4_scattering_uses_v105_phi_loop(det, geo, golden):
    """T4 (user decision 2026-12-14): v1.0.5 summed the atmospheric scattering
    over +phi only (range(1)); range(2) from 008567e / v1.1.0 is the bug."""
    from gbm_drm_gen.basersp_numba import get_database
    from gbm_drm_gen.drmgen import _db_arrays, at_scat
    from gbm_drm_gen.matrix_functions import geocoords

    db = get_database(det)
    rsps_all, at_scat_t, _, _ = _db_arrays(db)
    out_edge = np.asarray(golden[f"edges_out_{det}"], dtype=np.float64)
    theta_geo, phi_geo, theta_src, phi_src, il_low, il_high, l_frac = geo
    gx, gy, gz, _ = geocoords(*np.deg2rad([theta_geo, phi_geo, theta_src, phi_src]))

    n_grid = rsps_all.shape[0]
    got = at_scat(
        db.theta_cent, db.double_phi_cent, gx, gy, gz, np.arctan(1.0) / 45.0,
        db.grid_points_list, np.zeros((n_grid, rsps_all.shape[1], len(out_edge) - 1)),
        np.zeros(n_grid, np.uint8), rsps_all, db.epx_lo, db.epx_hi, db.ichan, out_edge,
        at_scat_t, il_low, il_high, l_frac,
    )
    want = _v105_at_scat(db, rsps_all, at_scat_t, out_edge, gx, gy, gz, il_low, il_high, l_frac)
    assert want.any()
    assert np.max(np.abs(got - want)) <= 1e-12 * np.abs(want).max()
