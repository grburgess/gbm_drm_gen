"""Physics invariants: occultation gives a zero DRM; effective area is continuous on the sky."""

import json
from pathlib import Path

import numpy as np
import pytest

GOLDEN = Path(__file__).resolve().parents[2] / "docs" / "audit" / "golden"

if not (GOLDEN / "manifest.json").exists():  # pragma: no cover - repo checkout only
    pytest.skip("golden files live in the repository, not the wheel", allow_module_level=True)

MANIFEST = json.loads((GOLDEN / "manifest.json").read_text())
R_EARTH = 6371.0
TIMES = (1.0, 30000.5, 70000.25)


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


def make(pi, golden, det, mat_type, occult, time):
    from gbm_drm_gen.drmgen import DRMGen, lu
    from gbm_drm_gen.input_edges import tte_edges

    n = lu.index(det)
    return DRMGen(
        position_interpolator=pi,
        det_number=n,
        ebin_edge_in=tte_edges["bgo" if n > 11 else "nai"],
        mat_type=mat_type,
        ebin_edge_out=golden[f"edges_out_{det}"],
        occult=occult,
        time=time,
    )


def sample_at_angle(rng, centre, theta_deg):
    """Unit vector at angular distance theta_deg from centre, random azimuth."""
    a = np.cross(centre, [0.0, 0.0, 1.0])
    if np.linalg.norm(a) < 1e-6:
        a = np.cross(centre, [1.0, 0.0, 0.0])
    a /= np.linalg.norm(a)
    b = np.cross(centre, a)
    phi = rng.uniform(0, 2 * np.pi)
    th = np.deg2rad(theta_deg)
    return np.cos(th) * centre + np.sin(th) * (np.cos(phi) * a + np.sin(phi) * b)


def to_radec(v):
    return np.rad2deg(np.arctan2(v[1], v[0])) % 360.0, np.rad2deg(np.arcsin(np.clip(v[2], -1, 1)))


@pytest.mark.parametrize("time", TIMES)
@pytest.mark.parametrize("det", ["n0", "n7", "b1"])
def test_occulted_is_zero(interpolator, golden, det, time):
    rng = np.random.default_rng(12345)
    g = make(interpolator, golden, det, 2, True, time)
    g.set_time(time)
    pos = np.asarray(interpolator.sc_pos(time), dtype=float)
    centre = -pos / np.linalg.norm(pos)
    radius = np.rad2deg(np.arcsin(R_EARTH / np.linalg.norm(pos)))

    for _ in range(20):
        ra, dec = to_radec(sample_at_angle(rng, centre, rng.uniform(0, radius - 1.0)))
        g.set_location(ra, dec)
        assert np.all(g.matrix == 0), (ra, dec)

    for _ in range(20):
        ra, dec = to_radec(sample_at_angle(rng, centre, rng.uniform(radius + 1.0, 180.0)))
        g.set_location(ra, dec)
        assert not np.all(g.matrix == 0), (ra, dec)


def circle(name):
    if name == "equator":
        return [(az, 0.0) for az in range(360)]
    if name == "meridian_0_180":
        return [(0.0, el) for el in range(-90, 90)] + [(180.0, el) for el in range(90, -90, -1)]
    if name == "meridian_90_270":
        return [(90.0, el) for el in range(-90, 90)] + [(270.0, el) for el in range(90, -90, -1)]
    raise ValueError(name)


B3_XFAIL = pytest.mark.xfail(
    strict=True,
    reason="B3 (needs-user): trfind interpolates on the 3 nearest grid points with "
    "|weights| sorted onto them, not on the enclosing triangle: steps up to 17 % of "
    "peak area near the poles; kept by user decision (R9 option b). docs/audit/b3.md",
)
# Pass with the published interpolation: b0 along the az=90/270 meridian, and
# every equator sweep since the B3 crash fix (91d1b50). The meridian steps near
# the poles remain (user decision 2026-12-14, board R9 option b).
SWEEPS = [
    pytest.param(det, mt, circ,
                 marks=() if circ == "equator" or (det, circ) == ("b0", "meridian_90_270") else B3_XFAIL,
                 id=f"{det}-{mt}-{circ}")
    for det in ("n0", "n6", "b0")
    for mt in (0, 2)
    for circ in ("equator", "meridian_0_180", "meridian_90_270")
]


@pytest.mark.parametrize("det, mat_type, circ", SWEEPS)
def test_effective_area_continuous(interpolator, golden, det, mat_type, circ):
    """No step > 5 % of the circle's peak area between 1-degree neighbours.

    The jump is normalised by the peak area along the circle, not by the
    local area: a smooth cos-like roll-off near 90 deg off-axis changes by
    ~33 % locally between 87 and 88 deg, so a local normalisation can never
    pass, while a discontinuity in the interpolation still shows as a step.
    """
    g = make(interpolator, golden, det, mat_type, False, 30000.5)
    g.set_time(30000.5)
    edges = np.asarray(g.monte_carlo_energies)
    k = int(np.searchsorted(edges, 100.0, side="right") - 1)

    pts = circle(circ)
    area = np.empty(len(pts))
    for i, (az, el) in enumerate(pts):
        g.set_location_direct_sat_coord(az, el)
        area[i] = g.matrix[:, k].sum()

    nxt = np.roll(area, -1)  # closed loop
    jump = np.abs(nxt - area) / area.max()
    assert jump.max() <= 0.05, (det, mat_type, circ, pts[int(jump.argmax())], jump.max())


@pytest.mark.xfail(
    strict=True,
    reason="D6 T3 (awaiting user decision): the last input bin (46.8-50 MeV NaI, "
    "189-200 MeV BGO) is always zero because tmp_phot_bin has no in_edge[-1]. "
    "docs/audit/d6.md",
)
@pytest.mark.parametrize("det, mat_type", [("n0", 0), ("n0", 2), ("b0", 0), ("b0", 2)])
def test_last_input_bin_has_response(interpolator, golden, det, mat_type):
    """D6 T3: on the boresight the top input bin should see a response like its neighbour."""
    g = make(interpolator, golden, det, mat_type, False, 30000.5)
    g.set_time(30000.5)
    ras, decs = interpolator.detector_pointings(30000.5)
    from gbm_drm_gen.drmgen import lu

    d = lu.index(det)
    g.set_location(ras[d], decs[d])
    area = g.matrix.sum(axis=0)  # per input bin
    assert area[-2] > 0
    assert area[-1] > 0.1 * area[-2]
