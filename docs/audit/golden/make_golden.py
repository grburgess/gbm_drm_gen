"""Capture the golden DRMs (balrog-drm-audit criterion 2).

Run ONCE, at the first commit where gbm_drm_gen imports on Python 3.12 /
NumPy 2 and BEFORE any optimisation commit:

    uv run python docs/audit/golden/make_golden.py

Writes golden.npz (matrices + output edges) and manifest.json (every case,
why it was chosen, and the commit / versions that produced it). Never re-run
it from code under test (control C6); a declared bug fix that changes a
case is recorded in docs/audit/declared_changes.md instead.
"""

import json
import subprocess
import sys
from pathlib import Path

import gbmgeometry
import numba
import numpy as np
from astropy.io import fits

from gbm_drm_gen.drmgen import DRMGen, lu
from gbm_drm_gen.input_edges import tte_edges

HERE = Path(__file__).resolve().parent
POSHIST = HERE / "inputs" / "posthist.fit"  # copy of cosmogrb/data/posthist.fit
CSPEC = Path.home() / "coding/projects/cosmogrb/cosmogrb/data/gbm_cspec"

EARTH_RADIUS_KM = 6371.0
TIMES = (1.0, 30000.5, 70000.25)  # seconds after the first poshist sample
LIMB_DETS = ("n0", "n5", "n9", "b0")


def unit(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def radec(v):
    v = v / np.linalg.norm(v)
    return float(np.rad2deg(np.arctan2(v[1], v[0])) % 360.0), float(
        np.rad2deg(np.arcsin(np.clip(v[2], -1, 1)))
    )


def offset(v, angle_deg):
    """Point angle_deg away from unit vector v, toward a fixed perpendicular."""
    ref = np.array([0.0, 0.0, 1.0]) if abs(v[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    w = np.cross(v, ref)
    w /= np.linalg.norm(w)
    a = np.deg2rad(angle_deg)
    return np.cos(a) * v + np.sin(a) * w


def out_edges(det):
    with fits.open(CSPEC / f"{det}.pha") as f:
        e = np.zeros(129, dtype=np.float32)  # exactly as DRMGenTTE builds it
        e[:-1] = f["EBOUNDS"].data["E_MIN"]
        e[-1] = f["EBOUNDS"].data["E_MAX"][-1]
    return e


def main():
    with fits.open(POSHIST) as f:
        T0 = float(f["GLAST POS HIST"].data["SCLK_UTC"].min())
    pi = gbmgeometry.PositionInterpolator.from_poshist(str(POSHIST), T0=T0)
    rng = np.random.default_rng(20261214)

    cases = []

    def add(det, ti, ra, dec, mat_type, occult, reason):
        cases.append(
            dict(
                id=f"c{len(cases):03d}_{det}_m{mat_type}_o{int(occult)}",
                det=det,
                time=TIMES[ti],
                ra=float(ra),
                dec=float(dec),
                mat_type=mat_type,
                occult=occult,
                reason=reason,
            )
        )

    for d, det in enumerate(lu):
        ti = d % 3
        ras, decs = pi.detector_pointings(TIMES[ti])
        bore = unit(ras[d], decs[d])
        add(det, ti, *radec(bore), 2, False, "on the detector boresight")
        add(det, ti, *radec(offset(bore, 60.0)), 2, False, "60 deg off-axis")
        add(det, ti, *radec(-bore), 2, False, "detector back side (boresight antipode)")
        v = rng.normal(size=3)
        add(det, (ti + 1) % 3, *radec(v), 0, False, "random sky position, direct only")
        v = rng.normal(size=3)
        tj = (ti + 2) % 3
        add(det, tj, *radec(v), 1, False, "random sky position, scattered only (raises at capture: bug; oracle mat2 - mat0)")
        add(det, tj, *radec(v), 0, False, "companion of the mat_type 1 case above (direct)")
        add(det, tj, *radec(v), 2, False, "companion of the mat_type 1 case above (direct + scattered)")

    for k, det in enumerate(LIMB_DETS):
        ti = k % 3
        sc = np.asarray(pi.sc_pos(TIMES[ti]), dtype=float)
        earth = -sc / np.linalg.norm(sc)
        r_ang = np.rad2deg(np.arcsin(EARTH_RADIUS_KM / np.linalg.norm(sc)))
        add(det, ti, *radec(offset(earth, r_ang + 2.0)), 2, True, "2 deg above the Earth limb, occult on (visible)")
        add(det, ti, *radec(offset(earth, r_ang - 2.0)), 2, True, "2 deg below the Earth limb, occult on (must be zero)")
        add(det, ti, *radec(earth), 2, False, "Earth centre, occult off")
        add(det, ti, *radec(offset(earth, r_ang - 2.0)), 2, False, "2 deg below the Earth limb, occult off")

    edges = {det: out_edges(det) for det in lu}
    gens = {}
    mats = {}
    for c in cases:
        key = (c["det"], c["mat_type"], c["occult"])
        if key not in gens:
            n = lu.index(c["det"])
            gens[key] = DRMGen(
                position_interpolator=pi,
                det_number=n,
                ebin_edge_in=tte_edges["bgo" if n > 11 else "nai"],
                mat_type=c["mat_type"],
                ebin_edge_out=edges[c["det"]],
                occult=c["occult"],
                time=c["time"],
            )
        g = gens[key]
        g.set_time(c["time"])
        try:
            g.set_location(c["ra"], c["dec"])
        except Exception as e:  # recorded, not stored: see the case's reason
            c["raises"] = f"{type(e).__name__}: {str(e).splitlines()[0]}"
            continue
        m = np.array(g.matrix, dtype=np.float64, copy=True)
        # determinism: a second evaluation must be bit-identical
        g.set_time(c["time"])
        g.set_location(c["ra"], c["dec"])
        assert np.array_equal(m, g.matrix), c["id"]
        mats[c["id"]] = m
        c["shape"] = list(m.shape)
        c["max"] = float(np.abs(m).max())
        c["n_nonzero"] = int(np.count_nonzero(m))

    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=HERE).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "gbm_drm_gen"], capture_output=True, text=True, cwd=HERE.parents[2]).stdout.strip()
    np.savez_compressed(HERE / "golden.npz", **mats, **{f"edges_out_{d}": e for d, e in edges.items()})
    manifest = dict(
        generated_at_commit=commit,
        package_tree_dirty=bool(dirty),
        python=sys.version.split()[0],
        numpy=np.__version__,
        numba=numba.__version__,
        poshist="inputs/posthist.fit (copy of cosmogrb/cosmogrb/data/posthist.fit)",
        T0=T0,
        times=TIMES,
        construction="DRMGen(position_interpolator=from_poshist(POSHIST, T0), det_number, ebin_edge_in=tte_edges[nai|bgo], mat_type, ebin_edge_out=edges_out_<det>, occult, time); set_time(time); set_location(ra, dec); matrix",
        raises_note="cases with 'raises' have no stored matrix: the code at capture could not build them",
        tolerance="max |a-g|/|g| over g != 0 <= 1e-10; |a| <= 1e-10 * max|g| where g == 0",
        cases=cases,
    )
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=1))
    print(f"{len(cases)} cases written at {commit} (dirty={bool(dirty)})")
    zero = [c["id"] for c in cases if c.get("n_nonzero") == 0]
    print("raising cases:", sum("raises" in c for c in cases), {c.get("raises") for c in cases if "raises" in c})
    print("all-zero cases:", zero)


if __name__ == "__main__":
    main()
