import json, sys, numpy as np, gbmgeometry
from pathlib import Path
from scipy.spatial import ConvexHull
import gbm_drm_gen.drmgen as dg
from gbm_drm_gen.input_edges import tte_edges
G = Path("/Users/jburgess/coding/projects/gbm_drm_gen/docs/audit/golden")
man = json.loads((G/"manifest.json").read_text()); npz = np.load(G/"golden.npz")
pi = gbmgeometry.PositionInterpolator.from_poshist(str(G/"inputs/posthist.fit"), T0=man["T0"])
_hull = {}
def trfind_hull(P, grid):
    key = id(grid)
    if key not in _hull:
        h = ConvexHull(grid); _hull[key] = (h.simplices, np.linalg.inv(np.transpose(grid[h.simplices], (0, 2, 1))))
    simp, inv = _hull[key]
    b = inv @ P                       # (nf, 3) barycentric on each facet plane
    f = np.argmax(b.min(axis=1))      # facet with all weights >= 0
    w = b[f]; i = simp[f]
    return w[0], w[1], w[2], i[0], i[1], i[2]
def gen(det, mt, t, alt):
    n = dg.lu.index(det)
    g = dg.DRMGen(position_interpolator=pi, det_number=n, ebin_edge_in=tte_edges["bgo" if n > 11 else "nai"],
                  mat_type=mt, ebin_edge_out=npz[f"edges_out_{det}"], occult=False, time=t)
    return g
orig_build, orig_trfind = dg._build_drm, dg.trfind
def build(g, az=None, el=None, ra=None, dec=None, alt=False):
    if alt:
        dg._build_drm, dg.trfind = orig_build.py_func, trfind_hull
    try:
        if ra is not None: g.set_location(ra, dec)
        else: g.set_location_direct_sat_coord(az, el)
        return np.array(g.matrix)
    finally:
        dg._build_drm, dg.trfind = orig_build, orig_trfind
def area(m, g, E):
    e = g.monte_carlo_energies; k = np.searchsorted(e, E) - 1; return m[:, k].sum()
mode = sys.argv[1]
if mode == "golden":
    rows = []
    for c in man["cases"]:
        if "raises" in c or c["mat_type"] != 0: continue
        g = gen(c["det"], 0, c["time"], True)
        a = build(g, ra=c["ra"], dec=c["dec"], alt=True); o = npz[c["id"]]
        rows.append([abs(area(a, g, E) / area(o, g, E) - 1) for E in (100., 1000.)])
    r = np.array(rows); print("mat0 golden cases", len(r), "nan", int(np.isnan(r[:,0]).sum()), "rel change area@100keV median/p90/max", np.nanmedian(r[:,0]), np.nanpercentile(r[:,0],90), np.nanmax(r[:,0]), "@1MeV", np.nanmedian(r[:,1]), np.nanpercentile(r[:,1],90), np.nanmax(r[:,1]))
else:
    for det in ("n0", "n6", "b0"):
        g = gen(det, 0, 30000.5, False)
        for name, pts in (("meridian_0_180", [(0, e) for e in range(-90, 91)] + [(180, e) for e in range(89, -90, -1)]),
                          ("equator", [(a, 0.0) for a in range(360)]), ("meridian_90_270", [(90, e) for e in range(-90, 91)] + [(270, e) for e in range(89, -90, -1)])):
            for alt in (False, True):
                A = []
                for az, el in pts:
                    try: A.append(area(build(g, az=az, el=el, alt=alt), g, 100.))
                    except ZeroDivisionError: A.append(np.nan)
                A = np.array(A); B = np.roll(A, -1); j = np.abs(B - A) / np.nanmax(A)
                k = int(np.nanargmax(j))
                print(det, name, "alt" if alt else "cur", "nan", int(np.isnan(A).sum()), "max |dA|/maxA %.4f at" % np.nanmax(j), pts[k], "meridian_90_270" if 0 else "")
