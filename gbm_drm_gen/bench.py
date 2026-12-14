"""Timing benchmark for DRM construction (audit baseline).

Usage:
    uv run python -m gbm_drm_gen.bench --record-baseline   # write docs/audit/baseline.json (once)
    uv run python -m gbm_drm_gen.bench                     # compare current code to baseline

Exit codes: 0 targets met (or baseline recorded); 1 targets missed;
2 baseline already exists (record refused); 3 baseline missing (default run).
"""
from __future__ import annotations

import argparse
import datetime
import importlib
import importlib.metadata
import json
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numba
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "docs" / "audit" / "golden"
BASELINE = ROOT / "docs" / "audit" / "baseline.json"

T = 30000.5
RA, DEC = 123.4, 12.3
DET_B = "n5"
N_POS = 1000
N_SPLIT = 200
REPS = 5
TARGET_A, TARGET_B = 10.0, 20.0


class Ctx:
    """Inputs shared by all tasks; built once, outside timing."""

    def __init__(self):
        import gbmgeometry
        from gbm_drm_gen.drmgen import lu
        from gbm_drm_gen.input_edges import tte_edges

        manifest = json.loads((GOLDEN / "manifest.json").read_text())
        npz = np.load(GOLDEN / "golden.npz")
        self.lu = lu
        self.tte_edges = tte_edges
        self.edges_out = {d: npz[f"edges_out_{d}"] for d in lu}
        self.pi = gbmgeometry.PositionInterpolator.from_poshist(
            str(GOLDEN / "inputs" / "posthist.fit"), T0=float(manifest["T0"])
        )
        rng = np.random.default_rng(1)
        self.ras = rng.uniform(0.0, 360.0, N_POS).tolist()
        self.decs = np.degrees(np.arcsin(rng.uniform(-1.0, 1.0, N_POS))).tolist()

    def in_edges(self, det):
        return self.tte_edges["bgo" if self.lu.index(det) > 11 else "nai"]

    def gen(self, det, mat_type):
        from gbm_drm_gen.drmgen import DRMGen

        return DRMGen(
            position_interpolator=self.pi,
            det_number=self.lu.index(det),
            ebin_edge_in=self.in_edges(det),
            mat_type=mat_type,
            ebin_edge_out=self.edges_out[det],
            occult=False,
            time=T,
        )


# ---- stateful DRMGen path -------------------------------------------------

def stateful_a(c, mat_type):
    gens = [c.gen(d, mat_type) for d in c.lu]

    def run():
        for g in gens:
            g.set_time(T)
            g.set_location(RA, DEC)
            _ = g.matrix

    return run


def stateful_b(c, mat_type, n):
    g = c.gen(DET_B, mat_type)
    ras, decs = c.ras[:n], c.decs[:n]

    def run():
        for ra, dec in zip(ras, decs):
            g.set_location(ra, dec)
            _ = g.matrix

    return run


# ---- stateless api path (gbm_drm_gen.api, not yet written) ----------------

def api_a(c, api):
    if hasattr(api, "drm_detectors"):
        def run():
            api.drm_detectors(c.lu, T, RA, DEC, mat_type=2, occult=False,
                              geometry=c.pi, out_edges=c.edges_out,
                              in_edges={d: c.in_edges(d) for d in c.lu})

        return run

    def run():
        for d in c.lu:
            api.drm(d, T, RA, DEC, mat_type=2, occult=False, geometry=c.pi,
                    out_edges=c.edges_out[d], in_edges=c.in_edges(d))

    return run


def api_b(c, api):
    ras = np.asarray(c.ras)
    decs = np.asarray(c.decs)
    times = np.full(N_POS, T)

    def run():
        api.drm_batch(DET_B, times, ras, decs, mat_type=2, occult=False, geometry=c.pi,
                      out_edges=c.edges_out[DET_B], in_edges=c.in_edges(DET_B))

    return run


# ---- timing ---------------------------------------------------------------

def time_task(run):
    run()  # untimed warm-up (numba compile)
    samples = []
    for _ in range(REPS):
        t0 = time.perf_counter()
        run()
        samples.append(time.perf_counter() - t0)
    return statistics.median(samples)


def api_module():
    try:
        api = importlib.import_module("gbm_drm_gen.api")
    except ImportError:
        return None
    return api if hasattr(api, "drm") and hasattr(api, "drm_batch") else None


def measure(c, split):
    api = api_module()
    if api is not None:
        return {
            "impl": "gbm_drm_gen.api (drm_detectors x1 if present else drm x14, drm_batch x1)",
            "A": time_task(api_a(c, api)),
            "B": time_task(api_b(c, api)),
        }
    out = {
        "impl": "stateful DRMGen (set_time/set_location)",
        "A": time_task(stateful_a(c, 2)),
        "B": time_task(stateful_b(c, 2, N_POS)),
    }
    if split:
        out["A0"] = time_task(stateful_a(c, 0))
        out["B0"] = 5.0 * time_task(stateful_b(c, 0, N_SPLIT))  # 200 positions scaled x5
    return out


def git_commit():
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                          text=True, check=True).stdout.strip()


def record():
    if BASELINE.exists():
        print(f"refusing to overwrite existing {BASELINE}", file=sys.stderr)
        return 2
    m = measure(Ctx(), split=True)
    a0, b0 = m.get("A0"), m.get("B0")
    data = {
        "task_A_median_s": m["A"],
        "task_B_median_s": m["B"],
        "task_A_direct_s": a0,
        "task_A_scatter_s": None if a0 is None else m["A"] - a0,
        "task_B_direct_s": b0,
        "task_B_scatter_s": None if b0 is None else m["B"] - b0,
        "task_B_direct_note": "200 positions timed, scaled x5",
        "implementation": m["impl"],
        "git_commit": git_commit(),
        "numba_version": importlib.metadata.version("numba"),
        "numpy_version": np.__version__,
        "NUMBA_NUM_THREADS": os.environ.get("NUMBA_NUM_THREADS", str(numba.config.NUMBA_NUM_THREADS)),
        "THREADING_LAYER": numba.config.THREADING_LAYER,
        "numba_get_num_threads": numba.get_num_threads(),
        "machine": "Apple M1 Max",
        "date": datetime.date.today().isoformat(),
    }
    BASELINE.parent.mkdir(parents=True, exist_ok=True)
    BASELINE.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data, indent=2))
    return 0


def check():
    if not BASELINE.exists():
        print(f"no baseline at {BASELINE}; run with --record-baseline first", file=sys.stderr)
        return 3
    base = json.loads(BASELINE.read_text())
    m = measure(Ctx(), split=False)
    ratio_a = base["task_A_median_s"] / m["A"]
    ratio_b = base["task_B_median_s"] / m["B"]
    ok = ratio_a >= TARGET_A and ratio_b >= TARGET_B
    print(f"implementation: {m['impl']} (baseline: {base['implementation']})")
    print(f"task A: current {m['A']:.4f} s, baseline {base['task_A_median_s']:.4f} s")
    print(f"task B: current {m['B']:.4f} s, baseline {base['task_B_median_s']:.4f} s")
    print(f"ratio_A = {ratio_a:.3f} (target >= {TARGET_A:g})")
    print(f"ratio_B = {ratio_b:.3f} (target >= {TARGET_B:g})")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--record-baseline", action="store_true",
                   help="measure and write docs/audit/baseline.json (refuses if it exists)")
    args = p.parse_args()
    return record() if args.record_baseline else check()


if __name__ == "__main__":
    sys.exit(main())
