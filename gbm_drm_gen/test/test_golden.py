"""Golden-matrix regression (balrog-drm-audit criterion 2, controls C2/C4/C6).

The golden DRMs in docs/audit/golden/ were produced once by make_golden.py at
the first commit that imports on Python 3.12 / NumPy 2 (manifest
``generated_at_commit``), before any optimisation commit. HEAD must reproduce
every stored case to 1e-10 relative; cases changed by a declared bug fix are
listed in docs/audit/declared_changes.md.

Declared change T4 (user decision 2026-12-14) touches every mat_type 1/2 case:
the scattering sum now uses only the +phi column of ``double_phi_cent``
(v1.0.5), while the golden matrices were made with both columns (v1.1.0). This
module therefore puts both columns back on the cached databases for its
duration (fixture ``v110_phi_table``), so all other code is still compared to
1e-10; test_bugs.py::test_t4_* checks the one-column default.
"""

import contextlib
import json
import re
from pathlib import Path

import numpy as np
import pytest

GOLDEN = Path(__file__).resolve().parents[2] / "docs" / "audit" / "golden"
RTOL = 1e-10

if not (GOLDEN / "manifest.json").exists():  # pragma: no cover - repo checkout only
    pytest.skip("golden files live in the repository, not the wheel", allow_module_level=True)

MANIFEST = json.loads((GOLDEN / "manifest.json").read_text())
STORED = [c for c in MANIFEST["cases"] if "raises" not in c]


def declared_changes():
    """Case ids listed in declared_changes.md (first table column, `cNNN_...`)."""
    p = GOLDEN.parent / "declared_changes.md"
    if not p.exists():
        return set()
    return set(re.findall(r"`(c\d{3}_[a-z0-9_]+)`", p.read_text()))


def golden_error(actual, golden):
    """Max relative error over golden != 0, and the zero-entry check.

    Declared change T3 (docs/audit/declared_changes.md): the last input-bin
    column (matrix[:, -1]) was always 0 in the golden and now holds the
    response. It is excluded from the 1e-10 comparison and checked instead:
    golden column all 0; HEAD column finite, >= 0, and nonzero whenever the
    golden matrix is not all zero. All other columns must match to RTOL.
    """
    actual = np.asarray(actual, dtype=np.float64)
    assert actual.shape == golden.shape, (actual.shape, golden.shape)
    last_g, last_a = golden[:, -1], actual[:, -1]
    assert np.all(last_g == 0), "golden last input-bin column is not all 0"
    assert np.all(np.isfinite(last_a)) and np.all(last_a >= 0), "T3 column not finite/non-negative"
    if np.any(golden != 0):
        assert np.any(last_a > 0), "T3 column is still all zero"
    actual, golden = actual[:, :-1], golden[:, :-1]
    nz = golden != 0
    rel = float(np.max(np.abs(actual[nz] - golden[nz]) / np.abs(golden[nz]))) if nz.any() else 0.0
    scale = float(np.abs(golden).max())
    zero_ok = bool(np.all(np.abs(actual[~nz]) <= RTOL * scale))
    return rel, zero_ok


@contextlib.contextmanager
def v110_phi_columns():
    """Both phi columns on the cached databases (the v1.1.0 loop the golden
    matrices were made with, declared change T4); restored on exit."""
    import h5py

    from gbm_drm_gen.basersp_numba import _all_dets, get_database, path_to_balrog_db

    with h5py.File(path_to_balrog_db, "r") as f, pytest.MonkeyPatch.context() as mp:
        for det in _all_dets:
            full = np.ascontiguousarray(f[det]["double_phi_cent"][()])
            assert get_database(det).double_phi_cent.shape[1] == 1
            mp.setattr(get_database(det), "double_phi_cent", full)
        yield


@pytest.fixture(scope="module", autouse=True)
def v110_phi_table():
    with v110_phi_columns():
        yield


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


@pytest.fixture(scope="module")
def build(golden, interpolator):
    from gbm_drm_gen.drmgen import DRMGen, lu
    from gbm_drm_gen.input_edges import tte_edges

    gens = {}

    def _build(case):
        key = (case["det"], case["mat_type"], case["occult"])
        if key not in gens:
            n = lu.index(case["det"])
            gens[key] = DRMGen(
                position_interpolator=interpolator,
                det_number=n,
                ebin_edge_in=tte_edges["bgo" if n > 11 else "nai"],
                mat_type=case["mat_type"],
                ebin_edge_out=golden[f"edges_out_{case['det']}"],
                occult=case["occult"],
                time=case["time"],
            )
        g = gens[key]
        g.set_time(case["time"])
        g.set_location(case["ra"], case["dec"])
        return np.array(g.matrix, dtype=np.float64, copy=True)

    return _build


def test_manifest_counts():
    cases = MANIFEST["cases"]
    assert len(cases) >= 50
    assert {c["det"] for c in cases} == {
        "n0", "n1", "n2", "n3", "n4", "n5", "n6", "n7", "n8", "n9", "na", "nb", "b0", "b1"
    }
    assert {c["mat_type"] for c in cases} == {0, 1, 2}
    assert {c["occult"] for c in cases} == {True, False}
    assert all(c["reason"] for c in cases)
    assert MANIFEST["package_tree_dirty"] is False


@pytest.mark.parametrize("case", STORED, ids=[c["id"] for c in STORED])
def test_golden(case, golden, build):
    if case["id"] in declared_changes():
        pytest.skip("changed by a declared bug fix (docs/audit/declared_changes.md)")
    rel, zero_ok = golden_error(build(case), golden[case["id"]])
    assert rel <= RTOL, f"max relative error {rel:.3e}"
    assert zero_ok


def _control_c4_build(golden, interpolator, monkeypatch, drop_one):
    """Rebuild the mat_type-2 companion case through ``_build_drm.py_func``.

    With ``drop_one`` the module-level ``at_scat`` is wrapped so that the
    single largest (theta i, phi j, +-k) term is subtracted from its sum.
    Returns (case, relative error, description of the dropped term).
    """
    import gbm_drm_gen.drmgen as dg
    from gbm_drm_gen.input_edges import tte_edges

    case = next(c for c in STORED if c["mat_type"] == 2 and "companion" in c["reason"])
    original = dg.at_scat
    dropped = {}

    def at_scat_dropping_one(theta_u, phi_u, gx, gy, gz, sf, grid, D_all, D_ok,
                             rsps_all, epx_lo, epx_hi, ichan, out_edge,
                             at_scat_t, il_low, il_high, l_frac, *rest):
        out = original(theta_u, phi_u, gx, gy, gz, sf, grid, D_all, D_ok,
                       rsps_all, epx_lo, epx_hi, ichan, out_edge, at_scat_t,
                       il_low, il_high, l_frac, *rest)
        if not drop_one:
            return out
        _, pts, term_slot = dg._scat_slots(theta_u, phi_u, gx, gy, gz, sf, grid)
        n_phi, n_k = phi_u.shape
        best = None
        for t in range(term_slot.shape[0]):
            i, j, k = t // (n_k * n_phi), (t // n_k) % n_phi, t % n_k
            blend = (at_scat_t[il_low, i, j] * l_frac
                     + at_scat_t[il_high, i, j] * (1 - l_frac))
            term = blend @ D_all[pts[term_slot[t]]]
            size = np.abs(term).sum()
            if best is None or size > best[0]:
                best = (size, (i, j, k), term)
        assert best[0] > 0
        dropped["term"] = best[1]
        return out - best[2]

    monkeypatch.setattr(dg, "_build_drm", dg._build_drm.py_func)
    monkeypatch.setattr(dg, "at_scat", at_scat_dropping_one)

    n = dg.lu.index(case["det"])
    g = dg.DRMGen(
        position_interpolator=interpolator,
        det_number=n,
        ebin_edge_in=tte_edges["bgo" if n > 11 else "nai"],
        mat_type=2,
        ebin_edge_out=golden[f"edges_out_{case['det']}"],
        occult=False,
        time=case["time"],
    )
    g.set_location(case["ra"], case["dec"])
    rel, _ = golden_error(g.matrix, golden[case["id"]])
    return case, rel, dropped.get("term")


def test_control_c4_harness_is_faithful(golden, interpolator, monkeypatch):
    """Control C4a: the py_func path with nothing dropped matches the golden."""
    _, rel, _ = _control_c4_build(golden, interpolator, monkeypatch, drop_one=False)
    assert rel <= RTOL, f"harness error {rel:.3e}"


def test_gate_fires_when_one_scattering_term_is_dropped(golden, interpolator, monkeypatch):
    """Control C4: drop the largest single (theta i, phi j, +-k) scattering term
    (one of 2*N_theta*N_phi) and the golden comparison must notice."""
    case, rel, term = _control_c4_build(golden, interpolator, monkeypatch, drop_one=True)
    print(f"C4 dropped (theta i, phi j, k)={term} in {case['id']}: rel error {rel:.3e}")
    assert rel > RTOL, "the golden comparison did not notice a dropped scattering term"
