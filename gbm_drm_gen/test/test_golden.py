"""Golden-matrix regression (balrog-drm-audit criterion 2, controls C2/C4/C6).

The golden DRMs in docs/audit/golden/ were produced once by make_golden.py at
the first commit that imports on Python 3.12 / NumPy 2 (manifest
``generated_at_commit``), before any optimisation commit. HEAD must reproduce
every stored case to 1e-10 relative; cases changed by a declared bug fix are
listed in docs/audit/declared_changes.md.
"""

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
    """Max relative error over golden != 0, and the zero-entry check."""
    actual = np.asarray(actual, dtype=np.float64)
    assert actual.shape == golden.shape, (actual.shape, golden.shape)
    nz = golden != 0
    rel = float(np.max(np.abs(actual[nz] - golden[nz]) / np.abs(golden[nz]))) if nz.any() else 0.0
    scale = float(np.abs(golden).max())
    zero_ok = bool(np.all(np.abs(actual[~nz]) <= RTOL * scale))
    return rel, zero_ok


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


def test_gate_fires_when_one_scattering_term_is_dropped(golden, interpolator, monkeypatch):
    """Control C4: drop the largest of the 2*N_theta*N_phi scattering terms.

    _build_drm runs as plain Python (``py_func``) so that its call to
    ``at_scat`` resolves through the module and can be intercepted.
    """
    import gbm_drm_gen.drmgen as dg
    from gbm_drm_gen.input_edges import tte_edges

    case = next(c for c in STORED if c["mat_type"] == 2 and "companion" in c["reason"])
    original = dg.at_scat

    def at_scat_dropping_one(tmp_out, *args):
        original(tmp_out, *args)
        idx = np.unravel_index(
            np.argmax(np.abs(tmp_out).sum(axis=(3, 4))), tmp_out.shape[:3]
        )
        assert np.abs(tmp_out[idx]).sum() > 0
        tmp_out[idx] = 0.0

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
    assert rel > RTOL, "the golden comparison did not notice a dropped scattering term"
