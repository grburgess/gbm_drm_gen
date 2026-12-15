# Project learnings · gbm_drm_gen

Distilled by `loop-distill` 2026-12-15 (1 loop). Authoritative project ledger; loops read it at RESUME.

## 1 Project state as-is
Foundation package of the cosmogrb program (board: ~/coding/projects/cosmogrb/docs/program/BOARD.md).
balrog-drm-audit COMPLETE 2026-12-15, 7/7 verified. Branch `audit/modernise` (fb24f1d), not merged, not pushed: merging is the user's step.
What the branch delivers: Python 3.12 / NumPy 2 install via uv; golden matrices (docs/audit/golden, 100 stored) reproduced to 1e-10; stateless API `gbm_drm_gen.api.drm / drm_batch / drm_detectors`; B1, B2, B3(b), D6 T3 and T4 fixes; 14 detectors 25.5× and 1000 positions 35.3× faster than baseline.
Output changes vs the published code (board C7, C8): the last input bin now has a response (T3), and the atmospheric scattering sums the +phi column only, as v1.0.5 (T4, up to −64.5 % at 100 keV). The lensed_grb_251115a analysis uses a frozen copy from before both.
Open outside the loop: board R8 (responsum does not build on 3.12; 2 skipped tests); ~2.2 GB RSS per process with all 14 detectors cached (board C6).

## 2 Loop registry + health

| loop | sessions | criteria | status | last touched | flags |
|---|---|---|---|---|---|
| balrog-drm-audit | 5 | 7/7 | complete 2026-12-15 | 2026-12-15 | — (§6 items fixed via P1/P2) |

## 3 Cross-loop verified facts
- Golden matrices (7bbd7f1, from code at 5211951) are never regenerated; output changes are declared in docs/audit/declared_changes.md, and the golden comparisons for mat 1/2 run with both phi columns (`test_golden.v110_phi_columns`). Verified via session-4 verifier, 2026-12-14. · used:0 last:2026-12-15
- Speed on an idle machine (2026-12-15, after T4): 14 detectors 25.5–25.7×, 1000 positions 35.3–36.1× vs the f0b86d0 baseline. Verified via session-5 verifier, 2026-12-15. · used:0 last:2026-12-15

## 4 Cross-loop rules
- numba `omp` threading layer + healpy (pulled in by gbmgeometry) = OMP Error #15 abort; the package forces workqueue because the user's shell exports omp. · used:1 last:2026-12-14
- Program rules live on the board (unbinned exact sampling; fix in own repo; M1 CPU float64). · used:1 last:2026-12-14
- Bench only when the 1-minute load is < 4–8: the user's other projects run this machine at load 100–240, which halves measured speed ratios. · used:2 last:2026-12-15
- Any change to DRM output gets a board C row (with size) before the commit, and a declared_changes.md row; never regenerate the golden files. · used:3 last:2026-12-15

## 5 Loop-system project notes
- Board log lines can carry user decisions written by another session (T4, 2026-12-14). They were confirmed with the user in the loop's own session before acting; keep doing that.
- Verifier prompts: paste GOAL text inline (`$(cat)` is not expanded in Agent prompts).

## 6 Stale / dangling / open
(All three items below were fixed 2026-12-15 by P1/P2.)
- contradiction (balrog-drm-audit Verified facts): "The new kernel ... adds it for both ±phi directions at full weight" vs "D6 T4 restored (cc74fae) ... sums only double_phi_cent[:, 0]". Both cannot be true now; proposal §7 P1.
- stale fact: the first Verified fact says scattering is "summed over num_theta × num_phi × 2"; since cc74fae it is × 1. Proposal §7 P1.
- stale-open (Open failures): the B3 line (decided 2026-12-14, option b, fixed 91d1b50) and the "D6 T4 undecidable · needs-user" line (resolved cc74fae) are still listed as open. Proposal §7 P2.

## 7 Promotion ledger
- P1 · retract/qualify 2 balrog-drm-audit Verified facts (±phi full-weight kernel fact; "× 2" in the DRM fact) → since the loop dir is committed, delete the ±phi line and edit "× 2" to "× 1 (+phi only since cc74fae)", carrying the old text into the iteration log · status:applied 2026-12-15 (user approved)
- P2 · mark the B3 and T4 Open-failures lines "(resolved …)" in balrog-drm-audit STATE · status:applied 2026-12-15 (user approved)
- P3 · global-learnings row 2026-12-15 "a speed gate on a shared machine needs a load guard" · phase-4 verifier HOLDS (under load 6.5×/10× vs targets 10×/20× would have failed; idle runs passed) · mirrored map:gl-2026-12-15-speed-gate-load-guard · status:promoted (global-learnings tier 1)
- CLAUDE.md block: not written. The project has no CLAUDE.md, and no rule clears the bar: the omp rule is already enforced by the package itself, and the bench and C-row rules only matter to audit loops, so they stay in §4.

## 8 Ideation
- Memory: drop the rsps_all duplicate (130 MB) or cap the per-detector caches (LRU) before cosmogrb runs many workers (board C6).
- Re-check T4 against an official GBM RSP2 for a source near the Earth limb, if one is available (d6.md T4: the table normalisation is still undocumented).
- Update the lensed_grb_251115a frozen copy to include T3/T4, or record why not (board C8).

## 9 Run log
- 2026-12-15 · loop-distill · triggered by balrog-drm-audit completion · 1 loop · flags: contradiction 1, stale-open 2 · promotions: P3 HOLDS → global row verified + mapped; loop node loop-balrog-drm-audit added · proposals P1, P2 await approval · CLAUDE.md: none written (nothing qualified)
