# Project memory · balrog-drm-audit

Created 2026-12-13. Read this file fully at session start. Update
after every verifier verdict and at session end — write before walking
away.

<!-- memory ladder: 1 open failure -> 2 investigated -> 3 verified fact -> 4 general rule -> 5 consulted next session
     ...plus one move DOWN: a fact a later verified fact contradicts is RETRACTED
     (deleted), not annotated. See SESSION END step 1. -->

Loop status: complete 2026-12-15
<!-- running | complete <YYYY-MM-DD> | escalated <YYYY-MM-DD>
     rewritten by SESSION END step 1. `loop-distill`'s `unclosed` check
     keys on the absence of `complete`, so a finished loop that never gets
     this line is flagged forever. -->

## Verified facts
<!-- stage 3 — stop guessing about these.
     Format: fact. Verified via <method>, <YYYY-MM-DD>.
     CURRENT STATE ONLY, not a history. RESUME reads this section whole every
     session, so a superseded line is a false fact re-injected every session.
     When a new fact makes one here impossible, retract the old line per
     SESSION END step 1 (delete if the loop dir is committed, else move it to
     ## Superseded) and carry its verbatim text into the Iteration log.
     NOT contradictions — keep both: a baseline and the result measured
     against it, a scope-split, a version-split, a general rule beside its
     special case. UNSURE IS THE DEFAULT: keep both, qualify, and flag for the
     structure pass. Never delete when unsure. -->

- DRM = barycentric interpolation of 3 tabulated direct matrices (_build_drm) + atmospheric scattering summed over num_theta × num_phi × 1 matrix products (+phi only since cc74fae; × 2 before) (at_scat, numba parallel); occultation returns a zero matrix when occult=True. Verified via source read of drmgen.py, 2026-12-13.
- Data: balrog_db.h5 (105 MB), trigdat_precalc.h5 (19 MB) in gbm_drm_gen/data; never modify. Verified via ls, 2026-12-13.
- Env: `uv sync --extra dev` on Python 3.12.16 / NumPy 2.5.5 / numba 0.68.1 works in a fresh clone with ../gbmgeometry; responsum is the optional extra `rsp` with static `[[tool.uv.dependency-metadata]]` (its 1.0.2 sdist cannot build on 3.12, and uv locks every extra). Verified via session-1 verifier fresh clone, 2026-12-14.
- numba's `omp` threading layer aborts (OMP Error #15) in any process that imports gbmgeometry, because healpy bundles its own libomp; the user's shell exports NUMBA_THREADING_LAYER=omp (~/.config/zsh/env.zsh). gbm_drm_gen/__init__.py maps unset/empty/omp → workqueue via the environment (numba re-reads config at compile). Verified via pytest under omp/unset/empty, 2026-12-14.
- Golden set: 114 cases (100 stored matrices + 14 mat_type 1 recorded as raising) captured at 5211951 in commit 7bbd7f1, before any optimisation commit; reproduced to 1e-10 at 6bd8d8f. Verified via verifier, 2026-12-14.
- Baseline (f0b86d0, 8 threads workqueue): task A (14 mat2 DRMs) 0.157 s, task B (1000 positions n5) 9.25 s; atmospheric scattering = 82 % (A) / 85 % (B) of cost. Verified via bench --record-baseline, 2026-12-14.
- `gbm_drm_gen.api.drm/drm_batch` are bit-identical to the stateful DRMGen on all 99 golden mat 0/2 cases and across 4 spawned processes. Verified via test_api + verifier, 2026-12-14.
- B1 (mat_type=1 broadcast error) and B2 (BGO custom edges UnboundLocalError) fixed in 53345d9; tests fail on f0b86d0, pass on HEAD. Verified via verifier pre-fix worktree, 2026-12-14.
- D6 (docs/audit/d6.md): T1, T2, T3 row alignment, T5 not bugs; T3 last input bin always zero (minor); T4 φ loop undecidable (half-weight reading: 100 keV area median −2.5 %). Verified via opus physics-audit scratch reimplementation reproducing golden to 4.4e-16, 2026-12-14.
- User decision 2026-12-14 (R9): B3 option (b) — keep the published nearest-3 sorted-weight interpolation; fix only the ZeroDivisionError (fallback when the weights sum to 0) with a failing-first test; mat0/mat2 golden must not change. Consequence: the continuity sweeps keep steps up to ~17 % of peak, so criterion 3 continuity cannot pass as written — GOAL §2 wording needs the user (proposal: the 16 sweeps become documented, decided exceptions). Verified via user message, 2026-12-14.
- Speed at a99d83c: task A (14 detectors via api.drm_detectors) 13.6–15.1×, task B (1000 positions via drm_batch) 21.3–22.2× vs baseline; all golden to 1e-10; B margin ~10 %. Verified via session-2 verifier + 2 orchestrator bench runs on an idle machine, 2026-12-14.
- Per-process caches for all 14 detectors at 128 output channels: F_all 521 MB, D_all 260 MB, at_scat_t 226 MB, rsps_all 130 MB (≈ 1.14 GB); max RSS ≈ 2.2 GB after 2800 DRMs. Verified via maker measurement (resource.getrusage), 2026-12-14.
- B3(b) fix 91d1b50: tests fail on 6b4b6a1, pass on HEAD; all 8 equator continuity sweeps now pass; 10 meridian sweeps (published interpolation) remain strict xfails. Verified via session-2 verifier, 2026-12-14.
- D6 T3 fixed (2d809ec, user decision): last input-bin column 0 → ~0.25× previous (NaI; database ends 46.9 MeV) / ~0.9–1.05× (BGO); other entries ≤ 2.6e-13; test fails on 25aeaa3. Verified via session-3 verifier, 2026-12-14.
- GOAL criteria 3 (decided exceptions count) and 5 (targets fixed 10×/20×) amended by the user 2026-12-14. Verified via user message, 2026-12-14.
- D6 T4 restored (cc74fae, user decision 2026-12-14): scattering sums only double_phi_cent[:, 0] (+phi), as v1.0.5; kernel equals a plain-NumPy v1.0.5 loop to 1e-12; test fails on e78e784. Golden comparisons run with both columns (test_golden.v110_phi_columns). Verified via session-4 verifier, 2026-12-14.
- Speed after T4 (idle machine, 2026-12-15): 14 detectors 25.5–25.7×, 1000 positions 35.3–36.1× vs baseline. Verified via session-5 verifier bench (exit 0), 2026-12-15.

## General rules
<!-- stage 4 — consult before re-deriving.
     Promoted when a pattern is verified ≥2×. -->
- Pass criteria text to a verifier inline (paste it); `$(cat file)` inside an Agent prompt is not expanded.
- A continuity bar on a quantity that rolls off to zero must normalise by the peak, not the local value, or smooth physics fails it.

## Routing overrides (learned)
<!-- task class | tier | reason | YYYY-MM-DD
     consulted by the router BEFORE GOAL.md §6 default routing.
     never above the ceiling; a class still failing at the ceiling is an
     Open failure, not a routing problem. -->

## Open failures
<!-- stages 1–2 — investigate next session.
     Format: <YYYY-MM-DD> · symptom · hypothesis. -->

- 2026-12-14 · (resolved 2026-12-14: user chose option (b), fixed 91d1b50) B3: `trfind` sky interpolation uses the 3 nearest grid points with sorted |weights| (ZeroDivisionError at el=0 for 12 az; steps up to 17 % of peak area); enclosing-triangle alternative changes golden 100 keV area median 1e-7, p90 2.2 %, max 10.6 %, and still leaves a 6 % step at el 83–84 on the az 0/180 meridian · needs-user (board R9); criterion 3 blocked until decided. docs/audit/b3.md.
- 2026-12-14 · (resolved 2026-12-14: user decision, range(1) restored cc74fae) D6 T4 (φ loop full weight on both halves) undecidable without the GBM table documentation or an official RSP2 near the limb · needs-user (R9).
- 2026-12-14 · responsum cannot build/import on 3.12/NumPy 2 · board R8 to the user (not blocking; 2 skips).
- 2026-12-14 · (resolved 2026-12-14: GOAL amended) criteria 3 and 5 cannot PASS without GOAL wording from the user: criterion 5 is still marked PROVISIONAL (targets now met: A ~15×, B ~22×); criterion 3 continuity conflicts with the R9 option-(b) decision (10 meridian sweeps). Proposed: fix criterion 5 targets at 10× / 20×; criterion 3 accepts sweeps covered by a recorded user decision listed in skips.md · needs-user.
- 2026-12-14 · memory: ~2.2 GB RSS per process with all 14 detectors cached; cosmogrb workers multiply this · flagged on board C6; options: drop rsps_all duplicate (130 MB), LRU cap.
- 2026-12-14 · routing deviation: env fixes (uv metadata, threading layer), the golden script/test, the B3 diagnosis and the physics-test xfail edits were done by the orchestrator, not by routed makers; the verifier stayed independent. Keep makers for code from session 2 on.
- 2026-12-14 · (resolved 2026-12-15: idle-machine bench passed) bench needs an idle machine: the user's other projects ran load ~76–100 during session 3; criterion 5 last measured idle at a99d83c (A 15×, B 22×); the T3 fix and any T4 change must be re-benched · needs a quiet window.
- 2026-12-14 · BOARD log line (not written by this loop): "user: R9 T4 → responses before the φ-loop change are correct; reference gbm_drm_gen v1.0.5 (a9ed330, range(1)); range(2) from 008567e / v1.1.0 is the bug". Not acted on until the user confirms in this loop's session: it changes every mat2 matrix (median −2 %, up to −64 % at 100 keV) · needs-user. RESOLVED 2026-12-14: user confirmed in this session ("confirm") → restore range(1) only; T1/T2/T5 (008567e fixes D6 found correct) stay.

## Advisor log
<!-- one line per advisor call; see references/advisor-protocol.md -->
none

## Iteration log
<!-- one line per iteration:
     <session>.<iter> · class:<label> · tier:<used> · maker: <action> · verdict: PASS | gaps(<n>): <short> -->
1.1 · class:env-uv · tier:haiku (+orchestrator fixes) · maker: pyproject/uv py3.12, pkg_resources→importlib, responsum→optional extra rsp (1.0.2 cannot build/import on 3.12/NumPy2) with static uv metadata, numba omp→workqueue (healpy libomp abort); commit 5211951; pytest 3 passed 2 skipped (skips.md) · verdict: deferred to session-end verifier
1.2 · class:golden-capture · tier:orchestrator (script written by orchestrator, see Open failures note on routing) · maker: 114 golden cases at 5211951 (100 stored, 14 mat_type=1 raise → bug B1), test_golden.py incl. C4 control; 102 passed; commit 7bbd7f1 · verdict: deferred to session-end verifier
1.3 · class:baseline · tier:haiku · maker: gbm_drm_gen/bench.py + docs/audit/baseline.{md,json} at 7bbd7f1 (A 0.157 s, B 9.25 s; scattering 82-85 %); bench exit 1 (ratios ~1) as expected; commit f0b86d0 · verdict: deferred to session-end verifier
1.4 · fan-out: stateless-api (sonnet, 953d918: drm/drm_batch bit-identical, 4-proc ok) · bug-regression (sonnet, 53345d9: B1 mat_type=1 broadcast, B2 BGO custom edges; fail on f0b86d0, pass HEAD) · physics-audit D6 (opus, docs/audit/d6.md: T4 undecidable, T3 last-bin minor) · physics-tests (sonnet + orchestrator diagnosis, commit 6bd8d8f: B3 trfind sky interpolation, needs-user, 16 strict xfails) · suite 236 passed 2 skipped 16 xfailed · verdict: verifier next
1.5 · class:verify · tier:sonnet · verifier (fresh clone, GOAL §2–3 only) at 6bd8d8f · verdict: 4/7 PASS (1,2,4,6 + controls C1–C6); gaps(3): C3 continuity strict-xfailed on B3 (needs-user R9), C5 provisional (bench A 0.83×, B 0.93×; no speed work yet), C7 contract "Verified at" missing → fixed by orchestrator after verdict (board also untracked in cosmogrb, so §4 dates cannot be compared with git log)
2.1 · fan-out: bug-regression B3(b) (sonnet, 91d1b50: trfind nearest-point fallback when weights sum to 0; fails on 6b4b6a1, golden unchanged) · drm-speed round 1 (sonnet high, uncommitted: cached D/F per grid point, terms grouped by grid point, prange batch; golden/api/bugs pass, C4 control broken by interface change; bench A 3.96×, B 22.2×) · verdict: maker round 2 (C4 control, dead code, batch-vs-drm test, task A, memory) before verifier
2.2 · class:drm-speed round 2 · tier:sonnet high · maker: C4 control rebuilt (drops one theta/phi/k term, rel 1.0) + faithfulness check; par/_scat_sum_parallel removed; closest_dot kept (5.7× faster search, same choice on 1e5 dirs); drm_batch 64-position and drm_detectors 14-detector bit-identity tests; api.drm_detectors (threads, nogil); orchestrator un-xfailed the 6 equator sweeps (pass since B3 fix); commits f69ef49, a99d83c; bench (orchestrator, idle) A 15.1×/14.8×, B 22.2×/22.0× · verdict: verifier next
2.3 · class:verify · tier:sonnet · verifier (fresh clone, GOAL §2–3) at a99d83c · verdict: 4/7 PASS (1 2 4 6, controls C1 C2 C4 C5 C6); gaps(3): C3 continuity (10 meridian sweeps strict-xfail by R9(b), criterion text unchanged), C5 met (A 13.6×, B 22.2×) but PROVISIONAL, C7 board §1/§2 stale → fixed by orchestrator after verdict
3.1 · class:bug-regression (T3, user: fix) · tier:sonnet + orchestrator test · GOAL criteria 3/5 amended by the user (25aeaa3); T3 test (strict xfail at 25aeaa3) → fix 2d809ec: tmp_phot_bin gets in_edge[-1], last column 0 → ~0.25× prev (NaI; database ends 46.9 MeV) / ~1× (BGO), other entries ≤ 2.6e-13; golden/api/B1 compare all but the declared column; suite 256 passed 2 skipped 10 xfailed; C7 posted before commit · verdict: verifier after the machine is idle (another project's make_golden.py workers at ~90 % CPU ×5)
3.2 · class:verify · tier:sonnet · verifier (fresh clone, amended GOAL §2–3) at 2d809ec · verdict: 5/7 PASS (1 2 3 4 6; controls C1–C6); C5 NOT MEASURED (load ~100 from the user's lensed_grb_251115a and GBM-background-model jobs; orchestrator bench under load 6.5×/10× invalid); C7 board stale → fixed by orchestrator after verdict
4.1 · class:bugfix · tier:ceiling (orchestrator) · T4 restore: loader gives only double_phi_cent[:, :1], kernel loops over phi columns; test_t4 vs plain-NumPy v1.0.5 loop (1e-12; ref with both columns matches old kernel to 7e-16) fails 4/4 on e78e784, passes at cc74fae; golden/api/B1 golden comparisons run with both columns (test_golden.v110_phi_columns); C8 posted before commit; suite 260/2/10 · verdict: pending verifier
4.2 · class:verify · tier:sonnet · verifier (fresh clone) at e43bfcd · verdict: 5/7 PASS (1 2 3 4 6; controls C1–C6; all 5 bug tests fail on their pre-fix commits); C5 NOT MEASURED (load 152–162); C7 board 'Verified at' stale → fixed by orchestrator after verdict
5.1 · class:verify · tier:sonnet · verifier for criteria 5 and 7 at 266a026 (1-min load 5.8) · verdict: 5 PASS (A 25.5×, B 35.3×, exit 0), 7 PASS, C1 PASS → with 1 2 3 4 6 from 4.2 (e43bfcd; only loop files changed since): 7/7 COMPLETE
distill P1/P2 (user-approved 2026-12-15) · retracted Verified fact, verbatim: "The new kernel blends each (theta, phi) at_scat table once and adds it for both ±phi directions at full weight (the T4 reading in d6.md). Verified via source read of _scat_sum_serial, 2026-12-14." (superseded by the D6 T4 restore, cc74fae); qualified the DRM fact (× 2 → × 1 since cc74fae); B3 and T4 Open failures marked resolved

## Consult
<!-- skills/files to read at session start, one per line -->
- ../../.claude/PROJECT-LEARNINGS.md
- /Users/jburgess/coding/projects/cosmogrb/docs/program/BOARD.md   <!-- program board: protocol, contracts, requests -->
- /Users/jburgess/coding/projects/cosmogrb/docs/audit/2026-12-13-audit-plan.md   <!-- why this loop exists (§7) -->   <!-- project layer: cross-loop facts, rules, loop-system notes -->

## Auto mode
<!-- read by an auto session to decide continue-vs-halt against the ceiling BEFORE designing the session. -->
- status: on
- budget spent: 13 / 30
- session-in-progress: no   <!-- set `yes <ISO timestamp>` at session start, back to `no` at SESSION END; a wakeup that finds `yes` must not double-run. This is the ONLY double-run guard. Exceptions: RESUME's liveness test may treat it as stale (newest loop/worktree write > 2 h old AND no live process) and resume the interrupted iteration; separately, `loop-distill` may clear a long-abandoned flag — and only when this STATE's mtime is >24h AND `Last session` is not today; a merely slow session (long build, wide test matrix) is flagged, never cleared. -->
- last wakeup: none
- halt reason: none — loop complete 2026-12-15

## Last session
<!-- Session <k> of <max sessions> · <YYYY-MM-DD> · what happened · criteria <n>/<m> passing
     Next: <exact next action> -->

Session 5 of 6 · 2026-12-15 · machine went idle; bench 25.7×/36.1× (orchestrator) and 25.5×/35.3× (verifier, exit 0); board updated; criteria 7/7 → loop COMPLETE.
Next: none for the loop. User: merge `audit/modernise` into master and push when ready; R8 (responsum on 3.12) stays with the user; the lensing analysis's frozen copy predates T4 (board C8).
Memory check (2026-12-15, s5): 1 fact added; 0 retractions; 1 open failure resolved (idle bench).

## Superseded
<!-- Retracted lines, kept verbatim for provenance. NOT READ AT RESUME — this
     is the one STATE.md section the session-start read skips, which is the
     whole point: the line leaves the working set without leaving the file.
     Only the structure pass and loop-distill read it.
     Format: <YYYY-MM-DD retracted> · <verbatim old line> · superseded by: <handle> -->
