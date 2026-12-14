# Project learnings · gbm_drm_gen

Seeded by `loop-system` INIT 2026-12-13 — not yet distilled.

## 1 Project state as-is
Foundation package of the cosmogrb program (board: ~/coding/projects/cosmogrb/docs/program/BOARD.md). Loop balrog-drm-audit session 1 done 2026-12-14 (4/7; halted on board R9 needs-user).

## 2 Loop registry + health

| loop | sessions | criteria | status | last touched | flags |
|---|---|---|---|---|---|
| balrog-drm-audit | 1 | 4/7 | running (halted: R9 needs-user) | 2026-12-14 | — |

## 3 Cross-loop verified facts

## 4 Cross-loop rules
- numba `omp` threading layer + healpy (pulled in by gbmgeometry) = OMP Error #15 abort; the package forces workqueue (user env exports omp).
- Program rules live on the board (unbinned exact sampling; fix in own repo; M1 CPU float64).

## 5 Loop-system project notes

## 6 Stale / dangling / open

## 7 Promotion ledger

## 8 Ideation

## 9 Run log
