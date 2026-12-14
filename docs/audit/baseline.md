# DRM timing baseline

Recorded by `gbm_drm_gen/bench.py` (`--record-baseline`) at commit `7bbd7f1d8b48f346220aaea94afc5ac2977b85a9`, machine Apple M1 Max, 2026-12-14. Numbers are the median of 5 timed runs after one untimed warm-up.

| field | value |
|---|---|
| task_A_median_s | 0.156624 |
| task_B_median_s | 9.254645 |
| task_A_direct_s | 0.028835 |
| task_A_scatter_s | 0.127789 |
| task_B_direct_s | 1.412379 (200 positions, scaled x5) |
| task_B_scatter_s | 7.842266 |
| implementation | stateful DRMGen (set_time/set_location) |
| git_commit | 7bbd7f1d8b48f346220aaea94afc5ac2977b85a9 |
| numba_version | 0.68.1 |
| numpy_version | 2.5.5 |
| NUMBA_NUM_THREADS | 8 |
| THREADING_LAYER | workqueue |
| numba_get_num_threads | 8 |
| machine | Apple M1 Max |
| date | 2026-12-14 |

## Direct vs scattering split

| task | total (s) | direct (s, %) | scatter (s, %) |
|---|---|---|---|
| A (14 DRMs) | 0.156624 | 0.028835 (18.4%) | 0.127789 (81.6%) |
| B (1000 positions, n5) | 9.254645 | 1.412379 (15.3%) | 7.842266 (84.7%) |

Direct cost is the mat_type=0 median; scatter is mat_type=2 minus mat_type=0. Task B direct is 200 positions timed and multiplied by 5.

## Default-run check (current code, same commit)

ratio_A = 0.983 (target >= 10), ratio_B = 0.996 (target >= 20). FAIL, expected since no optimisation has landed yet.

## Commands

```
uv run python -m gbm_drm_gen.bench --record-baseline
uv run python -m gbm_drm_gen.bench
```

`gbm_drm_gen.api` does not exist yet, so the stateful DRMGen path was timed.
