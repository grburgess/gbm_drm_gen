# Declared changes to golden cases

This file lists golden cases whose stored matrix is changed by a declared bug fix.
`gbm_drm_gen/test/test_golden.py` skips any case id written in backticks in the
first column. Neither bug below changes a stored matrix, so no case ids appear here.

| case id | bug | effect |
|---|---|---|
| (all stored cases; compared per column, not skipped) | T3 | last input-bin column (index n_in-1) changes from 0 to the response; every other entry unchanged (1e-10) |
| (none) | B1 (`matrix_type=1` broadcast error, drmgen.py) | no stored golden matrix changed; mat_type 1 cases now build (oracle m2 - m0) |
| (none) | B2 (`in_edge` unbound for BGO custom edges, drmgen_tte.py) | no stored golden matrix changed; mat_type 1 cases now build (oracle m2 - m0) |
| (none) | B3 (`trfind` zero weights, matrix_functions.py) | no stored golden matrix changed (only positions that raised before now return the nearest grid point's matrix); the published interpolation is otherwise kept by user decision 2026-12-14 (board R9) |
