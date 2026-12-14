# Declared changes to golden cases

This file lists golden cases whose stored matrix is changed by a declared bug fix.
`gbm_drm_gen/test/test_golden.py` skips any case id written in backticks in the
first column. No change below needs a case to be skipped, so no case ids appear here.

| case id | bug | effect |
|---|---|---|
| (all stored cases; compared per column, not skipped) | T3 | last input-bin column (index n_in-1) changes from 0 to the response; every other entry unchanged (1e-10) |
| (all stored mat_type 2 cases; compared with both phi columns, not skipped) | T4 (scattering phi loop restored to v1.0.5 `range(1)`, user decision 2026-12-14, board R9/C8) | the default now sums only the +phi column of `double_phi_cent`, so the scattered part of every mat_type 1/2 matrix shrinks: over the 68 non-zero stored mat2 cases the 100 keV area changes by median −0.02 %, 28 > 1 %, 12 > 10 %, largest −64.5 %; largest entry change 32 % of the matrix peak. `test_golden.py` puts both columns back (fixture `v110_phi_table`) and still compares every case to 1e-10; `test_bugs.py::test_t4_*` checks the one-column default against a v1.0.5 reference loop |
| (none) | B1 (`matrix_type=1` broadcast error, drmgen.py) | no stored golden matrix changed; mat_type 1 cases now build (oracle m2 - m0) |
| (none) | B2 (`in_edge` unbound for BGO custom edges, drmgen_tte.py) | no stored golden matrix changed; mat_type 1 cases now build (oracle m2 - m0) |
| (none) | B3 (`trfind` zero weights, matrix_functions.py) | no stored golden matrix changed (only positions that raised before now return the nearest grid point's matrix); the published interpolation is otherwise kept by user decision 2026-12-14 (board R9) |
