# Bug regression tests

Tests live in `gbm_drm_gen/test/test_bugs.py`. Pre-fix commit: f0b86d0 (code unfixed).

| id | bug | file:function | test | pre-fix commit | pre-fix result | HEAD result |
|---|---|---|---|---|---|---|
| B1 | `matrix_type=1` raised `ValueError: unable to broadcast argument 1 to output array` (`binned_matrix = atscat_diff_matrix` has one row fewer than `binned_matrix`) | gbm_drm_gen/drmgen.py:_build_drm | `test_b1_scattered_only_matrix_builds_and_equals_m2_minus_m0` (14 cases; asserts `max abs(m1-(m2-m0)) <= 1e-12*max abs(m2)` against golden companions) | f0b86d0 | 14 failed (ValueError) | 14 passed (worst relative error 9.6e-17) |
| B2 | BGO branch with `custom_input_edges` set `self._in_edge` instead of `in_edge` | gbm_drm_gen/drmgen_tte.py:DRMGenTTE.__init__ | `test_b2_bgo_custom_input_edges` | f0b86d0 | failed (UnboundLocalError) | passed |
| B3 | `trfind` `ZeroDivisionError` for degenerate nearest-3 triangles (P and the 3 points on one great circle give all-zero weights; `_build_drm` divides by their sum) | gbm_drm_gen/matrix_functions.py:trfind | `test_b3_no_zero_division_on_degenerate_triangle` (n0/b0, mat_type 0/2, el=0, az 34/46/133/214/313; finite, non-zero, 100 keV area continuous with az±0.5) | 6b4b6a1 | FAIL (ZeroDivisionError) | PASS |
| T4 | atmospheric scattering summed over ±phi (`range(2)`, 008567e / v1.1.0) instead of +phi only as in v1.0.5 (a9ed330); bug by user decision 2026-12-14 (board R9) | gbm_drm_gen/drmgen.py:_scat_slots/_scat_sum_serial, basersp_numba.py:DetDatabase_numba | `test_t4_scattering_uses_v105_phi_loop` (n0/b0 × 2 geometries; kernel `at_scat` vs a plain-NumPy v1.0.5 loop, 1e-12) | e78e784 | 4 failed (40 % off) | 4 passed |
| T3 | last input bin always zero | gbm_drm_gen/drmgen.py:_make_drm_numba/_build_drm (+ api.py) | `test_physics.py::test_last_input_bin_has_response` | 25aeaa3 | FAIL | PASS |
