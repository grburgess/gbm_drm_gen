# Bug regression tests

Tests live in `gbm_drm_gen/test/test_bugs.py`. Pre-fix commit: f0b86d0 (code unfixed).

| id | bug | file:function | test | pre-fix commit | pre-fix result | HEAD result |
|---|---|---|---|---|---|---|
| B1 | `matrix_type=1` raised `ValueError: unable to broadcast argument 1 to output array` (`binned_matrix = atscat_diff_matrix` has one row fewer than `binned_matrix`) | gbm_drm_gen/drmgen.py:_build_drm | `test_b1_scattered_only_matrix_builds_and_equals_m2_minus_m0` (14 cases; asserts `max abs(m1-(m2-m0)) <= 1e-12*max abs(m2)` against golden companions) | f0b86d0 | 14 failed (ValueError) | 14 passed (worst relative error 9.6e-17) |
| B2 | BGO branch with `custom_input_edges` set `self._in_edge` instead of `in_edge` | gbm_drm_gen/drmgen_tte.py:DRMGenTTE.__init__ | `test_b2_bgo_custom_input_edges` | f0b86d0 | failed (UnboundLocalError) | passed |
