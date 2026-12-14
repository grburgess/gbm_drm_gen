# Skipped tests

| test | file | reason | remove when |
|---|---|---|---|
| `test_basic_generation` | `gbm_drm_gen/test/test_drm_gen.py` | `pytest.importorskip("responsum")`: responsum 1.0.2 does not build on Python 3.12 (bundled versioneer uses `configparser.SafeConfigParser`, removed in 3.12); once built it also fails to import (`pkg_resources` in responsum's `utils/package_data.py` and `utils/fits_file.py`; `np.object` in responsum's `response.py` ×3 and `utils/fits_file.py`), checked in a scratch build 2026-12-14. Optional extra `rsp`. Board request R8. | a fixed responsum is released |
| `test_rsp2_gen` | `gbm_drm_gen/test/test_drm_gen.py` | same as above | a fixed responsum is released |
| `test_effective_area_continuous` (10 of 18 sweeps: the two meridians for n0, n6 and the az 0/180 meridian for b0, mat_type 0 and 2) | `gbm_drm_gen/test/test_physics.py` | strict xfail: B3, the published `trfind` interpolation (nearest 3 grid points, sorted weights) steps by up to 17 % of peak area near the detector-frame poles; kept by user decision 2026-12-14 (board R9 option b); only the crash was fixed (91d1b50, after which the equator sweeps pass); see docs/audit/b3.md | criterion 3 is reworded or B3 is revisited |
| `test_last_input_bin_has_response` (4: n0/b0 × mat_type 0/2) | `gbm_drm_gen/test/test_physics.py` | strict xfail: D6 T3, the last input bin is always zero (`tmp_phot_bin` has no `in_edge[-1]`); awaiting the user's decision (fix = last column ≈ 0.51 × the previous bin's area, nothing else changes) | T3 is decided |
