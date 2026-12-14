# Skipped tests

| test | file | reason | remove when |
|---|---|---|---|
| `test_basic_generation` | `gbm_drm_gen/test/test_drm_gen.py` | `pytest.importorskip("responsum")`: responsum 1.0.2 does not build on Python 3.12 (bundled versioneer uses `configparser.SafeConfigParser`, removed in 3.12); once built it also fails to import (`pkg_resources` in responsum's `utils/package_data.py` and `utils/fits_file.py`; `np.object` in responsum's `response.py` ×3 and `utils/fits_file.py`), checked in a scratch build 2026-12-14. Optional extra `rsp`. Board request R8. | a fixed responsum is released |
| `test_rsp2_gen` | `gbm_drm_gen/test/test_drm_gen.py` | same as above | a fixed responsum is released |
