import os as _os
import warnings as _warnings

# gbmgeometry imports healpy, whose wheels bundle their own libomp; numba's
# "omp" threading layer then aborts the process with "OMP: Error #15" (two
# OpenMP runtimes) at the first parallel kernel. Unset or "omp" therefore
# becomes the process-safe "workqueue" layer. Set through the environment
# because numba re-reads its config from it when compiling.
if (_os.environ.get("NUMBA_THREADING_LAYER") or "default") in ("default", "omp"):
    if _os.environ.get("NUMBA_THREADING_LAYER") == "omp":
        _warnings.warn(
            "gbm_drm_gen: NUMBA_THREADING_LAYER=omp aborts alongside healpy's "
            "libomp; using 'workqueue' instead",
            RuntimeWarning,
        )
    _os.environ["NUMBA_THREADING_LAYER"] = "workqueue"

#from .drmgen import DRMGen
from .drmgen_tte import DRMGenTTE
from .drmgen_trig import DRMGenTrig

from .drmgen import DRMGen

from .create_rsp2 import create_rsp2


from .input_edges import NaiTTEEdges, BgoTTEEdges

from gbm_drm_gen.io.palantir import Palantir
try:
    
    from gbm_drm_gen.io.balrog_like import BALROGLike
    from gbm_drm_gen.io.balrog_drm import BALROG_DRM
    from gbm_drm_gen.io.balrog_healpix_map import BALROGHealpixMap    

except:
    BALROGLike = None
    BALROG_DRM = None
    BALROGHealpixMap = None




__all__ = [
    "DRMGenTTE",
    "DRMGenTrig",
    "NaiTTEEdges",
    "BgoTTEEdges",
    "BALROG_DRM",
    "BALROGLike",
    "BALROGHealpixMap",
    "Palantir",
]

from importlib.metadata import version as _v
__version__ = _v("gbm_drm_gen")
