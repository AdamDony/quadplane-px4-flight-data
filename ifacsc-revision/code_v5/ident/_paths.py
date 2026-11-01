"""Paths of the published revision code, relative to this repository (no machine-specific path).
IFAC: the ifacsc-revision/ folder (code_v5/, results/, figures/), with a trailing slash.
REPO: the repository root, with a trailing slash.  ARCH: data/archive (one folder per session, log001.px4log)."""
import os
_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.isdir(os.path.join(_d, "code_v5")) or not os.path.isdir(os.path.join(_d, "results")):
    _p = os.path.dirname(_d)
    if _p == _d: raise RuntimeError("ifacsc-revision folder not found above " + __file__)
    _d = _p
IFAC = _d + os.sep
REPO = os.path.dirname(_d) + os.sep
ARCH = REPO + "data/archive"
