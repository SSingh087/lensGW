"""Run ONE eval_param case and report time and peak memory.

Usage: python scripts/memcheck_one.py {single|coinc|binary} {0|1}
       (second argument: optimization off=0 / on=1)
"""
import resource
import sys
import time
import warnings

warnings.filterwarnings("ignore")
from lensGW.waveform.waveform_utils import lens_waveform_model as L

case, optim = sys.argv[1], sys.argv[2] == '1'
cfg = {'single': ((0.3, 0.1), [0.0], [0.0], [1e6]),
       'coinc': ((0.4, 0.1), [0.0, 0.0], [0.0, 0.0], [6e5, 4e5]),
       'binary': ((0.3, 0.1), [-1.0, 1.0], [0.0, 0.0], [6e5, 4e5])}[case]
y, lra, ldec, m = cfg
t = time.time()
r = L.eval_param(y[0], y[1], lra, ldec, 2.0, 0.5, m, ['POINT_MASS'] * len(m), optim)
print(case, 'optim=%s' % optim, 'images:', None if r[0] is None else len(r[0]),
      '%.1fs' % (time.time() - t), '%d MB peak' % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024))
