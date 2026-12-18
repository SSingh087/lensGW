"""Run the multi-lens image finder on a few configurations and print the results.

Usage: python scripts/multilens_check.py
"""
import numpy as np
from lensGW.waveform.waveform_utils import lens_waveform_model as L
from lensGW.utils.utils import magnifications

ZL, ZS = 0.5, 2.0
cases = {
    "single lens, y=(0.3, 0.1)": ((0.3, 0.1), [0.0], [0.0], [1e6]),
    "two coincident lenses, y=(0.3, 0.1)": ((0.3, 0.1), [0.0, 0.0], [0.0, 0.0], [6e5, 4e5]),
    "binary lens, 3 or 5 images": ((0.3, 0.1), [-1.0, 1.0], [0.0, 0.0], [6e5, 4e5]),
}
for name, (y, lra, ldec, m) in cases.items():
    n = len(m)
    ra, dec, kw, sk = L.eval_param(y[0], y[1], lra, ldec, ZS, ZL, m, ['POINT_MASS'] * n, False)
    print("==", name)
    print("  images:", len(ra))
    print("  ra   :", np.round(ra, 6))
    print("  dec  :", np.round(dec, 6))
    print("  mu   :", np.round(magnifications(ra, dec, ['POINT_MASS'] * n, kw), 4))
