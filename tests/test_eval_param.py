import numpy as np
import pytest
from lenstronomy.LensModel.lens_model import LensModel

from lensGW.waveform.waveform_utils import lens_waveform_model as L

ZL, ZS = 0.5, 2.0


def run(y, lra, ldec, masses):
    n = len(masses)
    return L.eval_param(y[0], y[1], lra, ldec, ZS, ZL, masses, ['POINT_MASS'] * n, False)


def residual(img_ra, img_dec, lens_list, kwargs, y):
    """Distance between the ray-shot image position and the true source position."""
    lm = LensModel(lens_list)
    bx, by = lm.ray_shooting(np.asarray(img_ra), np.asarray(img_dec), kwargs)
    return np.hypot(bx - y[0], by - y[1])


# NOTE: the source is kept off the symmetry axes on purpose. lenstronomy's grid search uses
# strict "<" to find local minima, so a source exactly on an axis of a symmetric configuration
# puts an image between two equal grid rows and it is silently missed.
def test_single_lens_analytic_images():
    y = np.array([0.3, 0.1])
    u = np.hypot(*y)
    ra, dec, _, _ = run(y, [0.0], [0.0], [1e6])
    radii = sorted([(u + np.sqrt(u**2 + 4)) / 2, (u - np.sqrt(u**2 + 4)) / 2])
    got = sorted(np.hypot(ra, dec) * np.sign(np.asarray(ra) * y[0] + np.asarray(dec) * y[1]))
    np.testing.assert_allclose(got, radii, rtol=1e-6)


def test_validates_input_lengths():
    with pytest.raises(ValueError):
        L.eval_param(0.3, 0.1, [0.0], [0.0, 0.0], ZS, ZL, [1e6, 1e6], ['POINT_MASS'] * 2, False)


def test_two_coincident_lenses_equal_one_lens_of_total_mass():
    y = (0.4, 0.1)
    ra2, _, _, kw = run(y, [0.0, 0.0], [0.0, 0.0], [6e5, 4e5])
    ra1, _, _, _ = run(y, [0.0], [0.0], [1e6])
    np.testing.assert_allclose(sorted(ra2), sorted(ra1), rtol=1e-5)
    assert kw['ScaleFactor'] > 0


def test_binary_lens_images_satisfy_lens_equation():
    y = (0.3, 0.1)
    ra, dec, kwargs, _ = run(y, [-1.0, 1.0], [0.0, 0.0], [6e5, 4e5])
    assert len(ra) >= 3  # a binary point-mass lens has 3 or 5 images
    assert residual(ra, dec, ['POINT_MASS'] * 2, kwargs, y).max() < 1e-6


def test_source_on_symmetry_axis_still_finds_images():
    # regression: used to return no images (tied grid minima + non-converging spurious candidates)
    ra, dec, _, _ = run((0.3, 0.0), [0.0], [0.0], [1e6])
    assert ra is not None and len(ra) == 2
