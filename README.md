# lensGW

![lensGW](https://github.com/SSingh087/lensGW/blob/main/lensGW.png)

**lensGW** is a Python package for **geometrical-optics gravitational-wave lensing**. Given a lens model and a source position it finds the lensed images (via [lenstronomy](https://github.com/lenstronomy/lenstronomy)), computes their magnifications, time delays and Morse indices, builds the frequency-domain amplification factor F(f), and applies it to [PyCBC](https://pycbc.org) waveforms.

> **Regime:** geometrical optics only (point-like images, valid when the GW wavelength is much smaller than the lens scale). For wave-optics lensing of long-wavelength sources, e.g. LISA massive black hole binaries, use [GWLENS](https://github.com/hsreekanth15/GWLENS) instead. That is what [lisa-mbhb](https://github.com/SSingh087/lisa-mbhb) uses. lensGW has no dependency on it, and lisa-mbhb does not depend on lensGW.

## Installation

Python ≥ 3.9. PyCBC is the heavy dependency; installing into a fresh conda environment is easiest.

```bash
conda create -n lensgw python=3.11
conda activate lensgw
git clone https://github.com/SSingh087/lensGW.git
cd lensGW
pip install -e .
```

Dependencies (installed automatically, also listed in [requirements.txt](requirements.txt)): `numpy`, `astropy`, `matplotlib`, `pycbc`, `lenstronomy`.

## Related work

- S. Singh, *Prospects of Detection of Lensed Gravitational Wave Signals* (2022), Zenodo. [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.7029226.svg)](https://doi.org/10.5281/zenodo.7029226). Code: [Prospects-of-LGWs](https://github.com/SSingh087/Prospects-of-LGWs).

## Package layout

| Module | Contents |
|---|---|
| `lensGW.solver` | `lens_eq_solutions` (iterative lens-equation solver) and `microimages` / `OneDeflector` (image finding for a macromodel plus micro-lenses) |
| `lensGW.amplification_factor` | `geometricalOpticsMagnification`, `amplification_from_data`: F(f) = Σ √\|μⱼ\| exp[iπ(2f tⱼ − nⱼ)] |
| `lensGW.utils` | `magnifications`, `TimeDelay`, `NablaTimeDelay`, `getMinMaxSaddle` (Morse indices), `eval_Einstein_radius`, `get_lensed_gws` |
| `lensGW.waveform` | `lens_waveform_model.eval_param`: images for a given source/lens configuration |
| `lensGW.postprocess` | `plot_images`: plotting of image positions and the lens model |
| `lensGW.constants` | physical constants (LALSuite values) |

## Typical workflow

1. Set the source and lens sky positions, redshifts and lens mass, and choose the lens profiles (lenstronomy names, e.g. `POINT_MASS`).
2. Find the images with `lens_waveform_model.eval_param(...)`, which returns the image positions, the lens kwargs and the solver kwargs.
3. Compute magnifications, time delays and Morse indices with `lensGW.utils`.
4. Build F(f) with `geometricalOpticsMagnification`, then lens the PyCBC polarizations with `get_lensed_gws(F, hp, hc)`.

## Multi-lens support

`lens_waveform_model.eval_param` handles one lens or several point-mass lenses at the same redshift (e.g. a binary lens). Pass one entry per lens in `mL`, `lens_ra`, `lens_dec` and `lens_model_list`. The source position is in units of the Einstein radius of the *total* mass, and each lens position is in units of that lens' own Einstein radius.

```python
from lensGW.waveform.waveform_utils import lens_waveform_model as L

ra, dec, kwargs_lens, solver_kwargs = L.eval_param(
    0.3, 0.1,                      # source position
    [-1.0, 1.0], [0.0, 0.0],       # lens positions
    2.0, 0.5,                      # zS, zL
    [6e5, 4e5],                    # lens masses [Msun]
    ['POINT_MASS'] * 2, False)     # lens models, optimization off
```

## Known limitations

- Multi-lens support covers lenses at a single redshift, solved together as one macromodel.
- `eval_param` returns `None` for the images if none are found.
- Test coverage is limited to image finding (`tests/test_eval_param.py`); the amplification factor and waveform lensing are not tested yet.

## Development

```bash
pip install -e . pytest ruff
ruff check .
pytest
```

Every push and pull request runs the same lint and test steps through GitHub Actions (continuous integration), see [.github/workflows/ci.yml](.github/workflows/ci.yml).

## License

GPL-3.0, see [LICENSE](LICENSE).

## Author

Shashwat Singh
