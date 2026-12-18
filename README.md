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

## Known limitations

- Only the single-lens branch of `lens_waveform_model.eval_param` works. The multi-lens branch is marked work in progress in the source and refers to variables it never defines.
- `eval_param` is called on the class, not on an instance.
- There are no tests or worked examples yet.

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
