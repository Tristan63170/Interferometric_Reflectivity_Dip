# Interferometric Reflectivity Dip study

_This repository is dedicated to the study of "the Interferometric Reflectivity Dip" a new plasmonic effect predicted theoretically by the PHOTON/ELENA team from Institut Pascal (Clermont-Ferrand in France)._

## 📘 Overview

Surface Plasmon Resonance (SPR) sensors are used to measure biomolecular interactions in biological analyses. Current SPR sensors, which rely on measuring the reflection coefficient, are considered to be operating near the fundamental limit of sensitivity.

In 2016, a theoretical scientific paper suggested that SPR could induce a new effect—beam narrowing—which has the potential to push the accepted boundaries of SPR sensor sensitivity. This beam narrowing is thought to result from interference between the reflected beam (originating from the incoming beam's reflection on a multilayered structure) and the surface plasmon (excited within the structure by the incoming beam). This effect is now referred to as the Interferometric Reflectivity Dip.

The goal of this repository is to carry out a complete numerical analysis of the effect predicted in 2016, with the aim of proposing a realistic setup to observe it and evaluating its potential impact on SPR sensor sensitivity. The first step is to identify the experimental parameters that maximize the effect, then design a corresponding realistic setup, and finally compare its sensitivity to that of current SPR sensors.

Two versions of the study have been conducted, depending on the material at the end of the multilayered structure. In the first version, air is considered, corresponding to the 2016 paper. In the second version, water is used, which better reflects real-world SPR sensor conditions. Each version is stored in a dedicated folder; the code is largely similar across both, but the results differ.

The entire study has been conducted using Python. In particular, beam–multilayer structure interactions are simulated using the PyMoosh library. Most of the analysis is performed within Jupyter Notebooks, which include comments explaining much of the work carried out. Additional details about this repository are provided below.

This study is part of an ongoing research effort. Its main results are presented in a related scientific paper (reference to be added upon publication).

## 🗂 Repository Structure

```
.
├── my_module.py                      # Script with functions for beam and optic systems simulations
├── with_air/                         # Studies and analysis with air
│   ├── full_system.ipynb             # Notebook dedicated to the experimental setup determination
│   ├── observable_determination_and_sensitivity.ipynb  # Notebook dedicated to the sensitivity study
│   ├── optimal_parameters_determination.ipynb          # Notebook dedicated to the optimal parameters determination
│   ├── observable_determination_and_sensitivity_parallel.ipynb  # Notebook dedicated to the sensitivity study with multi-CPU computing (faster)
│   ├── optimal_parameters_determination_parallel.ipynb          # Notebook dedicated to the optimal parameters determination with multi CPU-computing (faster)
│   ├── enlargement_vs_n_below.ipynb             # Notebook dedicated to the plot of the enlargement vs the index under the structure
│   └── Plots/
│       ├── pdf/                      # PDF plots
│       └── svg/                      # SVG plots
├── with_water/                       # Studies and analysis with water
│   ├── animation_generator.py        # Script to generate animations of the effect
│   ├── full_system.ipynb             # Notebook dedicated to the experimental setup determination, with optional imperfections of the setup (see below)
│   ├── r_expression_study.ipynb  # Notebook dedicated to the theoretical study of the reflection coefficient
│   ├── surface_plasmon_illustration.ipynb  # Notebook dedicated to the production of 2D surface plasmon illustration
│   ├── observable_determination_and_sensitivity.ipynb  # Notebook dedicated to the sensitivity study
│   ├── optimal_parameters_determination.ipynb          # Notebook dedicated to the optimal parameters determination
│   ├── observable_determination_and_sensitivity_parallel.ipynb  # Notebook dedicated to the sensitivity study with multi-CPU computing (faster)
│   ├── optimal_parameters_determination_parallel.ipynb          # Notebook dedicated to the optimal parameters determination with multi CPU-computing (faster)
│   ├── NL_check.ipynb  # Notebook dedicated to the study of the non locality impact and to the production of pedagogical plots about observables
│   ├── enlargement_vs_n_below.ipynb             # Notebook dedicated to the plot of the enlargement vs the index under the structure
│   ├── exploration_more_realistic_structure.ipynb  # Exploratory notebook: optimal parameters and enlargement vs index for a more realistic biosensing structure (antibody layer + reaction layer, see below)
│   └── Plots/
│       ├── H_module.mp4                  # Animation of the field deformation in log scale
│       ├── sqrt_H_module.mp4             # Animation of the square root of the field deformation
│       ├── for_the_animation/        # Specific plots for animation (each frame)
│       ├── pdf/                      # PDF plots
│       └── svg/                      # SVG plots
```

### Options of `with_water/full_system.ipynb`

By default, the notebook assumes perfect optics, a spherical prism and a pure p-polarized beam, and reproduces the results of the study. Options gathered at the beginning of the notebook make it possible to include imperfections of the setup:
- `ABERRATIONS`: lens aberrations (astigmatism, coma and spherical aberration of both lenses) and defocus (`dz_focus`), modelled as phase factors on the angular spectrum;
- `PRISM`: a cylindrical (`"cylinder"`, axis along y) instead of a spherical (`"sphere"`) prism; the computation window is then enlarged automatically;
- `POLARIZATION`: the mixing between p and s polarizations for each plane wave of the beam;
- `TILT_OUT`: an out-of-plane tilt of the beam in the glass, for instance due to a decentred spherical prism or a rotated cylindrical prism (requires `POLARIZATION = True`);
- `CHI`: a rotation of the polarizer.

Each option has been tested individually; combinations of several of them have not been tested in depth.

### Exploratory notebook: `with_water/exploration_more_realistic_structure.ipynb`

This notebook is exploratory and is not used for the results of the paper. It addresses the dynamic range of the IRD in a biosensing context, where the index change is confined to a thin layer instead of the whole outer medium.

The multilayer is: BK7 / Cr 2 nm / Au 47 nm / antibody layer (`h_antibody` = 7 nm, n = 1.40) / reaction layer (`h_reac`, index `n_reac`) / water (n = 1.33). The reaction layer stands for the buffer region above the antibodies that fills with analyte upon binding, so that `n_reac` = 1.33 is the initial state.

The notebook contains:
- the joint optimization of the incidence and waist, followed by 1D scans in waist, incidence and wavelength, for the initial structure (antibody layer + water);
- the relative enlargement, the shift and the plane-wave reflectivity as a function of `n_reac`, at the optimal parameters.

Layer thicknesses and indices are representative orders of magnitude (IgG layer on gold, protein layer index), not the model of a specific assay.

## 🛠 Requirements

- Python >= 3.13 

Main dependencies:

- PyMoosh
- numpy  
- matplotlib  
- scipy  
- jupyter  
- imageio
- pickle
- joblib
- tqdm
- multiprocessing

## 🔢 Numerical notes

- In most notebooks, the inverse FFT is applied to `fftshift`-ed spectra without `ifftshift` (`U1i = ifft2(U1ki)`). This only multiplies the spatial field by a phase ramp and leaves its modulus unchanged, which is harmless there since only the modulus of the field is used. Where the spatial phase matters (`with_water/full_system.ipynb`), `ifftshift` is applied before `ifft2`.

## 👤 Authors

- Tristan Miralles (tristan.miralles@uca.fr)  
- Antoine Moreau
- Pauline Bennet
- Denis Langevin

## Citation

If you use this code in your research, please cite:

> Tristan Miralles. (2026). Tristan63170/Interferometric_Reflectivity_Dip: Interferometric Reflectivity Dip publication version 1 (Version v1.0.0) [Computer software]. Zenodo.
> [![DOI](https://zenodo.org/badge/991940230.svg)](https://doi.org/10.5281/zenodo.22282166)