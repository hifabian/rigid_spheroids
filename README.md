# A (Galerkin) Spectral Method for Brownian Rigid Spheroids under Flow

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17984051.svg)](https://doi.org/10.5281/zenodo.17984051)


This project provides a numerical simulation tool based on the (Galerkin) spectral method using real spherical harmonics to solve the Fokker-Planck equation describing rigid spheroids in 3D that follow Brownian motion and are under influence of a uniform flow field.
Specifically, this simulation tool solves for the orientation distribution of rigid spheroids in a dilute solution.
The system may either be a monodisperse or polydisperse system.
The order parameter and extinction angle are directly evaluated.
The flows supported are incompressible and either
- `3x3`, or
- `2x2`
where the latter is solved in the `xz`-plane with output transformed back to the full basis.

The flow may be steady or transient, both in terms of the flow field and the spheroid's motion.

For more details on the mathematics and references, see the documentation file in `doc/`.
Example scripts are provided in `scripts/`.
