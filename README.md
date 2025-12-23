# KKR Method Implementation in Fortran

This is a basic framework for the Korringa-Kohn-Rostoker (KKR) method for electronic structure calculations.

## Overview

The KKR method is a Green's function-based approach for solving the electronic structure of crystalline solids. It uses multiple scattering theory and is particularly useful for complex systems.

## Code Structure

- `kkr_constants.f90` - Physical and mathematical constants
- `kkr_structure.f90` - Crystal structure handling
- `kkr_radial.f90` - Radial Schrödinger equation solver and phase shift calculations
- `kkr_greens_function.f90` - KKR Green's functions and multiple scattering
- `kkr_main.f90` - Main program

## Compilation

```bash
make
```

This requires `gfortran`. For other compilers, modify the `FC` variable in the Makefile.

## Running

```bash
./kkr.x
```

## Current Features

- Radial grid generation (linear and logarithmic)
- Radial Schrödinger equation solver (Numerov method)
- Phase shift calculation
- Basic structure constant framework
- Single-site t-matrix calculation
- KKR equation setup

## To Be Implemented

- Self-consistent potential calculation (density functional theory)
- Proper Ewald summation for structure constants
- Integration with LAPACK for linear algebra
- Density of states calculation
- Band structure calculation
- Charge density calculation
- Energy integration (complex contour)
- Full multiple scattering equations

## Theory

The KKR method solves the multiple scattering equation:

τ = t + t G τ

where:
- τ is the scattering path operator
- t is the single-site t-matrix
- G is the structure constant matrix

The single-site t-matrix is related to phase shifts δₗ by:
tₗ = exp(iδₗ) sin(δₗ)

## References

1. Korringa, J. (1947). "On the calculation of the energy of a Bloch wave in a metal"
2. Kohn, W., & Rostoker, N. (1954). "Solution of the Schrödinger Equation in Periodic Lattices"
