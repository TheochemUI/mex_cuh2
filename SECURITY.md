# Security Policy

## Reporting a vulnerability

Email the maintainer at [rgoswami@ieee.org](mailto:rgoswami@ieee.org) with a
description, a way to reproduce the problem, the affected version or commit, and
the expected impact. Do not open a public issue for security matters.

## Supported versions

Security fixes land on `main` and ship in the next `vX.Y.Z` tag. Upgrade to the
latest tag before reporting.

## Scope

In scope: the gateway `cuh2_mex`, for example input that makes it read or write
outside its arrays or that ends the MATLAB or GNU Octave session.

Out of scope: defects of the potential itself, which belong to
[fortran_cuh2_src](https://github.com/TheochemUI/fortran_cuh2_src), and defects
of MATLAB or GNU Octave.
