# Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the versions follow [Semantic Versioning](https://semver.org/).

## [0.1.0] - 2026-12-22

The first tagged version, compared with the untagged state of 2023.

**The forces have a new layout.** `EF.forces` has one row x, y, z per atom, in
the order of the positions. Before, the same numbers sat in other places of the
matrix. Remove any code that put them in order.

### Added

- `cuh2_mex` builds and works in GNU Octave.
- The copper and hydrogen atoms can come in any order. Before, a hydrogen row
  above a copper row gave a wrong result.
- Positions can lie any number of boxes outside of the box.

### Changed

- CMake replaces tup. It links the potential into the MEX file, so there is no
  `libcuH2Fort.so` to put on `LD_LIBRARY_PATH`.
- The potential is version 0.1.0 of fortran_cuh2_src, with its parameters in
  double precision. The energy of the example in the README moves by 3e-7 eV, to
  the reference value of -2.7114096242662238 eV.

### Fixed

- The components of the forces were in the wrong places of the matrix.
- Sheared boxes, more than 500 atoms, two atoms on the same spot and values that
  are not finite raise an error. Before, the shear was ignored, and the others
  ended MATLAB or gave a wrong result.
- Every call leaked memory.

[0.1.0]: https://github.com/TheochemUI/mex_cuh2/releases/tag/v0.1.0
