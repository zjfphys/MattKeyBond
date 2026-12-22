# MattKeyBond

MattKeyBond analyzes chemical bonding and screens materials for strong electron–phonon coupling using static orbital Hamiltonians.

[Database](https://doi.org/10.57760/sciencedb.38081) · [Bonding analysis](https://arxiv.org/abs/2603.18876) · [Static electron–phonon response (SEPR)](https://arxiv.org/abs/2608.02426)

## Required inputs

`MattKeyBond.x` reads three files from the working directory.

| File | How to generate it |
| --- | --- |
| `QE-STRC` | [QEinit.x](src/QEinit.f90) reads your `POSCAR` and `KPOINTS` and writes the structure, k-point mesh and orbital selection. |
| `QE-SYM` | The modified `projwfc.x` writes the symmetry operations and orbital labels. |
| `atomic_proj.xml` | `projwfc.x` writes the orbital projections and overlap matrices. |

The [MgB₂ example](MgB2/) includes all three files and reference results. You can run `MattKeyBond.x` directly with these inputs.

## Requirements for a new material

- Required environment: Linux, Bash, GNU Fortran, MPI, OpenBLAS, LAPACK, and FFTW3.
- Compile `QEinit.x` and `MattKeyBond.x` separately from [src/](src/).
- Replace `PP/src/projwfc.f90` with [the supplied version](qe-update/projwfc.f90) before compiling Quantum ESPRESSO 7.1.
- Run `QEinit.x` with `POSCAR` and `KPOINTS` to generate `QE-STRC` and the QE input files. Set the pseudopotential directory to your local PSLibrary 1.0.0 PBE pseudopotential library.
- Most of computational parameters of QE can be adjusted as needed. The crystal structure, unshifted k-point mesh, pseudopotentials, and NSCF band count must remain consistent with `QE-STRC`. Keep `lwrite_overlaps = .true.` and `lsym = .false.` in `proj.in`.
- Perform SCF and NSCF calculations using `pw.x`, followed by orbital projection using `projwfc.x` and bonding and SEPR analyses using `MattKeyBond.x`.
- See [qe.sh](qe.sh) for a complete workflow using 16 MPI processes.

**Contact** · [Jian-Feng Zhang](mailto:jianfeng.zhang@hpstar.ac.cn)
