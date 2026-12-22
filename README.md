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

- Linux, Bash, GNU Fortran, MPI, OpenBLAS, LAPACK and FFTW3.
- Build `QEinit.x` and `MattKeyBond.x` separately from [src/](src/).
- Build Quantum ESPRESSO 7.1 after replacing `PP/src/projwfc.f90` with [the supplied version](qe-update/projwfc.f90).
- Add `QEinit.x`, `pw.x`, `projwfc.x` and `MattKeyBond.x` to your `PATH`.
- **Set `ESPRESSO_PSEUDO` to your local [PSLibrary 1.0.0](https://dalcorso.github.io/pslibrary/) PBE directory** containing the `.UPF` files named in [QEinit.f90](src/QEinit.f90). If rerunning the archived MgB₂ QE inputs, update `pseudo_dir` in both [scf.in](MgB2/scf.in) and [nscf.in](MgB2/nscf.in).

## Run

In a fresh directory, provide a `POSCAR` with element symbols and a `KPOINTS` file with an unshifted Γ-centered mesh. Run [qe.sh](qe.sh) with **16 MPI processes and one thread per process**.

```bash
bash /path/to/MattKeyBond/qe.sh
```

The script runs SCF, NSCF, orbital projection and MattKeyBond analysis at the supplied geometry. Results are written to `mkb.out` and the `.dat` files in the same directory.

**Contact** · [Jian-Feng Zhang](mailto:jianfeng.zhang@hpstar.ac.cn)
