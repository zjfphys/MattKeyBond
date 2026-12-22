# MattKeyBond

MattKeyBond analyzes chemical bonding and screens for strong electron–phonon coupling from static orbital Hamiltonians. It constructs a closest Wannier function (CWF) basis from Quantum ESPRESSO projections, resolves atomic pairs into bonding channels, and estimates the electronic response to atomic displacements using the static electron–phonon response (SEPR) method.

[MattKeyBond database](https://doi.org/10.57760/sciencedb.38081) · [Bonding method](https://arxiv.org/abs/2603.18876) · [SEPR method](https://arxiv.org/abs/2608.02426)

## What MattKeyBond reads

**`QE-STRC` is the structure file read by `MattKeyBond.x`.** For a new material, prepare `POSCAR` and `KPOINTS`. [QEinit.x](src/QEinit.f90) converts them into `QE-STRC` and writes the Quantum ESPRESSO (QE) input files `scf.in`, `nscf.in` and `proj.in`.

```text
POSCAR + KPOINTS  →  QEinit.x  →  QE-STRC
SCF → NSCF → modified projwfc.x  →  QE-SYM + atomic_proj.xml
QE-STRC + QE-SYM + atomic_proj.xml  →  MattKeyBond.x
```

| File | Produced by | Contents |
| --- | --- | --- |
| [QE-STRC](MgB2/QE-STRC) | `QEinit.x` | Lattice, atomic positions, k-point mesh, band count and orbital selection |
| [QE-SYM](MgB2/QE-SYM) | Modified `projwfc.x` | Orbital labels, symmetry operations and atom mappings |
| [atomic_proj.xml](MgB2/atomic_proj.xml) | `projwfc.x` | Eigenvalues, orbital projections and overlap matrices |

If you already have these three files from the same calculation, you can run `MattKeyBond.x` directly. The [MgB₂ example](#mgb2-example) follows this route.

## Build MattKeyBond

Use Linux, Bash, GNU Fortran, MPI (`mpifort` and `mpirun`), OpenBLAS and LAPACK. Build the two Fortran programs separately from the repository root.

```bash
git clone https://github.com/zjfphys/MattKeyBond.git
cd MattKeyBond
export MKB_ROOT="$PWD"
mkdir -p build
mpifort -O2 -ffree-line-length-none -J build \
  src/MAIN.f90 src/qe_symmetry.f90 src/cal*.f90 src/*_relat.f90 \
  src/memory_estimate.f90 src/read*.f90 src/tetra_dos.f90 \
  -lopenblas -llapack -o build/MattKeyBond.x
gfortran -O2 -ffree-line-length-none src/QEinit.f90 -o build/QEinit.x
export PATH="$MKB_ROOT/build:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
```

The examples use **16 MPI processes with one thread each**. Use the same MPI installation to build and run QE and MattKeyBond.

## MgB2 example

The [MgB2/](MgB2/) directory includes all three inputs and reference outputs. This example requires no QE installation or pseudopotentials. From the repository root, copy only the inputs to a fresh run directory.

```bash
mkdir -p run/MgB2
cp MgB2/{QE-STRC,QE-SYM,atomic_proj.xml} run/MgB2/
cd run/MgB2
mpirun -np 16 MattKeyBond.x > mkb.out
head -n 1 Xi_chi.dat
cd "$MKB_ROOT"
```

The first line of [Xi_chi.dat](MgB2/Xi_chi.dat) should give `46.75  155.57`, corresponding to **Ξ = 46.75 meV** and **χ = 155.57 meV·√u**. The [reference log](MgB2/out) also lists the contribution of each atom and Cartesian direction.

## Run a new material

### 1. Build Quantum ESPRESSO with the modified projection code

The supplied [qe-update/projwfc.f90](qe-update/projwfc.f90) adds the `QE-SYM` output to [Quantum ESPRESSO 7.1](https://github.com/QEF/q-e/tree/qe-7.1). Build it in a fresh QE source tree with GNU Make, C and Fortran compilers, MPI, FFTW3, BLAS and LAPACK.

```bash
cd "$MKB_ROOT"
git clone --depth 1 --branch qe-7.1 https://github.com/QEF/q-e.git qe-7.1
cp qe-update/projwfc.f90 qe-7.1/PP/src/projwfc.f90
cd qe-7.1
git submodule update --init --depth 1 external/fox external/mbd external/devxlib
./configure --enable-parallel
make -j16 LIBMBD_C_API=0 pw pp
export PATH="$PWD/bin:$PATH"
cd "$MKB_ROOT"
```

### 2. Set the PSLibrary PBE pseudopotential path

**Replace the path below with the absolute path to your local [PSLibrary](https://dalcorso.github.io/pslibrary/) 1.0.0 PBE directory containing the `.UPF` files.** Use the PBE ultrasoft pseudopotentials with the exact filenames specified in [src/QEinit.f90](src/QEinit.f90).

```bash
export ESPRESSO_PSEUDO=/path/to/pslibrary.1.0.0/pbe/PSEUDOPOTENTIALS
```

The generated `scf.in` and `nscf.in` use [QE’s `ESPRESSO_PSEUDO` setting](https://www.quantum-espresso.org/Doc/INPUT_PW.html). If you reuse the archived [MgB2/scf.in](MgB2/scf.in) and [MgB2/nscf.in](MgB2/nscf.in) to rerun QE, **change `pseudo_dir` in both files**. Their explicit paths override the environment variable.

### 3. Prepare the structure and run

In a fresh directory, supply a VASP 5/6 `POSCAR` with element symbols and Direct or Cartesian coordinates, plus a `KPOINTS` file for an unshifted Γ-centered grid. Here is a sample `KPOINTS` file for a 12 × 12 × 12 grid.

```text
Gamma-centered mesh
0
Gamma
12 12 12
0 0 0
```

Run [qe.sh](qe.sh) from that directory with the environment above loaded.

```bash
bash "$MKB_ROOT/qe.sh"
```

The script runs `QEinit.x` and links `atomic_proj.xml` to `tmp/bond.save/atomic_proj.xml`, where QE will write the projections. It then runs four calculations at the supplied geometry.

```bash
mpirun -np 16 pw.x -in scf.in > scf.out
mpirun -np 16 pw.x -in nscf.in > nscf.out
mpirun -np 16 projwfc.x -nd 1 -in proj.in > proj.out
mpirun -np 16 MattKeyBond.x > mkb.out
```

The [`-nd 1` option](https://www.quantum-espresso.org/Doc/INPUT_PROJWFC.html) keeps overlap output enabled during the 16-process projection. Logs and results stay in the working directory. Keep `tmp/bond.save/` while using the link.

## Read the results

| Output | Contents |
| --- | --- |
| `mkb.out` | Calculation summary, Fermi-level density of states and SEPR components |
| `Xi_chi.dat` | First row gives Ξ and χ. Subsequent rows give atom index, direction (1 = x, 2 = y, 3 = z), χ component and Ξ component. |
| `icohp.dat`, `cohp.dat` | Integrated and energy-resolved crystal orbital Hamilton populations for each pair |
| `2atombond.dat`, `2atomHD.dat` | Bond orders, hopping integrals, orbital coefficients and two-atom Hamiltonian and density matrices |
| `dos_CWF.dat`, `pdos_CWF.dat` | Total and orbital-resolved densities of states relative to the Fermi level |
| `CWF_HR.dat`, `valence.dat` | Real-space matrix elements, orbital occupations and on-site energies |

Ξ measures the mass-weighted electron–phonon scattering scale. χ measures the electronic deformation response before mass weighting. With a characteristic phonon energy $\hbar\bar{\omega}$, the average-frequency approximation gives $\lambda \approx (\Xi / (\hbar\bar{\omega}))^2$. The default calculation skips SEPR when the Fermi-level density of states is at most 0.001 states/eV per unit cell.

For a bonding example, the B–B pair `3 -1 0 0 2` in [icohp.dat](MgB2/icohp.dat) has an ICOHP of −7.6557 eV. The matching entry in [2atombond.dat](MgB2/2atombond.dat) resolves it into four channels.

### Reproducibility notes

- The supplied MgB₂ reference uses 31 bands and a reduced Mg basis with four excluded semicore bands. `QEinit.x` defaults to `ncore = 0`. Use the three archived inputs to reproduce the reference values.
- For Pd, Ag, Cd, Ce and Pr, the valence counts in [QEinit.f90](src/QEinit.f90) and [readele.f90](src/readele.f90) differ. Check these counts against your UPF files before interpreting `valence.dat`.

## References

- Jian-Feng Zhang et al., [Bridging Crystal Structure and Material Properties via Bond-Centric Descriptors](https://arxiv.org/abs/2603.18876) (2026). The [MattKeyBond dataset](https://doi.org/10.57760/sciencedb.38081) covers 36,377 inorganic compounds and more than 3.6 million bond records.
- Jian-Feng Zhang et al., [Screening phonon-mediated superconductors from static orbital Hamiltonians](https://arxiv.org/abs/2608.02426) (2026).

The modified `projwfc.f90` retains the [Quantum ESPRESSO license](https://github.com/QEF/q-e/blob/qe-7.1/License).

**Contact** · Jian-Feng Zhang · [jianfeng.zhang@hpstar.ac.cn](mailto:jianfeng.zhang@hpstar.ac.cn)
