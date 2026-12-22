# MattKeyBond

**Chemical bonding and electron–phonon response from static orbital Hamiltonians**

MattKeyBond identifies which orbitals contribute to each bond in a crystal and estimates how strongly the electronic states near the Fermi level respond to individual atomic displacements.

You can [run the prepared MgB₂ example](src/MgB2) or [start from POSCAR and KPOINTS](#start-from-poscar-and-kpoints). The [MattKeyBond database on ScienceDB](https://doi.org/10.57760/sciencedb.38081) provides precomputed descriptors for **36,377 inorganic compounds** and **over 3.6 million bond records**.

## What the code calculates

MattKeyBond constructs a Hamiltonian in a basis of closest Wannier functions (CWFs) from Quantum ESPRESSO eigenvalues, orbital projections and overlap matrices. It uses the same Hamiltonian for both analyses.

- **Chemical bonding.** The code calculates crystal orbital Hamilton populations (COHPs) and their integrals (ICOHPs) for individual atom pairs. It resolves each pair into bonding channels and reports their orbital composition, bond orders, hopping integrals and contributions to the ICOHP.
- **Static electron–phonon response (SEPR).** The code estimates how atomic displacements perturb the Hamiltonian using the bond-length dependence of hopping integrals. It evaluates two screening quantities directly from the static electronic structure, without model training or explicit phonon perturbation calculations.

## Build from source

Use Bash on Linux with GNU Fortran, an MPI Fortran wrapper (`mpifort`), OpenBLAS and LAPACK. On Ubuntu, the corresponding packages are `gfortran`, `openmpi-bin`, `libopenmpi-dev`, `libopenblas-dev` and `liblapack-dev`.

```bash
git clone https://github.com/zjfphys/MattKeyBond.git
cd MattKeyBond
mkdir -p build
mpifort -O2 -ffree-line-length-none -J build \
  src/MAIN.f90 src/qe_symmetry.f90 src/cal*.f90 src/*_relat.f90 \
  src/memory_estimate.f90 src/read*.f90 src/tetra_dos.f90 \
  -lopenblas -llapack -o build/MattKeyBond.x
gfortran -O2 -ffree-line-length-none qe/QEinit.f90 -o build/QEinit.x
```

## Start from POSCAR and KPOINTS

[qe.sh](qe/qe.sh) runs one fixed structure through SCF, NSCF, orbital projection and MattKeyBond analysis. Provide a VASP 5/6 [POSCAR](qe/Al/POSCAR) with element symbols and a [KPOINTS](qe/Al/KPOINTS) file with a Γ-centered, zero-offset mesh. The calculation uses your cell and k-point grid as supplied.

### Set up Quantum ESPRESSO once

Use **Quantum ESPRESSO 7.1** with the supplied [projwfc.f90](qe/projwfc.f90). This version writes the orbital labels and symmetry operations to `QE-SYM`. Start from the MattKeyBond repository root and use a fresh QE source tree.

```bash
export MKB_ROOT="$PWD"
git clone --depth 1 --branch qe-7.1 https://github.com/QEF/q-e.git qe-7.1
cp qe/projwfc.f90 qe-7.1/PP/src/projwfc.f90
cd qe-7.1
git submodule update --init --depth 1 external/fox external/mbd external/devxlib
./configure --enable-parallel
make -j8 LIBMBD_C_API=0 pw pp
export PATH="$PWD/bin:$MKB_ROOT/build:$PATH"
cd "$MKB_ROOT"
```

Set `ESPRESSO_PSEUDO` to the absolute path of your PBE pseudopotential directory. Use the exact UPF filenames listed in [QEinit.f90](qe/QEinit.f90). The [Al](qe/Al) and [diamond](qe/diamond) examples use the [Al UPF](https://pseudopotentials.quantum-espresso.org/upf_files/Al.pbe-nl-rrkjus_psl.1.0.0.UPF) and [C UPF](https://pseudopotentials.quantum-espresso.org/upf_files/C.pbe-n-rrkjus_psl.1.0.0.UPF), respectively.

### Run one material

Run the script in the directory containing your `POSCAR` and `KPOINTS`. To try the supplied Al example, start in `$MKB_ROOT/qe/Al`.

```bash
export ESPRESSO_PSEUDO=/absolute/path/to/pseudopotentials
export NP=2
bash "$MKB_ROOT/qe/qe.sh"
```

The script creates `mkb-qe/`, copies both inputs, runs `QEinit.x` to prepare `QE-STRC`, `scf.in`, `nscf.in` and `proj.in`, and links `atomic_proj.xml` to the QE output. It then runs these four commands.

```bash
mpirun -np "$NP" pw.x -in scf.in > scf.out
mpirun -np "$NP" pw.x -in nscf.in > nscf.out
projwfc.x -nd 1 -in proj.in > proj.out
mpirun -np "$NP" MattKeyBond.x > mkb.out
```

Read `mkb-qe/mkb.out` and the `.dat` files in the same directory. For another run, set `WORKDIR` to a new directory name. The examples use small meshes for testing. Converge the mesh and energy cutoffs for your system before interpreting the results.

## Run the MgB₂ example

The [MgB₂ example](src/MgB2) already contains `QE-STRC`, `QE-SYM` and `atomic_proj.xml`. It requires only the MattKeyBond executable. Run from the repository root in a fresh working directory.

```bash
mkdir -p run/MgB2
cp src/MgB2/{atomic_proj.xml,QE-STRC,QE-SYM} run/MgB2/
cd run/MgB2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mpirun -np 2 ../../build/MattKeyBond.x > run.log
head -n 2 Xi_chi.dat
```

### Check the results

The first two lines should agree with the [reference output](src/MgB2/Xi_chi.dat) to the precision shown.

```text
       46.75      155.57
    1    1       17.34        3.52
```

**The column order changes after the first line.** The first line gives the totals Ξ and χ. Each subsequent line gives the atom index, Cartesian direction (1 = x, 2 = y, 3 = z), χ component and Ξ component.

| Quantity | MgB₂ result | Physical meaning |
| --- | ---: | --- |
| Ξ | 46.75 meV | Mass-weighted electron–phonon scattering scale |
| χ | 155.57 meV·√u | Electronic deformation response before mass weighting |

Here, u is the atomic mass unit. In MgB₂, the in-plane displacements of each boron atom give Ξ components of about 22.9 meV, compared with 4.6 meV for the out-of-plane displacement. The [full output](src/MgB2/out) labels each component by element and direction.

Under the average phonon frequency approximation, $\lambda \approx \left(\frac{\Xi}{\hbar\bar{\omega}}\right)^2$. Estimating the coupling constant therefore requires an independent value of the characteristic phonon energy $\hbar\bar{\omega}$. The screening calculation alone does not determine the superconducting transition temperature.

## Read the bonding results

The first line of [icohp.dat](src/MgB2/icohp.dat) gives the number of atom pairs. Each remaining row has the format `i R1 R2 R3 j ICOHP_eV`. Atom indices start at 1. The lattice translation `(R1, R2, R3)` applies to atom `j`.

The MgB₂ example contains the following B–B pair.

```text
    3   -1    0    0    2     -7.65569816
```

The two atoms are 1.756 Å apart. The matching block in [2atombond.dat](src/MgB2/2atombond.dat) resolves the pair into four channels. The strongest channel contributes −6.67559 eV to the total ICOHP of −7.65570 eV.

| Output | Contents |
| --- | --- |
| `cohp.dat` | Energy-resolved COHP, one column per pair in the order used by `icohp.dat` |
| `2atomHD.dat` | Hamiltonian and density matrices for each atom pair |
| `dos_CWF.dat`, `pdos_CWF.dat` | Total and orbital-resolved densities of states |
| `valence.dat` | Atomic charge redistribution, orbital occupations and on-site energies |
| `CWF_HR.dat` | Real-space Hamiltonian and density matrix elements in the CWF basis |

In the COHP and DOS files, the first column is the energy relative to the Fermi level in eV. The row at zero energy ends with the text marker `E_Fermi`. With NumPy, use `np.loadtxt("cohp.dat", comments="E_Fermi")` to retain that row.

## Calculation notes

- [QEinit.f90](qe/QEinit.f90) selects orbitals from its element table and writes each atomic row as `ncore n_selected indices...` with `ncore = 0` by default. The prepared MgB₂ reference uses a reduced Mg basis and four excluded semicore bands. Its reference values apply to the supplied inputs.
- For Pd, Ag, Cd, Ce and Pr, the valence electron counts in the supplied QEinit table differ from those in [readele.f90](src/readele.f90). Reconcile the counts with your UPF files before using `valence.dat` for these elements.
- [projwfc.x](https://www.quantum-espresso.org/Doc/INPUT_PROJWFC.html) runs on one process with `lwrite_overlaps = .true.` and `lsym = .false.`. MattKeyBond uses the overlap matrices in `atomic_proj.xml` and the symmetry metadata in `QE-SYM` to reconstruct the full k-point grid.
- [MAIN.f90](src/MAIN.f90) sets the pair cutoff (`cutoff_bond`, default 3.0 Å) and enables COHP and SEPR. If the Fermi-level density of states is at most 0.001 states/eV per unit cell, the program skips SEPR. For diamond, expect bonding results without `Xi_chi.dat`.

The modified `projwfc.f90` comes from [Quantum ESPRESSO 7.1](https://github.com/QEF/q-e/tree/qe-7.1) and retains its [GNU GPL license](qe/LICENSE.projwfc).

## References

- **Database and bonding analysis** — Jian-Feng Zhang et al., [Bridging Crystal Structure and Material Properties via Bond-Centric Descriptors](https://arxiv.org/abs/2603.18876) (2026). [MattKeyBond dataset](https://doi.org/10.57760/sciencedb.38081).
- **SEPR** — Jian-Feng Zhang et al., [Screening phonon-mediated superconductors from static orbital Hamiltonians](https://arxiv.org/abs/2608.02426) (2026).

## Contact

Jian-Feng Zhang · [jianfeng.zhang@hpstar.ac.cn](mailto:jianfeng.zhang@hpstar.ac.cn)
