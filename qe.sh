#!/usr/bin/env bash
# Run from a directory containing POSCAR and KPOINTS.
set -e
NP=${NP:-1}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
bin=$(cd "$(dirname "$0")/../build" && pwd)
export PATH="$bin:$PATH"

# Prepare the input files in a fresh directory.
work=${WORKDIR:-mkb-qe}
mkdir "$work"
cp POSCAR KPOINTS "$work/"
cd "$work"
QEinit.x
ln -s tmp/bond.save/atomic_proj.xml atomic_proj.xml

# SCF, NSCF, orbital projections and MattKeyBond analysis.
mpirun -np "$NP" pw.x -in scf.in > scf.out
mpirun -np "$NP" pw.x -in nscf.in > nscf.out
projwfc.x -nd 1 -in proj.in > proj.out
mpirun -np "$NP" MattKeyBond.x > mkb.out
