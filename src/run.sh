#!/bin/bash
set -e

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

make

cd MgB2/
mpirun -np 16 --map-by core --bind-to core ../MattKeyBond.x > out
cd ..
