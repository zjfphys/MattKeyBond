#!/bin/bash
set -e

QEinit.x
ln -s tmp/bond.save/atomic_proj.xml atomic_proj.xml

mpirun -np 16 pw.x -in scf.in > scf.out
mpirun -np 16 pw.x -in nscf.in > nscf.out
mpirun -np 16 projwfc.x -nd 1 -in proj.in > proj.out
mpirun -np 16 MattKeyBond.x > mkb.out
