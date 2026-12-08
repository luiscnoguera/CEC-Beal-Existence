OPENQASM 2.0;
include "qelib1.inc";
// Toy predicate f(j)=1 iff j=3. Not an oracle for Beal.
qreg j[2];
qreg flag[1];
creg result[1];
h j[0];
h j[1];
// Phase oracle: mark |11>.
cz j[0],j[1];
// Diffusion, up to an irrelevant global phase.
h j[0];
h j[1];
x j[0];
x j[1];
cz j[0],j[1];
x j[0];
x j[1];
h j[0];
h j[1];
// Evaluate f into the output flag. Only the flag is measured.
ccx j[0],j[1],flag[0];
measure flag[0] -> result[0];
