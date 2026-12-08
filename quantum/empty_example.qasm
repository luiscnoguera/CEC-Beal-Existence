OPENQASM 2.0;
include "qelib1.inc";
// Toy predicate f(j)=0 for every j. Not an oracle for Beal.
qreg j[2];
qreg flag[1];
creg result[1];
h j[0];
h j[1];
// Identity phase oracle.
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
// Identity flag oracle.
measure flag[0] -> result[0];
