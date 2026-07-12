OPENQASM 2.0;
include "qelib1.inc";
qreg q11[6];
creg c1[6];

// state preparation for the 1st line
ry(pi/2) q11[0];
x q11[0];
cx q11[0],q11[1];
x q11[0];

// // state preparation for the 2nd line
// ry(pi/2) q11[2];
// x q11[2];
// cx q11[2],q11[3];
// x q11[2];

// // state preparation for the 3rd line
// ry(pi/2) q11[4];
// x q11[4];
// cx q11[4],q11[5];
// x q11[4];

measure q11[0] -> c1[0];
measure q11[1] -> c1[1];
// measure q11[2] -> c1[2];
// measure q11[3] -> c1[3];
// measure q11[4] -> c1[4];
// measure q11[5] -> c1[5];