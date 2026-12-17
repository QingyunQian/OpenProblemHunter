# Two-copy quantum cloning game

Run python3 verify.py with NumPy and SymPy. The first five tests cover the one-copy value, the two-copy challenge-independent value (Naig and Fenner, Prop. 4.5), their six-qubit construction, the directional cap matrix and a negative control. The sixth test rebuilds Patel's one-private-qubit-per-player permutation strategy. It verifies the integer Gram quotient exactly, isolates the largest root z* of z^3 - 14z^2 + 47z - 26, and compares the result with an independent dense floating-point evaluation.

The December 9 interval is [z*/16, 143839842311026678166819/250000000000000000000000], approximately [0.5748151562, 0.5753593692]. The script separately reports the subsequent 0.57524568562765334 upper bound. Only the lower construction is checked by the new calibration. The upper endpoints are attributed to their authors.

Run python3 verify.py --check-npz candidate.npz to screen response matrices U_00 through U_11 and V_00 through V_11, with at most one optional normalized psi or rho. Wire order is R1 R2 A1 A2 EA B1 B2 EB. The screen estimates the optimized score and optionally the actual input score against z*/16 with an absolute tolerance of 1e-10. Use small dimensions, since this is a dense implementation. Any improvement needs a rigorous certificate.

- [Chucheng Xiang](https://doi.org/10.5281/zenodo.25004547)
- [Ronak Patel](https://github.com/ronak14p/two-copy-quantum-cloning-bound/blob/main/paper.tex), [DOI](https://doi.org/10.5281/zenodo.25023386)
- [Subsequent reported bound and certificate instructions](https://gist.github.com/Magicalliuning/2e888413f2180e41f4529c9c96f147dc/481af588ebe3726710d0e48082cae8b3b1624d73)
