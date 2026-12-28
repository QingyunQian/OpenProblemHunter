# Reproduction record for PC-3360

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
n 1000 A 0.2218934897 B 0.1137915361 P_lower 0.5110079907
n 4000 A 0.2218934911 B 0.1137915339 P_lower 0.5110079914
n 16000 A 0.2218934911 B 0.1137915339 P_lower 0.5110079914
block 0.3 certificate 0.0011687986 sampled 0.00964409898
block 1.0 certificate 0.0161961609 sampled 0.0465847971
block 3.0 certificate 0.0180818154 sampled 0.0351185176
finite-window coverage inequalities passed
```

This resolves the stated harmonic-model step. The original fermion model, including effects outside the normal-process phonon Hamiltonian, and the liquid regime remain open.
