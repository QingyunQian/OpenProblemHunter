# Reproduction record for PC-5434

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
FCC 58 96 [168399443024, 190771965198] 884736000000 [0.19033863550708913, 0.21562586488850913]
BCC 58 96 [122265377056, 144589061268] 884736000000 [0.13819419245515047, 0.16342622123209635]
SC 58 96 [134924570880, 159073111040] 884736000000 [0.1525026345486111, 0.17979726273148147]
endpoint deficit comparison 4.695717505634861e-05 7.4088e-05
```

Each displacement is restricted to a fixed multiple of T^(1/4). The unrestricted Gibbs ensemble and global phase boundaries remain open.
