# Reproduction record for PC-4530

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
annuli each side 3 sampled majorant 2.49266647
annuli each side 19 sampled majorant 2.53119516
annuli each side 99 sampled majorant 2.53119516
annuli each side 199 sampled majorant 2.53119516
K integral 0.9252765113614658 exact 0.9252754126021273
delta 0.01 phase coefficient 0.934465742 loss/delta 1.08129502
delta 0.001 phase coefficient 0.926156918 loss/delta 1.01696292
delta 0.0001 phase coefficient 0.925364202 loss/delta 1.01154287
inverse loss weight integral 4.442882938158366
```

Only axial length is bounded by the question. Transverse size, static susceptibility and response time grow without bound in the sequence. The phase is unwrapped.
