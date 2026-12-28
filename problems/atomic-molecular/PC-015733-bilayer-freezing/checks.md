# Reproduction record for PC-15733

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
branches (1.0, 1.45) (1.0, 1.45) analytic 0.1932178023 h96 0.1932212309 rel 1.774e-05
branches (1.04, 1.9) (1.04, 1.9) analytic 0.0928874457 h96 0.0928880504 rel 6.51e-06
branches (1.0, 1.45) (1.04, 1.9) analytic 0.1327541387 h96 0.1327555604 rel 1.071e-05
mixed excess 0.010298485
h 1.0 hollow -0.1454389 bridge -0.0997103817 AA 0.301913445
h 2.0 hollow -0.00017384773 bridge -0.000115927892 AA 0.000347787477
h 3.0 hollow -2.03239584e-07 bridge -1.3549331e-07 AA 4.06479935e-07
```

No extrapolation to close layers. A numerical prediction for a particular repulsive core still requires solid and liquid branch data.
