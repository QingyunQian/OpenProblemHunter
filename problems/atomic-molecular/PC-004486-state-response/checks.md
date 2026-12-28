# Reproduction record for PC-4486

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
cutoff 1.0 tau -1.487379899 dis 0.192412340 ord 0.978360572 jump 1.956721145
cutoff 5.0 tau -1.904536584 dis 0.200691409 ord 1.057825173 jump 2.115650346
cutoff 20.0 tau -1.998995618 dis 0.200798159 ord 1.059100175 jump 2.118200349
cutoff 100.0 tau -2.024443851 dis 0.200799879 ord 1.059120989 jump 2.118241977
cutoff 10000000.0 tau -2.030809851 dis 0.200799893 ord 1.059121157 jump 2.118242314
cutoff 46.5471302329251 tau -2.017134355 dis 0.200799755 ord 1.059119489 jump 2.118238979
loss 10.0 T 25.25 scale 1.84618055e-05 pump 7.10646752
cutoff 22.44356132613308 tau -2.002456366 dis 0.200798666 ord 1.059106302 jump 2.118212603
loss 30.0 T 225.25 scale 7.9410229e-05 pump 21.2266728
cutoff 10.061256619166631 tau -1.967666218 dis 0.200786335 ord 1.058957489 jump 2.117914979
loss 100.0 T 2500.25 scale 0.000395144134 pump 70.7416988
```

The prediction assumes a thermalized low-frequency pair-channel shell and a surviving condensate. Mode-dependent temperatures and omitted resonant vertices are outside this treatment.
