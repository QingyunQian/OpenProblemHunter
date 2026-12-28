# Reproduction record for PC-6105

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
m=16 chi=0.643137 excess=6 guaranteed=0 edge_chi=0.733333 edge_excess=0
m=31 chi=0.637500 excess=42 guaranteed=14 edge_chi=0.763542 edge_excess=0
m=64 chi=0.636630 excess=156 guaranteed=78 edge_chi=0.771917 edge_excess=0
m=127 chi=0.636657 excess=636 guaranteed=300 edge_chi=0.779204 edge_excess=0
m=256 chi=0.636179 excess=2662 guaranteed=1224 edge_chi=0.782406 edge_excess=0
```

This does not establish a probability uniform in size or the proposed thermodynamic discontinuity.
