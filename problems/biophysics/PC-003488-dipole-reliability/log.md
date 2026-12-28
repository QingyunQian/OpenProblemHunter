# Research log for PC-3488

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3488) to define the target. The argument controls the tangent stiffness through primal and dual work bounds, including edges with zero leading extension. Four disordered dipole tests check the crossover.

The calculation produced the following result. In a disordered axial network with unequal tensile and compressive stiffening I prove a zero large-force exponent of reliability on every fixed mesh. Both stiffness moments scale as F^(2/3) when expressed as mean and standard deviation. Simulations of two sizes in each dimension show an initial gain followed by saturation.

This is a fixed-network constitutive result. Geometric buckling and the infinite-system-first limit remain open.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This is a fixed-network constitutive result. Geometric buckling and the infinite-system-first limit remain open.
