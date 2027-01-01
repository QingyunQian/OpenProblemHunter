# PC-3127 · Two singular values of the Biot–Savart potential gradient at high velocity records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Endpoint regularity under uniformly bounded Biot–Savart vector potential for forced 3D Navier–Stokes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003127/)

**Partial result**

At a breakdown with bounded potential, on each fixed ball in the natural velocity-record scaling, the second singular value of the potential gradient must be comparable from below to the record speed outside an arbitrarily small volume fraction. The same statement excludes potential concentration near any curve of bounded length. Both apply on every single time slice at bounded backward rescaled lag.

Constants are nonconstructive and can depend on the volume fraction, scaled ball, lag range and potential bound. The argument allows the center, time and curve to vary along the sequence. It does not infer a rank defect from boundedness alone.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003127/)

[PC-003127, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/156.json) · [Bouzekri, Corollary 2](https://arxiv.org/pdf/2611.31565) · [Koch, Nadirashvili, Seregin and Šverák, Lemma 4.1 and Theorem 5.1](https://arxiv.org/pdf/0709.3599) · [Dong and Zhang, Theorem 3.1](https://arxiv.org/pdf/1907.01687)

## Prior work on this problem

Bouzekri gives a small BMO condition. The ancient-flow compactness and planar Liouville framework of Koch, Nadirashvili, Seregin and Šverák and the time analyticity theorem of Dong and Zhang are used here. The extra step is rigidity of analytic divergence-free rank-one potentials, yielding a local single-slice obstruction. No matching submission was found.
