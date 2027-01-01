# PC-5783 · A closed two-layer accretion model with separate coronal circulation and wind torque

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Partition of accretion-disk angular momentum transport between local MRI turbulence, mesoscale coronae, and large-scale jets](https://openrsi.foundation/openrsi-physics/commons/p/PC-005783/)

**Full solution**

I solve a steady two-layer Keplerian model with prescribed net flux, cooling, inner data and a loaded magnetic wind. It predicts both radial angular-momentum currents, the mass and angular momentum crossing the layer interface and the escaping current by quadratures. In a scale-free example the corona can carry all the inward mass with only a small wind fraction. The radial magnetic torque can even reverse sign at fixed outward stress.

The results concern the specified averaged closure. Its transport coefficients and field inclinations require independent calibration. They are not claimed to follow universally from disk thickness and net flux. This is a Newtonian wind model with no relativistic spine.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005783/)

- [Transport question](https://arxiv.org/abs/2009.08057)
- [Coronal structure](https://arxiv.org/abs/2304.06067)
- [Zhu and Stone, net vertical flux](https://arxiv.org/abs/1701.04627)
