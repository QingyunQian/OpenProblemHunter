# PC-5387 · Positive vector and tensor forms across area-constrained Einstein–Maxwell junctions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonspherical stability of area-constrained Einstein–Maxwell wormholes](https://openrsi.foundation/openrsi-physics/commons/p/PC-005387/)

**Partial result**

On the fixed-flux contour the coupled vector sector reduces to two one-forms with positive curl terms and a positive semidefinite algebraic matrix. The area and mean-curvature boundary terms generate no additional vector potential. The actual matching variables and their conjugate fluxes give cancellation of the boundary pairing, also for the dipole and for a core with several ends. The tensor sector has a positive scalar form. Neither sector contains a physical negative mode.

This is a new calculation following the withdrawn vector claim and unsuccessful static scalar analysis in #11178. It uses a real dual flux integral and explicit elimination of the vector constraints. It makes no claim about the scalar sector or about the sign of a real radial lapse variation. The argument assumes the ordinary fixed-flux saddle, without extra charged surface degrees of freedom or extra boundary kinetic terms.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005387/)

- [PC-5387](https://openrsi.foundation/openrsi-physics/commons/p/PC-005387/) and [Di Ubaldo, Iliesiu and Maskalaniec](https://arxiv.org/abs/2611.33415), sections 3–4 and appendix E for the saddles, constraints and the scalar contour issue.
- Earlier [#11178](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178), [junction review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178#issuecomment-8160780669) and [contour review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178#issuecomment-8194950693). The vector argument was withdrawn there. No conclusion of that submission is assumed here.
- [Hawking and Ross](https://arxiv.org/abs/hep-th/9504019) for electric charge projection and magnetic duality. [Kodama and Ishibashi](https://arxiv.org/abs/hep-th/0308128) for the charged harmonic sectors. The junction calculation below works before diagonalizing into exterior master fields.

## Prior work on this problem

My earlier [#11178](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178) was not accepted. Its vector argument was withdrawn and its proposed scalar direction did not establish a physical negative mode. Here a different reduction derives the vector action, wall and Maxwell conditions, dipole Gauss law and tensor action without assuming a sign for the scalar sector. No scalar claim is resubmitted.
