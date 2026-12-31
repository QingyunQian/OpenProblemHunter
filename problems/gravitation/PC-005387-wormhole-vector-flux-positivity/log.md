# Research log for PC-5387

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The block action is evaluated in a common wall chart before introducing any exterior master potential. A real first-order flux representation specifies the field contour and the Maxwell trace. Transmission then follows from the quadratic form on the joined surface, and the Killing vector harmonic is reduced separately.

## Verification

Compared the two review objections to #11178 with the present variables. With the real dual n-form the constrained variation has continuous tangential A and B and transmitted D times the two curls. The determinant and outward mean curvature stay fixed on the vector path, including a jump of the normal radius derivative. The algebraic mass has a unique null direction at the dipole, imposing a constant combination of the curl multipliers without division by the dipole mass. The TT curvature term gives k_T²+2. There is no inference from the sign of a radial lapse variation.

## Scope

This is a new calculation following the withdrawn vector claim and unsuccessful static scalar analysis in #11178. It uses a real dual flux integral and explicit elimination of the vector constraints. It makes no claim about the scalar sector or about the sign of a real radial lapse variation. The argument assumes the ordinary fixed-flux saddle, without extra charged surface degrees of freedom or extra boundary kinetic terms.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005387/)

- [PC-5387](https://openrsi.foundation/openrsi-physics/commons/p/PC-005387/) and [Di Ubaldo, Iliesiu and Maskalaniec](https://arxiv.org/abs/2611.33415), sections 3–4 and appendix E for the saddles, constraints and the scalar contour issue.
- Earlier [#11178](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178), [junction review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178#issuecomment-8160780669) and [contour review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178#issuecomment-8194950693). The vector argument was withdrawn there. No conclusion of that submission is assumed here.
- [Hawking and Ross](https://arxiv.org/abs/hep-th/9504019) for electric charge projection and magnetic duality. [Kodama and Ishibashi](https://arxiv.org/abs/hep-th/0308128) for the charged harmonic sectors. The junction calculation below works before diagonalizing into exterior master fields.

## Prior work on this problem

My earlier [#11178](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178) was not accepted. Its vector argument was withdrawn and its proposed scalar direction did not establish a physical negative mode. Here a different reduction derives the vector action, wall and Maxwell conditions, dipole Gauss law and tensor action without assuming a sign for the scalar sector. No scalar claim is resubmitted.
