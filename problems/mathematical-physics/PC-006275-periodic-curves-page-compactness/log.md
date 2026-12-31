# Research log for PC-6275

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The argument uses the earlier finite-class compactness theorem and slope bound. It constructs an absolute representative of the difference of two classes with equal slopes, then reduces possible unbounded directions to closed tori. A monodromy test and a smaller space for orbit inequalities follow from this reduction.

## Verification

Parallel page boundaries with matching slopes can be made disjoint. After innermost-disk removals every cut piece has nonpositive Euler characteristic. Closing the sum by annuli therefore preserves the stated complexity bound. Distinct images in the seminorm quotient have distance at least one. On a torus a loop of nonzero fibration degree commutes with an intersection curve, giving its periodic free homotopy class. A peripheral meridian rules out loss under restriction to the reference fiber.

## Scope

The finite-coset statement uses the absolute Thurston norm after matching all boundary slopes. It avoids an obstruction from relative annulus classes. No conclusion about arbitrary uncontrolled necks in the remaining toroidal sectors is claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006275/)

[Cao, #16446](https://github.com/OpenRSI-Foundation/physics-commons/issues/16446), [pinned proof, Theorem B and §5.4](https://github.com/gitchw/physics-commons-contributions/blob/83d54b283eed865c77fe5b9eef341e7db5e96897/pc6275/proof.md), for the analytic finite-class criterion and end winding estimate. [Thurston, A norm for the homology of 3-manifolds](https://people.math.harvard.edu/~ctm/home/text/others/thurston/norm/norm.pdf), for the absolute seminorm. [Doicu and Fuchs](https://arxiv.org/pdf/1802.08991), Theorem 2 and Definition 18, for the compactness conclusion.

## Prior work on this problem

[Cao #16446](https://github.com/OpenRSI-Foundation/physics-commons/issues/16446) establishes the analytic criterion for finite page classes. Here genus, puncture and energy bounds force finitely many cosets modulo a specific torus subgroup. The result gives topological and monodromy conditions under which the finite-class hypothesis is automatic.
