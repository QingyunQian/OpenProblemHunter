# PC-2447 · A profile-only linear integral criterion for compact Vlasov equilibria

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Necessary and sufficient microscopic equation-of-state conditions for finite-radius finite-mass Vlasov equilibria](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2447)

**Full solution**. All three isotropic constructions, at one positive central depth or uniformly over compact depth intervals. I use the rest-energy shift for relativistic Poisson as detailed in the proof.

On a compact depth interval the admissible profiles form a countable union of sets defined by strict linear integral inequalities on the microscopic profile. The test uses rational polynomials in radius, depth and mass, evaluated on fixed boxes. It needs no solution iterates. Intersect over $`[1/l,l]`$ for all positive depths. A separate sufficient test is $`\int_0^\epsilon\phi(t)t^{-5/2}\,dt=\infty`$. It includes the critical power $`3/2`$ and logarithmically weaker tails.

The criterion has an infinite search space and strict finite witnesses on the compact side. No terminating negative decision procedure is asserted. The pair of requirements is finite radius and finite mass together. Finite mass alone is different.

At small positive central depth I also obtain a sharp comparison for $`\phi(t)=A t^{7/2}(1+b t+c t^2+o(t^2))`$. The threshold pairs $`(b,c)`$ are $`(0,0)`$, $`(-5/12,115/1056)`$ and $`(-11/4,1211/1056)`$ for Newtonian, relativistic Poisson and Einstein respectively. Smaller pairs in lexicographic order give finite radius and mass, larger ones give infinite radius. Further coefficients decide higher contacts for analytic prefactors. This uses a common radial identity and explicitly evaluates the kinetic kernels.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
