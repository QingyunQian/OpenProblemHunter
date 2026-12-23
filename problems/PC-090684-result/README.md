# PC-90684 · An entropy bound for impenetrable membranes gives size exponent at least 2/3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do self-avoiding tethered membranes crumple? Prove that the impenetrable plaquette model in three dimensions has size exponent ν = 1 at zero bending rigidity (conjecture of Bowick and Travesset; Flory theory predicts ν = 4/5)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90684)

**Partial result**. Milestones 1 and 2 for the specified three-dimensional impenetrable plaquette measure with the full Gaussian spring energy.

There are $`c,b>0`$ such that $`\Pr(R_G^2<c L^{4/3})\le e^{-b L^2}`$ for all large $`L`$. In fact with this probability of exception the product of the three principal radii enlarged by one is at least $`cL^2`$.

The bound does not distinguish the Flory prediction from a flat phase. It applies to the pinned model with free boundary specified in the question.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
