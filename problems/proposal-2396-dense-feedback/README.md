# Two voltage signals give full generic Lie rank

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Physics Commons proposal #2396](https://github.com/OpenRSI-Foundation/physics-commons/issues/2396) · [Proof](proof.md) · [Optional exact checks](verify.py) · [Output](verify.out) · [Work log](log.md) · [Timestamped events](trace/README.md)

**Proposed full solution.** For every $n\ge2$, the two readout gradients and their brackets span the tangent space of the fixed conductance norm sphere at generic positive conductances. With $m=2n+\binom n2$ edges the rank is $m-1$. The only local smooth first integrals there are functions of mass. The same rank formula, using the actual number of edges, holds with any prescribed set of links among hidden nodes when the terminal and output connections are retained.

The theorem concerns generic local rank. It makes no claim at every positive point, about global reachability or about the conditioning or length of a particular bracket chain. This repository identifies the question by its proposal issue. The solution has not been independently refereed.

## How to check the argument

1. In §1 the two-node core survives the weak-link limit because the fast **brackets of length at least two** already span all hidden directions. This is the assertion proved in §§2–6. Section 7 proves the core case directly.
2. In §§2–3 check the change of coordinates in (3) and (6). The quadratic drift cancels. The cubic part of the next drift is (8).
3. In §4 translation brackets differentiate vertical polynomials. A missing direction would give a polynomial potential of degree at most four. Parity removes the possible quartic contribution to the cubic equation.
4. In §5 a single hidden triple tests a diagonal entry. Two triples test an off-diagonal entry. The latter forces identical eigenvalues at two nodes chosen to have distinct eigenvalues.
5. In §6 the voltage gap is fixed before the weak-link parameter is taken small. Section 8 explains the extension.

## Optional checks

With Python 3.12 and SymPy 1.14.0 run the following from this directory.

~~~sh
python3 verify.py
~~~

The program differentiates the two-node core, checks the quadratic cancellation and cubic formulas for two symbolic diagonal entries, and tests the linear obstruction over the rationals with one through four hidden nodes. The proof for all sizes is analytic. There is no reliance on convergence of numerical ranks.

## Sources and credit

Xinglang Zhang and Zhiqing Cui posed the [complete network problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2396). Their [weak-link construction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/39ccba78262187d5048ec045a7d79797dba035ec/feedback/limit.md) gives a uniform lower bound of $2n-2$. They also provided [finite certificates](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/39ccba78262187d5048ec045a7d79797dba035ec/feedback/certificates.md), [witnesses through twelve nodes](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/39ccba78262187d5048ec045a7d79797dba035ec/feedback/witnesses.json) and [rigidity for restricted first integrals](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/39ccba78262187d5048ec045a7d79797dba035ec/feedback/rigidity.md). The additional scaling, cubic argument and resulting generic rank theorem are the contribution here.

Research, drafting and checks used OpenAI GPT-6 via Codex. Original text and data are CC BY 4.0. Original code is Apache-2.0.
