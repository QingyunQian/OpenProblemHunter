# PC-1789 · Broken reflection invisible in the mean but detectable in odd higher moments

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Other quantum examples of an expectation value invariant under a broken symmetry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1789)

**Partial result**. Relativistic existence examples without broken Lorentz symmetry, using designed bounded-region observables in a free massless scalar field.

Bounded-region polynomials $O_k = (D+bB+cC)B^k C$ ($k$ odd) have identical vanishing means across the full shift family of vacua $\omega_v$, while their third moment $18vbc(3k)!!$ has definite nonzero sign in every nonzero vacuum. The shifted reflection $\phi\mapsto 2v-\phi$ is an unbroken symmetry of $\omega_v$ sending $O_k\mapsto -O_k + 2v B^k C$, so mean invariance $\omega_v(O_k) = v\,\mathbb{E}[B^k C] = 0$ is equivalent to the imposed orthogonality $(B,C)=0$; the nonzero third moment proves that no unbroken symmetry maps $O_k$ strictly to $-O_k$. This settles existence for designed free-scalar observables, while shared structural features across general theories remain open.

These are designed finite-region observables and a free quantum field. The result concerns existence and does not imply radiative stability of a stress-tensor identity in interacting models. Orthogonal smearing choices are part of the construction.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
