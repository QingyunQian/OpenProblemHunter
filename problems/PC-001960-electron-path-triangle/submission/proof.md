# Two final paths cannot entangle unconditionally but a three-path electron can

Minimum number of coherent paths for the second electron in a single-pass controlled mediator architecture with no optical herald.

Any two-path final controlled unitary yields a separable electron pair after tracing a previously correlated mediator. I give a two-by-three vacuum displacement protocol with a negative partial-transpose witness at arbitrarily weak nonzero coupling. The distinction is exact for this architecture, with microscope implementation open.

## Last-interaction obstruction

Start the second electron B independently, allowing any state of A and the mediator. For a final controlled interaction on two paths, factor away the common output mediator unitary. Only one relative unitary remains. In its spectral resolution every value induces a diagonal phase gate on B. Tracing the mediator therefore mixes the initial state of B rotated by this phase with the corresponding positive conditional state on A. This separable representation works with continuous spectrum and arbitrary previous dynamics on A and the mediator. A single path is trivial. The argument allows no conditioning on the final mediator.

## Three paths and an explicit witness

Use a single initially empty optical mode. A in a uniform superposition of labels $a=\pm1$ controls $D(ga)$ and then B in a uniform superposition of cube roots of unity $b$ controls $D(gb)$, with $D(z)=\exp(zc^\dagger-\bar z c)$ and real $g$. Take addressable electron outputs. These are ideal path-dependent couplings with a common phase reference. The final mode on branch $ab$ is $e^{ig^2 a\Im b}|g(a+b)\rangle$. Denote by $R$ the reduced path density. In the following, a function of labels denotes its vector of values divided by $\sqrt6$.

Take orthonormal $u(a,b)=a$, $v(a,b)=\bar b$ and $w=(u+v)/\sqrt2$. The compression of $R^{T_A}$ to $u,v$ equals

$$g^2\begin{pmatrix}1&-1\\-1&0\end{pmatrix}+O(g^4).$$

Indeed $6R_{ab,a'b'}$ is $\exp(g^2 F)$ with

$$F=i(a\Im b-a'\Im b')+(a+b)(a'+\bar b')-(|a+b|^2+|a'+b'|^2)/2.$$

Swap $a,a'$ and average against the two functions. The diagonal terms survive as $aa'$ and a vanishing average of $b^2$, while the cross term is from $-ab'$. Here $|F|\le10$, so the operator remainder is at most $50g^4 e^{10g^2}$ by the maximal row sum. Thus $w$ gives a negative expectation for every $0<g\le.09$. This proves sufficiency of three paths. The included evaluation also checks larger finite amplitudes directly.

Measure $(ww^\dagger)^{T_A}$ by local path tomography using populations and each pair's two relative quadratures. It is nonnegative on separable states by transposition of local factors. Its operator norm is one half since $w$ has two equal Schmidt coefficients. A trace-distance error $d$ therefore costs at most $d$ in the witness. Use interleaved mediator-off and phase-randomized controls, verify initially independent paths, and separate transit times enough to bound direct electron coupling while retaining the optical mode. A negative value alone cannot distinguish uncontrolled direct interactions.

## Sources

[Physics Commons PC-1960](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1960) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/98.json)

Background abstract — Roadmap for Quantum Nanophotonics with Free Electrons (https://arxiv.org/abs/2503.14678)

## Follow-up

[Noisy channels, arbitrary finite-energy mode states and two triangular path sets](channel.md) gives a complementary extraction theorem and a thermal-loss example.
