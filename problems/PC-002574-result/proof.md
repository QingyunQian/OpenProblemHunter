# The sharp slow-control cooling coefficient for a thermal qubit with arbitrary auxiliary memory

Case (i) for a thermal amplitude-damping qubit in the regime of bath relaxation much faster than bounded coherent control, with a finite-ratio bracket.

Writing $`\Gamma`$ for the sum of excitation and decay rates, p for thermal excitation and $`x=g/\Gamma`$, the optimal steady ground population is $`1-p+4px^2+O(x^3)`$. A single damped auxiliary qubit attains the coefficient. The upper bound allows unrestricted trace-preserving quantum operations on arbitrary auxiliary memory.

## Bounds

Use units of $`\Gamma`$ for rates. The qubit has upward rate p and downward rate $`1-p`$, $`0<p<1`$. For any limiting population let $`\delta`$ denote its improvement over thermal ground population. For the supremum,

```math
\frac{4px^2}{(1+x)(1+4x)}\le\delta_{\rm opt}\le
\min\left\{p,4x^2,\frac{4px^2+40x^3}{1+4x^2}\right\}.
```

The estimates below also apply to long-time averages. Assume ordinary well-defined quantum controls (unitary interactions interspersed with auxiliary channels, or their continuous limits). Dilate all auxiliary channels, retaining unused environments. In the interaction picture of those auxiliary unitaries and the free qubit Hamiltonian the interaction remains norm bounded by x. Future registers can be present from the start. The bare phase-covariant bath is unchanged. Classical records and controlled choices can similarly be stored in orthogonal registers. This reduction works on each finite horizon, with dimension-independent estimates so that continuous channel limits at fixed horizon inherit the bounds. No postselection is allowed.

## Upper estimate

Write the joint density in ground-first blocks $`(A,C;C^\dagger,B)`$ and the interaction in blocks $`(H_0,V;V^\dagger,H_1)`$. Each interaction block has norm at most x. Put $`R=A+B`$ and $`b=\operatorname{tr}B`$. Write trace norm as $`\|\cdot\|_1`$. Then

```math
\dot C=-C/2-i(H_0 C-C H_1+VB-AV),\quad
\dot b=p-b-J,\quad J=2\operatorname{Im}\operatorname{tr}(V C^\dagger).
```

Left and right unitary propagators and $`\|VB-AV\|_1\le x`$ give $`\|C\|_1\le 2x+O(e^{-t/2})`$. Thus $`J\le4x^2`$ up to transients. Also $`\|\dot R\|_1\le2x`$ by partial tracing the commutator, and $`\dot A=(1-p)R-A`$ plus a block of trace norm at most $`2x`$. Variation of constants gives

```math
\|A-(1-p)R\|_1\le4x+O(e^{-t}),\qquad
\|\dot A\|_1,\|\dot B\|_1\le6x+O(e^{-t}).
```

All transients below have vanishing long-time mean, uniformly in the dilation.

In the integral for C, dropping the two diagonal Hamiltonian terms costs at most $`8x^2`$ in trace norm up to vanishing transients by the preceding C estimate, hence $`16x^3`$ in current. The term from $`V(s)B(s)`$ contributes at most $`2x^2\int_0^t e^{-(t-s)/2}b(s)ds`$, with average at most $`4x^2\overline b`$. To control the term from $`A(s)V(s)`$ retain A at the original integration time. Interchange the time integrations on the finite horizon $`[0,T]`$ and set $`U(s)=\int_s^T e^{-(t-s)/2}V(t)dt`$. The A contribution is now exactly the average of $`-2\operatorname{Re}\operatorname{tr}(A(s)U(s)V(s)^\dagger)`$. As $`U'=U/2-V`$, this equals the average of

```math
-\operatorname{tr}(AUU^\dagger)-\operatorname{tr}(\dot A UU^\dagger)
```

plus an endpoint of magnitude at most $`4x^2/T`$. It is bounded above by $`24x^3+o(1)`$. Adding the diagonal error gives $`40x^3`$. Finally $`\overline J=p-\overline b=\delta`$ in the limit, giving the third bound.

## Attainment at leading order

Use resonant exchange of strength x between $`|e0\rangle`$ and $`|g1\rangle`$, with an auxiliary zero-temperature decay of rate x. This has the required interaction norm. If q is auxiliary excitation, its stationarity equation gives $`q=J/x`$. The resonant coherence decays at rate $`(1+x)/2`$ and is driven by x times the difference of the two linked populations, exactly $`b-q`$. Therefore $`J=4x^2(b-q)/(1+x)`$, $`b=p-J`$. Solving gives the lower bound. These equations converge from arbitrary initial states: in the variables b, q and the imaginary exchange coherence, the homogeneous coupling is skew in the quadratic norm $`b^2+q^2+2\,\mathrm{coherence}^2`$ with consistent current sign, and all three diagonal dampings are strictly positive. The expansion follows by squeezing.

## Context and sources

Wang et al. (1205.3456) and the review 1407.8536 address coherent cooling and its limits. Here the expansion is at the opposite end of the rate ratio. A positive memory-kernel term removes the spurious ground-population contribution in a simple norm estimate.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2574) · [arXiv 1205.3456](https://arxiv.org/abs/1205.3456) · [arXiv 1407.8536](https://arxiv.org/abs/1407.8536)
