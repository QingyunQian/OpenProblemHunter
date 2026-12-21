# Certified positive-momentum backflow above 0.0314 under independent endpoint offsets

Finite momentum bandwidth, preparation error and independently misregistered detection planes and times in the massive free-flight test.

A 256-bin state with an explicit positive momentum gap gives $0.034180<\Delta P_-<0.034181$. All endpoint errors $|\delta X|\le0.001$, $|\delta\tau|\le0.0005$ still give $\Delta P_->0.0314$ in the stated units. The classical test below allows additional force and preparation errors, with the laboratory realization still open.

## State and flux

Use $u=p/p_*$, $X=x p_*/\hbar$, $\tau=t p_*^2/(2m\hbar)$. At nominal midflight use the real amplitudes in `weights` on successive intervals of width $1/32$ starting at $1/1024$, zero elsewhere. Divide by $\sqrt N$, $N=\int c^2$. Prepare the backwards free evolution at the initial time. The scaled position amplitude has integrand $c(u)e^{iuX-i\tau u^2}/\sqrt{2\pi N}$.

The increase between $-1$ and $1$ at zero is

$$-\frac{1}{\pi N}\int\!\!\int c(u)c(v)(u+v){\rm sinc}(u^2-v^2)\,du\,dv,$$

with unnormalized sinc. Integrate the negative current $-2\,{\rm Im}(\bar\psi\partial_X\psi)$ in time, extending the diagonal by continuity. Bounded momentum support gives the needed derivatives. Hard bin edges are an idealization, with finite preparation tolerance below.

The search diagonalizes a bin-averaged kernel by Gauss quadrature. The proof independently integrates the rounded vector. Expand sinc through power 220. Its cosine integral representation bounds the error by $65^{222}/223!$ since $|u^2-v^2|<65$. With $A=\int|c|$, $B=\int u|c|$, multiply this by $2AB/N$ before dividing by $\pi$. For each even power $n$ integrate by the binomial theorem using $2\sum_k(-1)^k{n\choose k}M_{2k}M_{2(n-k)+1}$, $M_j=\int c(u)u^jdu$. The checker clears moment denominators and uses rational arithmetic for the final comparisons.

## From two offset readouts to a separating experiment

Uniformly, density is bounded by $A^2/(2\pi N)$ and absolute current by $AB/(\pi N)$. The two plane errors and two time errors together cost at most $(0.001 A^2+0.001 AB)/(\pi N)<0.00270$. A response distributed over this rectangle is allowed without symmetry. At trace distance $D$ from the intended preparation subtract a further $2D$.

To control the classical threshold with unknown registration, measure initial left probability with the plane deliberately advanced by $0.001$ and final with it retreated by $0.001$. Require residual registration error at most $0.001$ each, giving ordered planes. Even including these shifts the quantum loss is bounded by the same expression with the density term doubled. Under a spatially uniform force with integrated absolute impulse below $p_*/1024$, the accelerated-frame solution only translates the density (integrate the force twice divided by mass). Reserve $0.0002$ of each $0.001$ registration allowance for this translation on the quantum side, leaving $0.0008$ for physical jitter. On the classical side a particle starting with $p\ge p_*/1024$ moves right throughout. Subtract an independently upper-bounded initial mass below the gap, including small positive momenta. With $D\le0.002$ this tail costs at most $0.002$ and the quantum excess exceeds $0.024$. Spatially varying forces require separate propagation bounds.

Three independent proportions (two position and one momentum), each from 200000 shots, have simultaneous one-sided error at most $0.005$ each except with probability $\le3e^{-10}$ by Hoeffding. Compare the observed excess with $0.015$ plus any further calibration allowance. These are prospective budgets.

## Sources

[Physics Commons PC-5377](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5377) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/189302807de5630d1e746be837e976127fda4b39/data/commons/p/268.json)

Background abstract — Detecting quantum backflow by the density of a Bose-Einstein Condensate (https://arxiv.org/abs/1302.3373)
