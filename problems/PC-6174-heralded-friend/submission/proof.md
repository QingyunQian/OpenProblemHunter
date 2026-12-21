# Optimal branch visibility versus herald rate with an inaccessible record

Quantifying environmental leakage in a heralded reversal followed by a specified interference test.

At fixed equal branch success, the visibility ceiling is a fidelity maximization over two dominated environment states. For commuting records I solve the entire curve by two scalar clipping equations, including the largest rate allowing perfect fringes. Testing a genuine observer and calibrating actual reversal remain open.

## Operational assumptions

Use two orthogonal accessible branch labels with balanced amplitudes, each accompanied by a pure joint state on an accessible register and an inaccessible environment. Include all purifying degrees of freedom explicitly. Allow coherent branch-controlled contractions of the register, retaining the label, with a common success flag and equal success probability $s>0$. On success scan the relative phase and read the label in the X basis. Visibility is the sinusoidal amplitude divided by the mean. The controls must be fixed independently of the scanned input phase. This specifies both the reversal target and the subsequent measurement.

Let $\rho,\sigma$ be the original environment marginals. The best visibility is

$$s^{-1}\max_{0\le X\le\rho,\,0\le Y\le\sigma,\,{\rm tr}X={\rm tr}Y=s}\|\sqrt X\sqrt Y\|_1.$$

Indeed the successful environment marginal is dominated by the original since failure contributes a positive operator. Conversely in a Schmidt basis a filter effect with transpose $\rho^{-1/2}X\rho^{-1/2}$ on the support realizes $X$. Accessible isometries then realize any purification with sufficient workspace. The fringe amplitude uses the overlap of the two success purifications. Writing their amplitude matrices as square roots times isometries bounds the absolute overlap by the trace norm, attained by the polar unitary. Keeping a coherent Kraus index covers general successful filters.

## Explicit optimum for commuting records

In a common basis write the laws $p_i,q_i$, initially strictly positive. Dephasing both candidates cannot decrease their best overlap since the same dephasing isometry can be applied to both purifications and its ancilla included in the purifying space. We must maximize $\sum\sqrt{x_i y_i}$ under the component caps and two sums.

Perfect visibility requires $x=y$ by Cauchy-Schwarz, so it is possible precisely through $s_0=\sum\min(p_i,q_i)$. Above this point choose $a,b\ge1$ by

$$\sum\min(p_i,a q_i)=s=\sum\min(q_i,b p_i).$$

Use those two clipped vectors for $x,y$. To prove optimality, the tangent of $\sqrt{xy}$ in $x$ has slope $1/(2\sqrt a)$ where $x$ is free (then $y=q_i$), and at least this on capped coordinates since $y\ge x/a$. The analogous statement holds for $y$. Every feasible change has zero sums and nonpositive increments on caps. Joint concavity now proves the result. For zero probabilities, extend by mixing both laws with vanishing uniform noise. Compactness bounds the upper limit, and mixing any feasible pair with the same mass-$s$ uniform pair proves the lower limit.

For $(.6,.3,.1)$ versus $(.1,.3,.6)$, perfect visibility survives only to half yield. At 80 percent yield the exact ceiling is $7/8$. This differs from simply dividing deterministic visibility by yield. Thus discarded trials can erase evidence of leakage at one rate while leaving an unavoidable visibility loss at another. A deficit from an optimum alone cannot establish collapse, since imperfect control can also reduce visibility.

## Sources

[Physics Commons PC-6174](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6174) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/308.json)

Background abstract — Universal Quantum Computation in a Wigner's Friend Framework (https://arxiv.org/abs/2611.18839)

[[Challenge] PC-6174: A branch-interference measurement and coherent recovery agree on statistics only after specifying a readout](https://github.com/OpenRSI-Foundation/physics-commons/issues/2979)

[[Newly posed problem] Sharp decay rate of interference visibility for a partially accessible Ising record](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274)
