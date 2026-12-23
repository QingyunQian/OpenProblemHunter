# Two three-path electrons can extract entanglement across every non-entanglement-breaking one-mode Gaussian channel

## Scope

Consider two addressable electrons A and B, each prepared independently in a uniform coherent superposition of three paths. Each electron controls a single displacement of a common bosonic mode. Between the two interactions the mode undergoes a fixed one-mode Gaussian channel with a fresh environment. The mode and environment are discarded unconditionally. No direct electron interaction, feedback, joint preparation or optical herald is allowed. The initial mode can be in **any** independent state with finite mean photon number. Assume controllable displacement amplitudes and phases on the paths, and an external phase reference.

For this model there exists a choice of two displacement triangles giving a negative partial transpose of the electrons **if and only if** the intervening channel is not entanglement breaking. In fact one choice of triangle shapes, depending only on the channel, works for every such initial mode state at all sufficiently small nonzero coupling. The permitted coupling interval may depend on that state.

The Gaussian channel boundary is established theory. The claim here concerns extracting actual path entanglement on two finite systems with one controlled kick each, no measurement of the field, and immunity of the leading witness coefficient to the initial mode state. Earlier work on three coherent test states and homodyne readout benchmarks channels with optical measurements. See the references below. The result complements the [two-path obstruction](proof.md) for the last interaction. It does not assert that three paths are always necessary on the first electron.

## Conventions and boundary

Identify a real column with two components with a complex number. Put $[u,v]=\Im(u\bar v)$ and use $D(u)D(v)=e^{i[u,v]}D(u+v)$. A known displacement offset of the channel produces only a local path phase on B and can be undone. Write its adjoint as

$$\mathcal E^*(D(z))=D(Xz)\exp(-z^T Yz/2),\quad Y=Y^T\succeq0,\quad d=\det X,\quad y=\sqrt{\det Y}.$$

Here the vacuum characteristic function is $e^{-|z|^2/2}$. Physical channels have $y\ge |1-d|$. For completeness, apply complete positivity to the matrix of products $D(z_i)^\dagger D(z_j)$ and conjugate the output by the block diagonal with entries $D(Xz_i)$ on the left and their adjoints on the right. The resulting scalar kernel is

$$e^{-i(1-d)[z_i,z_j]-(z_i-z_j)^TY(z_i-z_j)/2}.$$

Set the three points to zero and the two coordinate vectors scaled by a small real parameter. Test on coefficients summing to zero. At second order the resulting two by two Hermitian form has real part $Y$ and imaginary antisymmetric part with off-diagonal magnitude $|1-d|$. Positivity gives the inequality.

If $y\ge 1+|d|$, the channel is measure and prepare. For invertible $X$ take $V=Y/y$. Measure the input with a covariant displaced squeezed-vacuum POVM of seed covariance $Q=|d|X^{-T}V X^{-1}$ in characteristic-function units. Both $Q$ and $V$ have determinant one. For outcome $s$ the classical Fourier transform of its law at $u$ in the convention $e^{2i[u,s]}$ is $\chi_{\rm in}(u)e^{-u^TQu/2}$. This follows by inserting the Weyl expansion of the seed into the POVM density $D(s)\rho_QD(s)^\dagger/\pi$ and integrating the Fourier phase. Prepare a Gaussian of covariance $Y-X^T Q X=(y-|d|)V$ displaced by a linear function $s'$ such that $[z,s']=[Xz,s]$. This yields the stated map, including equality. For rank one $X$ the operators $D(Xz)$ are functions of one quadrature. Its spectral measurement supplies the entire input characteristic factor, followed by preparation with covariance $Y$ and the associated displacement. Rank zero just prepares a fixed state. Such channels separate A from the output mode even given prior A-mode entanglement. A subsequent local interaction with B cannot create entanglement across this cut.

In particular physical channels with $d\le0$ are covered. It remains to attain entanglement for every $d>0$ with $y<1+d$.

## Matched triangles

Use labels $a,b,c,f$ in the cube roots of unity, viewed also as unit real vectors. Choose a real matrix $L$ of determinant one. The physical displacements are $g A_a=g XL a$ on A and $g B_b=g L b$ on B. For the electron density $R$ measure

$$ W=(ww^\dagger)^{T_A},\qquad w_{ab}=\frac{\bar a+\bar b}{\sqrt{18}}. $$

This is a fixed witness in the path frame, with two equal Schmidt coefficients for $w$, hence $\|W\|_\infty=1/2$. In particular any separable state has nonnegative score.

Put $\Delta=B_b-B_f$ and $s_{ab}=XL(a-b)$. Cyclicity of the trace first combines the two B displacements. Applying the channel adjoint and then multiplying the three remaining Weyl operators in order $-A_a,X\Delta,A_c$ gives exactly

$$9(R^{T_A})_{ab,cf}=
e^{g^2(iP-\Delta^TY\Delta/2)}
\chi_{\rm in}\big(g(s_{cf}-s_{ab})\big),$$

$$P=[A_c,A_a]+[B_b,B_f]+[X\Delta,A_a+A_c].$$

The swap of A indices is essential. The direction $s_{ab}$ is the difference of the matched labels in the same coordinates.

Expand at $g=0$. The characteristic function along each of the finitely many directions has a second-order Taylor expansion with remainder $o(g^2)$ by the spectral theorem and finite quadrature second moments. The constant vector and both components of $s_{ab}$ are orthogonal to $w$. Indeed the two labels have identical first and second moments, and the sum is orthogonal to the difference. Thus the constant term, all first moments and **all** initial-state second moments disappear from the score. In the quadratic expansion, pure row or column terms vanish by centering and each mixed term contains the projection of a component of $s$. This works for non-Gaussian mode states as well.

For clarity the contractions below include the factor $1/9$ in the density. Using $[Tu,Tv]=\det(T)[u,v]$ and averaging each label independently with $E a=E a^2=0$ and $E|a|^2=1$ gives

| Entry in the exponent divided by $g^2$ | Contribution to the coefficient |
| --- | --- |
| $i[A_c,A_a]$ | $d/4$ |
| $i[B_b,B_f]$ | $-1/4$ |
| $i[X\Delta,A_a+A_c]$ | $-d/2$ |
| $-\Delta^T Y\Delta/2$ | $\operatorname{tr}(L^TYL)/8$ |

For example, in the mixed phase only $[b,c]-[f,a]$ survives after removing row-only and column-only terms, multiplied by $id$. Each of the two surviving terms gives $-d/4$. In the noise term the surviving bilinear form is $b^TL^TYLf$, using real coordinates with $E[b_{\mathbb R}\bar b]=(1,-i)^T/2$. Consequently

$$\operatorname{Tr}(WR)=\frac{g^2}{8}\left(\operatorname{tr}(L^TYL)-2(1+d)\right)+o(g^2).$$

For positive definite $Y$, choose $L=\sqrt y\,Y^{-1/2}$. Then the trace is $2y$, the smallest possible by the arithmetic-geometric mean. At rank one use oriented principal axes and compress the noisy axis while expanding the null axis reciprocally until the trace is below $2(1+d)$. At rank zero use the identity. The score is strictly negative for all sufficiently small nonzero $g$. This proves the matching direction and the boundary without assuming Gaussianity of the initial field.

## A finite operating point and falsification controls

For a phase-insensitive thermal attenuator with power transmission $\eta$ and mean environment occupation $n_E$, $X=\sqrt\eta I$ and $Y=(1-\eta)(2n_E+1)I$. Taking $L=I$ gives leading coefficient $((1-\eta)n_E-\eta)/2$. Thus the threshold is $\eta>n_E/(1+n_E)$. At $\eta=.64,n_E=1/3,g=.2$ and initial thermal occupation two, substituting $\chi_{\rm in}(z)=e^{-5|z|^2/2}$ into the nine-path formula gives a score about $-.00615614$. This is a finite model prediction. In trace distance less than .006 of this predicted state the witness remains negative, by its operator norm. The example does not guarantee such control.

In local path Fourier bases only the two-dimensional subspace spanned by the constant and first conjugate harmonic of each electron is needed before transposing the A operators. Resolve the two indicated diagonal joint populations and the real off-diagonal coherence by local X and Y measurements on those pairs, conjugating A's basis for the transpose and reversing its Y sign. Count all other outputs with weight zero, retaining all trials in the normalization. Calibrate correlated readout errors, loss flags and the local phase frames. Repeat with the mode interrupted, path phases randomized and direct interaction independently bounded. A negative score alone detects entanglement. Its attribution to this channel depends on those controls, initial independence and exclusion of any additional shared channel. Engineering the displacements without leaking which-path information into electron energy sidebands is an outstanding experimental requirement.

[The check](channel.py) tests the expansion with thermal, displaced squeezed and number states, including anisotropic and singular channels. A second calculation forms the full path density by Fock-space beam-splitter evolution and traces out two modes for the vacuum-loss case. [Output](../channel_output.txt) is numerical evidence for the algebra. The theorem uses the expansion above.

## Prior work

- [A. S. Holevo, Entanglement-breaking channels in infinite dimensions](https://arxiv.org/abs/0802.0235) gives the general Gaussian measure-and-prepare criterion.
- [H. Häseler and N. Lütkenhaus, Quantum benchmarks for the storage or transmission of quantum light from minimal resources](https://arxiv.org/abs/0910.1458) treats the benchmark using three coherent states and homodyne detection.
- [PC-1960](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1960) seeks an experimental certification. This theoretical result leaves the laboratory question open.
