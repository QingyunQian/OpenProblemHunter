# Partial result: Two different weak spectral limits for the very same square shape

**Claim (`partial result`).** Shape alone fails even on exact squares with a fixed unit cell and no added edge terms: this gives a negative answer to the sequence-independence question of PC-2676, with limiting nonreal spectral mass $1/6$ on sides $3m$ and $1/3$ on sides $3m+2$ and extensive families of genuine scale-free eigenvectors in both sequences. The boundary-determinant section below does **not** solve the second part of PC-2676 as a standalone non-Bloch prescription from the hopping Hamiltonian and scaled shape alone: it reformulates the exact finite-sample characteristic polynomial and recovers the limiting measure only *conditionally*, assuming a sequence-independent limit already exists.

## A fixed Laurent symbol

Use right shift $T$ on the horizontal coordinate, $`T|x\rangle=|x+1\rangle`$, and a vertical shift $Y$. There are two active and six auxiliary orbitals per cell. Write $\tau=1/4$, $g=16$ and use the internal order $+,-$. Put

$$
M_l=\begin{pmatrix}0&g\\ \tau/g&0\end{pmatrix},\qquad
M_r=\begin{pmatrix}0&\tau\\1&0\end{pmatrix},
$$

$$
D=100I+\mathrm{diag}(T^3+\tau T^{*3},T^{*3}+\tau T^3)+M_l+M_r,
$$

$$
A=[I,\ T^2I,\ T^{*2}I],\quad
B=[D,\ -T^{*2}M_l,\ -T^2 M_r]^{\rm block\ column},
\qquad H=\begin{pmatrix}0&A\\B&0\end{pmatrix}+(Y+Y^*)I/10 .
$$

The notation for $B$ means stacking the three blocks without transposing their entries. Truncate the **displayed hopping matrices** to the rectangle. Multiplication is only performed afterwards. Thus this is a finite-range two-dimensional translation-invariant bulk model with ordinary open cuts.

Separate the vertical sine modes, giving real shifts $`\cos(k_y)/5`$. On a horizontal interval of length $L$, write $`P_l,P_r`$ for projection on the first two and last two sites. Since $`I-T^2T^{*2}=P_l`$ and $`I-T^{*2}T^2=P_r`$, the active product is exactly

$$
AB=100I+\mathrm{diag}(T^3+\tau T^{*3},T^{*3}+\tau T^3)+P_l M_l+P_r M_r.
$$

This explains why multiplying bulk symbols before cutting would lose the effect.

## Non-Bloch quantization

Separate residue classes of $x$ modulo three, using coordinates $1,\ldots,L$. In each residue the plus channel runs right and the minus channel runs left, with forward weight 1 and reverse weight $\tau$. At a covered right endpoint there is a forward turn from plus to minus of weight 1. At a covered left endpoint there is a turn from minus to plus of weight $g$. Each turn has reverse weight $\tau$ divided by its forward weight. Both turns occur exactly for residues in

$$
\{1,2\}\cap\{L-1,L\}\pmod 3 .
$$

There are $p=1,1,2$ such residues for $L=0,1,2\bmod3$ respectively.

Remove the shift 100 for the next calculation. With both turns, the component is a directed cycle and its weighted forward shift $U$ on $m$ vertices satisfies $U^m=gI$. The matrix is $U+\tau U^{-1}$, giving

$$
\beta^m=g,\qquad \nu=\beta+\tau/\beta .
$$

Here $`m=2L/3+O(1)`$. Starting just after the large turn the right eigenvector has amplitudes proportional to $\beta^{-j}$ for $`0\le j<m`$. Its amplitude length in arc steps is $m/\log g$. In physical scaled horizontal position $s$ the two active intensities sum, up to normalization and vanishing mesh errors, to $g^{-s}+g^{s-2}$. The edge contrast persists with a width proportional to $L$. This is neither a uniform standing wave nor an ordinary finite decay length.

With one or zero turns there are open paths. Diagonal similarity makes each path symmetric with hopping $\sqrt\tau$ by successive ratios equal to the forward weight divided by $\sqrt\tau$. Hence $`\nu=2\sqrt\tau\cos(j\pi/(m+1))`$ on each path of size $m$. All paths have diverging lengths. All active energies $100+\nu$ are nonzero. For each active vector $u$ lift to $`(u,Bu/E)`$ at $E=\pm\sqrt{100+\nu}$. The lifted vector has a uniformly positive fraction of its norm in the active channels by boundedness of $B$ and the lower bound on $`|E|`$. Its remaining components are finite translates with bounded coefficients. Thus the family has scale-free width also on the full lattice, and the active-channel intensity gives the stated measurable profile. The residual $4L$ zero eigenvalues per vertical mode before vertical shift follow from the rectangular block dimensions and invertibility of $AB$. They are semisimple since the auxiliary space splits as $\ker A\oplus\operatorname{im} B$.

## Counting and existence

Use independent uniform angles $`k_y\in[0,\pi]`$ and $`k\in[0,2\pi]`$. Take zero with probability $1/2$. Otherwise choose a fair sign times $\sqrt{100+\nu}$, with

$$
\nu=\begin{cases}
e^{ik}+\tau e^{-ik}&\text{with probability }p/3,\\
2\sqrt\tau\cos k&\text{otherwise}.
\end{cases}
$$

Finally add $`\cos(k_y)/5`$ in every case. These laws follow by Riemann sums and the residue densities. The cycle ellipse is nonreal almost everywhere, yielding mass $p/6$ off the real axis (i.e., $1/6$ for $L = 3m$ where $p = 1$, and $1/3$ for $L = 3m+2$ where $p = 2$, since half of the $8L$ eigenvalues per vertical mode are nonzero and a $p/3$ fraction of those lie on the directed cycles; at finite $L$, each even-length cycle of size $m$ contributes $m - 2$ nonreal roots lifted to $`2(m - 2)`$ nonreal eigenvalues out of $8L$, giving exact nonreal fractions $36/240 = 0.150$ at $L = 30$ and $80/256 = 0.3125$ at $`L = 32`$). This proves different weak limits directly, without using weak convergence to pass through a discontinuous indicator. It gives a prescription for all fixed rectangular aspects in this model, including exactly when a particular sequence converges (eventually constant $`p`$). Replacing step three and the two-site projectors by step one and one-site projectors, with the matching changes of exponents in $A,B$, makes the cycle fraction one independently of side arithmetic. The same quantization then gives a shape-independent example.

## Conditional finite-sample boundary determinant reformulation (when the shape limit is assumed to exist)

*Scope note:* This section rewrites the exact finite-sample characteristic polynomial via the matrix determinant lemma and takes a limit that is **assumed to exist**. It does not derive the limiting measure directly from the bulk hopping Hamiltonian and scaled shape alone, and therefore does not provide a standalone non-Bloch prescription for the second part of PC-2676.

For a bounded regular scaled shape use a canonical lattice digitization, e.g. integer cell centers in the dilated shape. Embed it with a hopping-range buffer in a rectangular torus. Cut links from the sample to the exterior and through excluded faces, leaving a decoupled exterior. Let $`H_P`$ be the periodic hopping matrix and $`H_{\rm cut}=H_P+UV^*`$ with $U,V$ supported at the cuts (new notation local to this paragraph). Compute the free Green function $`G=(z-H_P)^{-1}`$ by Fourier inversion of the bulk symbol. Then

$$
D_{\rm sample}(z)=
\frac{\det(z-H_P)\det(I-V^*GU)}{\det(z-H_{\rm ext})}.
$$

This is a polynomial after cancellation by the determinant lemma. To avoid the exterior determinant one may instead compute the sample trace of $`G+GU(I-V^*GU)^{-1}V^*G`$, exactly $`D'_{\rm sample}/D_{\rm sample}`$. The boundary matrix has surface rather than volume dimension. The Green sums can be evaluated on each strip by the complex roots of the Laurent characteristic polynomial in a propagation factor, or by the discrete Fourier sums directly. No equality of moduli of just two roots is assumed. Away from free poles, reconstruct a mode from $GUc$ for a boundary nullvector $c$ of $`I-V^*GU`$, restricting to the sample and discarding zero restrictions. At coincident poles one can instead take the kernel on the range of the sample resolvent contour projection, including the nilpotent restriction for defective eigenvalues. This prescription enforces all faces jointly.

With $n$ sample orbital count, take $`(2\pi n)^{-1}\Delta_z\log|D_{\rm sample}|`$ distributionally, or $`1/(\pi n)`$ times the distributional $`\partial_{\bar z}`$ of the trace. These are the exact algebraic counting measures. Equivalently take a local $L^1$ limit of normalized log potentials before the Laplacian whenever the measures converge weakly. Indeed spectra lie in a common disk by the hopping norm, and the translated logarithm is a continuous function of its center into local $L^1$ by truncation of the integrable singularity. Uniform approximation by a finite partition of unity on that disk proves the assertion. Therefore if the scaled shape determines a unique limit, this boundary procedure on the canonical digitization returns it. It is a limiting algorithm, not a universal finite-size convergence rate.

For localization, normalize the reconstructed right vectors and project their intensity onto distance from the specified face divided by sample length. Nontrivial boundary-biased limiting profiles of nonzero scaled width are the scale-free diagnostic. For a single complex exponential this retains $`L\log|\beta|`$ instead of setting $`|\beta|=1`$ prematurely, with step length accounted for as in the cycle calculation. A limit of counting measures alone need not fix eigenvector profiles or select bases in degenerate eigenspaces. The prescription computes them before taking limits. Without sequence independence, extra microscopic cut information can be indispensable as the two square sequences demonstrate.
