# Complex Haar BosonSampling hardness by a single bunched spectator output

[PC-4810](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4810)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Yes under the all-occupation-vector multiplicative guarantee of PC-4810. For any fixed positive failure exponent and fixed computable quadratic mode scaling as in the question, the sampler would collapse PH. We use a highly collisional output, a small prescribed block and approximate counting. We do not obtain this conclusion for a promise limited to collision-free patterns.

## Argument

### Strategy

The two essential quantifiers are that even a very rare occupation must have small relative error and that the exceptional interferometers have exponentially small Haar measure in the **total** photon number. Compare [the real-ensemble reduction](https://arxiv.org/abs/2411.04566) and [Aaronson and Arkhipov](https://arxiv.org/abs/1011.3245) on linear optics and approximate counting. Our change of measure will cost $\exp(o(n))$. We do not require a conjecture about permanents of perturbed matrices.

### A small hard amplitude with a known gap

Given a circuit counting instance with h variables, count s, and proposed count j in $[0,2^h]$, compute the sign of a predicate on h+1 bits. On branch zero mark the original satisfying inputs, on branch one mark integers below $2^h-j$. Use a reversible computation with clean work bits and uncompute. Sandwich the sign by Hadamards on all h+1 bits. The all-zero amplitude is $(j-s)/2^h$. Use a polynomial-size exact circuit of one-qubit gates and controlled Z, via the usual exact decomposition of reversible gates (a doubly controlled flip uses controlled square roots of X, controlled flips and their inverses).

Here are details ensuring the optical amplitude gap. Use dual rails with one photon per logical bit. A one-qubit unitary mixes its rails. A postselected one-mode nonlinear sign uses the two-by-two contraction
$$
 \begin{pmatrix} a&b\\ b&d \end{pmatrix},
 \qquad a=1-\sqrt2,\quad d=1/8,\quad b^2=d(1-a).
$$
Its squared Frobenius norm is less than one. Complete to a unitary with two vacuum modes by the usual square-root dilation (for symmetric T use diagonal blocks T and $-T$ and off-diagonal blocks $\sqrt{I-T^2}$). Supply one photon in the second mode and require one there and vacuum in the extra modes on output. On j signal photons the diagonal amplitude is $da^j+j b^2a^{j-1}$, interpreting the second term as zero at j zero, by selecting the photon sent to the flag rail. This is $d,d,-d$ at zero, one and two. A balanced beam splitter on the two logical one-rails sends $|11\rangle$ to a superposition of $|20\rangle$ and $|02\rangle$. Apply a nonlinear sign to each rail and undo the splitter. This gives controlled Z times $d^2$ on the code. Use fresh flags and vacua, never touched later, so all conditions can be imposed at the final detection.

Consequently for k input photons in distinct modes and a specified collision-free k-output event on the small device, after relabeling the k-by-k block T from those input to those output modes has
$$
 {\rm per}(T)=d^{2g}(j-s)/2^h
$$
up to an immaterial phase, where g is the number of controlled Z gates. The amplitude is zero or at least $2^{-6g-h}$ in modulus. The entries are efficiently computable to polynomially many bits. The smaller device is used only to specify a target matrix.

### Planting and the spectator cancellation

Choose an integer t at least the circuit size, k, g, h and a sufficiently large constant, polynomial in the counting input size. Put $n=t^8$, $m=\lceil b_0 n^2\rceil$ for the fixed mode constant, $\sigma=n^{-3}$ and $\delta=2^{-t^3}$. The first n columns are occupied. Choose k distinct output rows R and one more row z. Prescribe the block in these $r=k+1$ rows and first k columns to be within $\delta$ per complex entry of
$$
 A_0=\begin{pmatrix}\sigma T\\0\end{pmatrix}.
$$
The other n-k occupied columns are spectators. Let $b_i=U_{zi}$. We use the event with one photon in every R row, $n-k$ photons at z and zero elsewhere.

For the moment assume $|b_i|\ge n^{-3}$ on spectator columns. Expanding the permanent by the columns assigned to R, the **normalized** transition amplitude equals
$$
 \sqrt{(n-k)!}\left(\prod_{i=k+1}^n b_i\right)
 \left[{\rm per}(U_{R,[k]})+
 \sum_{\substack{S\subset[n],\ |S|=k\\ S\ne[k]}}
 {\rm per}(U_{R,S})\frac{\prod_{i\in[k]\setminus S}b_i}
 {\prod_{i\in S\setminus[k]}b_i}\right].
$$
Indeed all permutations of the repeated rows contribute identically and the Fock normalization removes one square root factorial. Each wrong subset misses at least one planted column. Since all entries have modulus at most one, its contribution in brackets is at most $k!\delta n^3$ when $\delta n^3\le1$. The planted permanent differs from $\sigma^k{\rm per}(T)$ by at most $k!k\delta$ by telescoping. Thus total error in brackets is at most
$$
 k!(k+n^{k+3})\delta < D/100,\qquad D=\sigma^k2^{-6g-h},
$$
for sufficiently large t since the logarithmic costs apart from $\delta$ are $O(t\log t)$. The common spectator factor may be extremely small. We compare probabilities relative to its **actual** squared modulus $B=(n-k)!\prod_{i>k,\ i\le n}|b_i|^2$, not a typical value.

### A samplable change of law

Draw the r-by-k block A by independent uniform complex squares about the targets, of real and imaginary half-width $\delta/4$, allowing center computation errors below $\delta/8$. Complete to Haar conditional on A. We show that its likelihood relative to full complex Haar is at most $\exp(O(rkt^3))=\exp(o(n))$.

Reveal the first k columns successively under Haar. If previous top portions form matrix C, the projection from the remaining orthogonal complement of dimension $M=m-i+1$ to the selected r coordinates has row Gram $J=I-CC^*$. On the small boxes $J\ge I/2$. The conditional density of the next top vector x is
$$
 \frac{(M-1)!}{(M-r-1)!\pi^r\det J}
 (1-x^*J^{-1}x)^{M-r-1}
$$
on the indicated ellipsoid. This follows by projecting a uniform complex unit vector onto r coordinates (normalize independent complex Gaussians, whose squared moduli are exponential) then applying $J^{1/2}$. It depends on prior columns only through C, so the same formula holds knowing only their tops. Here $M\|x\|^2=o(1)$ uniformly by the choice of $\sigma$, hence the density is at least $1/(2\pi^r)$ for large t. Multiplying these bounds and comparing to the square densities proves the claim.

To complete the first k columns, use bottom block $W(I-A^*A)^{1/2}$ with W a uniform orthonormal k-frame in dimension m-r. Unitary invariance on the bottom rows gives precisely this conditional law. Complete the remaining columns by a uniform orthonormal basis in the complement. Conditional on the first k columns, the remaining z coordinates are uniformly distributed on a complex sphere of radius at least $1/2$. A single coordinate has probability at most $4m n^{-6}$ to have modulus below $n^{-3}$ by the same projection formula. The union cost over spectators is $O(n^{-3})$. This also proves that we have not paid an exponential price for controlling a long product of random entries.

### Decision and bit model

The sampler's exceptional probability under the tilted draw tends to zero for any stipulated fixed exponent. On a good draw, invoke Stockmeyer approximate counting on the randomized classical sampler's tapes for the one specified output at relative tolerance at most 1/10. Estimate that probability within factor two with high confidence, including the case zero. Compare with $BD^2/5$. In the equal case the true probability is at most $BD^2/10^4$, in the unequal case it is at least $BD^2(99/100)^2$. Even a factor-two approximation of the comparison threshold suffices. Drawing the interferometer and doing this test thus puts equality of a Boolean count to a given integer in BPP with an NP oracle. A nondeterministic machine with this test as an oracle can guess the exact count and compare it to any threshold. Hence exact counts are reconstructible at a fixed level of PH by binary search, using the relativized second-level containment of BPP. Toda's theorem gives the collapse.

As usual a polynomial-time algorithm receives polynomial-precision gate or matrix entries (or queries polynomially many leading bits), with the probability guarantee over the underlying Haar draw. No exact-real arithmetic oracle is necessary in the reduction. Generate W and the remaining frame by orthogonalizing Gaussian columns. The small positive square root can be computed by the binomial series since $\|A^*A\|<1/2$. At each Gram–Schmidt step the residual norm of a fresh Gaussian is above $2^{-n}$ except with exponentially small probability by projection onto any remaining unit direction. All entries have modulus below $2^n$ with overwhelming probability. With these cutoffs each step magnifies absolute errors by at most $2^{O(n+\log m)}$ by the triangle inequality for projections and normalization. Polynomially many extra bits cover all m steps. Truncated uniform bits and the polar Gaussian transform provide the same precision with negligible tail failure. Compute entries to the requested precision plus $O(n^2)$ guard bits. The chance of approaching any rounding boundary within this error is negligible by a union bound, since each Haar real coordinate has density $O(\sqrt m)$, and the change of law costs only $\exp(o(n))$. Thus one can couple even a discontinuous classical sampler's discrete input to the prescribed rounded description. On the spectator good event, inverse polynomial lower bounds on each modulus allow B to be calculated to constant relative error in polynomial time, with $O(n\log n)$ bits for the scale. This completes the argument for the all-pattern formulation.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
