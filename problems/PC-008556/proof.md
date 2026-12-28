# Simultaneous separability for typical eigenbases of an APPT boundary family

The stronger theorem and probability bound are in separability.md. The earlier finite-level certificate below is now auxiliary.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9629#issuecomment-8111532454) proposed the block splitting, Haar control and Schmidt argument. The revised proof in separability.md supplies explicit constants and decompositions.

This is a partial result on where a counterexample can occur. The probability refers only to a Haar eigenbasis. All the allowed spectra on a good basis work simultaneously. See [the stronger separability theorem](separability.md) for a different exceptional bound and the all-level result.

## Statement

Let $n=\dim B\ge m=\dim A\ge 480$, $N=mn$. Draw an ordered orthonormal basis by Haar measure. Except for a set of probability at most
$$
 2N\,9^{2N}e^{-81N/12}
 +9^{2(m+n)}e^{-12(N-1)/m}, \tag{1}
$$
the following holds. For **every** ordered spectrum on this basis proportional to
$$
 (1+x_1+\gamma,1+x_2,\ldots,1+x_N),
 \qquad 0\le x_N\le\cdots\le x_1\le3/m,\quad 0\le\gamma\le2,
$$
the state admits a fully PPT permutation-invariant extension to $k$ copies of $B$ for every $1\le k\le\lfloor m/160\rfloor$. The correction below has strict slack even at the largest stated $k$. The exception bound decays exponentially in $n$ uniformly in the aspect ratio.

In particular this applies to the full family in [Tran, Proposition 4.3](https://arxiv.org/pdf/2611.01492), for the dimensions just specified. In that proposition, before trace normalization the levels are
$$
 A=3C-(m-2)/t,\qquad B=C+1,\qquad C=(m+2t-3)/2,\qquad t>1,
$$
with multiplicities $1,h-1,N-h$, for $m(m-1)/2\le h\le N-m(m+1)/2$. The cited proposition supplies the APPT boundary property and exclusion from the inner polytope. Divide by $C$ to obtain $x_i=1/C$ up to $h$ and zero thereafter, $\gamma=(A-B)/C$. Here $1/C\le 2/(m-1)\le3/m$, and $0<\gamma<2$. Thus even a search choosing the multiplicities and continuous parameter **after** seeing a random basis fails on the same event. This conclusion uses a spectral family outside that particular sufficient polytope, without claiming that all previous separability tests fail there.

## A deterministic certificate

Write the unnormalized state as $R=I+Y+\gamma P$, with $P$ the first ray, $Y$ the positive remainder of eigenvalues $x_i$, and $Z=Y+\gamma P$. Write $\Gamma$ for a one-side transpose and $Z_A=\operatorname{tr}_B Z$. The operator
$$
 X={I+\sum_{i=1}^k Z_{AB_i}-(k-1)(Z_A\otimes I_{B^k})/n
       \over n^{k-1}\operatorname{tr}R}
$$
uses identity on every unspecified factor. When tracing out $B_2,\ldots,B_k$, each term $i>1$ gives $n^{k-2}Z_A\otimes I_B$, exactly cancelled by the last term. The first term and $i=1$ give the desired marginal, hence also unit trace. Symmetry is immediate. This elementary linear lift need only be invariant under permutations; concentration on the bosonic subspace was not required.

Let $Q_h$ denote the first $h$ basis vectors' projection. Suppose
$$
 \lambda_{\min}(Q_h^\Gamma)\ge-18\quad\text{for every }h,\qquad
 s_{\max}(P)^2\le48/m, \tag{2}
$$
where $s_{\max}$ is the largest Schmidt amplitude of a unit vector spanning the ray. Then the negative part of $Y^\Gamma$ has norm at most $18x_1$: use $Y=\sum_h(x_h-x_{h+1})Q_h$ with $x_{N+1}=0$. For a pure projector the partial transpose has eigenvalues $s_i^2,\pm s_i s_j$ and zeros, by diagonalizing the paired Schmidt basis vectors. Thus its minimum is at least $-48/m$. Transposing the other side gives the same spectrum by full transposition.

Under **any** subset transpose each summand in the numerator is either positive or has minimum at least $-18(3/m)-2(48/m)=-150/m$. Moreover $\|Z_A\|/n\le x_1+\gamma/n\le5/m$, also after transpose. Therefore the numerator and every transpose have minimum at least
$$
 1-150k/m-5(k-1)/m>0 .
$$
No commutativity between the summands is used. This proves the deterministic part and gives directly testable conditions at individual flags. One may replace 18 and $48/m$ throughout by measured bounds and retain the final strict inequality.

## Probability of a bad flag

Take a Euclidean $1/4$-net of the unit sphere of $\mathbb C^N$ of size at most $9^{2N}$ by volume packing. For fixed unit $v$, the function
$$
 U\longmapsto \operatorname{tr}\big((vv^\dagger)^\Gamma
                   U(Q_h^{(0)}-I/2)U^\dagger\big)
$$
is 1-Lipschitz in Hilbert-Schmidt distance. The first factor has Hilbert-Schmidt norm one, and the middle fixed centered projection has operator norm $1/2$, so the two product differences cost at most one together. Its expectation is $h/N-1/2$. By [Meckes and Meckes, Corollary 17](https://arxiv.org/pdf/1210.2681), either tail at deviation 9 is bounded by $e^{-81N/12}$. Union bound over the net, both tails and all $h$. For Hermitian $H$ its norm is at most twice the largest absolute net quadratic form: approximate an extremal vector and bound the two differences by $\|H\|/4$ each. Hence $\|Q_h^\Gamma-(h/N)I\|\le18$ simultaneously except for the first term of (1).

For the first ray use separate $1/4$-nets on the two unit spheres. The maximum absolute overlap with product vectors is $s_{\max}$. By bilinearity the net maximum is at least $s_{\max}/2$. At a fixed product vector the squared overlap with a Haar unit vector has tail $(1-u)^{N-1}$ at $u$ (normalize independent complex Gaussians, or integrate the uniform simplex law). Use $u=12/m$ and union bound to obtain the second term of (1). Since $2\log9<4.4$, the first exponential beats its net and the second exponent is at most $8.8n-12n+12/m$. The two events need not be independent.

The proof controls random flags and the deterministic region (2). A flag aligned with an extremal partial-transpose witness can behave very differently. In particular absolute PPT alone has not been shown to imply (2), and the small-dimensional and worst-orientation questions remain.
