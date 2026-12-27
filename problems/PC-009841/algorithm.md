# Constructing samples at fixed accuracy

All references to degrees, $C$ and $\nu$ are as in the [proof](proof.md). Draw the total from the negative binomial pair law. We can truncate beyond $Bm$ photons and replace out-of-window outcomes by any fixed mask. The error is at most the discarded probability. It can be made smaller than any given fixed budget for large $m$. For a finite set of small sizes one may enlarge the cutoff and use direct finite enumeration. It suffices here to give an asymptotic algorithm.

## Computing the signed approximation

At total $n$ use the factorial monomials $\phi_\beta(x)=\prod_i\binom{x_i}{\beta_i}$ with $\beta_m=0,\ |\beta|\le L$. They form a basis of polynomials of degree at most $L$ on the simplex for $n\ge L$. Eliminate $x_m$ by the total constraint and evaluate on the first $m-1$ coordinates of total at most $L$ to see a unit triangular submatrix. Compute their Gram matrix $G$ under $\nu$. Products of binomials reduce to binomials in the same coordinate by counting pairs of sets by union size. The sum for a single monomial is
$$
 \sum_{|x|=n}\phi_\beta(x)=[y^n]y^{|\beta|}(1-y)^{-m-|\beta|}.
$$
Compute $b_\beta=\mathbb E_{P_U}\phi_\beta$ under the ideal conditional number law as below. Then $G^{-1}b$ gives the coefficients of the orthogonal projection through degree $L$. For a proposed mask replace each basis function by its conditional mean under $\nu$. This mean is zero if the mask misses a required mode. Otherwise take the coefficient of $y^n$ in a product over clicked sites, using $y/(1-y)$ for degree zero and $y^e/(1-y)^{e+1}$ for positive degree $e$, dividing by $\binom{n-1}{h-1}$ for $h$ clicks. This evaluates $g=C\sum_{j\le L}\Pi_j f_U$. The computation never lists all masks.

## Low moments for the fixed sector

Let $A=U\,\mathrm{diag}(1_k,0)\,U^t$, taking the creation-operator convention for $U$. Put $W=\mathrm{diag}(w_i)$. Then
$$
 \mathbb E_{P_U}\prod_i w_i^{X_i}=
 \frac{[t^s]\det(I-tA^\dagger W A W)^{-1/2}}{(k/2)_s/s!}.
$$
Indeed the exponential of $\sqrt t\,a^\dagger A (a^\dagger)^t/2$ on vacuum has the desired unnormalized sector coefficients. Weighting amplitudes by $W^{1/2}$ on creation indices replaces $A$ by $\sqrt W A\sqrt W$. Diagonalize this symmetric matrix by unitary congruence for positive real $w_i$. Multiplying its single-mode squared norms gives the determinant. At $W=I$ the generating function is $(1-t)^{-k/2}$. Coefficient identities extend as polynomials in the weights.

Use $w_i=1+v_i$ at the at most $L$ involved sites and one elsewhere. Extract $v^\beta$ for the desired factorial moment. One explicit algorithm computes the exponential of
$$
 \tfrac12\sum_{a=1}^s\frac{t^a}{a}\operatorname{tr}[(A^\dagger W A W)^a]
$$
modulo $t^{s+1}$ and monomials of $v$-degree above $L$. This costs polynomial time at fixed $L$ for each of polynomially many moments.

## Turning the signed approximation into a sampler

For the exact parameters $\int g\,d\nu=1$ (identifying mask functions with pulled-back functions). Let $M$ bound $|g|$. A polynomial bound independent of the circuit exists. For example the reproducing diagonal of $H_j$ at $x$ is at most
$$
 \frac{D_n(m)}{D_{n-j}(m+2j)}
 \sum_{|\beta|=j}\phi_\beta(x)^2
$$
by the translation-kernel basis in the proof. The dimension ratio is at most polynomial for fixed $j$ by cancellation of factorials, and $\phi_\beta\le n^j$ for $n>0$. Sum over $j\le L$ and apply Cauchy–Schwarz to the reproducing kernel evaluated against a probability distribution. Conditional averaging cannot increase the supremum. Thus a valid explicit $M$ is one plus the sum of the bounds with $\sum\phi_\beta^2$ replaced by $D_j(m)n^{2j}$.

Propose a uniform weak composition by stars and bars and retain its mask with probability $g_+/M$, where $g_+=\max(g,0)$. The acceptance probability is at least $1/M$. Stop after $\lceil M\log(1/\eta)\rceil$ proposals and give an arbitrary fallback with probability at most $\eta$. If $p=Cf_U$, then
$$
 \tfrac12\|g_+/\!\int g_+-p\|_1\le\|g-p\|_1\le\|g-p\|_2.
$$
The first step uses $\|g_+-p\|_1\le\|g-p\|_1$ and the cost of normalization. The integral is with respect to the same uniform-composition mask law.

## Precision and Haar quantifiers

All finite-sector coefficient calculations can be carried out with rational complex input approximations to $U$. For fixed $L$ the Gram matrix has polynomial order and rational entries of polynomial bit length, so exact elimination has polynomial bit cost using determinants or fraction-free elimination. In the trace expansion, with a common power-of-two denominator for matrix entries, powers through $s$ have common denominator with polynomially many bits. Exponentiation of the series can use $s!$ and powers of $2s!$ to clear all additional denominators. Coefficient magnitude is bounded by counting matrix index paths and series products, at most $\exp(\mathrm{poly}(m))$ for bounded entries. These bounds permit direct polynomial-bit rational computation.

The rational interferometer need not be exactly unitary. In a retained sector, changing $U$ by operator norm $\xi$ changes the outgoing vector by at most $n\xi(1+\xi)^{n-1}$ by tensor telescoping. With the original normalization the corresponding change in the occupation law in $\ell_1$ is bounded by this quantity times $1+(1+\xi)^n$. The determinant formula still computes these unnormalized moments. The projection kernel bound above amplifies the change pointwise by at most $M$. Hence inverse-polynomial input error suffices for any fixed margin (choose the exponent after $L$). Use $2M$ in rejection, keeping the integral above $1/2$, and allow $4M\log(1/\eta)$ attempts rounded up. Negative-binomial probabilities are obtained by a scalar recurrence, with normalizer $(1-z)^{k/2}$, computable to polynomial bit accuracy. Sampling finite discrete choices and acceptance coins with a polynomial number of bits incurs arbitrarily small total error by allocating the rounding budget over the capped number of trials.

For fixed $\epsilon,\delta$ take the squared tail in the proof below $(\epsilon\delta/8)^2$ uniformly over retained sectors for all sufficiently large $m$. Such a constant degree exists by the exponential bound. The Haar **mean** of the TV error averaged over the sampled total is at most $\epsilon\delta/8$ from truncating degrees, by Cauchy–Schwarz. Make sector tails, timeout, input rounding and sampling errors together at most $\epsilon\delta/2$. Convexity of TV for the mixture and Markov's inequality then give failure probability below $\delta$. No simultaneous good event over all occupation patterns or photon numbers is needed.
