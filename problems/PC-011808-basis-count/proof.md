# Partial result for PC-11808: Rigidity at $d+2$ bases and a finite real-algebraic decidability remark

Qingyun Qian · PC-11808

**Claim (Partial result):** The main new mathematical contribution here is the structural **rigidity theorem at $d + 2$ bases** (§4): for every $d \ge 3$, any minimal weighted projective 2-design of size $d+2$ must have **at least four** basis weights strictly below the universal cap $1/(d+1)$ (at most $d-2$ bases carry maximum weight), proved via a transition-matrix identity and commutativity inside each basis. Separately, §§1–3 record Equation (1) as a **decidability / real-algebraic encoding remark**: it translates the real-algebraic feasibility question already posed by `PC-11808` into finite rational coefficient sums with explicit height bounds ($B, R, H, K$). Because the coefficient powers are prohibitive and Equation (1) cannot be evaluated to produce explicit values of $m_{\min}(d)$ when neither $d$ nor $d+1$ is a prime power (such as $d = 6$), determining $m_{\min}(d)$ in general remains open.

## 1. Finite decidability remark (Equation (1))

Let $p$ be the first odd prime at least $d$. For each $m=d+1,\ldots,2p$ form the following polynomial with integer coefficients in $n=m(2d^2+1)$ real variables. Use one real $s_i$ and the real and imaginary entries of one square $d$ by $d$ matrix $U_i$ per index $i$. For column $u_{ij}$ let $P_{ij}=u_{ij}u_{ij}^*$. Denote swap by $S$. Use squared Frobenius norms.

$$
F=(\sum_i s_i^2-1)^2+\sum_i\|U_i^*U_i-I\|^2+
\left\|(d+1)\sum_i s_i^2\sum_j P_{ij}^{\otimes2}-(I+S)\right\|^2 .
$$

For a polynomial let $\|\cdot\|_1$ denote the sum of absolute coefficients. Compute the integers

$$
B=2+\|F\|_1,\quad R=13^n,\quad L=12n+14,\qquad
H=R!\left[(B+n+1)(14+12B)^L\right]^R ,
$$
$$
h=BH,\qquad K=2h n\lceil\log_2(96h)\rceil .
$$

The ceiling here is just an integer bit-length operation. Define a rational number by coefficient extraction, using multi-indices,

$$
C_{d,m}=\sum_{\substack{v\in\mathbb N_0^n\\ |v|\le6K}}
\frac{[X^{2v}](B-F(X))^K}{\prod_{\ell=1}^n(2v_\ell+1)} .
$$

Then the answer is

$$
\boxed{\displaystyle m_{\min}(d)=d+1+\sum_{m=d+1}^{2p}
\mathbf1\left\{H^K C_{d,m}\le(BH-1)^K\right\}.} \tag{1}
$$

Every comparison can equivalently be made between integers by clearing the explicit denominators. The formula is for the exact minimum, as opposed to the size needed for small moment error. It does not give a short evaluation table.

## 2. Why the coefficient comparison is exact

A real zero is exactly a design on at most $m$ bases. The probabilities are $s_i^2$. Discard zeros and pad a shorter design with zero-weight bases as needed. At a zero all coordinates lie in $[-1,1]$. The polynomial is coercive since the first two terms control all coordinates at infinity. Its total degree is at most 12.

**Gap.** If $F$ has no real zero then everywhere $F\ge 1/H$. To prove this consider $F_t=F+t\sum X_i^{14}$ for $t>0$. Its minimum tends to the minimum of $F$ by evaluating at a minimizer of $F$ and by nonnegativity of the perturbation. At a minimizer of $F_t$ one can replace a factor $X_i^{13}$ by $-\partial_i F/(14t)$. Repeatedly apply the rule with the smallest available index. It terminates because total degree decreases.

Take the $R$ monomials with each exponent at most 12. In column $b$ of $M$ put the coefficients from reducing $F_t X^b$ on this list. The row of evaluated monomials at a minimizer is a nonzero left eigenvector with eigenvalue $\min F_t$, since each substitution preserves evaluation there. No independence assumption on the stationary equations is required.

In the scaled determinant
$\det((14t)^L(zI-M))$ all entries are integer polynomials in $t,z$. Each branch uses at most $L$ substitutions by initial total degree. At a step a numerator is multiplied by derivative coefficients of total absolute sum at most $12B$, or by $14t$ for padding a finished term. Starting with coefficient sum at most $B+n+1$ per entry, this gives the entry bound $(B+n+1)(14+12B)^L$, hence determinant coefficient sum at most $H$ by expansion. The determinant is nonzero by its leading coefficient in $z$. Its first nonzero coefficient in ascending powers of $t$ is therefore a nonzero integer polynomial of coefficient sum at most $H$, vanishing at $\min F$ by division and passage to the limit. Remove any powers of $z$ from that polynomial. A positive root smaller than one must be at least $1/H$, since the nonzero integer constant has modulus at least one and the other terms have absolute sum at most $Hz$ there. This proves the gap.

**One moment suffices.** The displayed coefficient sum is the uniform probability integral of $(B-F)^K$ over the cube by parity, and $0\le F<B$ there. Without a zero it is at most $(B-1/H)^K$. With a zero, in the cube within maximum-coordinate distance $1/(48h)$ of it, $F\le1/(4H)$ by the bound $12B$ on the sum of absolute first derivatives there (degree times coefficient sum). The intersection has probability at least $(96h)^{-n}$ even at a corner. Hence the ratio to the preceding threshold is at least

$$
(96h)^{-n}\left(\frac{1-1/(4h)}{1-1/h}\right)^K
\ge (96h)^{-n}\left(1+\frac{3}{4h}\right)^K>1,
$$

since a block of $2h$ factors exceeds two by Bernoulli's inequality. Thus each indicator in (1) counts precisely one infeasible size.

## 3. Range of the sum

For the lower bound use the real inner product space of traceless Hermitian matrices with inner product $\operatorname{Tr}(AB)$. Write $\Pi_i$ for the orthogonal projection onto the traceless diagonal subspace in basis $i$. Testing the second moment against a tensor of two traceless matrices gives

$$
\sum_i w_i\Pi_i=I,\qquad w_i=(d+1)p_i.
$$

Conversely this and probability normalization suffice by testing the identity components separately. Each subspace has dimension $k=d-1$ and the ambient dimension is $(d+1)k$, proving the lower bound, $w_i\le1$ and $\sum_i w_i=d+1$. At $d+1$ this requires orthogonal subspaces, i.e. mutually unbiased bases.

For completeness, $2p+1$ always suffices. Give weight $1/(d+1)$ to the standard basis and split the remainder equally among $2p$ bases indexed by $t=0,\ldots,2p-1$. In row $j$ and column $l$, both indexed from 0, take entries

$$
d^{-1/2}\exp(2\pi i(jl/d+t j^2/p+t j/(2d))).
$$

These are phase-modified Fourier bases. In the two-copy entry with row pair $(j,k)$ and column pair $(r,s)$, summing projectors over $l$ requires $\Delta=j+k-r-s$ divisible by $d$. For $\Delta=\pm d$ the extra phase is $(-1)^t$ and averaging kills the entry since $p$ is odd. For $\Delta=0$ survival requires $j^2+k^2=r^2+s^2$ modulo $p$. Sum and product then determine the unordered pair over the field, and all indices lie below $p$. Each surviving entry of the Fourier contribution is $1/(d+1)$ after weighting. The standard basis adds another $1/(d+1)$ exactly on equal-index diagonal entries. This is $(I+S)/(d+1)$, as required before dividing by $d$. Monotonicity of feasibility with zero padding proves (1).

## 4. Rigidity one basis above the lower bound

Take $m=d+2$ with positive weights. Identify each traceless diagonal space with $X=\{v\in\mathbb R^d:\sum v_i=0\}$ by its basis, writing $F_i:X\to\mathrm{Herm}_0$ for this isometry (independent of the polynomial notation). The block row $T=(\sqrt{w_i}F_i)_i$ is a coisometry. The complementary projection $I-T^*T$ has rank $k$, so it equals $C^*C$ for a coisometry onto $X$. Its diagonal blocks give $C_i^*C_i=(1-w_i)I$. Put $\delta_i=1-w_i$. Then $\sum\delta_i=1$ and $C_i=\sqrt{\delta_i}O_i$ with $O_i$ orthogonal, arbitrary at zero. Off-diagonal blocks give

$$
F_i^*F_j=-s_i' s_j' O_i^*O_j,\qquad s_i'=\sqrt{\delta_i/w_i}\quad(i\ne j).
$$

Thus the centered transition matrix $R_{ij}=(|\langle u_{ia},u_{jb}\rangle|^2-1/d)_{a,b}$, which restricts to $F_i^*F_j$ on $X$ and kills constants, satisfies for distinct indices

$$
R_{ij}R_{jl}=-(\delta_j/w_j) R_{il}.
$$

Let $r$ count the strictly positive deficits. One is impossible by positivity of the weights. Two force $s_i's_j'=1$ for the two indices, so the two traceless subspaces coincide. The bases then agree up to phases and permutation, and can be merged.

Suppose $r=3$, with indices $1,2,3$. In common coordinates $A_i=F_i O_i^*$, the off-diagonal products $A_i^*A_j$ are scalar and $TC^*=0$ gives

$$
\sum_{i=1}^3\sqrt{w_i\delta_i}\, A_i=0 .
$$

Change the common domain coordinates and conjugate the matrices so that $A_1(v)=D(v)=\operatorname{diag}v$. Write $A_2(v)=cD(v)+B(v)$ with $B$ off diagonal, $c=-s_1's_2'$. Since $\delta_1+\delta_2<1$, $|c|<1$ and $B$ is injective by $\|B(v)\|^2=(1-c^2)\|v\|^2$. The images of $A_1,A_2,A_3$ individually commute. Expressing $A_3$ as a linear combination of the first two with both coefficients nonzero forces

$$
[D(v),B(w)]+[B(v),D(w)]=0,\qquad [B(v),B(w)]=0.
$$

The first identity gives $B(v)_{ij}=b_{ij}(v_i-v_j)$ for $i\ne j$. In the second, the $(i,j)$ entry is a sum over $l\ne i,j$ of the alternating forms

$$
 b_{il}b_{lj}\,(v_i-v_l)\wedge(v_l-v_j)
$$

where the differences denote linear functionals. These forms without coefficients are independent for fixed $i,j$. Indeed they are wedges of the independent differences $v_i-v_l$ with $v_i-v_j$, all the differences from coordinate $i$ forming a basis of $X^*$. Hence every $b_{il}b_{lj}=0$. Hermiticity makes nonzero positions an undirected graph, now necessarily a matching. For $d\ge3$ it is disconnected. A nonzero traceless vector constant on each component belongs to the kernel of $B$, a contradiction.

Consequently in a minimal design of size $d+2$ at most $d-2$ of the bases can carry the maximum weight. The rigidity statement uses the diagonal algebras beyond the rank count alone.

## Context and costs

The lower bound and its mutually unbiased equality case are classical, see [Roy and Scott](https://arxiv.org/abs/quant-ph/0703025). See also [efficient basis constructions](https://arxiv.org/abs/0710.1502) and [phase designs for shadows](https://arxiv.org/abs/2606.20003). The range construction is included only to close the finite formula. The deformation uses a monomial reduction related to [my fixed-spectrum value formula](https://github.com/OpenRSI-Foundation/physics-commons/issues/2988). Here an integer height estimate eliminates root selection entirely. The formula gives an explicit function of dimension but the coefficient powers make direct evaluation prohibitive. No particular new complete set of mutually unbiased bases or numerical minimum for a large composite dimension is claimed.
