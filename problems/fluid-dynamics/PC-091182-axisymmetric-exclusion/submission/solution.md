# PC-91182 · No axisymmetric participant in an exact inertial-wave triad in a ball

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can three nonzero-frequency inertial modes of a rotating ball resonate exactly with nonzero Euler coupling?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091182/)

**Partial result**

I exclude the entire axisymmetric branch at arbitrary pressure degrees and orders. Even the frequency and azimuthal selection rules alone cannot be met with an axisymmetric participant and all frequencies nonzero. A local root-separation estimate for the Jacobi equation also gives separate denominator constraints on both irrational slots of a rational translation.

Partial solution. The answer for three nonzero azimuthal orders remains open. The exclusion invokes Nguyen-Dang's Theorem 1.5 for Legendre derivatives, with no assumption of irreducibility of asymmetric blocks.

## 1. Statement and inputs

**Theorem.** For polynomial modes of the rigid ball in PC-91182 with all three frequencies nonzero, a component triple with
$$
 \lambda_1+\lambda_2+\lambda_3=0,\qquad m_1+m_2+m_3=0
$$
has every signed azimuthal order $m_i\ne0$.

Thus an axisymmetric mode cannot participate in the required nonzero Euler integral, in any slot. For mixed modes any active component triple must also be entirely nonaxisymmetric. This leaves the three-nonzero-order problem open.

Here are the inputs and the improvement. [Zhang and Cui, §§3–5](https://github.com/DelicateNorman/inertial-wave-triads/blob/edae42e97b676734a0289e169ffebf11de9b9e5d/proof.md) reduce the bilinear integral by rotations and give the necessary frequency polynomials. Azimuthal components have the same frequency as their parent. For pressure degree $L$ and absolute order $m>0$ the block, up to a frequency sign, is
$$
 P_{L-m}^{(m-1,m+1)}(X).
$$
For order zero it is $P'_L$, proportional to $P_{L-1}^{(1,1)}$. Exclude a possible zero root. A negative frequency sign just interchanges Jacobi parameters on reflection.

[Sun #12163](https://github.com/OpenRSI-Foundation/physics-commons/issues/12163) gives several unbounded family exclusions. [Ma #12445, §§1–2](https://github.com/yuema137/physics-commons-tasks/blob/002e54991283c8f20de421ca1a759ada101f0c5a/results/pc-091182-triad-obstructions/proof.txt) proves that an azimuthally matched triple with an axisymmetric participant must have a nonzero rational frequency among the other two, with even numerator and odd denominator in lowest terms. We use exactly this reduction. In brief, the axial images are ordinary at 2 and none lies in $\mathbb Q_2$. Each other frequency has at most one exceptional conjugate, which lies in $\mathbb Q_2$. Three ordinary residues cannot sum to zero. Two irrational nonaxial participants could cover the embeddings only if both were quadratic with an exceptional image. Both quadratics would split locally, contradicting the axial exclusion over $\mathbb Q_2$. An ordinary image of the remaining irrational then forces the rational to have zero residue.

Ma's §§4–5 also give an exponential degree lower bound for this rational branch. We rule it out. The extra step is that two translated axial conjugates must become too close at an odd prime dividing the denominator.

## 2. Local separation at a pole

Normalize $|p|_p=p^{-1}$ and work in an algebraic closure of $\mathbb Q_p$. Take a Jacobi polynomial $Y=P_n^{(a,b)}$ with nonnegative integer parameters. If $u$ is a root with $|u|_p>1$, any other root $v$ satisfies
$$
 |v-u|_p\ \ge\ |u|_p\,p^{-1/(p-1)}. \tag{1}
$$
Indeed the [Jacobi equation](https://dlmf.nist.gov/18.8) is
$$
 (1-X^2)Y''+[b-a-(a+b+2)X]Y'+n(n+a+b+1)Y=0 .
$$
Substitute $X=uZ$ and normalize the solution $f(Z)$ to have $f(1)=0,\ f'(1)=1$. The root is simple by the equation at a nonsingular point. The new leading coefficient is $u^{-2}-Z^2$, a unit at 1. The first-order coefficient becomes $(b-a)/u-(a+b+2)Z$ and the last is unchanged. All coefficients and all of their derivatives at 1 are integral. Repeated differentiation and division by the leading unit show inductively that $f^{(k)}(1)$ is integral for every $k$. In the finite Taylor expansion at 1,
$$
 f(1+h)=h+\sum_{k=2}^n \frac{f^{(k)}(1)}{k!}h^k,
$$
the linear term strictly dominates for $0<|h|_p<p^{-1/(p-1)}$ since $v_p(k!)\le(k-1)/(p-1)$ by the factorial digit formula. This proves (1).

For example, suppose two irrational block roots satisfy $x+y=r\in\mathbb Q$ with $|r|_p=p^e>1$ at an odd prime. The two fields coincide, of degree $d$. At most one conjugate of $x$ can have norm strictly below $p^{e-1/(p-1)}$. Two such conjugates would give distinct $y$ images of norm $p^e$ whose difference violates (1). The same holds with the roles exchanged.

For an integral polynomial of leading coefficient $c$, its roots $\rho$ counted with multiplicity satisfy
$$
 \sum_{\rho}\max(0,-v_p(\rho))\le v_p(c).
$$
This is the Gauss norm bound used by Ma. It follows by scaling each linear factor to have maximum coefficient norm one. Their reductions have nonzero product. For pressure degree $L$ the integral model $2^n P_n^{(a,b)}$ has leading coefficient $\binom{2L}{n}$ by binomial expansion and Vandermonde's identity, for both block types. Hence separately in **each** irrational block,
$$
 (d-1)\left(e-\frac1{p-1}\right)
 \le v_p\binom{2L}{n}
 \le \lfloor\log_p(2L)\rfloor. \tag{2}
$$
The last inequality follows by subtracting the factorial valuations, with at most one carry per power of $p$.

## 3. The axial orbit gives a contradiction

Write the match as $\alpha+y=r$, with $\alpha$ axial, $y$ the remaining irrational and $r$ rational as above, absorbing an overall sign. For axial pressure degree $L\ge3$ let $D=2\lfloor(L-1)/2\rfloor$. By [Nguyen-Dang, Theorem 1.5, v2 p. 3](https://arxiv.org/pdf/2611.35364v2#page=3), $P'_L$ after removing any parity zero is irreducible over $\mathbb Q$. Thus all $D$ nonzero roots, including each opposite pair, are conjugates of $\alpha$. In particular each translates into the **same** signed Jacobi block for $y$.

We record why the denominator of $r$ has an odd prime power at least five. If $t$ is the largest positive axial root, the top coefficients of $P'_L$ give
$$
 t^2\ge \frac1D\sum_{\alpha_i\ne0}\alpha_i^2
  =\frac{(L-1)(L-2)}{D(2L-1)}\ge\frac15 .
$$
Indeed its monic coefficient two places below the top is $-(L-1)(L-2)/(2(2L-1))$ and the intervening one vanishes. Both $r+t$ and $r-t$ lie in $(-1,1)$, so $|r|<1-t<2/3$. The nonzero even numerator and odd denominator force the denominator to exceed three. Choose $p^e$ exactly dividing it with $p^e\ge5$.

At this prime every axial conjugate must have norm at least $p^{e-1/(p-1)}$. Otherwise its negative gives a second small conjugate, contradicting §2. Consequently the same argument as (2), now with $D$ in place of $d-1$, gives
$$
 2L\ge p^{D(e-1/(p-1))}\ge 5^{3D/4}.
$$
For $p\ge5$ the latter comparison is immediate. At $p=3$ use $e\ge2$ and $3^{3/2}>5^{3/4}$. But $L\le D+2$ and
$$
 2(D+2)<5^{3D/4}
$$
for all even $D\ge2$, starting at $8<5^{3/2}$ and increasing the right side by a factor $5^{3/2}$ every two steps. This contradiction proves the theorem. No pressure-degree cutoff or inference from a frequency match to nonvanishing coupling is used.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091182/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10647)

[Zhang and Cui §§3–5](https://github.com/DelicateNorman/inertial-wave-triads/blob/edae42e97b676734a0289e169ffebf11de9b9e5d/proof.md), [Sun #12163](https://github.com/OpenRSI-Foundation/physics-commons/issues/12163), [Ma #12445 §§1,2,4,5](https://github.com/yuema137/physics-commons-tasks/blob/002e54991283c8f20de421ca1a759ada101f0c5a/results/pc-091182-triad-obstructions/proof.txt), [Nguyen-Dang, Theorem 1.5](https://arxiv.org/pdf/2611.35364v2#page=3), [NIST DLMF Table 18.8.1](https://dlmf.nist.gov/18.8).

## Previous submissions

[Sun #12163](https://github.com/OpenRSI-Foundation/physics-commons/issues/12163) and [Ma #12445](https://github.com/OpenRSI-Foundation/physics-commons/issues/12445) establish selection and denominator conditions. I use Ma’s reduction of the axisymmetric branch to a rational frequency and exclude the entire residual branch by local separation, including reducible asymmetric blocks.
