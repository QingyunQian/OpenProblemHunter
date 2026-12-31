# PC-91526 · Sharp minimum at stabilizer rank two and a quantitative unrestricted neighborhood

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the four-qubit spike state a global maximizer of order-two stabilizer Rényi entropy?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091526/)

**Partial result**

The proposed value is the exact minimum among states of stabilizer rank at most two, with equality precisely on the Clifford orbit of the spike and its conjugate. In any projective direction from a minimizing ray, at angle $\arctan t$ with $0\le t\le1/50$, the fourth moment increases by at least $t^2/[12(1+t^2)^4]$.

Any strict counterexample must have stabilizer rank at least three and squared fidelity below 2500/2501 with every minimizing spike in the indicated orbits. The global inequality on that remaining region is open.

## Reduction of two stabilizer rays

Use binary Pauli labels with the symplectic commutation pairing. The stabilizer labels of each ray form a maximal isotropic subspace of dimension four, with eigenvalue signs. A shared nonidentity label with agreeing signs confines the span to one Pauli eigenspace. After a Clifford change of basis a qubit factors off. Orthogonality of the Pauli basis on the remaining dimension eight and Cauchy give $F_4\ge 2(1+7^2/63)=32/9$. This also handles a single stabilizer ray. If the intersection has dimension at least two, the sign ratio there is a character and has a nonzero kernel.

Here is the normal form in the two remaining cases. Take a basis of the common labels, then complete it in each space. The two complements pair perfectly since each original subspace is its own symplectic orthogonal. Choose dual bases, then complete these hyperbolic pairs and the common labels to a symplectic frame by elementary symplectic elimination. This frame can be implemented directly. Use simultaneous eigenvectors of its four commuting Z generators, starting with one joint eigenvector and applying the four commuting dual X generators in all combinations. These give sixteen orthogonal basis vectors with precisely the standard Pauli actions, hence a Clifford. Pauli translations fix individual signs on the dual pairs and one sign for each common generator.

With one disagreeing common generator the two rays are therefore $|0000\rangle$ and $|1+++\rangle$. Let the squared moduli be $p,1-p$ and put $u=p(1-p)$. The identity and first Z contribute $1+(2p-1)^4$. The two sets of seven nonidentity tail stabilizers, each with I or Z on the first site, contribute $14(p^4+(1-p)^4)$. For each of the 64 tail Paulis the transition amplitude between the tail rays has modulus $1/\sqrt8$. First-site X and Y take twice the real and imaginary parts of the same transition times the product of coefficients up to conjugation. Their fourth powers sum to at least $u^2/8$. Thus
$$ F_4\ge 16-64u+52u^2\ge13/4,\qquad 0\le u\le1/4. $$

## Transverse stabilizers

With no common labels, write the state as $a|0^4\rangle+b|+^4\rangle$, with $|a|^2=s+d$, $|b|^2=s-d$. Normalization gives $\Re(\bar a b)/2=1-2s$. Put $W=s^2/4-(1-2s)^2$. For nonidentity pure X and pure Z labels the expectations are $1-s\mp d$. Of the remaining labels, 105 have nonzero binary shift and nonzero modulation with even dot product, giving expectation $1-2s$ up to sign. The 120 with odd dot product have squared expectation $W-d^2/4$. These formulas follow by applying $X^u Z^v$ with an extra factor $i$ for odd parity.

Consequently
$$
 F_4=f(s)+(405s^2-600s+240)d^2+\tfrac{75}{2}d^4,
 \quad f(s)=1+30(1-s)^4+105(1-2s)^4+120W^2 .
$$
The quadratic coefficient is at least $160/9$. The equal-amplitude family is the one studied by Ye. Its derivative is $30g(s)$, with $g=453s^3-708s^2+368s-64$. It has exactly one real zero $s_*$, in $(0.6225430,0.6225439)$, with $W>0$. This follows by a rational root count in the verifier, or from the discriminant and endpoint signs. The zero gives the global minimum, feasible at $d=0$, and $s_*=2/(4+c)$ by substitution. The two relative phases are complex conjugates. This proves the claimed classification.

## All projective directions

Write $v=\phi$ and take any complex unit $w\perp v$. Set $x_P=v^*Pv$, $p_P=2\Re(w^*Pv)$, $y_P=w^*Pw$. In the polynomial
$$
 B(t)=\sum_P(x_P+t p_P+t^2 y_P)^4-(1+t^2)^4 f(s_*)
$$
the constant vanishes. The linear term vanishes on the symmetric plane by the preceding minimization. On the complex space $U$ of vectors vanishing at zero and summing to zero it vanishes by averaging over invertible binary linear changes of basis. This group fixes $v$ and permutes the fifteen nonzero indices doubly transitively. The same averaging kills mixed quadratic terms between $U$ and the symmetric plane.

The coefficient of $t^2$ is
$$
 Q(w)=6\sum x_P^2 p_P^2+4\sum x_P^3 y_P-4 f(s_*)\|w\|^2
$$
where the last expression defines the homogeneous extension. On $U$, every block in real and imaginary coordinates of this invariant quadratic form acts by a scalar on the zero-sum subspace. Indeed its matrix on the fifteen letters has constant diagonal and constant off-diagonal. It suffices to evaluate on $h=(e_1-e_2)/\sqrt2$ and $ih$.

For clarity, in the following formulas $s=s_*$. In that real basis the matrix is
$$
 s^{-1}\begin{pmatrix}A&E\sqrt W\\E\sqrt W&C\end{pmatrix},
$$
$$
\begin{aligned}
22801 A&=-890304s^2+2051584s-827392,\\
22801 C&=2794176s^2-2692608s+643072,\\
151 E&=38976s^2-35328s+6144.
\end{aligned}
$$
The supplied loop computes these entries from the displayed $Q$ using $\sqrt{s}v_j=s/4+\mathbf1_{j=0}(2(1-2s)+2i\sqrt W)$ and reducing modulo $g$. Subtracting $29/10$ times the identity leaves a positive first minor and determinant. For these and the following sign checks, reduce numerator polynomials modulo $g$ and bound each monomial with the rational endpoints above, choosing the lower endpoint for positive coefficients.

In the symmetric plane use the local coordinates $s,d$ and split the relative phase $\theta$ evenly between the coefficients. From $\cos\theta=2(1-2s)/\sqrt{s^2-d^2}$ we get $|\dot\theta|=2|\dot s|/(s^2|\sin\theta|)$ at the solution. The synthesis Gram matrix has norm $5/4$, and projection onto the horizontal tangent cannot increase length. Thus
$$
\|w\|^2\le \tfrac54\left(\frac{\dot s^2+\dot d^2}{2s}+
 \frac{2\dot s^2}{s^3\sin^2\theta}\right)\le34\dot s^2+2\dot d^2
$$
using $\sin^2\theta>1/3$. But $Q(w)=f''(s)\dot s^2/2+(405s^2-600s+240)\dot d^2\ge150\dot s^2+16\dot d^2$. Thus $Q(w)\ge29/10$ on the entire unit tangent sphere.

Finally $\sum p_P^2=32$ by Pauli Parseval for $vw^*+wv^*$, and $p_I=0$, $\sum_{P\ne I}y_P^2=15$. Off the identity $|x_P|<19/50=X$, while $|p_P|\le2$, $|y_P|\le1$ and $f(s)<11/5$. In ascending orders 3 through 8 the coefficients of $B$ are bounded below by the negatives of
$$
 137,\ 170,\ 370,\ 40,\ 100,\ 3 .
$$
Indeed the cubic loss is at most $4X\cdot64+12X^2\cdot22$ since $\sum|p_P y_P|<22$. Dropping nonnegative terms, the next five losses are at most $12X\cdot32+6f$, $4\cdot64+12X\cdot22$, $4X\cdot16+4f$, $4\cdot22$ and $f$. Therefore $B(t)\ge t^2/12$ for $0\le t\le1/50$. Dividing by $(1+t^2)^4$ proves the quantitative claim. Clifford conjugation and complex conjugation preserve the fourth moment.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091526/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15290)

[Ye, spike-family calculation](https://github.com/LingyeNBird/multi-qubit-mub-nonexistence/blob/main/paper/main.tex) · [Ye, unrestricted bound and open gap](https://github.com/LingyeNBird/four-qubit-contextuality-magic/blob/main/paper/main.tex) · [E28](https://openquantumproblems.com/p/E28)
