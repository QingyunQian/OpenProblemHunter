# PC-91581 · Conditional Pauli collision bounds for two checks that anticommute at every site

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must Pauli noise with one bit of collision entropy per physical qubit leave one bit per logical qubit after syndrome readout?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/)

**Partial result**

The exact $2^{-k}$ bound holds at all even lengths for the code with checks $P^{\otimes m}$ and $Q_1\otimes\cdots\otimes Q_m$, where each $Q_i$ is either Pauli axis transverse to $P$. It also holds for tensor products of such codes. The proof pairs the potentially positive reciprocal-syndrome Fourier coefficient with another one via an ordering inequality for even-subset sums.

The common-axis condition is on the physical code in the given noise axes. Arbitrary independent local changes of axes can change the iid channel. No conclusion for every stabilizer is claimed.

## Result

Take even $m\ge4$ and two checks
$$
 P^{\otimes m}, \qquad Q_1\otimes\cdots\otimes Q_m ,
 \qquad P\in\{X,Y,Z\},\quad Q_i\in\{X,Y,Z\}\setminus\{P\}.
$$
They commute globally and anticommute at every individual site. For all iid Pauli laws with $\sum p_e^2\le1/2$, I prove
$$
 \sum_{s:q_s>0}\frac{\sum_\ell P(s,\ell)^2}{q_s}\le 2^{-k},
 \qquad k=m-2. \tag{1}
$$
Here $P(s,\ell)$ is the error probability in stabilizer coset $\ell$ within syndrome $s$, and $q_s$ is the syndrome probability. The result includes products of any such blocks with free qubits since the syndrome and class distributions factorize and each free qubit contributes $\sum p_e^2$. The proof gives a test for other pairs of locally anticommuting checks. The common-axis hypothesis is used only at the last comparison.

This addresses a family in [1,3] outside the locally commuting setting. Its constant-axis stabilizer precludes a condition requiring many sites off every single axis for each nonzero check. We impose no spectral product inequalities of the type in [2].

## 1. The four syndrome weights

Identify Paulis modulo phase with the additive group $\mathbb F_2^2$ at each site. For now take any pair of checks anticommuting at every site. Write $g=1,2,3$ for the two checks and their product, and $g_i$ for the local Pauli. At each site these three are a permutation of the axes. Let $\chi_g(s)$ be the syndrome character giving $+1$ or $-1$ according as the error commutes or anticommutes with $g$. The trivial character is indexed by 0. Use unnormalized Fourier coefficients $\widehat f_g=\sum_s f_s\chi_g(s)$.

Let $\lambda_X,\lambda_Y,\lambda_Z$ be the one-site means of the corresponding commutation signs. By Parseval,
$$
 \sigma=\lambda_X^2+\lambda_Y^2+\lambda_Z^2=4\sum_e p_e^2-1\le1 .
$$
We can first take probabilities strictly positive and all attenuations nonzero. Translating every site by a fixed Pauli merely permutes error classes and syndromes, and flips the signs of two attenuations. Arrange that the three signs agree, possibly all negative. Set
$$
 x_{g,i}=|\lambda_{g_i}|,\qquad
 A_g=\prod_i x_{g,i},\qquad \delta=(1-\sigma)/2,\qquad h=1-\delta .
$$
The even length ensures that $\widehat q_g=A_g$ for $g\ne0$. In particular
$$
 q_s=\tfrac14(1+\chi_1(s)A_1+\chi_2(s)A_2+\chi_3(s)A_3).
$$

Set $r_s=2^{m-2}\sum_\ell P(s,\ell)^2$. We compare $r_s$ with $q_s^2$ before dividing by the actual $q_s$. Squaring the class masses counts ordered error pairs whose difference lies in the stabilizer. For one-site commutation character $\chi_u(e)$ put
$$
 B(u,v)=\sum_e\chi_u(e)p_e p_{e+v}.
$$
Consequently $\widehat r_g=2^{m-2}\sum_{v\in S}\prod_i B(g_i,v_i)$ where $S$ includes the identity check. For distinct nonzero labels $u,v,w$ the elementary transform gives
$$
 2B(0,0)=h,\qquad 2B(0,u)=\delta+\lambda_u^2,
$$
$$
 2B(u,0)=\lambda_u+\lambda_v\lambda_w,\quad
 2B(u,u)=\lambda_u-\lambda_v\lambda_w,\quad B(u,v)=0.
$$
Indeed expand $p_e=(1+\sum_{u\ne0}\lambda_u\chi_u(e))/4$ and use character orthogonality. The zero also follows by interchanging $e$ and $e+v$.

Write $\Delta_g=\widehat r_g-\widehat{q^2}_g$. At the trivial character this yields
$$
 4\Delta_0=h^m-1+
 \sum_{g=1}^3\left[\prod_i(\delta+x_{g,i}^2)-A_g^2\right]\le0. \tag{2}
$$
To see the sign, for any nonempty $I$ use $\sum_g\prod_{i\in I}x_{g,i}^2\le \sigma^{|I|}$ by expanding the product of column sums. The bracket sum is at most $h^m-\sigma^m+2\delta^m$ because the empty subset contributes three copies of $\delta^m$. Now $1+\sigma^m=(h+\delta)^m+(h-\delta)^m\ge2h^m+2\delta^m$.

For $g\ne0$, call the other two labels $v,w$. Only stabilizer differences $0,g$ survive. Both common signs of the attenuations yield the same sum of two products since $m$ is even. The empty subset and full subset in their expansion cancel $\widehat{q^2}_g=(A_g+A_vA_w)/2$. Thus
$$
 2\Delta_g=
 \sum_{\substack{I\subset[m]\\0<|I|<m,\ |I|\ {\rm even}}}
 \prod_{i\notin I} x_{g,i}\prod_{i\in I}x_{v,i}x_{w,i}\ge0. \tag{3}
$$

## 2. A sufficient ordering criterion

Put $b_g=\sum_s\chi_g(s)/q_s$. By Fourier inversion the excess of $2^k$ times the left side of (1) over one is
$$
 \sum_s(r_s-q_s^2)/q_s=\tfrac14\sum_{g=0}^3 b_g\Delta_g .
$$
Here $b_0>0$. For $g,v\ne0$ distinct, $b_g+b_v\le0$ since only the syndromes with $\chi_g=\chi_v$ contribute, and the all-positive one has largest mass. Moreover $A_g\le A_v$ implies $b_g\ge b_v$, by comparing the other two syndromes. Hence at most one of the three coefficients is positive, and if there is one it corresponds to a smallest $A_g$. The sum is nonpositive if for that $g$ there exists some $v\ne0,g$ with
$$
 \Delta_v\ge\Delta_g. \tag{4}
$$
Indeed pair those two terms using $b_v\le-b_g$ and apply (2)–(3) to the rest. This criterion is valid before assuming a common axis.

## 3. Ordering the even-subset sums

Put $\rho=|\lambda_X\lambda_Y\lambda_Z|$ and $u_{g,i}=\log(x_{g,i}/\sqrt\rho)$. Equation (3) becomes
$$
 2\Delta_g=\rho^{m/2}
 \sum_{I}\cosh\left(\sum_i\epsilon_i u_{g,i}\right),\qquad
 \epsilon_i=1-2\mathbf1_{\{i\in I\}},
 \tag{5}
$$
where $I$ has the same range as in (3). Indeed a subset and its complement have opposite exponents. The ordering of $A_g$ is the ordering of the row sums of $u$.

Now suppose the first row is constant. Denote its common value by $u_0$. The other rows contain complementary permutations of the two remaining values $v_-\le v_+$. If the constant row minimizes the row sum, its $\Delta$ is at most that of either remaining row. To check this, the means of those rows are at least $u_0$ and also at least $-u_0$, since $u_0+v_\pm$ equals minus the logarithm of the third absolute attenuation. For fixed $|I|=l$ the signed sum in (5) has mean $(m-2l)$ times the row mean. Apply Jensen to $\cosh$ and its monotonicity in absolute value.

If one of the other two rows minimizes the sum, call it row 2. This includes the possibility that all rows are individually constant. Write the two rows as
$$
 u_{2,i}=\mu-d\,\nu_i,\qquad u_{3,i}=\mu+d\,\nu_i,\qquad
 \mu=(v_++v_-)/2\ge0,\quad d=(v_+-v_-)/2\ge0 .
$$
Here $\mu$ equals minus half the logarithm of the absolute attenuation of the fixed axis. The signs $\nu_i$ can be chosen with $\sum_i\nu_i\ge0$ since row 2 has no larger sum than row 3. The difference of the row 3 and row 2 summands in (5) is
$$
 2\sinh((m-2l)\mu)\sinh\left(d\sum_i\epsilon_i\nu_i\right).
$$
For $l\le m/2$, its average is nonnegative by the lemma below. Larger $l$ follow by complementing $I$. Hence $\Delta_3\ge\Delta_2$, proving (4).

**Sign lemma.** For even $m$, suppose $\sum_i\nu_i\ge0$, and $\epsilon$ is a uniformly random sign vector of fixed sum $L=m-2l\ge0$. For $d\ge0$,
$$
 \mathbb E\sinh\left(d\sum_i\epsilon_i\nu_i\right)\ge0 .
$$
Pair each negative $\nu$ with a distinct positive $\nu$. All unpaired signs of $\nu$ are positive. Condition on the set of pairs on which the two $\epsilon$ signs differ. Their orientations are independent fair signs and their total contribution to the signed inner product is symmetric. The pairs on which $\epsilon$ agrees contribute zero to the inner product. Let $p$ be the number of these agreeing pairs and $r$ the number of unpaired indices. The sum $Y$ of the unpaired $\epsilon$ signs has conditional mass proportional to
$$
 \binom r{(r+Y)/2}\binom p{p/2+(L-Y)/4},
$$
with impossible indices giving zero. For $Y\ge0$ the first factor is unchanged at $-Y$. The second is at least as large as at $-Y$ since $|L-Y|\le |L+Y|$ and $Y$ is even, so the two indices differ by an integer. This proves the sign inequality for $Y$. Adding the independent symmetric contribution multiplies its expected hyperbolic sine by a positive expected hyperbolic cosine.

Finally, strictly positive laws with nonzero attenuations are dense among the allowed laws, by mixing with a generic interior law and avoiding finitely many zeros. Each ratio in (1) has continuous extension zero when $q_s=0$ since its numerator is bounded by $q_s^2$. This proves (1) including the boundary.

## 4. A case where a reciprocal coefficient is positive

Take $m=4$ and probabilities $(4,1,0,1)/6$ in order $I,X,Y,Z$. Their attenuations are $(2/3,1/3,2/3)$ and the squared probability sum is $1/2$. The product condition for the $Y$ axis fails because $1/3<4/9$. Use $Y^{\otimes4}$ as first check and, for example, $XZXZ$ as second. The three attenuation products in the order of the proof are $(1,16,16)/81$. The syndrome masses in character order $(+++),(+--),(-+-),(--+)$ are $(114,50,80,80)/324$. Thus
$$
 b_1=324(1/114+1/50-2/80)>0.
$$
Direct grouping by stabilizer coset gives the collision value $1283/5700$ in this example. This illustrates why a termwise sign test on the inverse syndrome probabilities would miss part of the family. The pairing in §2 applies. No reduction of all stabilizer codes to this family is known here.


## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752)

[1] Chen et al., [Quantum learning survives any memory loss short of total](https://arxiv.org/abs/2611.34474), for the conjecture motivating the problem.

[2] Trureturing, [Noise threshold for learning with quantum memory](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html), sections on independent and correlated Pauli errors and on one Pauli direction.

[3] [Problem proposal #15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752), [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852), [#16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) and [#17011](https://github.com/OpenRSI-Foundation/physics-commons/issues/17011), for earlier scope and comparison.

## Prior work on this problem

[Soga #15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) treats locally commuting checks. [Titov #16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) and [Qian #17011](https://github.com/OpenRSI-Foundation/physics-commons/issues/17011) obtain sufficient conditions and typical-code results. The spectral product inequalities in [2] treat a class of noise laws for general codes. Here every active site has two distinct check directions and all admissible iid noise laws are allowed. [Review #16461](https://github.com/OpenRSI-Foundation/physics-commons/issues/16461) discusses the syndrome denominator. Reference [2] uses the same exceptional attenuation triple up to permutation in a comparison example and supplies related Fourier methods. The new argument proves the bound for the specified two-check family.
