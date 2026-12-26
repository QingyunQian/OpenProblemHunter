# The half-turn, static resonances and the two boundaries of dS₃

**Result.** There is an analytic mode dictionary for the common free scalar sector. It identifies the two *folded state spaces*, their mode algebras, the bilinear dual and the Euclidean state. I give an explicit reconstruction check all the way to the Bunch–Davies two-point function and the ordered boundary kernels. There is also a no-go result. Actual past and future extrapolate fields cannot be operators on separate commuting factors under an algebra isomorphism. The distinction is important even at points on the two equators.

Use the global case $`L=\lambda=1`$, with $`L`$ restored in the mass by

```math
\delta=1+i\mu,\qquad \mu^2=m_{\rm bulk}^2 L^2-1,\qquad
\check\delta=2-\delta,\qquad
q=e^{-i\pi\delta},\qquad Q=q^2 .
```

Assume nonintegral weights, initially $`0<\Re\delta<2`$. I give the mode condition for the conical case at the end. All normalization factors below refer to a canonically normalized bulk scalar in unit radius. The input on the CFT side is the free, generalized-free-field module of the scalar, including its global descendants and their symmetric products. This is the scalar content in the prescription of [Cotler–Strominger, Sections 4–5](https://arxiv.org/pdf/2302.00632) continued to boundary dimension two. An unspecified interacting gravity CFT is not determined by a one-particle mass.

## 1. The map on two circles

For positive real part of the cylinder separation $`u`$ one has

```math
[2(\cosh u-\cos\theta)]^{-\delta}
=\sum_{a,b\ge0} b_{ab}^2\,e^{-E u+i m\theta},
\quad b_{ab}^2=\frac{(\delta)_a(\delta)_b}{a!b!},
\quad m=a-b,\quad E=\delta+a+b .
\tag{1}
```

This follows by two binomial expansions. It fixes the normalization of the two translation descendants at levels $`a,b`$, with the Taylor factorials included. In particular a massive primary on its own is insufficient. Write

```math
i=(m,p),\quad n=|m|,\quad p=\min(a,b),\quad
\bar i=(-m,p),\quad E_i=\delta+n+2p .
```

Map a normalized occupation basis for the first circle to the corresponding occupations of the north modes $`i`$ and one for the second to the south modes $`\bar i`$. Reversing the angular coordinate accounts for the bar. In a dual basis the maps of the raising and lowering operators are

```math
(c_{1i}^{\sharp},c_{1i})\longmapsto(P_{Ni},F_{Ni}),\qquad
(c_{2i}^{\sharp},c_{2i})\longmapsto(P_{S\bar i},F_{S\bar i}),\qquad
[F_{Ai},P_{Bj}]=\delta_{AB}\delta_{ij},
\tag{2}
```

with other commutators zero. Equivalently map occupations $`k_i`$ to $`\prod_i P_i^{k_i}/\sqrt{k_i!}`$ on the right vacuum in each factor. It is killed by all $`F`$'s. The left vacuum is killed on the left by all $`P`$'s and pairs to one with the right vacuum. The symbol $`\sharp`$ means linear BPZ transpose, exchanging $`P,F`$ in this basis and reversing order. These are inverse maps of the algebraic modules and polynomial mode algebras. The radial functions and the normalizations identifying these modes as static resonances are derived below.

Now set $`q_i=e^{-i\pi E_i}=(-1)^nq`$. The half path integral of [Fujiki et al., (13)–(15)](https://arxiv.org/pdf/2608.01729) and its displayed dual become

```math
|K\rangle=\exp\!\left(\sum_i q_i P_{Ni}P_{S\bar i}\right)|0_F\rangle,\qquad
\langle\widetilde K|=\langle0_P|\exp\!\left(\sum_i q_i F_{Ni}F_{S\bar i}\right).
\tag{3}
```

A rotation by $`\pi`$ on the second circle can absorb $`(-1)^n`$, as in a convention using the primary phase only. Keeping the factor makes the antipodal angular dependence manifest. The common vacuum energy has been divided out.

For a finite set of modes and initially $`|q|<1`$, sum the geometric series in each occupation. In the normalized pairing one gets

```math
\begin{aligned}
\langle PF\rangle&=Q/(1-Q),& \langle FP\rangle&=1/(1-Q),\\
\langle P_{Ni}P_{S\bar i}\rangle
&=\langle F_{Ni}F_{S\bar i}\rangle=q_i/(1-Q),\\
\rho_N&\propto e^{-2\pi i D_N},&
D_A&=\sum_i E_i P_{Ai}F_{Ai}.
\end{aligned}\tag{4}
```

Unwritten pairings vanish except for index matching and exchange of commuting operators. One can also diagonalize (3) explicitly. The annihilator and its transpose in the north are

```math
a_i=(F_{Ni}-q_i P_{S\bar i})/\sqrt{1-Q},\qquad
a_i^\sharp=(P_{Ni}-q_i F_{S\bar i})/\sqrt{1-Q}.
\tag{5}
```

Exchange the patches for the second set. They obey the same canonical relations, annihilate the corresponding sides of (3), and give vacuum Wick contractions. Thus the map extends to every finite polynomial by meromorphic continuation of the normalized moments. With $`H_A=iD_A`$, the commutator evolution $`e^{iH_A T}(\cdot)e^{-iH_A T}`$ gives $`e^{-E_iT}`$ on $`P_{Ai}`$ and $`e^{E_i T}`$ on $`F_{Ai}`$. This proves $`D_A=-iH_A`$ with the convention used in the question. Each patch uses its own future direction. The relative boost uses opposite signs in the two patches.

Here and below the word “trace” for resonances needs this continuation. For a light scalar $`|q|=1`$, and for positive real $`\mu`$ on the stated heavy branch $`|q|=e^{\pi\mu}>1`$. Even a single oscillator's geometric series then fails to converge absolutely. We have constructed neither an ordinary trace-class operator in that basis nor a unitary change of a positive-energy eigenbasis. The physical meaning of the thermal statement is checked on fields in Section 3.

## 2. Which modes these are

Use the north embedding

```math
X=(\alpha\sinh T,-\alpha\cosh T,r\cos\varphi,r\sin\varphi),\qquad
\alpha=\sqrt{1-r^2},\qquad 0\le r<1 .
```

Reverse the sign of $`X^1`$ for the south. A mode with time dependence $`e^{-E T}`$ and angular dependence $`e^{im\varphi}`$ obeys

```math
(1-r^2)R''+(1/r-3r)R'
-\left(\frac{E^2}{1-r^2}+\frac{n^2}{r^2}+\delta(2-\delta)\right)R=0.
```

Choose the regular origin and outgoing future horizon. Inserting $`r^n\alpha^{-E} f(r^2)`$ gives the hypergeometric equation with upper parameters $`(n+\delta-E)/2,(n+2-\delta-E)/2`$ and lower parameter $`n+1`$. The unwanted horizon branch vanishes when an upper parameter is a nonpositive integer. For the $`\delta`$ family this gives exactly the $`E_i`$ in (1), with

```math
R_i(r)=r^n\alpha^{-E_i}{}_2F_1(-p,1-\delta-p;n+1;r^2).
\tag{6}
```

The other family is obtained with $`\check\delta`$. The time reverse of (6) is used for the growing modes. We will see how the second weight reappears without counting two independent primaries.

Define

```math
A_{np}=(-1)^n\frac{(p+1)_n(\delta+p)_n}{(n!)^2},\qquad
d_i^2=\frac{i_{\rm c}}{2\pi} A_{np},
```

where $`i_{\rm c}=\sqrt{-1}`$ distinguishes the imaginary unit from a mode index. Choose identical roots for $`m,-m`$. The static field prescription is

```math
\Phi_A=\sum_i d_i R_i(r)\left(
 e^{-E_i T+im\varphi}P_{Ai}+e^{E_i T-im\varphi} F_{Ai}
 \right).
\tag{7}
```

Equation (7) is a prescription for analytic contractions. The two sums require opposite convergence domains. Their boundary values will be specified explicitly.

## 3. Reconstruction in the two patches

Put $`t=T-T'`$, $`\theta=\varphi-\varphi'`$, and let $`Z=X\cdot X'=\alpha\alpha'\cosh t+rr'\cos\theta`$ in the same patch. Define

```math
D=\operatorname{arcosh} Z,\qquad
K_h(D)=\frac{e^{-hD}}{1-e^{-2D}}.
```

For real $`t`$ sufficiently large and positive, $`D>0`$ and

```math
K_\delta(D)=\sum_i A_{np}e^{-E_i t+im\theta}R_i(r)R_i(r').
\tag{8}
```


Here is a derivation including the residues. The left side satisfies $`(1-Z^2)K''-3ZK'-\delta(2-\delta)K=0`$ in $`Z`$, so it solves both Klein–Gordon equations. For $`z=e^{-t}`$ near zero, $`z^{-\delta} K_\delta`$ is analytic, since $`e^{-D}=1/(Z+\sqrt{Z^2-1})`$ is $`z`$ times a unit. Its order-$`k`$ coefficient is a polynomial of degree at most $`k`$ in $`\cos\theta`$ of parity $`k`$. This follows by expanding $`zZ=\alpha\alpha'(1+z^2)/2+zrr'\cos\theta`$ and the square root. Thus $`k=n+2p`$. For each $`k,m`$, regularity in both radii fixes the solution up to a number by (6), including the exclusion of the log solution at $`n=0`$. The leading $`(rr')^n e^{im\theta}`$ coefficient is $`\partial_Z^n K_\delta(\cosh t)/(2^n n!)`$, writing the kernel as a function of $`Z`$. Since $`\partial_Z=-2z^2(1-z^2)^{-1}\partial_z`$, the coefficients satisfy

```math
A_{0p}=1,\qquad A_{np}=-\frac1n\sum_{j=0}^p(\delta+n-1+2j)A_{n-1,j}.
```

Substitution, or differencing in $`p`$, gives the displayed $`A_{np}`$. This proves (8), locally uniformly for large enough $`t`$ on compact subpatches. One can shrink the $`z`$ disk to allow the polynomially many angular terms at each order.

For the $`PF`$ contraction start in (8). For $`FP`$ start at large **negative** $`t`$, with $`-t`$ in (8). Continue both into $`-\pi<\Im t<0`$. There is no branch point $`Z=\pm1`$ inside the strip. Indeed a real $`Z`$ there requires $`\Re t=0`$, when $`-1<Z<1`$. At $`\Re t=0`$ the first inverse hyperbolic cosine is $`-i\arccos Z`$ and the second is $`+i\arccos Z`$. The two branches are therefore $`D,-D`$ throughout. In particular

```math
K_\delta(-D)=-K_{\check\delta}(D).
\tag{9}
```

This is the step that supplies the shadow. Replacing both series by a principal value at positive real $`Z>1`$ before continuing would lose it.

It follows from (4), (7) and (9) that

```math
G_{NN}=\frac{i}{2\pi(1-Q)}\left[QK_\delta(D)-K_{\check\delta}(D)\right]
=\frac{\sinh(\mu(\pi-\gamma))}{4\pi\sinh(\pi\mu)\sin\gamma},
\qquad \gamma=iD .
\tag{10}
```

The boundary value is from $`t-i0`$. In the opposite patches,
$`Z=-\alpha\alpha'\cosh(T+T')+rr'\cos\theta`$. The factor $`(-1)^n`$ changes $`\theta`$ to $`\theta+\pi`$, so (8) uses $`D'=\operatorname{arcosh}(-Z)`$ and time sum $`T+T'`$. Thus

```math
G_{NS}=\frac{iq}{2\pi(1-Q)}
\left[K_\delta(D')-K_{\check\delta}(D')\right].
\tag{11}
```

This equals the same invariant function in (10) at $`\gamma=\pi-iD'`$. The branch at $`D'=0`$ is removable in the combination. Both identities follow by writing $`K_\delta(D)=e^{-i\mu D}/(2\sinh D)`$.

This is precisely the regular Euclidean Green function with the $`1/(4\pi\gamma)`$ short-distance singularity, continued to de Sitter. Compare [Fujiki et al. (25)–(28)](https://arxiv.org/pdf/2608.01729) with their field normalization. It gives the physical commutator by the difference of the two boundary values. Continuing through the lower thermal strip exchanges the order at $`t-2\pi i`$. For example for large positive real $`t`$, $`D\mapsto D-2\pi i`$ gives the expression with $`D\mapsto-D`$ in (10), and hence the identity holds by continuation. This is static KMS at inverse temperature $`2\pi`$. The opposite-patch contraction is the half-turn value with the opposite patch time orientation. Wick expansion now reconstructs the whole free state. This is a statement of completeness **for the analytically summed kernels**, without any assertion that quasinormal modes form an orthogonal Hilbert basis. For related quasinormal reconstructions see [Jafferis et al.](https://arxiv.org/abs/1305.5523).

## 4. Which boundary operators the map gives

There is a direct check of the descendant identification, beyond agreement of character spectra. In the exterior coordinates (1)–(6) of Fujiki et al. use

```math
r=\cosh|\eta|,\quad \alpha=-i\sinh|\eta|,\qquad
T=-\chi\pm i\pi/2
```

in the north embedding for future/past respectively. The leading coefficient of the polynomial in (6) gives

```math
R_i\sim e^{i\pi E_i/2} r^{-\delta} C_{np},\qquad
C_{np}=\frac{(\delta)_p}{(n+1)_p},\qquad
A_{np}C_{np}^2=(-1)^n b_{ab}^2 .
\tag{12}
```

Thus a north decaying residue extrapolated to the future acquires $`C_{np}e^{E_i\chi}`$ after stripping $`r^{-\delta}`$, whereas the growing one acquires $`C_{np}e^{i\pi E_i-E_i\chi}`$. At the past end these phases interchange. For instance in the ordered $`PF`$ kernel changing the second end from future to past multiplies a residue by $`q_i`$. Its alternating part supplies the angular antipode and its constant part supplies $`q`$. Equation (12) concerns the residues. To take the boundary limit of a full distribution first use (10). Exchanging the limit with both infinite sums in (7) would incorrectly assign both series to the same weight.

In global coordinates let $`B_+`$ and $`C_+`$ be the coefficients of $`e^{-\delta t_{\rm gl}}`$ at the future and $`e^{\delta t_{\rm gl}}`$ at the past. Minus subscripts will denote $`\check\delta`$. For separated points, set $`s_\pm=(1\pm\Omega\cdot\Omega')/2`$ and $`B=i/(4\pi\sinh\pi\mu)`$. Expanding (10) gives

```math
\langle B_+B_+\rangle=\langle C_+C_+\rangle=B\,s_-^{-\delta},
\quad
\langle B_+ C_+\rangle=Bq\,s_+^{-\delta},\quad
\langle C_+ B_+\rangle=Bq^{-1}s_+^{-\delta}.
\tag{13}
```

For example at large opposite times $`\gamma\sim i\log(e^{2|t_{\rm gl}|}s_+)`$ in the first mixed ordering, while on the same end $`\gamma\sim\pi+i\log(e^{2|t_{\rm gl}|}s_-)`$. The shadow terms follow by $`\mu\mapsto-\mu`$. Multiplying the fields by a common factor whose square is $`e^{i\pi\delta}/B`$ gives exactly (30), (31) of Fujiki et al. at the two equators for their displayed order.

Here is a convenient realization of the **ordered $`\delta`$ kernels** on the doubled state. It keeps the phases of the static modes in mixed contractions. Put $`s=\sqrt{1-Q}`$ and use (5) to write

```math
\mathcal B(u,\varphi)=\frac{2^\delta}{s}
\sum_i d_i C_{np}\left[
q_i e^{-E_i u-im\varphi}a_i+e^{E_i u+im\varphi}a_i^\sharp
\right].
\tag{14}
```

Use $`u=0,-i\pi`$ for the two ends and start at positive real separation of the first operator from the second. Since $`q_i(d_i C_{np})^2/s^2=B b_{ab}^2`$, contractions give (1) times $`4^\delta B`$. A separation $`+i\pi`$ or $`-i\pi`$ gives $`q`$ or $`q^{-1}`$ and the angle shift, precisely (13). At equal $`u`$ the kernel is $`4^\delta B[2(1-\cos\theta)]^{-\delta}`$. These formulas concern the separated kernels or their ordered limits. They do not require a literal restriction of contact distributions to a submanifold. The continuation over the open half-circle gives the sine kernel (23) with its specified ordering. No periodic identification of different Wightman sheets is assumed.

For a check with a bulk leg use

```math
\langle\mathcal B(0,\varphi)\Phi_N(T,r,\varphi')\rangle
=2^\delta B\sum_i\frac{b_{ab}^2}{C_{np}}e^{-E_i T-im\theta}R_i(r)
=B(\alpha\sinh T-r\cos\theta)^{-\delta}
```

initially at large positive $`T`$. The last identity follows by expanding the right side as in (8). More explicitly, write it as

```math
2^\delta B\,e^{-\delta T}
[\alpha(1-e^{-2T})-2r e^{-T}\cos\theta]^{-\delta}.
```

It solves the bulk equation, either directly or by extrapolating (10). The regular radial solution is unique. The leading $`r^n`$ coefficient of harmonic $`m`$ at level $`n+2p`$ after removing $`2^\delta B`$ is $`(\delta)_{n+p}/(n!\,p!)=b_{ab}^2/C_{np}`$, proving the identity. At $`r=0`$ this reduces to $`B(\sinh T)^{-\delta}`$. The phase in (14) matters for this normalization even though one could reciprocally rescale the two coefficients without affecting the purely boundary kernel.

This is a representation of ordered analytic kernels in one weight, not a claim that $`\mathcal B`$ is a real-field operator in the finite mode algebra. The physical extrapolate fields, their adjoints and contact terms are defined by taking the boundary coefficients of the **summed** Wightman distributions. The algebra isomorphism (2) concerns finite mode polynomials. There is no common ordinary domain of convergence of both terms in (7). One cannot commute the terms first and then apply the same analytic continuation to both orders. The physical field algebra is recovered by Wightman reconstruction after taking the prescribed boundary values separately.

This construction implements folding. In finite mode notation a half-cylinder amplitude is a matrix $`K_{ab}`$ made into a vector $`\sum K_{ab}|a\rangle|b\rangle`$. Acting with $`X\otimes Y`$ corresponds to $`XKY^{\mathsf t}`$. Inserting two ordered fields during the evolution uses an ordered product of matrices. In (14) the modes use **both** factors through (5). It is incorrect to infer from the two ket indices that extrapolation at the two different times gives a commuting pair.

## 5. Two conjugations and a no-go theorem

**Duality.** The linear transpose in (2) keeps the analytic parameters of the Boltzmann factor. This reads (15) of Fujiki et al. by its actual displayed coefficients. If one complex-conjugated $`\delta`$ while treating only $`\beta`$ as real, the product of the two primary half-weights would be $`e^{-i\pi(\delta+\delta^*)}=1`$ for the heavy scalar. It would not give (4).

Physical real-field conjugation is antilinear. For light real weights use the root choices above and

```math
P_{m,p}^\dagger=i(-1)^nP_{-m,p},\qquad
F_{m,p}^\dagger=i(-1)^nF_{-m,p}.
```

This makes (7) real since $`d_i/d_i^*=i(-1)^n`$ for $`0<\delta<2`$. For a heavy scalar use the conjugate presentation $`\delta^*=\check\delta`$ and choose $`d_{\check\delta,i}=i\,d_{\delta,i}^*`$. Then

```math
P_{\delta,m,p}^\dagger=iP_{\check\delta,-m,p},\qquad
F_{\delta,m,p}^\dagger=iF_{\check\delta,-m,p},
```

and the inverse convention with the same $`i`$ for the reverse operation. These rules preserve the CCR as an involutive anti-automorphism, including the order reversal. They relate two presentations of the real field, without adjoining an independent species. The conjugate of the right vacuum condition $`(F_N-q_iP_S)|K\rangle=0`$ is the appropriate left condition, since $`q_{\check\delta,i}=1/q_{\delta,i}^*`$ (with the same relation on the real branch). No positive mode norm is inferred. Analytically continue $`\mu`$ from imaginary to real off the poles. Starting with the other light weight amounts to using $`\mu\mapsto-\mu`$, which leaves (10) invariant. The double root $`\mu=0`$ requires a logarithmic basis and the singular oscillator formulas cannot be substituted there term by term.

**Obstruction to a spacetime-local identification.** There is a check independent of the resonance sum. In real spherical harmonics write $`\Phi=\operatorname{sech}t_{\rm gl}\sum Y_{\ell m} f_{\ell m}`$. Suppress the global subscript. Then

```math
f_\ell''+[\mu^2+\ell(\ell+1)\operatorname{sech}^2 t]f_\ell=0,\qquad
f^\pm_\ell=(\partial_t-\ell\tanh t)\cdots(\partial_t-\tanh t)e^{\mp i\mu t}.
```

The formula follows by intertwining adjacent equations, as in [Lagogiannis, Maloney and Wang](https://arxiv.org/abs/1106.2846). Letting $`t\to\pm\infty`$ in the factors gives

```math
B_+=\mathcal T C_-,\quad B_-=\mathcal T^{-1}C_+,\qquad
 \mathcal T_\ell=(-1)^\ell\frac{(\delta)_\ell}{(2-\delta)_\ell}.
\tag{15}
```

The normalization of the leading terms in $`\operatorname{sech}t`$ cancels. The coefficient of the opposite weight at the past is used because the sign of global time is reversed there. On the sphere the kernel is

```math
\mathcal T(\Omega,\Omega')=\frac{1-\delta}{4\pi}s_+^{-\delta}.
```

Indeed multiply $`y^{-\delta}`$ by $`(1-\delta)P_\ell(2y-1)`$ and integrate from zero to one. Rodrigues' formula and $`\ell`$ integrations by parts give (15), first in $`\Re\delta<1`$ and then by continuation.

With $`[\Phi,\cosh^2t\,\partial_t\Phi]=i\delta_{S^2}`$ at equal times, the asymptotic symplectic form gives $`[B_+,B_-]=[C_-,C_+]=(2/\mu)\delta_{S^2}`$. For example the future Wronskian of the two falloffs times $`\cosh^2t`$ tends to $`i\mu/2`$. Hence

```math
\boxed{[B_+(\Omega),C_+(\Omega')]=\frac2\mu\mathcal T(\Omega,\Omega')
=-\frac{i}{2\pi}s_+^{-\delta}.}\tag{16}
```

This is also the difference of the two orders in (13). The kernel is nonzero on open sets of non-antipodal pairs, including neighborhoods of two equatorial points. The assertion can be tested with smooth functions supported in such neighborhoods. In contrast $`X\otimes1`$ always commutes with $`1\otimes Y`$. No invertible algebra map, unitary or otherwise, can assign the actual two extrapolate algebras separately to the two factors. Analytic continuation in mass does not remove (16).

## 6. The conical parameter

For clarity about the alternative geometry in the question, assume the regular scalar extension at the tip and zero angular twist. In the static metric with lapse squared $`\lambda^2-r^2`$, set $`\tilde r=r/\lambda,\ \tilde T=\lambda T,\ \tilde\varphi=\lambda\varphi`$. The local radial equation is (6) with $`n=|m|/\lambda`$, while $`m`$ must be integral in the original angle. Therefore the static decay labels and half-turn factors are

```math
\mathcal E_{mp}=\lambda(\delta+2p)+|m|,\qquad
q_{mp}=\exp(-i\pi\mathcal E_{mp}/\lambda).
\tag{17}
```

This identifies the required boundary energies for a mode dictionary with the physical angular generator and static time. Using the unchanged global module and changing only $`\beta`$ fails for $`\lambda\ne1`$. Already the lowest energy in the $`m=0`$ tower differs, and the radial spacing is $`2\lambda`$ instead of $`2`$. An intertwiner of both generators cannot fix that mismatch. A purely local rescaling of a correlator must also respect the angular identification.

For $`\lambda=1/k`$ with $`k`$ a positive integer the matching untwisted module is explicit. Keep the covering one-particle modes with $`a-b=km`$, take their symmetric Fock space and use the rescaled generator $`D/k`$. Use the same restriction on the bulk side and multiply the mode functions by $`\sqrt k`$ for the reduced angular volume. The sum of the $`k`$ rotated covering two-point functions implements that projector times $`k`$ by finite Fourier summation. It is regular at the Euclidean horizon, has the original local singularity away from the fixed locus and implements (17) with precisely the half-turn (3). This projects individual scalar modes, not just total many-particle momentum. For other $`\lambda`$, (17) gives the required mode data and the obstruction for the unchanged module. Extra defect sectors or a microscopic CFT spectrum are not fixed by the two prescriptions.

The global dictionary (1)–(14) and the obstruction (16) address the common free-field problem. They separate the analytic thermofield pairing, for which an explicit map exists, from a spacetime-local tensor factorization, for which even the elementary scalar commutators disagree.

## Reproduction

[check.py](check.py) checks three masses using 65-digit arithmetic. It substitutes the radial waves in the equation, checks the residues and their boundary coefficients, sums (8) through level 21, compares both patch kernels with the Euclidean function, checks KMS and the transformed vacuum covariance, evaluates the mixed bulk-boundary kernel through level 23 at two radii, tests both ordered cylinder separations, and independently compares the global Darboux and Legendre multipliers. These finite evaluations test the signs and normalizations. The continuation and the algebraic obstruction are proved above.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
