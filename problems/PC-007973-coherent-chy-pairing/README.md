# Cancellation of a marked single-trace EYM factor before CHY integration

## Revised result

Dividing out the two marked factors before integration recovers a product of flat-space reduced Pfaffians. This operation uses a prescribed EYM representative and is not a map on fixed-metric amplitudes. It does not establish a finite-strength or chiral plane-wave double copy.

### Precise input and algebra

Let $G$ be ordered gluon labels ($`n\ge2`$), $B$ background graviton labels ($`m`$), $N=n+m$. Assume as an input the single-trace formula

$$
I_\alpha=C_\alpha D_B\,{\rm Pf}'\Psi_{G\cup B},\quad
C_\alpha=\prod_i \sigma_{\alpha_i\alpha_{i+1}}^{-1},\qquad D_B={\rm Pf}\Psi_B .
$$

This is [CHY, eq. (15)](https://arxiv.org/abs/1409.8256). Its YMS/KLT motivation and finite checks are not used as an independent all-multiplicity proof. Work with momentum rows first, then polarization rows in the same order. Take the upper-right block $-C^t$, the three blocks $A,B,C$ off diagonal equal to $`k_i k_j,e_i e_j,e_i k_j`$ (dot products) divided by $`\sigma_{ij}`$, and $`C_{ii}=-\sum_{j\ne i} e_i\cdot k_j/\sigma_{ij}`$ over **all** labels. Other diagonals vanish. Use $`\mathrm{Pf}[[0,a],[-a,0]]=a`$ and reduced Pfaffian $`2(-1)^{i+j}\mathrm{Pf}(\Psi^{ij}_{ij})/\sigma_{ij}`$ for momentum deletions $`i<j`$, with labels starting at one. Relative to [eqs. (12)–(13)](https://arxiv.org/abs/1307.2199), the doubled entries of the EYM convention multiply the ordinary Pfaffian by $2^m$ and the minor by $2^{N-1}$. Strip these powers and use the same reduced prefactor in both copies, fixing overall coupling conventions accordingly.

A shift $`e_i\to e_i+c k_i`$ on a marked leg adds $c$ times the momentum row and column to its polarization row and column. The exceptional diagonal change is zero by the scattering equation. This congruence has determinant one, proving invariance of $`D_B`$. With the same marked polarization data,

$$
\frac{I_\alpha\widetilde I_\beta}{C_\alpha C_\beta D_B^2}
 = {\rm Pf}'\Psi\,{\rm Pf}'\widetilde\Psi
$$

by cancellation in the specified representative before inserting the CHY measure. At zeros use the cancelled expression, never numerical division. For $n=4,m=1$ take punctures $0,1,2,3,4$ and marked contractions $`e_5\cdot k_{1:4}=(1,-1,0,0)`$. Then $`D_B=1/4-1/3=-1/12`$, $`C_{1234}=-1/3`$, $`C_{1324}=1/12`$. The product of the two prefactors is $-1/5184$. This is a local factor check. Choosing the fifth momentum row proportional to $`(4,-6,2,0)`$ keeps its scattering equation zero. In a $`U(N_c)`$ color convention the central generator has vanishing structure constants, so it decouples in the interacting nonabelian color chain. This does not remove gravitational coupling to the Abelian stress tensor.

### On-shell check at one, two and three marked legs

The rational script uses complexified four-dimensional kinematics in a real split-signature slice. Label the particles from zero for this construction, take $z_j=j^2+2j$ and write $k_j=(1,z_j)^t u_j$ as rank-one matrices with the determinant quadratic form. The first $N-2$ row spinors are $(2+j^2,3-j-j^3)$. Solve $\sum u_j=\sum z_j u_j=0$ for the last two, a nonsingular two-by-two solve per component. This gives momentum conservation and the scattering equations because the undotted spinor determinant cancels the puncture difference and $\sum u_j=0$. The script checks every equation separately.

For each leg use either $(1,z_j)^t(1,7)$ or $(0,1)^t u_j$ as polarization. These unnormalized vectors are null and transverse. The first copy uses the first choice on legs 0 and 1, the second copy tests both the same choice and legs 0 and 2. All marked polarizations agree. The program evaluates the Pfaffians by exact signed matchings, constructs the two ordered integrands, divides by the marked factors and compares with the gravity product using *different* reduced minors. For example $m=2$ gives $D_B=-3263389/1254528$ and the identical-copy product $657958769599849/45321981788160000$. It also checks a gauge shift on a marked leg and verifies that the longitudinal substitution gives zero. These are tests of the flat rational identity only.

### Conditional interpretation of coherent coefficients

There are three additional hypotheses. None is implied by cancelling the marked factors.

1. Assume that after summing and amputating all de Donder metric trees and gauge-fixed Yang–Mills diagrams of the specified single trace, the result at **each multiplicity** agrees with the integral of the representative (15) of [CHY](https://arxiv.org/abs/1409.8256), in a common external-state normalization. This identification includes contact and probe-leg terms. We do not derive it from that paper's finite checks.
2. Assume the vacuum map (3.9) of [the coherent-state construction](https://arxiv.org/abs/2505.16852) with the same target theory and polarization map at every order. Assume that the incoming coherent expansion of that vacuum prescription agrees with the perturbative background calculation, with no extra homogeneous data. This is an additional identification, not a theorem about an arbitrary prescribed metric.
3. Assume the amputated Feynman boundary values and on-shell LSZ limits exist as continuous distributions on the specified incoming Schwartz packets with the required soft and collinear singularities excluded or regulated consistently. Assume the order-by-order smearing and cutoff limits agree with LSZ. In particular the outgoing conjugate coherent datum vanishes in the incoming-only specialization. We make no distributional assertion for general long-range tails.

For precision fix all-outgoing momentum conventions for the vacuum kernel, with positive energies in $d\Pi(k)=d^3k/((2\pi)^3 2k^0)$. Let $\Delta Q$ denote outgoing minus incoming hard momentum. Strip overall tree couplings and the common S-matrix phase before applying the algebraic cancellation. Our canonical tree normalization assigns $g^{n-2}(\kappa/2)^m$ to each $n$-gluon, $m$-graviton single-trace EYM kernel and $(\kappa/2)^{n+m-2}$ to its gravity target. In other conventions absorb leg and phase factors into the stripped kernels, with the same choice at every order. Thus the two EYM couplings are removed separately, not multiplied into the gravity coupling. Define $\mathcal G$ as the stripped gravity kernel including the usual amplitude phase in the chosen S-matrix convention, excluding the momentum delta. In the identical-helicity graviton sector its CHY integrand is the cancelled product. The projected incoming profile is

$$
 \beta_P(k)=\sum_{a,s}C^s_P\alpha_s^a(k),
 \qquad \beta'_P(k)=\sum_{a,s}C^s_P\alpha_s^{\prime a}(k)
$$

as in (3.12), with any fixed color projection included in the choice of profiles. Use the conjugated coefficients for outgoing waves. In the convention of (2.30)–(2.34), put

$$
 {\cal M}_{[m]}=(\kappa/2)^{n+m-2}
 \sum_{r=0}^m\frac{1}{r!(m-r)!}
 \sum_{P_1,\ldots,P_m}\int\prod_{j=1}^m d\Pi(k_j)
 \prod_{j\le r}\overline{\beta'_{P_j}(k_j)}
 \prod_{j>r}\beta_{P_j}(k_j)
 (2\pi)^4\delta^4(\Delta Q+\sum_{j\le r} k_j-\sum_{j>r} k_j)
 {\cal G}(\bar1,\ldots,\bar r,r+1,\ldots,m).
$$

A bar means $+k_j$ with conjugate polarization, an incoming entry means $-k_j$ with the incoming polarization. When $\beta'=0$ only $r=0$ survives. There is one factor $\beta_{P_j}$ per marked wave and the weight is $1/m!$ from the incoming exponential. For normalized coherent states multiply the sum of the relevant connected contributions by the single overlap

$$
 \exp\{-\|\beta'\|^2/2-\|\beta\|^2/2+\langle\beta',\beta\rangle\},
$$

where the scalar product uses the same on-shell measure and is antilinear in its first argument. This is the factor of (2.31)–(2.32). If one divides the matrix element by the coherent overlap this factor is absent. For a Taylor coefficient of the entire normalized matrix element the overlap must itself be expanded. The displayed grading counts explicit wave insertions before that expansion.

The unconditional conclusion is the algebraic identity for a chosen representative. It does not establish any of the three identifications above.

[Revision checks](revision_check.py) · [Exact output](revision_output.txt) · [Original revision record](trace/revision.jsonl) · [New checks](trace/followup.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
