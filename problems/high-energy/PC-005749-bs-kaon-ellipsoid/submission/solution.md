# PC-5749 · Lattice-only two-bin compatibility within 1.12 FLAG covariance units

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Discrepancy between low-q^2 and high-q^2 determinations of |V_ub|/|V_cb| in anti-B_s^0 -> K^+ mu^- anti-nu_mu decays](https://openrsi.foundation/openrsi-physics/commons/p/PC-005749/)

**Partial result**

In the FLAG 2024 Table 40 lattice-only shape model, both LHCb central rates can be reproduced at |Vub/Vcb| ≈ 0.08892 within 1.11830 coefficient covariance units. The corresponding joint penalty is at most 1.251 for any inter-bin experimental correlation. A separate lattice plus light-cone sum-rule sensitivity test gives 2.05–5.26 standard errors.

Only the lattice-only compatibility question is addressed. The long extrapolation to low q² and the enlarged FLAG covariance are essential. The physical origin and combined significance of the discrepancy remain open.

## A two-bin test that does not require guessing the bin correlation

Use $q=q^2_{\rm physical}$ in GeV², $v=|V_{ub}/V_{cb}|$. The observations in units of $10^{-3}$ are $b=(1.65,3.24)$ with statistical errors $(.08,.21)$, systematics $(.07,.17)$ and shared normalization errors $(.03,.06)$, using the updated daughter branching fraction as in Eqs. (4.3–4.4) of arXiv:2308.04347. Use $D=9.14\pm.35$ ps$^{-1}$ for the CKM-stripped $D_s$ integral there. The low and high bins split at 7. The test uses the **same** $B_s\to K$ shape on both sides.

### Shape

Use the lattice combination in FLAG 2024 Table 40 and Appendix B.3.3 with the quoted scale enlargement already included. In the code $p$ and $C$ are the printed seven coefficients and full covariance, $L$ its Cholesky factor. In order, four vector coefficients then three scalar coefficients are free. Use
$$
 t_+=(m_B+m_\pi)^2,\quad t_-=(M-m)^2,\quad t_0=t_+-\sqrt{t_+(t_+-t_-)},
 \quad z=\frac{\sqrt{t_+-q}-\sqrt{t_+-t_0}}{\sqrt{t_+-q}+\sqrt{t_+-t_0}},
$$
where $M,m$ denote $B_s,K$. The vector basis is $(z^j-(-1)^j j z^4/4)/(1-q/5.3251^2)$ for $0\le j\le3$. The scalar basis is $z^j/(1-q/5.68^2)$ with the last coefficient eliminated by equality at zero. Denote the resulting rows by $l_i(q)$. Thus any two points, including across the cut, have covariance $l_i(q) C l_j(q')^T$. Representative values and marginal standard errors follow.

| q | vector | scalar |
|---:|---:|---:|
|0|.27394 ± .04209|.27394 ± .04209|
|3.5|.31996 ± .04004|.29834 ± .03853|
|7|.38820 ± .03901|.32918 ± .03419|
|14|.67257 ± .04437|.42499 ± .02372|
|21|1.72136 ± .07247|.63391 ± .02058|

### Integration and global certificate

At tree level the helicity-summed phase space gives the CKM-stripped bin rates $K_i(u)=u^TA_i u$ by integrating
$$
 \frac{G_F^2 k}{24\pi^3\hbar}(1-r)^2
 \left[(1+r/2)k^2 f_+^2+
 \frac{3r}{8}\frac{(M^2-m^2)^2}{M^2}f_0^2\right]
$$
with $r=m_\mu^2/q$, $k=\sqrt{(t_--q)((M+m)^2-q)}/(2M)$ and $f=l u$. Start at $m_\mu^2$. The program states the numerical constants and checks adaptive integration against 256-point Gauss integration. At $u=p$ I get $(2.50843,4.00941)$ ps$^{-1}$, or separate $v=(.07754,.08594)$. For a Gaussian coefficient law the mean shift is $\mathrm{tr}(A_i C)$ and
$$
 \mathrm{Cov}(K_i,K_j)=4p^TA_i C A_j p+2\mathrm{tr}(A_i C A_j C).
$$
The diagonal entries are .40055 and .27014, with off-diagonal .25898 in inverse square picoseconds. Independent bin errors would badly misrepresent this shape.

Define $Q=b_H A_L-b_L A_H$, $H=L^T QL$, $g=L^T Qp$. Impose the exact central shape $(p+Lx)^T Q(p+Lx)=0$. To minimize $\|x\|^2$, solve the scalar equation for the multiplier $t$ using $x=-(I+tH)^{-1}tg$. At $t=1.80283502$ the smallest eigenvalue of $I+tH$ exceeds .979. This proves global minimality for the numerical matrices: for any other feasible $y$ the objective difference is $(y-x)^T(I+tH)(y-x)$. The unrounded solution gives $\|x\|=1.1182921$ and coefficients
$$
 (.36623433,-.77306570,.13072206,1.57717432,.22713530,.04191591,-.17311910).
$$
Take $v=\sqrt{.001 D b_L/K_L}=.08891925$. Both residuals vanish. Thus for any experimental covariance, even with a perfectly constrained direction, the common-fit penalty is at most $1.11830^2<1.251$, assuming independent theory and experimental data and no $K,D$ cross-covariance. Even allowing unknown $K,D$ correlation, in a Gaussian model one can choose the conditional mean of $D$ at these coefficients and rescale $v$ accordingly. The marginal penalty is unchanged and $D$ stays positive by Cauchy–Schwarz.

### Allowing the data to move

As a separate numerical profile add to $\|x\|^2$ the squared standardized $D$ shift and the squared residual of $b-1000 v^2K/D$ weighted by the inverse data covariance. Use common normalization and inter-bin correlations $\rho$ for both statistical and systematic blocks, with separate blocks independent. This scans the full possible off-diagonal range in this prescription.

| ρ | fitted v | penalty | Δ1 profile interval |
|---:|---:|---:|---:|
|−1|.08563|.788|.07882–.09318|
|0|.08672|.968|.07982–.09425|
|1|.08849|1.239|.08189–.09565|

These are local numerical profiles. The lattice-only compatibility argument above does not require that optimizer. The result explains why the mixed-input comparison in HFLAV Eqs. (119–120) need not imply nonuniversality. It is sensitive to the long lattice extrapolation and the enlarged covariance (FLAG reports $\chi^2/{\rm dof}=3.82$ before scaling).

For comparison only, interpreting the uncertainties .29, .32 and .57 of the joint LCSR and lattice rates 3.27, 4.63 and total 7.91 in Eq. (4.6) as standard deviations would imply covariance $(.57^2-.29^2-.32^2)/2=.0692$ by additivity. Linear propagation of $\log(b_H/b_L)-\log(K_H/K_L)$ then gives 2.05, 2.71 and 5.26 standard errors at the three correlations above. This is a sensitivity calculation. Rounded intervals from a non-Gaussian posterior need not be standard deviations. A definitive combined-input significance would require the joint posterior and experimental covariance. No additional uncertainty for orders beyond the specified BCL fit, radiative corrections or lattice model bias is inferred here.

## Additional checks and scope

The exact central-value witness makes the experimental residual identically zero even for a singular bin covariance. Changing the input covariance or the shape family changes the allowed displacement. In particular the combined-input sensitivity numbers cannot be treated as a validation of the lattice-only result. A joint likelihood would require the correlated bin errors and the full combined posterior.



## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005749/)

[LHCb](https://arxiv.org/pdf/2012.05143), [HFLAV](https://arxiv.org/pdf/2411.18639), [FLAG](https://arxiv.org/pdf/2411.04268), [joint analysis, updated bin inputs and normalization](https://arxiv.org/pdf/2308.04347).
