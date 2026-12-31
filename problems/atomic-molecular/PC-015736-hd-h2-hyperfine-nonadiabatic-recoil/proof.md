# PC-15736 · Hydrogen recoil benchmarks and a finite-basis test for HD+ and H2+ hyperfine shifts

**Partial result.** Two atomic benchmarks and a quantitative failure of the proposed molecular precision test. The new expressions (3) and (4) specify the implementation. Convergence of the molecular kinetic sector, a uniform uncertainty and level-resolved predictions remain open.

The review identified the underestimated spread and extrapolated level tables. The original H2+ values alone require a 9.25 Hz half-range. I removed the extrapolation routine and withdrew the tables and assignments of error. The archive adds direct HD+, physical and fourfold-mass H2+ calculations, both cusp prescriptions, an operator list and independent analytic and numerical atomic checks.

## What changes in the molecular conclusion

The earlier uncertainty budget is withdrawn. I also withdraw Tables 5 onward in full. They extrapolated kin, so-fo, so-so, sec_cc and sec_tt from a small set of states. Scaling a contact density does not determine an intermediate-state resolvent. For instance, changing one excited-state gap while keeping the reference state and the two transition matrix elements fixed changes their product divided by that gap without changing the reference contact. No level-independent error follows from that scaling. The old estimates and the associated claims of agreement survive only in the historical version. The present verifier never calls the old synthesis.

For any set of reported finite-run values $x_i$, the smallest radius covering every run is $(\max x_i-\min x_i)/2$ by the triangle inequality, attained at the midpoint. It is **not** an error certificate for an infinite basis. The four historical H$_2^+$ values were $-7004.17,-6992.42,-7010.92,-6997.13$ Hz. Against the historical BO comparison $-7007.91$ Hz, the residuals span $[-3.01,15.49]$ Hz with midpoint $6.24$ and radius $9.25$ Hz. This contradicts the stated spread calculation, without assuming that either cusp treatment is exact.

### Direct finite-basis audit

For $v=L=0$, the table gives raw atom-subtracted kin in Hz **before** subtracting any molecular BO estimate. The first basis parameter is $n$, the remaining two are $n/2,n/2$. The intermediate layer count parameter is 32 for HD at $n\le260$, 38 for larger HD, 30 for symmetric $n=160$ and 34 for symmetric $n=220$. In the symmetric cases $M=k m_p$ with $g$ held fixed, so $k=4$ is an artificial mass test. HD uses the two physical masses directly. The symmetric zero-rotation test is an operator benchmark, with no observable ortho splitting inferred.

| system | n | decades | +cc | no cc |
|---|---:|---:|---:|---:|
| HD, proton | 360 | 5 | −7130.9458 | −6920.9108 |
| HD, proton | 440 | 5 | −7043.2580 | −6986.8711 |
| HD, deuteron | 360 | 5 | −1068.3100 | −1084.8270 |
| HD, deuteron | 440 | 5 | −1078.4168 | −1076.7368 |
| symmetric, k=1 | 160 | 5 | −7226.0363 | −6857.1276 |
| symmetric, k=1 | 160 | 6 | −7225.4281 | −6820.3766 |
| symmetric, k=1 | 220 | 5 | −7037.6059 | −6991.2890 |
| symmetric, k=4 | 160 | 5 | −1572.8875 | −1789.2079 |
| symmetric, k=4 | 160 | 6 | −1572.7616 | −1820.0189 |
| symmetric, k=4 | 220 | 5 | −1724.8612 | −1824.1230 |

[Every run in this comparison](raw), including the smaller HD bases with both decade settings, is parsed by [verify_all.py](verify_all.py). [The output](verification_output.txt) reports the full spread as well as the two largest HD bases. HD at $n=360,440$ uses $N_0=1440,1760$ and $N_i=2116,2436$. Its energies change from $-0.59789796860268$ to $-0.59789796860995$ atomic units. The proton cusp residual improves from 0.002681 to 0.000541, yet even the final pair differs by 56.3869 Hz. The two-basis intervals have centres and half-ranges $-7025.9283\pm105.0175$ and $-1076.5685\pm8.2585$ Hz respectively. For $k=4$ increasing the decade count changes the small-basis +cc result by only 0.1259 Hz, but the larger basis still has a 99.2618 Hz gap between prescriptions. Agreement when varying only the decade count is therefore an inadequate stopping test. I infer neither convergence nor a $1/M$ law from these data.


## An atomic test independent of the molecular basis

Use $m_e=Z=1$ and factor out $(Z\alpha)^6 (g/M)\,\mathbf s\cdot\mathbf I$ in mass units. Put $x=1/M$, $\mu=(1+x)^{-1}$. In the **atomic** derivation below scale lengths to the reduced Bohr radius. Write $\Delta X=8 X_{2S}-X_{1S}$ for raw matrix elements. For quantities already divided by the contact $1/n^3$, take just the difference of their two values. Only the static and linear terms in $x$ will be compared. The reference is [Hevler, Maroń and Pachucki, v1](https://arxiv.org/abs/2602.15616v1), specifically the terms labelled 64, 68, 70 and 71 in that version's source. Use $I^{ij}\sigma^{ij}=4\mathbf s\cdot\mathbf I$ in three dimensions. Contact terms independent of $n$ after normalization drop out, including the common poles. This check cannot determine a state-independent contact coefficient.

The two radial shapes normalized at the origin are $f_1=e^{-r}$ and $f_2=(1-r/2)e^{-r/2}$. They have the same cusp. Integration by parts yields
$$ R_4=4\int_0^\infty\frac{f_2^2-f_1^2}{r^2}\,dr
=4\int_0^\infty [2(e^{-2r}-e^{-r})/r+(3/2-r/4)e^{-r}]\,dr=5-8\log2. $$
Put $\Delta E=3/8$. In the reduced spin-orbit first-order expression the regular contact gradients vanish on S waves and the second centre is absent. Thus, stripping the additional $(g-1)/(gM)$,
$$ S=\tfrac7{12}R_4+\Delta E/3=\tfrac{73}{24}-\tfrac{14}3\log2. $$
Independently, the reference gives $(2/3)[-7/4-11/16+7(1-\log2)]$.

For the kinetic term let $H=p^2/2-1/r$, $G=(E-H)'^{-1}$ denote the pole-removed resolvent, $Q$ the S-state complement, $P=\pi\delta^3(r)$. Work in the radial S channel. With a common near-origin regulator the needed differences are
$$ C=\Delta\langle PGP\rangle=3/2-\log2,\qquad D=\Delta\langle PG r^{-2}\rangle=3-2\log2.$$

* For $C$, at $E=-1/(2\nu^2)$ the decaying point-source kernel $\pi G_E(r,0)$ is $-\Gamma(1-\nu)W_{\nu,1/2}(2r/\nu)/(2r)$. This follows from the radial Coulomb equation with singular part $-1/(2r)$. Its next terms are $\log(2r/\nu)+\psi(1-\nu)+2\gamma-1+1/(2\nu)$. At $\nu=n+h$ subtract $f_n(r)/[n^3(E-E_n)]$. At the origin the pole factor expands as $1/h+3/(2n)$, while $\psi(1-\nu)=1/h+H_{n-1}-\gamma+O(h)$. The finite state-dependent part is $H_{n-1}-\log n-1/n$. The code separately evaluates the subtracted Whittaker functions at nonzero radii.
* For $D$, perturb by $\lambda/r^2$. At fixed radial node count $n-1$ the regular solution has effective $\ell(\ell+1)=2\lambda$, hence $\ell'(0)=2$. The leading normalized radial amplitude is proportional to $(2r/(n+\ell))^\ell\sqrt{\Gamma(n+2\ell+1)}/[(n+\ell)^2\Gamma(2+2\ell)]$ up to $\ell$-independent factors, by the Laguerre value at zero. Its logarithmic derivative in $\lambda$ gives the first-order wavefunction response divided by the unperturbed amplitude. Subtraction cancels the common $2\log r$.
* Charge scaling gives $\langle PG/r\rangle/\langle P\rangle=-3/2$ by differentiating the normalized Coulomb amplitude at the origin. Thus $A=\Delta(E\langle PG/r\rangle)=-9/16$. Also $B=\Delta\langle P Q/r\rangle=3/4$ since the state-independent singular and cusp terms cancel and $\langle 1/r\rangle=1/n^2$.

On the ket, $p^4=4(E+1/r)^2+2[p^2,1/r]$ and $G[p^2,1/r]=-2Q/r$ when applied to this eigenstate. The retardation operator $T_r=-p_i(\delta_{ij}/r+r_i r_j/r^3)p_j/2$ acts on the radial function as $f''/r+f'/r^2$. Equivalently this is $-2(E/r+1/r^2)-[p^2,1/r]/2+2P$ on the ket. Hence
$$ V=\Delta\langle P G p^4\rangle=4(2A+D)-4B,\quad T=\Delta\langle P G T_r\rangle=-2(A+D)+B+2C. $$
The contact-normalized difference of $p^2P$ is $2\Delta E$ by the Coulomb equation. The direct term and the cross of the Fermi contact with kinetic energy, Darwin and retardation give
$$ K=\frac{\mu^5}{6}(R_4-8\Delta E)
+\frac83\mu^3[-\mu^3 V/8+\mu^2 C/2+x\mu^2 T]
=\frac56+x(-17/3+8\log2/3)+O(x^2). $$
The powers in the bracket include one inverse power of $\mu$ from the resolvent. The independent Breit and recoil formulas give $5\mu^3/6+4x[-1/8-(2/3)(1-\log2)]$ to the same order. [hydrogen.py](hydrogen.py) compares the uncombined $n$-dependent reference formulas symbolically and checks the radial integral and the contact limit numerically. See [output](hydrogen.txt).

## Replacements for the molecular Eqs. (3) and (4)

These equations **specify the implementation being tested** for unit charges. They supersede the schematic list, including the old signs of the disconnected terms. They do not assert a complete matching of the two-centre theory. Work in unscaled atomic coordinates with $\mathbf r_a=\mathbf r_e-\mathbf R_a$, $\mathbf R=\mathbf R_b-\mathbf R_a$, and $b$ the other centre. Define $V_a=-1/r_a$, $V=V_a+V_b+1/R$, $\rho_a=-4\pi\delta_a$, $D_a=\langle\pi\delta_a\rangle$, $\mu_i=M_i/(1+M_i)$, $\mu=\mu_a$, $c_i=\mu_i(2\mu_i-1)/4$, $U=\sum_i c_i/r_i$. Let $e_i=\mathbf r_i/r_i^3$, $e_R=\mathbf R/R^3$. Products inside expectations take the real part, momenta act on the adjacent states in gradient forms. The spin-independent terms used are
$$ H_B=-p^4/8+\sum_i\pi\delta_i/2,\qquad H_r=\sum_i p_j W_{jk}(r_i)P_{ik}/M_i-P_{aj}W_{jk}(R)P_{bk}/(M_a M_b),\quad W_{jk}(r)=(\delta_{jk}/r+r_jr_k/r^3)/2. $$
Here $p$ is the electron momentum and $P_i$ nuclear momenta. Write $R_j=\langle r_a^{-j}\rangle_{\rm fp}$ as implemented by compute_I3_I4_r1 in [qintegrals.hpp](src/qintegrals.hpp), $J=R_4+2\mu R_3$. For a cusp state the finite parts add $4D_a(\log\epsilon+\gamma)$ for $j=3$ and subtract $4D_a[1/\epsilon+2\mu(\log\epsilon+\gamma)]$ for $j=4$ from the integrals over $r_a>\epsilon$. The code uses the actual basis slopes before taking their cusp limit.

With $P_a^2-p^2=P_b^2+2p\cdot P_b$ on the ket, the primed combinations in the code are
$$
\begin{aligned}
X&=\mu\langle V_a^2[2(E-V_b-1/R)-(P_a^2-p^2)/M_a-P_b^2/M_b]\rangle,\\
Y&=X-\langle p V_a^2 p\rangle,\qquad Z=J+Y,\\
P_2&=-4\mu Y+\mu[-16ED_a+8\langle\pi\delta_a((P_a^2-p^2)/M_a+P_b^2/M_b)\rangle],\\
L_p&=\langle p(1/(r_ar_b)-1/(r_a R))p\rangle,\\
L_a&=\langle P_a(1/(r_ar_b)-1/(r_a R))P_a\rangle,\\
L_b&=\langle V_a^2 P_b^2+P_b(1/(r_ar_b)-1/(r_a R))P_b+V_a\rho_b/2\rangle,\\
P_4&=-4(1-1/M_a)X+4E\langle V_a(p^2-P_a^2/M_a-P_b^2/M_b)\rangle-4L_p\\
&\quad+4(L_a+\langle V_a^2(P_a^2-p^2)\rangle)/M_a+4L_b/M_b .
\end{aligned}
$$
The momentum-contact combinations here and below use the finite parts in the source, dropping the local electron cusp component before taking contact gradients. In particular $Z$ has the cusp diagnostic $Z+12\mu D_a=0$. Denote $H_{ra}=p W(r_a)P_a/M_a$. The six first-order and disconnected terms in the kinetic expression, in the order dH2, Vp4, Vrho, r4cr, VHret, disc of [solve_L0_full.cpp](src/solve_L0_full.cpp), are
$$
\begin{aligned}
F_1&=(-4\mu J+P_2)/12,\\
F_2&=-\mu[-4(1-1/M_a)J+P_4]/12,\\
F_3&=(2c_a/3-\mu/6)Z-\mu\langle V_a\rho_b\rangle/6+2c_b\langle V_b\rho_a\rangle/3,\\
F_4&=(-2c_a/3+\mu/6)R_4+(1/6-2\mu c_b/3)\langle e_a\cdot e_b\rangle
+\langle e_a\cdot e_R\rangle/(6M_a)+\langle e_b\cdot e_R\rangle/(3M_b),\\
F_5&=(4\mu/3)[-R_4/(2M_a)+\langle p W(r_a)V_aP_a\rangle/M_a+\langle V_a(H_r-H_{ra})\rangle],\\
F_6&=(4\mu/3)\langle1/r_a\rangle\langle H_B+H_r\rangle-(8/3)D_a\langle U\rangle.
\end{aligned}
$$
Write $G'=Q(E-H_0)^{-1}Q$ on the molecular complement. The right-hand sides for the regularized sources are $d'=[4\pi\delta_a+2\mu(E-H_0)/r_a]\phi$ and $b'=[H_B-(E-H_0)U]\phi$, projected orthogonal to $\phi$. The latter is the no-cc form. In the +cc run subtract additionally the finite-basis residual with matrix element $\sum_i(\mu_i-\beta_i)\langle\text{test}|\pi\delta_i|\text{basis}\rangle$ on a ket exponential of slopes $\beta_i$. This makes the sensitivity to an imperfect cusp directly measurable. In units of $\alpha^4(g_a/M_a)2R_\infty c$ the implemented expressions are
$$
K_a=\sum_{i=1}^6 F_i+\tfrac23\langle d'|G'|b'+H_r\phi\rangle
-D_a[2+(46/3-(8/3)\log(2\mu))/M_a].\tag{3}
$$
Define $T_a=\langle\pi\delta_a[(P_b^2+2p\cdot P_b)/(2M_a)+P_b^2/(2M_b)]\rangle$ with the same regularization. The spin-orbit first-order expression is
$$
\begin{aligned}
S_a=\frac{g_a-1}{g_a M_a}\big[&7R_4/12-\langle e_a\cdot e_b\rangle/12-2\langle e_a\cdot e_R\rangle/3\\
&+2\langle p\,\pi\delta_a\,(p+P_b)\rangle/9+(ED_a-T_a)/3\\
&-D_a\mu(-29/6+(14/3)\log(2\mu))\big].\tag{4}
\end{aligned}
$$
The two bracketed subtractions specify the atomic constants per unit contact. At 1S the radial finite part $R_4/D_a=8\mu(\log(2\mu)-1)$ supplies the logarithm in (4). Factors retained beyond the formal recoil order in the code are prescriptions. The independent difference test above checks the state dependence through first recoil order only.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015736/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15444#issuecomment-8231645916) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ea2b95a6510a9c775cef57976f0a7cd7c41039c1/problems/atomic-molecular/PC-015736-hd-h2-hyperfine-nonadiabatic-recoil) · [Sources and checks](README.md)
