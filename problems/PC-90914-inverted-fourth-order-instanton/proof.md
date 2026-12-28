# Inverted-regime fourth-order rates under analytic, saddle and edge hypotheses (PC-90914)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

At $\hbar=0.00625$ the maximum Wronskian discrepancy is $4.146045\times10^{-2}$ on 60,801 spatial points. With 121,601 points it is $2.109045\times10^{-2}$, and the weighted $k_{4B}$ changes by $5.539398\times10^{-6}$ relatively at fixed energy quadrature. Non-Condon well amplitudes generally give $O(\hbar)$ relative corrections to the leading closing term. The factor $k_2^{\rm sc}/k_2=1+O(\hbar)$ also limits the relative accuracy of the full B approximation.

The starting fourth-order integrals follow [Trenins and Richardson](https://arxiv.org/abs/2202.08874). For the negative product-time construction see [Heller and Richardson](https://arxiv.org/abs/1911.06730). The review identified missing general-case hypotheses and the original accuracy errors. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9132#issuecomment-8106064066).

## 1. Scope, normalization and regularization

Set $h=\hbar$, $B=\beta h$ fixed, $\tau_p<0$ and $\tau_r=B-\tau_p$. We consider the two-state Hamiltonian
$$\hat{H} = |\mathrm{A}\rangle\langle\mathrm{A}|\,\hat{H}_{\mathrm{A}} + |\mathrm{B}\rangle\langle\mathrm{B}|\,\hat{H}_{\mathrm{B}} + \hat{\Delta}\,(|\mathrm{A}\rangle\langle\mathrm{B}| + |\mathrm{B}\rangle\langle\mathrm{A}|), \qquad \hat{H}_J = \frac{\|\hat{\mathbf{p}}\|^2}{2m} + V_J(\hat{\mathbf{q}}), \quad J \in \{\mathrm{A}, \mathrm{B}\},$$
with a real coordinate-dependent coupling. Write $K_J(z)=e^{-zH_J/h}$, $Z_J=\operatorname{Tr}K_J(B)$ when available, and $c_2(z)=\operatorname{Tr}[K_A(B-z)(\Delta/h)K_B(z)(\Delta/h)]$. In the trace formulas $\hat{\mathcal K}_J=K_J$, $Z_{J,0}=Z_J$. All appearances at complex times below refer to joint scalar traces or their specified analytic continuations. In particular a negative-time product factor need not be a bounded operator. We take as starting integrands
$$c_{4A}(z_0, z_1, z) = \operatorname{Tr}_{\mathrm{n}}\!\left[\hat{\mathcal{K}}_{\mathrm{A}}\!\left(\tfrac{z_{\mathrm{r}}}{2} + z_0\right)\tfrac{\hat{\Delta}}{\hbar}\hat{\mathcal{K}}_{\mathrm{B}}\!\left(\tfrac{z_{\mathrm{p}}}{2} + z_1\right)\tfrac{\hat{\Delta}}{\hbar}\hat{\mathcal{K}}_{\mathrm{A}}\!\left(\tfrac{z_{\mathrm{r}}}{2} - z_0\right)\tfrac{\hat{\Delta}}{\hbar}\hat{\mathcal{K}}_{\mathrm{B}}\!\left(\tfrac{z_{\mathrm{p}}}{2} - z_1\right)\tfrac{\hat{\Delta}}{\hbar}\right],$$
$$c_{4B}(z_0, z_1, z) = \operatorname{Tr}_{\mathrm{n}}\!\left[\hat{\mathcal{K}}_{\mathrm{A}}(z_{\mathrm{r}} - z_0)\tfrac{\hat{\Delta}}{\hbar}\hat{\mathcal{K}}_{\mathrm{B}}(z_1)\tfrac{\hat{\Delta}}{\hbar}\hat{\mathcal{K}}_{\mathrm{A}}(z_0)\tfrac{\hat{\Delta}}{\hbar}\hat{\mathcal{K}}_{\mathrm{B}}(z_{\mathrm{p}} - z_1)\tfrac{\hat{\Delta}}{\hbar}\right].$$

For $X=A,B$, put $L_{4X}(z_0,z_1)=\int_{\mathbb R}c_{4X}(z_0,z_1,\tau+it)\,dt$. Write $F=L_{4B}/Z_A$ and $G(t_0,t_1)=L_{4A}(it_0,it_1)/Z_A$. In an open channel use the prescribed finite scattering normalization in place of thermal division. We analyze integrals of the following form, with comparable cutoffs $T_0,T_1\to\infty$ (their ratio stays between positive constants):
$$
K_A^{(4)}=\lim_T\left[\tfrac12\int_{-T_0}^{T_0}\!\int_{-T_1}^{T_1}G\,dt_1dt_0-\lambda_0T_0-\lambda_1T_1\right],
$$
$$
K_B^{(4)}=K_A^{(4)}+\lim_T\left[2\operatorname{Re}\int_0^{iT_0}\!\int_0^{iT_1}F\,dz_1dz_0+\lambda_0T_0+\lambda_1T_1\right].\tag{1}
$$
The sign convention is $k_{4A}=-K_A^{(4)}$, $k_{4B}=K_B^{(4)}$. In the thermal case $\lambda_0=k_2^2,\lambda_1=k_2 k_b$, $k_b=k_2 Z_A/Z_B$. A scattering application with vanishing disconnected terms sets both constants to zero. The identification of (1) with a given physical rate, including existence of the chosen normalization, is an input. The partition correction in $k_4=k_{4A}+k_{4B}-k_2\widetilde Z_{r,2}/Z_A$ is separate.

## 2. Conditional contour theorem

Put $a=\tau_r/2>0$, $b=-\tau_p/2>0$, $a_0=a$, $a_1=-b$. The strips for $z_j$ have real part between $0$ and $a_j$ in either order and imaginary part nonnegative. Use the following sufficient hypotheses for each fixed $h$.

1. **Analyticity and growth.** The normalized scalar integrands admit joint holomorphic extensions to neighborhoods of every finite subrectangle used below. In the third variable include the entire vertical strip spanning the initial positive $\tau$ and the intended inverted shifts, including $\tau_p$ for B and $2\tau_p(\beta/2)$ for A. For the A integral include the pure imaginary $z_0,z_1$ lines. For $z_0,z_1$ in compact subsets and all real shifts in this interval assume a bound $C_K(1+|t|)^{-1-\epsilon}$ with $\epsilon>0$ on the normalized integrands. For any additional trace shifts of $c_2$ assume the same property on their specific strips.
2. **Clustering.** Suppose $G=g_0(t_1)+g_1(t_0)+R_A(t_0,t_1)$ with $\int_{\mathbb R}g_j=\lambda_j$, and
$$F(z_0,z_1)=f_0(z_1)+f_1(z_0)+R_B(z_0,z_1).$$
On the strips assume $f_j$ are holomorphic, real on their real intervals and satisfy $2\operatorname{Re}\int_0^\infty f_j(u+it)\,dt=\lambda_j$ for each allowed $u$ of the corresponding argument. Suppose each one-variable function is bounded by $C(1+|t|)^{-2-\epsilon}$ in its own imaginary coordinate (or real $t$ for $g_j$), and both remainders by $C\prod_{j=0}^1(1+|t_j|)^{-1-\epsilon}$ uniformly over the real shifts. These constants can depend on $h$.
3. **Thermal specialization.** To use the closing formula with two-point functions require the actual axis profiles
$$f_0(z_1)=k_2 c_2(z_1)/Z_A,\qquad f_1(z_0)=k_b c_2(B-z_0)/Z_A=k_2 c_2(B-z_0)/Z_B.$$
For vanishing disconnected profiles require $g_j=f_j=0$. No automatic clustering assertion is made for open channels.

**Proposition 1.** Under hypothesis 1 the third-time integrals are holomorphic in the other variables on the specified domains, and independent of the vertical line chosen in the strip. Indeed, truncating at $\pm iT$ gives a holomorphic sequence converging locally uniformly by the majorant. The horizontal end pieces have bounded length times $O_K(T^{-1-\epsilon})$, so the rectangle theorem yields the asserted invariance. In particular the shift commutes with any finite-cutoff subtraction in (1). This is a strip result. There is no inference from analyticity of a harmonic influence function to analyticity of a general anharmonic trace.

**Theorem 1.** Under hypotheses 1–2 let $r_j=[0,a_j]$, $v_j=[a_j,a_j+iT_j]$, $c_j=[a_j+iT_j,iT_j]$, $o_j=[0,iT_j]$ with the displayed orientations. Write $I_{xy}=2\operatorname{Re}\int_{x_0}\int_{y_1}F\,dz_1dz_0$ for $x,y\in\{r,v\}$. Then
$$K_B^{(4)}=I_{rr}+I_{\rm close}+\lim_T(I_{rv}+I_{vr})+K_A^{(4)}
+\lim_T(I_{vv}+\lambda_0T_0+\lambda_1T_1),\tag{2}$$
$$I_{\rm close}=-2a_0\operatorname{Re}\int_0^{i\infty} f_0(z_1)\,dz_1
                 -2a_1\operatorname{Re}\int_0^{i\infty} f_1(z_0)\,dz_0.\tag{3}$$

**Proof.** Integrating $G$ shows that the two one-variable parts give the subtractions plus errors bounded by $C(T_0T_1^{-1-\epsilon}+T_1T_0^{-1-\epsilon})$. The remainder is absolutely integrable. At finite cutoffs the contour algebra by Cauchy's theorem is
$$o_0 o_1=(r_0+v_0)(r_1+v_1)+c_0o_1+o_0c_1-c_0c_1.$$
For $c_0o_1$ the $f_0$ integral has multiplier $-a_0$, while $f_1$ gives $O(T_1 T_0^{-2-\epsilon})$ and $R_B$ contributes $O(T_0^{-1-\epsilon})$. Interchanging the indices gives the other closing term, including its opposite orientation. All parts of $c_0c_1$ tend to zero. In a mixed product the term constant along the vertical segment has real coefficient, hence zero real part after multiplication by $i$. The other terms converge absolutely. In $v_0v_1$ the factor $i^2=-1$ and the normalized integrals of $f_j$ give $-\lambda_0T_0-\lambda_1T_1+o(1)$ by the same tail bound as for $G$. This proves (2) and (3). Under hypothesis 3 the latter becomes the thermal closing-segment formula or zero in the zero-profile case. A pointwise axis limit without a tail estimate would not justify the double limit.

## 3. Conditional saddle calculation

**Action ordering.** Assume an energy branch for $0<s\le B$ with $E(s)>0$, $W'(E(s))=-s$, $W''(E(s))>0$, $S_2(s)=W(E(s))+sE(s)$ and $S_2(0)=0$ by continuity. Require a repeated saddle with $S_{4A}(B)=2S_2(B/2)$. Then $S_2'=E>0$ and $S_2''=-1/W''<0$. Strict concavity and monotonicity give
$$0<S_2(B)<2S_2(B/2)<2S_2(B).$$
This orders exponential factors. It does not bound an unexamined contour contribution. The sign of $W''$ is a separate assumption.

**Indices and orientation.** Assume a deformation through regular saddles with the specified integration orientations and no Stokes changes, no additional saddles of equal or smaller real action, and no caustics. Require that the following real Hessian inertias and block signs hold throughout the temperature range being used. In the table RP denotes a discretization with $N_A,N_B$ beads per segment, $\Sigma_2,\Sigma_{4A}$ the two- and four-bounce Hessians after eliminating internal beads, and $\Phi_0,\Phi_1$ their two-bounce edge versions retaining a split point. $\Theta_\pm$ are the symmetric and antisymmetric spatial blocks of the repeated saddle. $C_J$ denotes the segment van Vleck determinant. We also assume positive temporal Schur coefficients $d_0,d_1$ at the four-bounce saddle.
| Quantity | Matrix / Hessian | Dimension | Positive eigs | Negative eigs (Index) | Propagator phase | Thimble phase | Net phase | Determinant sign |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $Z_{\mathrm{A},0}^{\mathrm{sc}}$ | $\mathbf{H}_{\mathrm{RP}}^{(Z)}$ | $N_{\mathrm{A}} f$ | $N_{\mathrm{A}} f$ | $0$ | $1$ | $1$ | $+1$ | $>0$ |
| $K_{\mathrm{B}}(\tau_{\mathrm{B}} < 0)$ | $\mathbf{H}_{\mathrm{B}}^{\mathrm{int}}$ | $(N_{\mathrm{B}}-1)f$ | $0$ | $(N_{\mathrm{B}}-1)f$ | $e^{+i\pi N_{\mathrm{B}} f/2}$ | $e^{-i\pi(N_{\mathrm{B}}-1)f/2}$ | $e^{+i\pi f/2}$ | $\operatorname{sgn}(C_{\mathrm{B}}) = (-1)^f$ |
| $\tilde{k}_2^{\mathrm{sc}}$ (reduced) | $\mathbf{\Sigma}_2$ | $2f + 1$ | $f$ | $f + 1$ | $e^{+i\pi f/2}$ | $e^{-i\pi f/2}$ | $+1$ | $\operatorname{sgn}(-\det\mathbf{\Sigma}_2) = (-1)^f$ |
| $\tilde{k}_2^{\mathrm{sc}}$ (RP) | $\mathbf{H}_{\mathrm{RP}}^{(2)}$ | $(N_{\mathrm{A}}+N_{\mathrm{B}})f+1$ | $N_{\mathrm{A}} f$ | $N_{\mathrm{B}} f + 1$ | $e^{+i\pi N_{\mathrm{B}} f/2}$ | $e^{-i\pi N_{\mathrm{B}} f/2}$ | $+1$ | $\operatorname{sgn}(-\det\mathbf{H}_{\mathrm{RP}}^{(2)}) = (-1)^{N_{\mathrm{B}} f}$ |
| $\tilde{k}_{4A}^{\mathrm{sc}}$ (blocks) | $\mathbf{\Theta}_+,\;\mathbf{\Theta}_-$ | $f,\; f$ | $0,\; f$ | $f,\; 0$ | — | — | — | $\operatorname{sgn}(\det\mathbf{\Theta}_+) = (-1)^f$, $\det\mathbf{\Theta}_- > 0$ |
| $\tilde{k}_{4A}^{\mathrm{sc}}$ (reduced) | $\mathbf{\Sigma}_{4A}$ | $4f + 3$ | $2f$ | $2f + 3$ | $e^{+i\pi f}$ | $e^{-i\pi f}$ | $+1$ | $\det\mathbf{\Sigma}_{4A} < 0$ (all $f$) |
| $\tilde{k}_{4A}^{\mathrm{sc}}$ (RP) | $\mathbf{H}_{\mathrm{RP}}^{(4A)}$ | $2(N_{\mathrm{A}}+N_{\mathrm{B}})f+3$ | $2 N_{\mathrm{A}} f$ | $2 N_{\mathrm{B}} f + 3$ | $e^{+i\pi N_{\mathrm{B}} f}$ | $e^{-i\pi N_{\mathrm{B}} f}$ | $+1$ | $\operatorname{sgn}(\det\mathbf{H}_{\mathrm{RP}}^{(4A)}) = -1$ |
| $\tilde{k}_{4B}^{\mathrm{sc}}$ (react. edge) | $\mathbf{\Phi}_0$ | $3f + 1$ | $2f$ | $f + 1$ | $e^{+i\pi f/2}$ | $e^{-i\pi f/2}$ | $+1$ | $\operatorname{sgn}(-\det\mathbf{\Phi}_0) = (-1)^f$ |
| $\tilde{k}_{4B}^{\mathrm{sc}}$ (prod. edge) | $\mathbf{\Phi}_1$ | $3f + 1$ | $f$ | $2f + 1$ | $e^{+i\pi f}$ | $e^{-i\pi f}$ | $+1$ | $\operatorname{sgn}(-\det\mathbf{\Phi}_1) = +1$ |

If a real symmetric block varies continuously without a zero eigenvalue then its inertia stays fixed, by continuity of the ordered eigenvalues. This applies separately to the eliminated blocks and to the Schur complements. Short-time signs of the complete Hessian alone do not imply the hypotheses. On continuation below the axis a product segment carries the factor $e^{i\pi f/2}$ after eliminating internal variables. Each negative spatial direction rotated by $-i$ contributes $e^{-i\pi/2}$. With the stated oriented contours the original imaginary-time integration measures account for the extra one or three time directions. This gives the phase products shown in the table. The signs are conditional even for real smooth potentials.

**Theorem 2 (A contribution).** In addition to these assumptions suppose the normalized regularized A integral has one contributing local Laplace representation with $4f+3$ variables, factor $(2\pi h)^{-2f}/(2h^4 Z_A^{\rm sc})$, smooth amplitude with leading value $\Delta(q^\ddagger(B/2))^4|C_A C_B|>0$ and uniform $O(h)$ symbol error. Require a nondegenerate descent chart with real quadratic lower bound, determinant magnitude $-\det\Sigma_{4A}$, action at least $S_{4A}+\eta$ outside the chart for some $\eta>0$ with integrated tails bounded by a polynomial in $1/h$ times that exponential, and relative $O(h)$ partition error. These conditions include the regularized subtraction and the passage to a continuum saddle if one is used. Then $k_{4A}$ is the negative of the following expression divided by $Z_A^{\rm sc}$, to relative $O(h)$:
$$\tilde{k}_{4A}^{\mathrm{sc},\,\mathrm{Gauss}}(\beta) = \frac{1}{2}(2\pi\hbar)^{3/2}\,\frac{\Delta\big(\mathbf{q}^\ddagger(\beta/2)\big)^4}{\hbar^4}\,\frac{\big|C_{\mathrm{A}}(\beta/2)\,C_{\mathrm{B}}(\beta/2)\big|}{\sqrt{-\det\mathbf{\Sigma}_{4A}}}\,e^{-2 S_2(\beta/2)/\hbar} \tag{4.1a}$$

Indeed a Gaussian integral over the chart contributes $(2\pi h)^{(4f+3)/2}/\sqrt{-\det\Sigma_{4A}}$. After scaling by $\sqrt h$, the order-$\sqrt h$ integrands from the linear amplitude and cubic phase are odd. Taylor expansion to the next order against Gaussian moments gives a relative $O(h)$ remainder, using a sufficiently small symmetric chart and the assumed tail bound. The calculation establishes the fixed-$B$ coefficient only. The Bessel interpolation in the numerical examples is a separate approximation.

## 4. Logarithmic corner and the B contribution

**Lemma 3 (rectangle).** On $[0,a]\times[0,b]$ let $g,A$ be real $C^2$ functions with $A\ge m>0$. Write $c=A(0,0)$, $g_*=g(0,0)$ and
$$
\begin{aligned}
H(h)={}&\frac{g_*}{c}\left[\log(cab/h)+\gamma_E\right]\\
&+\int_0^a\left[\frac{g(x,0)}{A(x,0)}-\frac{g_*}{c}\right]\frac{dx}{x}
+\int_0^b\left[\frac{g(0,y)}{A(0,y)}-\frac{g_*}{c}\right]\frac{dy}{y}.
\end{aligned}
$$
Then
$$\int_0^a\!\int_0^b g(x,y)e^{-xyA(x,y)/h}\,dy\,dx
=hH(h)+O(h^2\log(1/h)).\tag{4}$$

**Proof.** For fixed $t$ write $F_t(x,y)=g(x,y)e^{-t A(x,y)}$. Its mixed derivative is bounded by $C(1+t^2)e^{-mt}$. Subtract $F_t(x,0)+F_t(0,y)-F_t(0,0)$ and use the fundamental theorem twice before setting $t=xy/h$. The remaining integrand is bounded by $Cxy(1+t^2)e^{-mt}$. Its integral is $O(h^2\log(1/h))$ by the exact identity
$$\int_0^a\!\int_0^b \varphi(xy/h)\,dy\,dx
=h\int_0^{ab/h}\varphi(t)\log(ab/(ht))\,dt.$$
The first edge contributes
$$h\int_0^a\frac{g(x,0)}{A(x,0)}(1-e^{-bxA(x,0)/h})\frac{dx}{x}.$$
Split off $g_*/c$. In the difference term deleting the exponential costs $O(h^2)$ because the remaining quotient is bounded. For the constant term replacing $A(x,0)$ in the exponential by $c$ costs $O(h^2)$ by the mean value bound $C x^2 e^{-mbx/h}/h$. The second edge gives the analogous expression. Subtracting the constant model once leaves exactly one copy of $(hg_*/c)\int_0^{cab/h}(1-e^{-t})dt/t$. This last integral is $\log(cab/h)+\gamma_E+O(h e^{-cab/h})$ by integration of the exponential tail. This proves (4).

**Theorem 4 (B contribution, conditional).** In addition to the contour and saddle hypotheses, require the following uniform inputs as $h\to0$ at fixed $B$.

* The rectangle reduction at $x=z_0$, $y=-z_1$ has the form
$$ I_{rr}=-\frac{2k_2}{h^2}\int_0^a\!\int_0^b [g(x,y)+O(h)]e^{-xyA(x,y)/h}\,dy\,dx,$$
with $A,g$ as in Lemma 3, $k_2>0$, $g_*=\Delta(q^\ddagger)^2>0$. The minus sign comes from the reversed $z_1$ orientation. The reduced exponent must be positive away from the axes over the **entire** rectangle with the indicated factorization. Require the edge derivatives $xA(x,0)=-\alpha_1(x)>0$ for $x>0$, $yA(0,y)=\alpha_0(-y)>0$ for $y>0$. Here $\alpha_1=V_B-V_A$ on the reactant branch $q_r$, $\alpha_0=V_A-V_B$ on the product branch $q_p$. Require $g(x,0)=\Delta(q_r(x))^2$ and $g(0,y)=\Delta(q_p(-y))^2$. Local seam geometry does not establish these global conditions.
* The mixed sum in (2) is $O(k_2)$ and the regularized vertical sum including $K_A^{(4)}$ is $O(k_2)$, for example if the latter is bounded by a polynomial times the separated four-bounce exponential with the same normalization. These estimates are additional assumptions. Analytic continuation of a trajectory about a real turning point with zero velocity gives a locally real Newtonian trajectory by uniqueness of the initial-value problem. It does not control the full vertical segments or exclude other saddles.
* $k_2^{\rm sc}/k_2=1+O(h)$. For nonzero thermal closing profiles assume the two endpoint deformations of (3) are admissible, with exponentially small displaced vertical integrals after factoring out $k_2$. In the inward real coordinate $v\ge0$ let the normalized integrand $f_j/k_2$ have form $h^{-2}[D_J+O(v+h)]e^{-(|\alpha_J|v+O(v^2))/h}$ with phase bounded below by a positive multiple of $v$, and exponentially small tails away from zero. Here $D_J=\Delta(q_J^{\min})^2$, $\alpha_A=(V_B-V_A)(q_A^{\min})<0$, $\alpha_B=(V_A-V_B)(q_B^{\min})>0$. Use the negative real direction for $f_0$ and positive for $f_1$. Omit a vanishing profile.

Under these assumptions the leading closure and rate are
$$I_{\rm close}=-\frac{2 k_2}{h}\left(C_{\rm cl}+O(h)\right),\qquad C_{\rm cl}=a_0 D_A/\alpha_A+a_1 D_B/\alpha_B,\tag{4.8}$$
$$k_{4B}^{\rm sc}=-\frac{2k_2^{\rm sc}}{h}\left[H(h)+C_{\rm cl}\right],\qquad
\frac{k_{4B}^{\rm sc}}{k_{4B}}=1+O(h).\tag{5}$$
When both profiles vanish use $C_{\rm cl}=0$ and $I_{\rm close}=0$.

**Proof.** Scaling $v=ht$ in each endpoint integral gives its signed $D_J/(h\alpha_J)$ plus $O(1)$. The amplitude variation $O(v+h)$ generally contributes at relative order $h$ when $D_J\ne0$. Keeping only a quadratic phase correction cannot remove that term. For zero leading amplitude the additive bound is the one that applies. By (4), the rectangle is $-2k_2[H(h)+O(h\log(1/h))]/h$, including the uniform amplitude error. Insert this and (4.8) in (2) and use the assumed bounds on the other pieces. Since $H(h)\sim(g_*/c)\log(1/h)>0$, the full leading coefficient is negative for sufficiently small $h$. Replacing $k_2$ by its semiclassical approximation costs relative $O(h)$, yielding (5). This proof uses the explicit edge integrals in $H$. It makes no stronger accuracy claim for a finite-temperature diagonal interpolation.

## 5. Finite checks and limitations

The script compares selected finite models, including older diagonal and Bessel interpolations. The model comparisons are independent numerical evidence. They do not validate every analytic hypothesis or measure the asymptotic error of (5) directly.

* **Linear crossings.** For positive parallel slopes $\kappa_B>\kappa_A$ the scaled times $z_0=au,z_1=-bv$ give the elementary identity
$$E(\tau_0^* u, \tau_1^* v) = \frac{\hbar\tilde{\beta}^3}{16}\,u(2-u)\,v(2-v) \ge 0, \qquad \tilde{\beta} = \beta\left[\frac{\hbar^2\kappa_{\mathrm{A}}^2\kappa_{\mathrm{B}}^2}{2m(\kappa_{\mathrm{A}}-\kappa_{\mathrm{B}})^2}\right]^{1/3} > 0,$$
  Thus the nonnegative exponent factors as $uv$ times a strictly positive smooth function on the unit square. The orientation contributes $-ab$. The script compares the rectangle with the Dawson formula on five grid points. The largest observed relative Taylor-interpolation error is about 2.702%.
* **Gaussian-Ohmic spin-boson example.** The Gaussian cutoff gives an entire harmonic $Q$ by compact domination of the frequency integral. At $\Lambda=1$, $\epsilon=2.5$, $\omega_c=2$, $B=1.5$ the sampled actions are $0.478011<0.677455<0.956021$ for $S_2,S_{4A},2S_2$. At $h=0.1$ and finite cutoff $T=3.5$ direct and deformed quadratures including the closing pieces differ relatively by $1.89\times10^{-11}$.
* **Open-channel comparison.** The potentials and coupling are
$$V_{\mathrm{A}}(q) = e^{-0.8 q}, \qquad V_{\mathrm{B}}(q) = 2 e^{-1.6 q} - 1, \qquad \Delta(q) = e^{-0.8 q}.$$
  Numerov integration uses a finite box $[-1.2,26]$ with matched scattering data and 24 energy nodes per chosen energy interval. The maximum Wronskian diagnostic on the two-bounce nodes at $h=0.00625$ is $0.04146045$. Halving the spatial step reduces it to $0.02109045$. The fine-grid worst node is at $E=0.730050$ and contributes about $4.85\times10^{-7}$ of the weighted B sum. The weighted B sum changes by $5.54\times10^{-6}$ relatively, with fine-grid non-Condon interpolation error $-0.03274314$. This test keeps both the box and the energy grid fixed and supplies no uniform continuum error bound.
* **Hessian samples.** At $(N_A,N_B)=(12,6)$ and $f=1,2,3$ the discrete four-bounce indices are $15,27,39$. The reduced and full fluctuation determinants give prefactors agreeing within $10^{-10}$ on these cases.

## References

1. G. Trenins and J. O. Richardson, "Nonadiabatic instanton rate theory beyond the golden-rule limit," *J. Chem. Phys.* **156**, 174115 (2022); https://doi.org/10.1063/5.0088518 ; https://arxiv.org/abs/2202.08874
2. E. R. Heller and J. O. Richardson, "Instanton formulation of Fermi's golden rule in the Marcus inverted regime," *J. Chem. Phys.* **152**, 034106 (2020); https://doi.org/10.1063/1.5137823 ; https://arxiv.org/abs/1911.06730
3. T. P. Fay, "Extending non-adiabatic rate theory to strong electronic couplings in the Marcus inverted regime," *J. Chem. Phys.* **161**, 014101 (2024); https://doi.org/10.1063/5.0218653 ; https://arxiv.org/abs/2407.01323
4. R. A. Zarotiadis, J. E. Lawrence, and J. O. Richardson, "Nonadiabatic ring-polymer instanton rate theory: A generalized dividing-surface approach," *J. Chem. Phys.* **163**, 044114 (2025); https://doi.org/10.1063/5.0279454
