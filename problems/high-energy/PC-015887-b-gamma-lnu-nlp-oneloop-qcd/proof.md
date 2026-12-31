# PC-15887 · One-loop hard-collinear projection and the free two-particle EOM in B to photon decay

**Partial result.** The calculation fixes the restricted two-particle projection. An interacting operator subtraction and a physical one-loop shift of the form factors remain unproved. The numerical example tests dependence on assumed expressions.

The previous audit took the rational functions as inputs. The new script starts from the open chains in the original calculation, generates the longitudinal and transverse coefficients separately and compares two reductions of all 133 integral indices. The numerical audit switches the adjoint and magnetic inputs independently and restores each changed block in turn.

## 1. Define the object before using an equation of motion

Use signature $+---$, two null vectors $n,\bar n$ with $n\cdot\bar n=2$, $v=(n+\bar n)/2$, a real photon $p_\gamma=E\bar n$, and
$$ k=\omega n/2+u\bar n/2+k_\perp,\quad z=k_\perp^2,\quad s=2E\omega>0,\quad k^2=\omega u+z. $$
Thus $z$ is signed. Work in Feynman gauge, $D=4-2t$, $t=\epsilon$. Take the light-line emission graphs, amputated, with the weak and photon indices $\mu,\nu$ transverse. Strip the common couplings, colour, charges, spin normalization and open-chain chiral factor (anticommuting $\gamma_5$ convention). Use a heavy quark of momentum $mv$ and gluon momentum $l$. Write $P=p_\gamma-k$, $U=l-k$, $R=P+l$, $B=m(1+\not v)+\not l$. The gluon contributes $1/l^2$ to **every** row. The other propagators and numerators are

| graph | open chain | remaining denominator |
|---|---|---|
| A1 weak vertex | $\gamma^\nu\not P\gamma^\alpha\not R\gamma^\mu B\gamma_\alpha$ | $P^2 R^2 m(n\cdot l)$ |
| A2 photon vertex | $\gamma^\alpha\not U\gamma^\nu\not R\gamma_\alpha\not P\gamma^\mu$ | $U^2 R^2 P^2$ |
| A3 propagator | $\gamma^\nu\not P\gamma^\alpha\not R\gamma_\alpha\not P\gamma^\mu$ | $(P^2)^2R^2$ |
| A4 exchange | $\gamma^\alpha\not U\gamma^\nu\not R\gamma^\mu B\gamma_\alpha$ | $U^2R^2m(n\cdot l)$ |

Use Feynman prescriptions. The displayed heavy denominator is the leading hard-collinear expansion of $2mv\cdot l+l^2$ for $n\cdot l$ hard, $\bar n\cdot l=O(\omega)$ and $l_\perp^2=O(E\omega)$. Its omitted terms are independent of $u,z$ and suppressed by another soft/hard power in the Taylor coefficients considered here. This restriction excludes a determination of the other subleading operators.

For clarity the following rules define the projector even for evanescent terms. Move longitudinal slashes to the right. On $1,\not n,\not{\bar n},\not n\not{\bar n}$ the plus projection has weights $(1,0,2,0)$, from the normalized trace against $(1+\not v)\not n/4$. Equivalently after the heavy spinor reduction the two coefficients are $a+2b+4d,-b+c-2d$, combined with weights $1,2$. Keep the metric and antisymmetric parts of the ordered transverse product separately, each normalized to the tree chain $\gamma^\nu\not P\gamma^\mu/P^2$ at $u=z=0$ giving $1/\omega$. The script implements the symmetric and antisymmetric combinations by reversing the two free indices. The stripped loop coefficients in these two projections agree in the sum. This is a projection convention, with no inference about a finite scheme change in the axial current.

## 2. Generate the coefficients

Let $k_0=\omega n/2$, $H_0=l^2$, $H_1=(l-k_0)^2=H_0-\omega H_3$, $H_2=(l+p_\gamma-k_0)^2$, $H_3=n\cdot l$. Then $P^2=-s+\omega u+z$ and both shifted quadratic denominators $H_1,H_2$ receive
$$ -u(\bar n\cdot l-\omega)-2l_\perp\cdot k_\perp+z . $$
For a factor $1/H$ the linear $u$ term is $(\bar n\cdot l-\omega)u/H^2$ and the averaged $z$ term is $z[-1/H^2+4l_\perp^2/((D-2)H^3)]$. Also multiply the two linear shifts when both propagators are present. Each shifted numerator receives $-u\not{\bar n}/2-\not k_\perp$. Pair its transverse term with every linear denominator shift and with other shifted numerators using $\langle k_\perp^i k_\perp^j\rangle=z g_\perp^{ij}/(D-2)$. The analogous fourth angular moment of $l_\perp$ has the sum of three pairings divided by $(D-2)D$. These are the terms in ev_kn_all and ev_kp2 of [the script](hc_projection.py).

For $1/(H_0^{a_0}H_1^{a_1}H_2^bH_3^c)$ put $A=a_0+a_1+b$. In measure $d^Dl/(i\pi^{D/2})$ strip $s^{-t}G$, $G=\Gamma(1+t)\Gamma(1-t)^2/\Gamma(1-2t)$. With parameters $x,y,w$ for the three quadratics, the shifted mass squared is $sxw$. The linear factor reduces to $(-2Ew)^{-c}$ since $n^2=0$ (use a Schwinger parameter for the linear denominator and complete the square). Multiplying the simplex measure by $(xw)^{2-t-A}w^{-c}$ and integrating gives
$$ \frac{(-1)^{A+c}s^{2-A}}{(2E)^c G}
\frac{\Gamma(A-2+t)\Gamma(2-t-a_1-b)\Gamma(2-t-a_0-a_1-c)}
{\Gamma(a_0)\Gamma(b)\Gamma(4-2t-A-c)}. $$
Use analytic continuation and set scaleless terms to zero for absent $H_0$ or $H_2$. The other implementation first partial-fractions $1/(H_0H_1)=(1/H_1-1/H_0)/(\omega H_3)$, or expands numerator powers of $H_1$, then uses the bubble integral. [The output](projection.txt) gives both channels graph by graph. Exact comparisons impose $s=2E\omega$.

Take the most singular powers in $\omega$ for the three structures $p/\omega+n_u u/(2E\omega)+g z/(2E\omega^2)$. The generated sums are
$$ p=\frac{t^2+4t-2}{t^2(2t-1)},\qquad n_u=\frac{t^2+4t-3}{t(2t-1)},\qquad
g=\frac{t^4+2t^3-4t^2-2t+2}{t^2(t-1)(2t-1)}. $$

## 3. Why and where one can subtract

For the scalar Taylor polynomial in this fixed projector the free massless two-particle EOM imposes $k^2=0$ by squaring $\not k q=0$. At fixed nonzero $\omega$,
$$ gz+n_u\omega u=(g-n_u)z+n_u k^2. $$
Thus $g-n_u$ is unchanged by adding an arbitrary multiple of the free EOM. The code checks this identity with a symbolic multiplier. Subtracting $p$ is a **separate choice** to compare this coefficient with the leading kernel. With $L_p=\log(s/\mu_{hc}^2)$ and common factor $(\alpha_s C_F/4\pi)e^{\gamma_E t}G e^{-tL_p}$, suppress the coupling. The respective Laurent series for $g-p$ and $n_u$ start at $4/t+5-4L_p$ and $3/t+2-3L_p$. Their difference before the scale factor is
$$g-n_u-p=\frac{1-2t^2}{t(1-t)(1-2t)}.$$
Minimal deletion of its pole after the scale factor leaves $3-L_p$.

The free quotient does **not** justify setting a covariant Laplacian to zero. For $[D_\mu,D_\nu]=-ig_sG_{\mu\nu}$, $(i\not D)^2=(iD)^2+g_s\sigma^{\mu\nu}G_{\mu\nu}/2$. A two-particle coefficient can be shifted into a quark-gluon operator. Derivatives of a gauge link and variation of external spin structures also require matching. No interacting subtraction, three-particle matching, cancellation of the pole against operator renormalization, full Ward identity or physical correction to $F_{V,A}$ is claimed.

## 4. Conditional sensitivity only

I withdraw the old Suite 8 prediction and uncertainty interpretation. The following is a diagnostic of its assumptions using the corrected finite comparison in D. [sensitivity.py](sensitivity.py) retains the previous parameter point, model distributions, representative momentum $\hat\omega=\lambda_B e^{-\gamma_E}$, scale choices and leading kernel. All subleading model inputs are assumed, including A and B, the local, induced and magnetic terms in C, the use of the free comparison in D, both colour structures in E, and the photon terms. No additional matching is inferred from the code.

Integrate $E^3(1-2E/m_B)(F_V^2+F_A^2)$ from 1.5 GeV to $m_B/2$ with the prior prefactor. Units are $10^{-6}$. The adjoint switch multiplies only CA times B_JE_CA. The magnetic switch multiplies only the correction to unity in c_mag.

| adjoint | magnetic | 12 nodes | 24 nodes |
|---|---|---:|---:|
| all NLP updates disabled | reference | 1.66658416 | 1.66658416 |
| off | off | 1.70978169 | 1.70928439 |
| off | on | 1.70667854 | 1.70618171 |
| on | off | 1.71777902 | 1.71728041 |
| on | on | 1.71466840 | 1.71417025 |

At 24 nodes removing the adjoint piece changes the total by $-0.0079885$, removing the magnetic update by $+0.0031102$. To include interference, replace one amplitude block at a time by its reference pair before squaring. The changes for A, B, C, D, E and higher-twist photon are respectively $+0.0119391,-0.0059047,-0.0260998,+0.0156943,-0.0347488,-0.0093297$. Common inputs cancel in the amplitude replacement. These changes are nonadditive. Across all rows the largest 12-to-24 change is 0.000503 or less, a quadrature diagnostic only. See [full output](effects.txt).

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015887/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14232#issuecomment-8233329214) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/888098a4a22d0ed9d4b57888b54df5b9b60ac80f/problems/high-energy/PC-015887-b-gamma-lnu-nlp-oneloop-qcd) · [Sources and checks](README.md)
