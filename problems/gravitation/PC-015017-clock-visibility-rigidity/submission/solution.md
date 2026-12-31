# PC-15017 · What a finite visibility test certifies about both clock interferometers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Loss of spatial interference contrast from gravitational time dilation](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/)

**Partial result**

For a two-level clock, a test on three great circles with nine settings per circle forces the effective reference interference operator to be scalar and the signal operator to equal the predicted proper-time unitary up to scale, phase and adjoint. This converse permits arbitrary input-independent path-environment coupling. I give finite-error bounds, a height and hold-time protocol, and an indistinguishability construction showing what visibility alone cannot certify.

The fringe coefficients must be linear in the prepared state. Use balanced total detection or retain unnormalized fringe amplitudes. Input-dependent postselection or changing the apparatus between preparations can invalidate the test.

## 1. What is observable

For balanced paths use the output probability
$$
 P_+(\chi|\rho)=\tfrac12[1+\mathrm{Re}(e^{i\chi}\operatorname{tr}\rho A)] .
$$
For arm isometries $V_1,V_2$ into the joint clock, motion and environment space, $A=V_1^\dagger V_2$. One can purify the initial environment. Random phases or apparatus fluctuations independent of the prepared state can be averaged into $A$. The reference has its own unknown contraction $B$. Thus the two visibilities on a pure Bloch vector $n$ are
$$
 v_A(n)=|a_0+a\cdot n|,\qquad v_B(n)=|b_0+b\cdot n|,
$$
using the Pauli expansions of $A,B$ with complex coefficients. This assumes fixed apparatus in each scan and constant total detection. If the DC levels vary with state, use calibrated fringe amplitudes before dividing by the DC levels, or first verify constant throughput. Scan the path phase to get the amplitudes. Its unknown constant origin does not matter.

In the ideal experiment the unread clock contributes $\langle\psi|U_1^\dagger U_2|\psi\rangle$ and identical external overlap factors cancel against a reference with identical arm clock evolution. With gap $\hbar\omega$ and relative elapsed time $\Delta\tau$, discard a global phase to write $U=cI+i s Z$, where $c=\cos(\omega\Delta\tau/2)$ and $s=\sin(\omega\Delta\tau/2)$. Hence the prediction is
$$
 v_A^2=W(n)v_B^2,\qquad W(n)=c^2+s^2 n_z^2.
$$
This forward calculation assumes cancellation of the external factors. Here is a converse without that assumption.

## 2. Finite test

Assume $s\ne0$. On each of the three meridians
$$
 n=e_z\cos t+u\sin t,\quad u=e_x,e_y,(e_x+e_y)/\sqrt2
$$
use $t=2\pi j/9$ for $j=0,\ldots,8$. If the prediction holds exactly at these settings and some reference visibility is nonzero, then
$$
 B=b_0 I,\qquad A=e^{i\alpha}|b_0|\,U
 \quad\text{or}\quad A=e^{i\alpha}|b_0|\,U^\dagger.                \tag{1}
$$
The adjoint ambiguity is intrinsic to visibility. Agreement consequently extends to all inputs.

For the robust version let $\epsilon$ bound $|v_A^2-Wv_B^2|$ at all sampled points, including experimental uncertainty. Put $d=4\epsilon/s^2$, $r=|b_0|$, $h=\epsilon+32d$. Then throughout the Bloch ball
$$
 |v_B^2-r^2|\le32d,\qquad |v_A^2-r^2 W|\le 50h.                 \tag{2}
$$
In particular, a verified reference floor $v_B\ge v_*>0$ at the input of interest gives squared ratio error at most $(50h+32d)/v_*^2$. A single reference sample bounds $r^2$ by (2). The constants are conservative. The factor $1/s^2$ explains poor calibration leverage at small elapsed time differences. Each estimate uses the ideal qubit preparations or requires preparation errors to be added to the residual budget.

## 3. Proof

Treat complex coefficients as vectors in $\mathbb R^2$ with dot product $\mathrm{Re}(\bar z w)$. For any fringe $v$ let $G$ be the real Gram matrix of the three Pauli coefficients, $p_i$ their inner products with the scalar coefficient and $g$ its squared norm. Then
$$
 v^2=g+2p\cdot n+n^TGn,\qquad G\succeq0,\quad \operatorname{rank}G\le2.
$$
Use Fourier coefficients with weight $e^{-ikt}$. On a meridian the order-one coefficient is $p_z-i p_u$, and order two is $(G_{zz}-G_{uu})/4-iG_{zu}/2$. The residual has degree at most four, so nine samples recover its coefficients exactly and bound each by $\epsilon$. Its orders three and four are $-s^2/4$ times orders one and two, respectively, of $v_B^2$. Thus both latter coefficients have magnitude at most $d$.

For clarity, consider a general comparison to $g_*+n^TPn$ with $P=\beta e_ze_z^T$, $\beta\ge0$. Suppose the order-one and order-two differences on the three meridians have magnitudes at most $D$. Put $t_0=G_{zz}-\beta$. Then
$$
 |p_i|\le D,\qquad
 \|G-P-t_0 I\|_{\rm op}\le14D.
$$
Indeed the $x,y$ diagonal discrepancies are at most $4D$, the two $z$ cross entries at most $2D$, and using the diagonal meridian bounds $|G_{xy}|$ by $8D$. Apply the absolute row sum bound. Positivity on the $x$ axis gives $t_0\ge-4D$. A unit vector in the kernel of $G$ gives $t_0\le14D$ since $P$ is positive semidefinite. Thus $\|G-P\|_{\rm op}\le28D$.

Apply this first to $B$ with $\beta=0$, $g_*=r^2$, $D=d$. This gives the first bound in (2) since $2\sqrt3+28<32$. Now on the grid $|v_A^2-r^2W|\le h$. Apply the same comparison to $A$ with $D=h$, $\beta=r^2s^2$ and $g_*=r^2c^2$. Its constant Fourier discrepancy on the $xz$ meridian is at most $h$. As $(G_{xx}+G_{zz}-\beta)/2$ differs from $t_0$ by at most $2h$, this gives $|g-g_*|\le17h$. Adding the linear and quadratic bounds proves (2).

At zero residual the reference spatial Gram matrix vanishes and the signal has only a $Z$ component orthogonal, in the real plane, to its scalar coefficient. Their lengths are $r|s|$ and $r|c|$. This proves (1), including $c=0$. When $s=0$ identical arbitrary signal and reference operators pass, so that exception is necessary.

## 4. Separating gravity and checking the limitation

For stationary holds on vertically separated supports in a weak, nearly uniform field the leading proper-time difference is $g_{\rm lab}\Delta z\,T/c_{\rm light}^2$. More generally integrate $[\Delta\Phi-\Delta(v^2)/2]dt/c_{\rm light}^2$ in the same lab coordinates. For example, take a hypothetical optical gap $\omega/(2\pi)=4.30\times10^{14}$ Hz, $\Delta z=1$ m and $g_{\rm lab}=9.81$ m/s². A five-second hold predicts an equatorial ratio about $0.74$. The first zero occurs near $10.65$ s. These are design numbers with no assumption that such trapping and coherence have been achieved together.

Compare at least two hold lengths with matched splitting and recombination, and invert the height ordering, keeping the known internal eigenbasis fixed. For phase calibration keep the complex fringe quadratures for the two eigenstates. The difference of their arguments cancels any common path phase. Difference that quantity between the two hold lengths to cancel fixed transport offsets, then take half the difference between height orderings. With an unwrapped signed phase this yields $\omega g_{\rm lab}\Delta z\,\Delta T/c_{\rm light}^2$ up to sign convention and other shifts odd under height reversal. Interleave same-height and refocused reference trials. Monitor motional overlap and differential trap and magnetic shifts independently. If the net unaccounted differential phase is bounded by $b$ radians, the induced absolute error in $W$ is at most $b/2$ by differentiation. This can be added directly to $\epsilon$ since $v_B\le1$. Phase differencing presupposes stable relative phase calibration across the eigenstate preparations. Without it one can still use (2).

Even exact (1) does not establish microscopic origin. For any isometry $V_1$, choose an orthogonal copy $J$ of its input space in a larger output space and let
$$
 V_2=V_1 rU+J\sqrt{1-r^2}.
$$
This produces the target $A=rU$ irrespective of how the relative rotation is generated. A clock-dependent detuning tracking height and hold duration can reproduce it at zero proper-time difference. Likewise replacing $U$ by $I$ realizes the reference. Thus the converse certifies the effective overlaps, while an actual gravitational claim requires independent physical controls and data.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/)

M. Zych et al., [Quantum interferometric visibility as a witness of general relativistic proper time](https://arxiv.org/abs/1105.4531), for the ideal unread-clock prediction. A. Roura, [Gravitational redshift in quantum-clock interferometry](https://arxiv.org/abs/1810.06744), for differential timing and redshift control. [Quantum signatures of proper time in optical ion clocks](https://arxiv.org/abs/2509.09573) discusses motional and gravitational contributions. The finite visibility converse and its error estimates below concern the two effective interference operators.
