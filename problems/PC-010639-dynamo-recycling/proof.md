# When removing folds helps and when current sheets become a sink

I separate a measured energy identity from a causal, two-population closure. The latter gives a threshold, a rate derivative and a saturation test in terms of quantities obtainable from tagged flows. The dimensionless examples are model predictions. Reconnection speed by itself cannot determine the sign.

## The comparison to make

Use a periodic domain, negligible displacement current, $e=B^2/(2\mu_0)$, and $R=E+u\times B$ for a specified bulk velocity. Induction and the magnetic divergence constraint imply
$$\partial_t e+\nabla\cdot(eu+R\times B/\mu_0)
=B_i B_j\partial_j u_i/\mu_0-e\nabla\cdot u-J\cdot R.$$
Thus for volume integral $M$,
$$\log[M(t)/M(0)]=\int_0^t(\Sigma-D)ds,$$
where the two rates are integrated stretching plus compression, and integrated nonideal work, each divided by $M$. In matched runs using the same mechanical forcing law, facilitation means an increase in the integrated first rate larger than the increase in the second. Compare the *subsequent* stretching as well as the instantaneous sheet loss. Use an ensemble of paired initial data for a mean logarithmic comparison. If electromagnetic wave energy matters one must instead retain full Poynting balance.

The identity prevents attributing every $J\cdot E$ peak to dissipation. Test connectivity changes separately by field-line mapping in three dimensions or flux transfer across X points in two. Integrating the local equation over moving masks adds the boundary flux with the mask velocity subtracted. Dropping that flux would confuse transport of folded field with local loss. Resistive $R=\eta_{\rm el}J$ has positive work. A pure Hall term has zero work, and pressure-tensor and inertial contributions need not be positive separately. In a kinetic budget track species energy transfer and boundary export too. When comparing different nonideal laws the identity measures the total effect of the intervention. Isolating topology requires showing that restored stretching follows reconnected flux, rather than merely a change in forcing or viscosity.

## A soluble selection rule

At the forcing-dependent stretching scale separate energy $X$ in stretchable segments from $Y$ in stressed folds with negligible further net stretching. Model successive intervals by rates per unit time
$$\dot X=(s-k-qr)X+(1-l)rY,\qquad
\dot Y=kX-(r+d)Y.$$
Here $s$ is net productive stretching excluding the explicitly counted losses, $k$ the rate of folding into the inactive population, $d>0$ other fold loss, $r$ the processing rate of the folds by reconnection, $0\le l<1$ the fraction of processed energy lost, and $qr$ a rate of destruction of still productive structures. Require $k>0,q\ge0$. These terms can be tested by following magnetic energy through tagged folds and their outflows over a strain time, correcting for mask flux and within-class work. The closure assumes time-homogeneous rates in a growth stage and that a single residence time describes each population. In particular the returning fraction means restored **stretchability**, not mere reclassification of magnetic energy. It implies the exact closure budget $\dot M=sX-qrX-(d+lr)Y$.

For $r>0$ the dominant real growth exponent $\lambda$ has a positive eigenvector and solves
$$\lambda=s-k-qr+{(1-l)kr\over\lambda+r+d}.$$
The right side decreases with $\lambda$ above $-r-d$. Growth therefore requires
$$s>s_c(r)=k+qr-(1-l)kr/(r+d).$$
Implicit differentiation at fixed forcing and other rates gives
$$\operatorname{sign}\lambda'=\operatorname{sign}\{(1-l)k(\lambda+d)-q(\lambda+r+d)^2\}.$$
Thus in a growing folded field, targeted low-loss processing helps, while large indiscriminate losses can overwhelm the recovered stretching. In the fast limit the return saturates and any fixed $q>0$ eventually penalizes the threshold. At marginal growth the minimum $s_c$ occurs at $r=\max(0,\sqrt{(1-l)kd/q}-d)$ for $q>0$. If other coefficients vary with the intervention, differentiate the full equation including those changes or use the paired energy identity. The partial derivative alone is then insufficient.

For example with Lorentz feedback $s=s_0/(1+M/M_*)$ and fixed positive $s_c<s_0$, the equilibrium satisfies
$$M/M_*=s_0/s_c-1,\qquad Y/X=k/(r+d).$$
The frozen two-by-two generator there has zero dominant eigenvalue and negative trace. Feedback adds $Xs'(M)(1,1)$ to the first row. It makes the trace more negative and increases the determinant by $-Xs'(M)(r+d+k)>0$, proving local stability. The fraction $(qr+lrY/X)/s_c$ of gross production then lost to the two reconnection channels distinguishes reconnection-controlled balance from other saturation. A small fraction indicates that reconnection may organize geometry while other losses set the energy.

## Scale separation

For a sheet of length $L_s$ processing a width $w$, take $r\sim v_{\rm in}/w$ times its exposure fraction. In laminar incompressible resistive balance $v_{\rm in} L_s\simeq v_A\delta$, $v_{\rm in}\simeq\eta_m/\delta$, so $v_{\rm in}/v_A\simeq S_s^{-1/2}$ for $S_s=L_s v_A/\eta_m$. With fixed geometry this makes recycling slow at high Lundquist number. Shrinking $w$, multiple sheets or fast plasmoid and kinetic inflows can reverse this estimate. Compare $r/k$ using the *measured* geometry. When diffusion or kinetic scales are well below the stretching scale, processing can be selective (small $q$) if sheets form chiefly in folds. When sheets invade the energy-containing stretching structures $q$ can grow. The dissipation regime changes $l,d$ as well. Scale separation alone enforces none of those correlations. This explains why early coalescence assisting a seed and late loss near equipartition can coexist without a universal critical Lundquist number.

The check compares both eigenvalue formulas, their derivative signs and the nonlinear equilibrium.
