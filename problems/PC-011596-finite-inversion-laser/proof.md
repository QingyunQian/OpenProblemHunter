# A finite-window comparison with two dynamical populations

I answer the existence question in the local, large-photon-number Langevin regime. At the specified two stable bias points the same output estimator gives an input-referred standard deviation ratio **below 1/4**. Both settings are charged a long identical settling interval. This advantage does not apply to optimal use of the entire observation path.

## Model and comparison

Scale fields by $\sqrt N$, set $R=r^2$, $0<r<1$, and rotate the phase of the second cavity to write coherent coupling as a real antisymmetric pair. In common rate units the drift is
$$
\dot a=(G-4+i\delta)a-rb,\quad
\dot b=ra-Hb,\quad
\tau\dot G=2(4+R)/(1+|a|^2)-G,\quad
\tau\dot H=1/2+(1+R)/(2(1+|b|^2))-H,\qquad \tau=1/10 .
$$
Gain and absorption biases can be set separately. At zero signal $(a,b,G,H)=(1,r,4+R,1)$, and the monitored output coupler on the first cavity has amplitude loss one of the total four. Thus both have nominal output flux $2N$. At $R=1$ the saturated field matrix is nonzero and squares to zero. Compare $R=399/400$ with $R=1/4$. Use a shift $\delta$ only of the first resonance. The noiseless initial point is the unshifted bias, with its phase chosen as reference.

Specify the following noise in the symmetrically ordered, quantum-limited linear-noise convention. Independent vacuum quadratures of unit white spectrum enter each real and imaginary field component with coefficient $\sqrt{s/(2N)}$ per channel of amplitude rate $s$. Gain conjugates its incident field, leaving that variance unchanged. Use rates $G,1,3$ on the first and $H$ on the second, with independent material noise allowed in the real population equations. Include independent bounded, mean-zero telegraph fluctuations of fractional size $0.01/\sqrt N$, unit flip rate, on the gain pump and on the real coupling (both occurrences). There is no amplitude-phase conversion factor. These latter two disturbances drive only the amplitude block to first order. The operating comparison uses ideal heterodyne detection of the output, including the extra independent vacuum. This is a specified semiclassical laser noise model.

## Stability with finite inversion times

For real amplitude perturbations eliminate the two population variables in the characteristic determinant, retaining the denominator factors. The resulting quartic is
$$
[(s-R)(1+\tau s)+4+R][(s+1)(1+\tau s)-R/(1+R)]+R(1+\tau s)^2 .
$$
For coefficients $a,b,c,d,e$ in descending order, the supplied rational check verifies positivity and $bc-ad>0$, $(bc-ad)d-b^2e>0$ at both settings and at one. The phase block has the global neutral mode and a relative eigenvalue $-C$, $C=1-R$. Thus the two compared oscillations are orbitally stable. At coalescence the relative eigenvalue vanishes. Operation exactly there is excluded. Stability also holds for sufficiently small signal by continuation on the phase quotient.

## Signal and emitted-field noise

Work in scaled fluctuations, with $\delta=\theta/\sqrt N$. Let $\phi=\sqrt N\,\operatorname{Im}a$, $\psi=\sqrt N\,\operatorname{Im}b/r$ to first order, and $d=\phi-\psi$. Then
$$
d\phi=(\theta+R d)\,dt+dA,\qquad
d(d)=(\theta-Cd)\,dt+dA-dB .
$$
Here $A,B$ are independent Brownian noises with variance rates $q_a=(8+R)/2$, $q_b=1/(2R)$. The scaled, normalized output phase record satisfies
$$
dY=\phi\,dt+(dW_v-dW_o)/\sqrt8,
$$
where $W_o$ is the output-port input vacuum already present in $dA$ with coefficient $1/\sqrt2$, and $W_v$ is independent image-band vacuum. Indeed the output field is $\sqrt2\,a$ minus the input vacuum in physical units, with quadrature standard deviation $1/2$ per square-root bandwidth. The normalization divides by $\sqrt2$ after field fluctuations are scaled. The shared vacuum is not counted as independent twice.

Switch on the shift at time zero. Wait $W=4000$ at **both** settings, then difference the mean phases in adjacent unit windows. Write $h=-1$ on the first, $+1$ on the second, zero otherwise. The statistic is $Z=\int h\,dY$. Its signal part is equivalently the integral of $d\phi$ against the triangular weight $w(s)=\int_s^\infty h(t)\,dt$ of area one and squared integral $2/3$. Its slope is
$$
S=E[Z]/\theta=\int w(t)(1-R e^{-Ct})/C\,dt.
$$
Thus estimate the resonance shift by $Z/(\sqrt N S)$, using the same unit-window frequency estimator with the appropriate calibration.

For completeness an exact leading variance uses $K(s)=R\int_s^\infty w(t)e^{-C(t-s)}dt$ for $s\ge0$. Stochastic Fubini gives
$$
N\operatorname{Var}(\widehat\delta)=S^{-2}\int_0^\infty
[q_a(w+K)^2+q_b K^2+h^2/4-(w+K)h/2]\,ds .
$$
The cross term comes from $W_o$. This formula assumes initially zero fluctuation. An equilibrated initial relative phase adds its variance times $K(0)^2/S^2$ in the scaled variance.

## Separated bounds

At the near setting the standard deviation of $Z$ is at most
$$
\sqrt{2q_a/3}+R\sqrt{(q_a+q_b)/(2C)}+\sqrt{1/2}<2+32+1=35 .
$$
This is the triangle inequality in mean square applied to the direct noise, the weighted relative phase and the two readout vacua. The relative phase variance never exceeds its stationary value. Also $S\ge(1-e^{-10})/C>(1-2^{-10})/C$. The near scaled variance is below $1/125$. Far away, the independent image vacuum alone gives $\operatorname{Var}Z\ge1/4$ and $S\le1/C$, so the far scaled variance is at least $9/64$. The strict factor follows even without exploiting favorable readout correlations.

## Asymptotic interpretation

The equations above are exact for the linear-noise model. They also give leading local mean-square errors in a smooth small-noise rate-equation completion over this **fixed** horizon. For example drive the displayed nonlinear equations by the stated quadrature diffusions and telegraph modulation with fixed initial bias. On a compact neighborhood of the bias all coefficients have bounded first and second derivatives. Stop on exit, extend coefficients smoothly outside, and apply the integral equation, the martingale maximal inequality and Gronwall. For each fixed bounded $\theta$ the fourth moment of the maximum deviation is $O(N^{-2})$ and the scaled deviation minus the displayed linearization tends to zero in mean square by Taylor's formula. The second-order drift remainder in scaled variables is bounded by a constant times $\sqrt N$ times the squared deviation. The same argument handles the noise coefficient by Itô isometry. One can clip the final estimate at fixed physical detuning to bound the exit contribution to the scaled risk by $O(N^{-1})$. Thus strict separation persists at sufficiently large matched nominal output. This gives no finite-power universal threshold.

The comparison capitalizes on a slow relative phase built up during a long wait and then read over a short interval. It neither grants free settling to the near device nor asserts a singular improvement in the long-time information rate. Pump-induced dispersive shifts, colored phase noise, and estimation using the settling record would be different specifications.
