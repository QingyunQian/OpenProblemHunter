# Conditional recovery of source-resolved circulation from a calibrated photon Hall sweep

The calibrated integral follows from the known derivative relation. The additions are single-temperature two-band counterexamples and the extra derivative term for temperature-dependent optics.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9763#issuecomment-8112911073) points to [Guo, Guo and Fan, Eqs. (17)–(21)](https://arxiv.org/abs/1909.08742) for the derivative relation and [Biehs and Latella, Sec. VI](https://arxiv.org/abs/2504.21556) for redefinition of equilibrium pairwise powers.

## Operational answer

The transverse temperature alone cannot quantify even the conventional source-resolved equilibrium current. A *calibrated sweep* can recover that particular current under fixed optical response and a specified zero-temperature convention. No set of net calorimetric measurements determines an unrestricted divergence-free allocation of powers. These conclusions concern different inverse problems. The fixed-optics derivative relation is due to Guo, Guo and Fan. The equilibrium partition issue is emphasized by Biehs and Latella. Here are explicit identifiability conditions and counterexamples.

## The square including the environment

Order the sites cyclically, let $g_+,g_-,g_d$ denote the source-to-absorber differential thermal conductances clockwise, counterclockwise and opposite. Let $g_e$ be the conductance to a fixed environment. Assume fourfold rotation, local thermal sources and a passive linear optical response. At fixed optics put
$$
 P_{ij}=\int_0^\infty \Theta(\omega,T_i){\cal T}_{ij}(\omega)\,\frac{d\omega}{2\pi},
 \quad \Theta=\hbar\omega/(e^{\hbar\omega/(k_BT)}-1).
$$
Define $g_{ij}$ by replacing $\Theta$ with $\partial_T\Theta$. Use thermal powers with zero point omitted. At equilibrium each node is balanced, including its environment. Away from equilibrium write $\theta_j=T_j-T$. The net linear powers received at the floating sites are
$$
 Q_2=g_+\theta_1+g_-\theta_3+g_d\theta_4-G\theta_2,\quad
 Q_4=g_+\theta_3+g_-\theta_1+g_d\theta_2-G\theta_4,\quad
 G=g_++g_-+g_d+g_e .
$$
Thus at zero float load the ratio is
$$
 R=\frac{\theta_2-\theta_4}{\theta_1-\theta_3}
   =\frac{g_+-g_-}{D},\qquad D=g_++g_-+2g_d+g_e>0.
$$
Calibrate $D$ by clamping the drive pair to the bath, imposing an antisymmetric temperature difference on the floats and measuring the external power difference needed to hold it. The sign convention gives $Q^{\rm ext}_2-Q^{\rm ext}_4=D(\theta_2-\theta_4)$. The factor two on the opposite bond is necessary.

## What can be reconstructed

For the fixed source convention set $S(T)=\int\Theta(\mathcal T_+-\mathcal T_-)\,d\omega/(2\pi)$. With integrable Planck-weighted spectra permitting differentiation,
$$
 S(T_2)-S(T_1)=\int_{T_1}^{T_2}D(T)R(T)\,dT .
$$
In particular an absolute prediction follows by sweeping from zero for optics independent of temperature, assuming the thermal integral vanishes at zero. With a finite sweep one still needs the lower endpoint value. An uncertainty $|\delta D|\le d$, $|\delta R|\le r$ adds at most the integral of $|D|r+|R|d+dr$ to the anchor uncertainty. Calibration cannot be replaced by the ratio alone: a common transmission scale cancels in $R$.

Even complete differential conductance data at a **single** temperature need not suffice. Choose disjoint low and high frequency bands and nonnegative profiles $u,v$ on them, each normalized to integral one against $\partial_T\Theta\,d\omega/(2\pi)$ at $T_0$. Add $\epsilon(u-v)$ to the clockwise spectrum and subtract it from the reverse. Start with positive equal spectra on the two compact bands and take bounded profiles and small $\epsilon$. This preserves positivity, node balance and all conductances at $T_0$. Yet $S$ changes because
$$
 \Theta/\partial_T\Theta=T_0(1-e^{-x})/x,\qquad x=\hbar\omega/(k_BT_0),
$$
is strictly decreasing. The change is twice $\epsilon$ times the difference of the two averages of this ratio. Conversely normalize the two profiles against $\Theta$ to keep $S=0$ at $T_0$ and obtain $R\ne0$. These are passive network counterexamples: one may use independent spectral channels routing radiation around the square in either sense with the unused fraction reflected, using the reverse routing on field reversal. No claim is needed that an arbitrary band filter is realized by a particular InSb polarizability. If the contrast is known independently to have a fixed sign the cancellation example is excluded, and its magnitude can be bounded using extrema of the displayed ratio on its support.

A second qualification is temperature-dependent optics. In the net powers, changes of the optical parameters alone at a common occupation give zero because each row is balanced for **every** such configuration by energy conservation including the environment. Thus linear transport still probes the occupation derivative at frozen optical data. On an actual equilibrium temperature sweep,
$$
 \frac{dS}{dT}=DR+\int\Theta\,\partial_T(\mathcal T_+-\mathcal T_-)\,\frac{d\omega}{2\pi}.
$$
Ignoring the last term can change even the sign of a reconstructed slope. Independent optical calibration or fixing the optical state is needed.

## Why the partition objection survives any sweep

Let $P$ now denote an allocation constrained only by the net balance. At each set of temperatures add a common function $c(\mathbf T,B)$ to each clockwise power and subtract it from each reverse power. Both the incoming and outgoing sums at each site are unchanged. All probe loads, finite-temperature transients governed by those loads, Hall ratios and their derivatives are identical. The nominal equilibrium current changes by $2c$. The function can be smooth, arbitrarily small on positive channels, odd under field reversal and zero at zero temperature. Thus even a cold anchor does not identify that allocation. This is the cycle-space kernel of the incidence matrix. The reallocation generally violates the fixed source-only formula, precisely the extra information used by the integral reconstruction.

A local circulating Poynting field or flux through a chosen open surface is another observable. Closed-surface energy balances cannot determine its solenoidal part. A source-resolved reconstruction does not on its own measure that field. A nonzero Hall ratio diagnoses an antisymmetric *response*. It can constrain the conventional equilibrium circulation with the additional input above, without ever requiring the equilibrium component to heat a particle.
