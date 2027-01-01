# PC-7400 · Membrane entrainment and a permeation threshold for Janus-driven tethers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[How enclosed Janus swimmers sustain the extension of lipid membrane tethers](https://openrsi.foundation/openrsi-physics/commons/p/PC-007400/)

**Partial result**

A translating fixed-shape cap draws a plug flux equal to the volume growth in a no-slip cylindrical shaft. Water permeation must replace the net deficit. In an illustrative 20 μm long, 0.25 μm radius DOPC shaft a deficit speed of 1 μm/s requires about 2.20 mOsm/L effective excess. A separate bending-force estimate constrains single-swimmer explanations.

Shaft sizes and deficit speeds are scenarios. The local effective osmolarity, membrane speed, cap geometry and pressure were not measured here. The calculation gives a necessary supply test for the specified geometry, not a determination of the in situ driving force.

## Area first

Let the cylindrical shaft have radius $a$, length $l$, and tip speed $U$ relative to the vesicle body. With a translating cap of fixed area and no local membrane storage, area balance requires $2\pi a U$ of bilayer per unit time. Local inextensibility on a fixed-radius cylinder gives constant axial wall speed $U$. This requires a membrane reservoir such as excess area on the body, with depletion time at most $A_{\rm spare}/(2\pi a U)$ at constant speed. Permeation alone cannot supply that area.

With no slip, the moving wall already contributes $\pi a^2 U$ of forward volume flux. A velocity towards the body in the swimmer frame is therefore insufficient evidence of a negative laboratory flux. The quantity to measure is the integrated deficit $Q_d=\pi a^2 U-Q(0)$, where $Q(0)$ is flux entering the shaft at the base in the body frame.

## A distributed supply bound

Use the lubrication limit, water viscosity $\mu$, hydraulic permeability $L_p$, constant effective osmotic pressure $\Pi$ (inside minus outside), and transmembrane hydrostatic pressure $p$. Put $q=Q-\pi a^2U$, $K=\pi a^4/(8\mu)$, $c=2\pi a L_p$. Outside the localized propulsion and cap regions the pressure-driven Poiseuille term and membrane filtration give
$$
q=-K p',\qquad q'=c(\Pi-p).
$$
Take $p(0)=p_0$ and zero relative flux at a closed nonpermeating translating cap. The solution has $\Pi-p(x)=(\Pi-p_0)\cosh((l-x)/\lambda)/\cosh(l/\lambda)$ with $\lambda=\sqrt{K/c}$. Thus the sustainable base deficit is
$$
Q_d=-q(0)=\sqrt{Kc}(\Pi-p_0)\tanh(l/\lambda).
$$
Equivalently define the missing speed $u_d=Q_d/(\pi a^2)$. With $L_p=P_f\bar V_w/(RT)$,
$$
\Delta C_{\rm eff}=\frac{\Pi-p_0}{RT}
=\frac{a u_d}{2l P_f\bar V_w}\frac{l/\lambda}{\tanh(l/\lambda)}.
$$
The pure area estimate is a lower bound. More generally integration of continuity gives $Q_d=\int_0^l 2\pi a L_p(\Pi(x)-p(x))\,dx$ even for distributed active slip, if the same cap condition holds. A permeating cap or changing cap volume adds its own term. A narrow annulus around a wrapped particle can greatly reduce hydraulic conductance.

## Numbers and a separate mechanical test

The experimental particles have diameter about one micrometre in DOPC. Vutukuri et al. report an effective propulsion scale near $0.1$ pN at free speeds around $15$ micrometres per second. That free speed should not be substituted for $u_d$. Use the independently published DOPC $P_f=0.0158$ cm/s as a reference, $\bar V_w=18$ cubic centimetres per mole, $303.15$ K and $\mu=0.8$ mPa s as illustrative fluid parameters. For $a=0.25$ micrometres the screening length is about 1040 micrometres. At $u_d=1$ micrometre per second the required effective osmolarity in mOsm/L is 8.79, 2.20 and 0.88 for lengths 5, 20 and 50 micrometres respectively. At the middle length, a stationary fluid column with $U=1$ requires 2.20, while an actual backward mean speed equal to $U$ doubles it. These estimates scale inversely with permeability in the short-shaft limit. Permeant fuel concentration need not be a sustained osmotic difference.

With zero spontaneous curvature, the uniform-shaft energy per length at prescribed pressure is $\pi\kappa/a+2\pi a\sigma-\pi a^2 p$. At negligible hydrostatic head and nonnegative tension, the bending term alone for a test $\kappa=8\times10^{-20}$ J and $a=0.25$ micrometres is about 1.01 pN. That is an order of magnitude above the cited single-particle propulsion scale. A force-free swimmer's confined traction, collective pushing, curvature preferences and pressure work therefore require separate accounting. One must not count the full osmotic head as a mechanical pressure while also assigning it to filtration. Resolving the experiment requires the membrane and fluid velocity profiles, local solute reflection and the actual shaft force balance together.

## Prior work on this problem

None

## Sources

[Official statement for PC-7400](https://openrsi.foundation/openrsi-physics/commons/p/PC-007400/)

- [arXiv 2411.19783](https://arxiv.org/abs/2411.19783)
- [Vutukuri et al., vesicle experiments](https://www.nature.com/articles/s41586-020-2730-x)
- [DOPC osmotic permeability](https://www.cmu.edu/biolphys/jfstn/PwaterExp.pdf)
