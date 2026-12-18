# A geometry-dependent slip test for an already nucleated band

The following is a falsifiable post-nucleation mechanism. It treats a single dominant band crossing a prismatic gauge and separates tensile opening from unloading. It requires independently measured band properties at the preparation and temperature of interest.

## Project the loading train onto slip

Let $A,H,E$ be the original gauge cross section, length and Young modulus. Measure the series compliance $C_m$ of grips and frame at the slip timescale. Use the magnitude of axial load $F$ and the imposed displacement in its direction. The band normal makes angle $\theta$ with the axis, so $n=|\cos\theta|$, $c=\sin\theta$, band area $A_b=A/n$ and axial displacement increment $c\,d\delta$ for tangent slip $d\delta$. Require the band to fit entirely inside the gauge. For a round gauge of diameter $D$ this needs axial room $D\tan\theta$. Neglect transverse constraint away from the platens. At fixed actuator position
$$F=F_0-c\delta/(H/(EA)+C_m).$$
Work per unit band area is $(Fc/A_b)d\delta$, giving resolved shear $cn F/A$. Signed normal tension is $s n^2 F/A$, $s=+1$ for tension and $-1$ for compression.

Use an opening-sensitive yield surface with effective drive shear plus $\mu$ times normal tension. Positive $\mu$ models the reduction of resistance by tensile dilatation and the frictional increase under compression. Then
$$D_s(\delta)=D_{s0}-k_s\delta,\quad
D_{s0}=n(c+s\mu n)F_0/A,\qquad
k_s=\frac{nc(c+s\mu n)}{H/E+A C_m}.$$
Require $c>\mu n$ and continued load contact. Here normal stress modulates the flow threshold, not the actuator work. For a constrained geometry replace $k_s$ by the measured negative derivative of the same resolved drive at fixed actuator displacement, including the normal-stress response. This is why a free cylinder and a confined compression specimen need not share a size curve.

## Stability and rupture are different boundaries

Use a drained or effectively isothermal slip law with viscosity $\eta>0$ and measured weakening
$$\eta\dot\delta=[D_s(\delta)-R(\delta)]_+,\quad
R(\delta)=R_p-W\min(\delta,d_w),\qquad R_r=R_p-Wd_w>0.$$
Let $e=D_{s0}-R_p>0$ be the overload at the start of an event. At $e=0$ take a seed and a one-sided limit. While weakening the net drive is $e+(W-k_s)\delta$. Thus a quasistatically traversable weakening branch requires $k_s>W$. The fixed-displacement arrest slip is
$$\delta_a=
\begin{cases}
e/(k_s-W)& k_s>W,\ e\le (k_s-W)d_w,\\
(e+Wd_w)/k_s&\text{otherwise}.
\end{cases}$$
This is the first zero of a continuous piecewise linear drive, approached asymptotically. For $k_s<W$ an infinitesimal seed can therefore produce a finite slip burst even when subsequent unloading arrests it. Under load control $k_s=0$ no such arrest occurs. A displacement ramp can resume motion on a stable branch. Inertia can overshoot these overdamped thresholds.

Model a through-band fracture by a local damage integral
$$\mathcal D(\delta)=\int_0^\delta
\frac{1+\alpha [s n^2 F(u)/A]_+/\sigma_*}{d_0}\,du.$$
Here $d_0$ is critical sliding displacement without opening, and $\alpha/\sigma_*$ describes enhancement of cavity growth by tensile normal traction. Obtain them by confined and tensile slip tests or direct band-opening measurements, not by fitting the same size trend. This minimal law assumes failure of the load path once the cross-section-spanning band reaches unit damage. For compression $\mathcal D=\delta/d_0$. For tension the extra term is $\alpha n^2(F_0\delta-c\delta^2/[2(H/(EA)+C_m)])/(A\sigma_*d_0)$ up to unloading. If $\mathcal D(\delta_a)>1$ fracture precedes arrest. If smaller, the event arrests. Equality is marginal. Additional geometric loss of overlap or platen contact should stop the calculation at its own measured slip limit.

## Predicted size and mode contrasts

For similar gauges $H\propto D$, $A\propto D^2$, so reducing diameter raises $k_s$ with fixed machine compliance and angle. With a rigid frame at fixed $H$ the pure area effect vanishes. The stable threshold is $H/E+A C_m<nc(c+s\mu n)/W$. Critical diameter for fracture instead follows from the damage test. In particular, take identical $45^\circ$ bands with $\mu=0$, scaled $E=100$, $C_m=0$, $R_p=2$, $W=d_w=1$, $e=.1$, $d_0=2$ and $\alpha/\sigma_*=1$. At $H=50$ both reach $\delta_a=1.1$. Compression damage is .55, whereas tension gives $[1.1+2.1(1.1)-1.1^2/2]/2>1$. At $H=20$ both arrest early, and at $H=100$ both reach rupture. Varying frame compliance at fixed gauge tests the unloading explanation independently of flaw-count statistics. A change of angle, nucleation overload distribution, constraint or thermal softening can change the ordering. The model predicts conditional outcomes given these inputs rather than a universal size in micrometers.
