# Separating stream speed and pitch-angle scattering in the solar electron heat flux

## Result

Weaker scattering **can** steepen the decline at equal initial heat flux, but the effect can also reverse. In a focused, elastic kinetic model the reversal occurs even when the two winds have the same shape of the outward injection. In each such experiment fast and slow use a common shape. Which shape the pair shares matters. The ordering seen by Parker Solar Probe (PSP) persists in examples with either sign of the scattering effect. Thus that ordering does not identify the proposed cause.

The test below compares the central third moment with the entire electron bulk speed determined from the evolving distribution. It includes both an analytic stationary solution and a two-boundary calculation to isolate sensitivity to the injected pitch angles.

## 1. A steady kinetic pair

Take a radial field of magnitude proportional to \(r^{-2}\), \(x=r/r_0,\ r_0=5R_\odot\), and an attractive potential energy \(-W(r)\) for an electron, with \(W=W_0 x^{-p}\). Use energy units consistently (multiply quoted eV by the elementary charge for SI). Define
\[
E=mv^2/2-W,\quad \mu=v_\parallel/v,\quad
b=v/r+W'/(mv)=\frac vr\left(1-\frac{pW}{2(E+W)}\right).
\]
Here \(v\) is the speed in the solar frame and \(\mu\) is measured outward. The radial force is \(W'\), which is negative. Conservation of magnetic moment during flight gives \(\dot\mu=b(1-\mu^2)\). Use the steady transport equation at fixed \(E\),
\[
v\mu f_r+b(1-\mu^2)f_\mu
=D\,\partial_\mu[(1-\mu^2)f_\mu].
\tag{1}
\]
This is elastic pitch-angle diffusion in the solar frame, with a prescribed potential. For escaping electrons take \(D=b/A\) with \(A=3\) for strong scattering and \(A=12\) for weak scattering. The dipole collision relaxation rate is \(2D\). Since \(0<p<2\), the rate is positive at \(E>0\). For bound particles any nonnegative rate suffices for the isotropic solution below.

Take a core \(f_c=c(-E)^{2/p-3/2}{\bf1}_{E<0}\). It solves (1) exactly. Integrating over velocity with \(y=mv^2/(2W)\) gives a beta weight \(y^{1/2}(1-y)^{2/p-3/2}\). Hence the density is \(n_c=n_{c0}x^{-2}\), mean velocity zero in the solar frame, and one-component thermal energy \(T_c=m\langle v_z^2\rangle=W/(2/p+1)\). The core has an inward drift in the total bulk frame. Its contribution to heat flux is included.

For the suprathermal part let
\[
f_b=\frac{C\,\delta(E-E_b)}{r^2v^2}\exp(A\mu),\qquad E_b>0 .
\tag{2}
\]
Indeed \(v\partial_r\log(r^2v^2)=2b\) at fixed energy. Both sides of (1) become \(b[-2\mu+A(1-\mu^2)]f_b\). The shell is a monoenergetic test population. Positive superpositions in \(E_b\) also solve (1), and the strict inequalities below persist for a sufficiently narrow smooth energy band by continuity. Equation (2) fixes incoming as well as outgoing populations. Section 4 removes this convenient boundary condition.

**Why the scattering leverage is limited here.** Multiplying by \(r^2v^2\) and transforming to \(s=\log(rv/(r_0v_0))\), \(g=r^2v^2f_b\), yields
\[
\mu g_s=\partial_\mu[(1-\mu^2)(g_\mu/A-g)] .
\tag{3}
\]
The angular integral gives \(\partial_s\int\mu g\,d\mu=0\). Since \(v^2dv=(v/m)dE\), net number flux \(J\) on the shell scales as \(x^{-2}\), independent of the rate at fixed net injection. The solar-frame kinetic energy flux is \(J(E_b+W)\). Replacing the spacecraft heat flux by this quantity would remove much of the physics under test.

## 2. Normalize the two streams using the measured moment

Let \(L=\langle\mu\rangle_b\), \(K=\langle\mu^2\rangle_b\). For (2),
\(L=\coth A-1/A,\ K=1-2L/A\).
Choose a provisional base density of one particle per unit volume and base bulk speed \(u=300\) or 600 km/s. Hence
\[
J=u/x^2,\quad n_{c0}=1-\frac{u}{v_0L_0},\quad
n_b=\frac{J}{vL},\quad U=\frac{J}{n_c+n_b}.
\]
The same formulas use the local numerical moments for (3). Ion density and velocity may match these electron moments for quasineutral, current-free transport. The potential and ion dynamics are not solved self-consistently.

The field-aligned heat flux is \(q=(m/2)\int|\mathbf v-U\hat r|^2(v_\parallel-U)f\,d^3v\). Direct expansion gives
\[
\begin{split}
q_b &=\frac{mn_b}{2}
 \{(v^2+3U^2)vL-U[v^2(1+2K)+U^2]\},\\
q_c &=-\frac{mn_c}{2}U(U^2+5T_c/m).
\end{split}
\]
The sum is positive throughout the reported tests. Rescale both populations together by \(Q/q(1)\) in each run, where \(Q=0.035\ {\rm W\,m^{-2}}\) simply sets units. All normalized results are independent of \(Q\). This fixes both the desired bulk speed and heat flux initially. It allows the coronal densities to differ, as they must in this family. At fixed \(u\) the trial scattering exchange compares \(q(x)/q(1)\), so no uniform density normalization can create the effect.

## 3. Exact profiles and the causal control

Set \(W_0=250\) eV, \(E_b=470\) eV, \(p=1/2\). The physical pair uses 300 km/s with \(A=3\) and 600 km/s with \(A=12\). Their initial densities are 1309 and 697 cm\(^{-3}\) to the indicated precision. At 35 solar radii their speeds are about 299 and 597 km/s, with shell fractions 0.0316 and 0.0462. Compare the normalized solutions \(H_{u,A}(x)=q_{u,A}(x)/q_{u,A}(1)\).

| \(r/R_\odot\) | slow \(q\), W/m² | fast \(q\), W/m² | fast/slow | weak/strong at 600 km/s |
|---:|---:|---:|---:|---:|
| 5 | 0.035 | 0.035 | 1 | 1 |
| 15 | 0.003534 | 0.003528 | 0.99844 | 1.00110 |
| 35 | 0.0006183 | 0.0006169 | 0.99771 | 1.00175 |
| 70 | 0.0001503 | 0.0001499 | 0.99732 | 1.00216 |

At 35 solar radii the effective indices \(-\log H/\log x\) are 2.07414 and 2.07532. The fast wind declines slightly faster. But
\[
\frac{H_{600,12}}{H_{300,3}}
=\frac{H_{600,12}}{H_{600,3}}\frac{H_{600,3}}{H_{300,3}}
=1.0017491\times0.9959706 .
\]
The reduction in scattering actually **opposes** this ordering. Exchanging rates at 300 km/s also raises the normalized heat flux. Among the 27 combinations of \(W_0,E_b,p\) in the verifier the isolated ratios exceed one at 35 solar radii, even though the actual fast/slow ordering changes for some choices.

## 4. Common injection shape and a reversal test

In (2) the equilibrium angular distribution depends on \(A\). To test the sensitivity to incoming data, independently solve (3) with outward \(g(0,\mu>0)\propto\exp[B_0(\mu-1)]\) common in shape to all runs of a comparison, and no incident shell at \(x=20\). The amplitudes are again selected by the two constraints at the inner edge. The inward component there is computed, without imposing a reflected fraction.

The verifier uses angular finite volumes of width \(d=2/N\), \(6N\) uniform cells in \(s\), and upstream radial streaming in the direction of each \(\mu\). The positive-right angular flux between \(i\) and \(i+1\) is
\[
(1-\mu_{i+1/2}^2)
\frac{\exp(Ad)g_i-g_{i+1}}{\exp(Ad)-1}.
\]
This fits the equilibrium exponential exactly and tends to \((1-\mu^2)(g-g_\mu/A)\). Angular end fluxes vanish. Summing the discrete equations conserves the signed streaming flux, checked to relative range below \(10^{-8}\). The implicit linear system treats both signs of streaming together. The following ratios are at 35 solar radii.

| \(B_0\) | \(N\) | weak/strong at 300 | weak/strong at 600 | fast/slow |
|---:|---:|---:|---:|---:|
| 2 | 48 | 0.99936 | 0.99783 | 0.99558 |
| 2 | 96 | 0.99933 | 0.99776 | 0.99555 |
| 5 | 48 | 1.00121 | 1.00159 | 0.99670 |
| 5 | 96 | 1.00122 | 1.00159 | 0.99668 |
| 12 | 48 | 1.00203 | 1.00325 | 0.99886 |
| 12 | 96 | 1.00203 | 1.00324 | 0.99886 |

For broad outward injection (\(B_0=2\)) the proposed scattering effect occurs. Narrower injection reverses it. Each change from 48 to 96 cells is much smaller than the associated difference from one. Moving the outer edge from \(x=20\) to 40 in the \(B_0=5,\ N=48\) run leaves the weak/strong ratio above one (1.00193 at 600 km/s). Grid comparisons are numerical checks, not rigorous error intervals. In all cases angular redistribution changes both the shell density required for the same streaming flux and the angular pressure subtracted in the bulk frame. Changing the reflected angular distribution at the inner edge also changes the normalization.

## 5. Comparison and scope

Halekas et al. report decreasing heat flux in all speed bins and smaller heat flux in faster streams near the Sun. They discuss lower carrying capacity in the fast wind. The calculation reproduces the direction of the ordering in the reference pair but gives only a sub-percent separation, and the proposed scattering contribution has no robust sign. This is a negative test of sufficiency as a general explanation, with a positive regime specified above. It is not a quantitative fit to PSP. Farther out the indices quoted by Štverák et al. for the total heat flux are about 2.84 (slow) and 2.44 (fast), another reason not to infer the inner slope difference from an amplitude ordering.

Tang et al. varied scattering in a model including wave and collisional transport over 0.2–2.2 au and suggested the coronal comparison. The present test isolates elastic angular scattering. It neglects energy exchange with moving scatterers, a broadband halo, Parker-spiral effects and self-consistent wave and potential adjustment. It therefore does not rule out a larger effect in an inelastic or self-consistent model. Distinguishing a scattering explanation observationally requires inner-boundary pitch-angle and energy distributions, density and potential constraints, and the **fixed-speed scattering exchange** in addition to the fast/slow comparison. Equal coronal heat flux supplies only one scalar constraint.
