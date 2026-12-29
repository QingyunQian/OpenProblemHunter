# Coherent work on the resonance flanks and reversal at the cyclotron line centre

## A sign test with a specified velocity resolution

Use the setup of [the original calculation](https://arxiv.org/pdf/2507.19436), Eqs. (4)–(7), (11)–(14), Sec. V and Appendix B. Use units of ion gyrofrequency, thermal speed and gyroradius. Put \(P=.01,\ K=.525,\ w=.2665,\ T=2\pi/w,\ x=.1\). The two electric phasors are \(\epsilon (E_x,E_y,\pm E_z)\exp[i(Px\pm Kz-wt)]\), with \(E_x=1\), taking real parts. Multiply by the one-period sine-squared turn-on starting at \(-4T\), then hold at full strength. Correlate from 0 to \(2T\). The reference amplitude is \(\epsilon=.02\) per mode.

Use the **net** perpendicular correlation at \(v_z=u\), i.e. integrate the gyrotropic correlation over transverse velocity with its area measure. By integration by parts this equals the time average of

\[
\int d^2 v_\perp\,{\bf E}_\perp\cdot{\bf v}_\perp f({\bf v})
\]

in ion work units, with density normalized to one. No boundary contribution survives a Maxwellian tail. This eliminates the opposite low- and high-\(v_\perp\) lobes of the derivative diagnostic in a controlled way. Below we multiply this net work by \(\sqrt{\pi}/\epsilon^2\). We give point values as well as integrals in \(u\) because "near a resonance" does not define a unique integration band. For \(u<0\) the forward wave resonates, for \(u>0\) the backward wave does.

## Why phases survive

Write \(M(s){\bf v}\) for the velocity a time \(s\) back on a guide-field helix. Its transverse block is the rotation through \(+s\). Set \(L=P(\sin s,\cos s-1)\). A backward displacement produces the factor \(\exp[-i(L\cdot{\bf v}_\perp + Kus)]\) for the forward wave. Linearizing around \(F_0=\pi^{-3/2}\exp(-v^2)\) gives its contribution to \(f_1\) as

\[
2\epsilon F_0\Re\left[e^{i(Px+Kz-wt)}
\int_0^{6T} g(t-s)e^{i(w-Ku)s-i L\cdot{\bf v}_\perp}
(M(s){\bf v})\cdot{\bf E}\,ds\right],
\]

with \(g\) the ramp extended by zero into the past. The magnetic perturbation does zero work on a radial distribution at this order. Reverse both \(K,E_z\) to get the other term. This calculation is linear in the distribution response. The work is quadratic.

For an explicit quadrature write \(Y=M^t{\bf E}\) and \(H_j=\langle g(t-s)e^{ijwt/2}\rangle_{0:2T}\). Define

\[
A(u)=\tfrac12\int_0^{6T} e^{i(w-Ku)s-|L|^2/4}
[H_0{\bf E}_\perp^*+e^{2iPx}H_{-4}{\bf E}_\perp]
\cdot[(I-LL^t/2)Y_\perp-iu L E_z]\,ds.
\]

This follows by differentiating the Maxwellian transverse Fourier transform twice. The small double-frequency term is retained. Multiplying by the standing field gives the exact linear-response work

\[
W(u,z)=e^{-u^2}\Re[(1+e^{2iKz})A(u)+(1+e^{-2iKz})A(-u)].
\]

For a pair \((-v,+v)\), \(v>0\), put \(S=e^{-v^2}\Re[A(-v)+A(v)]\), \(D=e^{-v^2}\Im[A(-v)-A(v)]\). The answers are
\((1+\cos 2Kz)S\mp\sin(2Kz)D\).
Dropping cross correlations leaves just \(S\) on both sides. The odd part is the phase quadrature of the driven current projected onto the other wave. It cancels in a spatial average and in the sum over the two sides. It vanishes at nodes and antinodes. This local energy exchange need not imply negative total damping.

The distinction between centre and flank can already be seen in the circular parallel limit. Then \(A(u)=\int H_0(s)e^{i(w-Ku-1)s}ds\). The resonant term at zero detuning is real positive, whereas a small detuning generates a large imaginary part since the drive acts for many gyroperiods. The perpendicular wave number and parallel electric field are retained in all results below.

## Polarization and linear results

For reproducibility the verifier independently solves the Maxwellian wave equation. For species with signed gyrofrequency \(o=1,-1836\), set \(r=|o|\) and \(M_o\) to the backward rotation through \(os\). With
\(d=(P\sin(os)/o,P(\cos(os)-1)/o,Ks)\) and \(k=(P,0,K)\), the electric-field matrix is

\[
 kk^t+[(10^{-4}\nu)^2-k^2]I+i\nu\sum_o r
 \int_0^\infty e^{i\nu s-rd^2/4}(I-rdd^t/2)M_o^t\,ds .
\]

Indeed the current is obtained by applying the same Gaussian moment calculation in all three directions, with thermal speed squared \(r\), charge squared over mass proportional to \(r\) and \(v_A=v_{ti}\). The Gaussian in \(Ks\) allows continuation to complex frequency. The left-handed root is \(\nu=.26654892-.07961177i\), with
\(E_y=.0003613-.9996386i,\ E_z=-.0029611+.0057887i\).
As in the prescribed-field calculation we drive at the stated **real** frequency without damping.

Each entry lists negative and positive \(u\), in that order. The two quadrature refinements agree to the displayed digits.

| \(z\) | linear at \(|u|=1.35\) | linear at \(|u|=(1-w)/K\) | linear integral per half-space |
|---:|---:|---:|---:|
| −2.9 | −1.12, 1.15 | .079, .061 | −.121, .129 |
| −1.4 | −8.36, 14.99 | 16.67, 16.48 | −.350, 2.220 |
| .1 | 7.24, 4.78 | 30.02, 30.04 | 1.830, 1.559 |
| 1.6 | 14.35, −8.98 | 13.32, 13.51 | 2.041, −.527 |

The half-space quadrature stops at speed 6 where the Maxwellian factor is below \(3\times10^{-16}\). At 1.35 the incoherent term is 3.015 and the odd coefficient is −11.734. For a symmetric band \(1.30<|u|<1.50\) the linear work on the negative side at −1.4 is **positive** (.756). A negative half-space integral alone would therefore fail to settle the line-centre question.

## Finite-amplitude intervention

For an independent check the embedded C++ code integrates the full characteristics backward. It alternates exact guide-field streaming and rotation with a midpoint wave kick (electric half-impulses bracketing a Boris rotation by the wave field). The magnetic phasors are \(k_\pm\times E_\pm/\nu\), with the same real-frequency drive and ramp. The last free half-step can be omitted or extended since only the initial speed enters \(F_0\). Subtraction of the final Maxwellian removes a zero-work background. We integrate radius by Gauss–Legendre on [0,4], gyroangle uniformly, and use left endpoints in time as in the reference. See the captured refinements, including all 80 source time slices at line centre. These are numerical sign tests, not high-precision amplitude estimates.

| \(z\) | full orbit at centre, .02 | same drive with wave magnetic force disabled |
|---:|---:|---:|
| −2.9 | −.360, .370 | .078, .060 |
| −1.4 | −2.60, 5.20 | 16.15, 15.93 |
| .1 | 2.83, 2.00 | 29.03, 29.06 |
| 1.6 | 4.91, −2.82 | 12.88, 13.10 |

The full signs persist at 1.35 and 4/3, the latter the nearest line-centre sample on an endpoint-inclusive 40-point grid from −4 to 4. The weak full-orbit control at amplitude \(5\times10^{-5}\) recovers the positive central signs and the asymmetric flank. Switching off the wave magnetic force is a diagnostic intervention in the particle equations, not a second Maxwell eigenmode.

The missing feedback is explicit in the Vlasov source \(-({\bf v}\times\delta{\bf B})\cdot\nabla_v(f-F_0)\). It redistributes an already perturbed distribution in pitch angle, altering parallel streaming, accumulated resonant phase and the current that does work. In particular \(\dot v_z\) contains \(v_x\delta B_y-v_y\delta B_x\), and the forward and backward transverse magnetic phasors have opposite signs. The magnetic field supplies no direct energy. The intervention identifies the importance of this trajectory feedback without claiming a unique higher harmonic or a trapping threshold.

Thus the qualitative asymmetry and even net loss near a resonance already occur in **linear** response. Reversal through the centre of the line at the published amplitude is a distinct **nonlinear** effect. The comparison addresses the net perpendicular work, not every pixel of a particular velocity derivative stencil.
