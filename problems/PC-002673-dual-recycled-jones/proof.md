# Classical force from birefringence fluctuations in a dual-recycled interferometer

Qingyun Qian and Huai-Ming Yu

## Result and scope

[PC-2673](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2673) asks for a model, with no prescribed mirror maps or material noise spectra. We give a frequency-dependent transfer operator from maps and cross spectra to polarization losses, detected phase, circulating powers, four forces and displacements. It is exact for the finite optical network below to first order in **temporal fluctuations** about an arbitrary static Jones map. We apply it to a fully specified synthetic two-dimensional example. The large static retardances intentionally give a poor operating point for a detector. The numerical results illustrate a coupling mechanism and do not estimate the noise budget of an existing instrument.

One consequence is a test for force hidden from a phase monitor. At 100 Hz in our example 74.78% of the differential force **power spectrum** remains after the optimal linear subtraction using even noiseless single-channel phase data. A constructive drive cancels the measured phase while producing $5.6331\times10^{-15}$ N per unit spectral input norm. Independently, removing the recycling polarization splits increases the predicted force amplitude by 21.96% while reducing the phase amplitude by 7.03%.

[Freise and Strain](https://doi.org/10.12942/lrr-2010-1) give background on interferometer optics. [Michimura et al.](https://arxiv.org/pdf/2308.00150#page=10) pose the extensions of a small-birefringence calculation. [Kuramoto et al.](https://arxiv.org/abs/2512.19476) treat a nonperturbative cavity. [Wang et al.](https://arxiv.org/abs/2606.08943) give a way to simulate a spatial Jones map using coupled scalar fields. We work directly with vector fields and close the longitudinal dynamical force loop through both recycling ports. The test for a hidden force uses these same complex response matrices.

![Noise comparison](spectra.png)

## 1. Carrier at all ports

Fields have Euclidean norm in $\sqrt{\mathrm W}$. Each port has two polarizations and a common orthonormal transverse representation. Positive displacement points along each arm from the splitter toward the end. Use reciprocal reference frames so backward matrices transpose, with image flips absorbed into the coordinate maps. The Fourier convention is $e^{-i\Omega t}$. A delay $\tau$ contributes $e^{i\Omega\tau}$.

Stack the two ports in each of the following vectors. External fields $s,o$ are incident on and leaving the power and signal recycling mirrors. Arm fields $u,v$ point to and away from the exterior input test mass (ITM) faces. Intracavity fields $a,b$ leave and approach the inside ITM faces. The end test mass (ETM) incident field is $e$. Let $r_R$ and $t_R$ be real diagonal recycling amplitudes with $r_R^2+t_R^2=I$. With $L$ the one-way short propagation and $B$ the central splitter from recycling to arm ports,
$$
 Q=B L r_R L^T B^T,\quad O=t_R L^T B^T,\qquad
 u=d+Qv,\quad d=B L t_R s,\quad o=Ov-r_R s.
$$
Our $L$ is symmetric. A lossless birefringent splitter is obtained by surrounding the normalized two-port Hadamard by local unitary Jones plates on both sides. Different plates act on the two branches. More general measured lossless transmission and reflection blocks can be used as $B$ with the same backward convention. Neither polarization nor the symmetric/antisymmetric arm combinations need diagonalize $Q$.

For a retarder with differential phase $\eta$ and local axis $\theta$, write
$$
 J(\eta,\theta)=I\cos(\eta/2)+i\sin(\eta/2)
 \begin{pmatrix}\cos2\theta&\sin2\theta\\\sin2\theta&-\cos2\theta\end{pmatrix}.
$$
All entries can vary with position. Each ITM is the reciprocal two-port
$$
 S_i=\operatorname{diag}(U_i^T,C_i^T)
 \begin{pmatrix}-r_i I&t_i I\\t_i I&r_i I\end{pmatrix}
 \operatorname{diag}(U_i,C_i).
$$
Here $U$ is the one-pass substrate, $C$ an effective coating half-retarder on the arm side, $r_i^2+t_i^2=1$. Both reflection and transmission contain the plates. Stacking the two mirrors by port type gives $S$. Translation $x_I$ multiplies the two reflection blocks by $e^{\pm2ikx_I}$ respectively and leaves transmission unchanged. Each perfect ETM has reflection $M_i=e^{2ikx_{E_i}}J_i$. With $D$ the one-way arm propagator, $e=Da,\ b=Ea,\ E=D^T M D$. These formulas assume negligible propagation time within a plate and neglect order $v/c$ Doppler changes in optical power.

At the carrier set all audio frequencies to zero. The simultaneous scattering solution is
$$
 y_0=\binom{v_0}{a_0}=
 [I-S\,\mathrm{diag}(Q_0,E_0)]^{-1} S\binom{d_0}{0}. \tag{1}
$$
Only the external laser is driven. The inverse includes all resonances, misalignments of optic axes, multiple returns through the splitter and arm asymmetries. It also gives the error signals for choosing an operating point if separate control laws are supplied. Constant offsets of the suspension cancel static forces here.

For any field $w$ define the orthogonal-polarization fraction $l_\perp=\|\Pi_\perp w\|^2/\|w\|^2$, with fixed laboratory axes. The additional aligned-polarization higher-mode fraction is $l_h=(\|\Pi_\parallel w\|^2-|g^\dagger w|^2)/\|w\|^2$, for the unit aligned fundamental $g$. An aligned mode cleaner rejects $l_\perp+l_h$. At the two external ports absolute loss of input power to the rejected polarization is $\sum_{i=P,S}\|\Pi_\perp o_i\|^2/P_{\rm in}$. Internal polarization conversion can be reversed on return and must not be summed as dissipation. All optics in the example conserve total power.

## 2. Two sidebands and the four-mass solution

Expand time-dependent retardance and axis perturbations on arbitrary spatial functions with real coefficients $z$. A discretized map may use one basis vector per pixel. In addition to the example's six retardance coordinates, axis noise is accommodated by differentiating $J$ in $\theta$,
$$
 J_\theta=2i\sin(\eta/2)
 \begin{pmatrix}-\sin2\theta&\cos2\theta\\\cos2\theta&\sin2\theta\end{pmatrix}.
$$
For each real drive coordinate $q$ in $(z,x)$ form $s_I=(\partial_q S)(u_0,b_0)^T$ and $s_E=(\partial_q M)e_0$. Keeping the source at its actual surface,
$$
 y_q(\Omega)=[I-S\,\mathrm{diag}(Q_\Omega,E_\Omega)]^{-1}
 \left[s_I+S\binom{0}{D_\Omega^T s_E}\right].\tag{2}
$$
Recover $u_q=Q_\Omega v_q$, $e_q=D_\Omega a_q$, $b_q=D_\Omega^T(Me_q+s_E)$ and $o_q=O_\Omega v_q$. The return delay of the ETM perturbation is one arm traversal. Extra fluctuating splitter or short paths may be included by differentiating their own scattering equations at the carrier and propagating their local sources to the relevant ports. More generally in a network $a=G a+d$ this adds $(I-G_\Omega)^{-1}(\delta G\,a_0+\delta d)$ with the downstream delays included.

For any port, the power response to the real drive is
$$
 P_{w,q}=w_0^\dagger w_q(+\Omega)+w_0^T w_q(-\Omega)^* .
$$
Write $h_q=g^\dagger o_{S,q}$, $h_0=g^\dagger o_{S,0}$. The phase response in radians is
$$
 H_q=\frac{h_q(+\Omega)/h_0-[h_q(-\Omega)/h_0]^*}{2i} .
$$
This uses the nonzero carrier in the detected mode. At an exact dark fringe one should use a specified homodyne quadrature with an external local oscillator instead. Keeping just the upper sideband would generally give a wrong phase and a wrong force.

By momentum balance in vacuum the force columns for each arm are
$$
 F_{I,q}=(P_{u,q}+P_{v,q}-P_{a,q}-P_{b,q})/c,\qquad F_{E,q}=2P_{e,q}/c .
$$
The ITM feels the external as well as the internal fields. With $F=[F_z,K]$, $H=[H_z,H_x]$ and mechanical compliance $\chi$, the closed solution is
$$
 G=(I-\chi K)^{-1},\qquad X=G\chi F_z,\qquad
 F_{\rm cl}=F_z+KX,\qquad H_{\rm cl}=H_z+H_x X.\tag{3}
$$
Here $X$ maps $z$ to the four displacements. Similarly $P_{e,z}+P_{e,x}X$ gives the fluctuating incident power on each ETM. Coordinates are $(I_X,I_Y,E_X,E_Y)$, with differential elongation row $d_L=(1,-1,-1,1)$. We report $d_LX$ and $d_L F_{\rm cl}$, the latter a signed sum of forces without a factor of one half. A prescribed differential free displacement on the end masses with column $v_L=(0,0,-1/2,1/2)^T$ has phase gain $H_xG v_L$. Dividing phase by this gain gives equivalent displacement noise, distinct from actual radiation-pressure motion.

For any one-sided cross spectrum $S_z=W W^\dagger$ the output cross spectrum is $A S_z A^\dagger$, for the desired stack of response rows $A$. For instance the phase PSD contains $2\Re[H_z S_z(H_x X)^\dagger]$ in addition to the direct and motion auto terms. This common classical drive precludes adding those two amplitudes in quadrature in general.

## 3. Stability and a force invisible to a phase monitor

The example admits a conservative stability check independent of a frequency sweep. For complex Laplace frequency in the closed right half-plane all delays contract. Write $R=\max r_R$, $r=\max r_i$, $t=\max t_i$, $t_*=\min t_i$. Close just the short feedback $u=Qv$ without sources, taking $b$ as input. Unitarity of $S$ gives
$$
 \|a\|^2\le\|b\|^2-(1-R^2)\|v\|^2,\qquad
 t_*\|b\|\le(1+rR)\|v\|.
$$
Thus the effective map from $b$ to $a$ has norm at most $q=\sqrt{1-(1-R^2)t_*^2/(1+rR)^2}<1$. This also proves existence of (1) and (2), since the ETM round trip is contractive and $rR<1$.

Put $U=\|u_0\|=\|v_0\|$, $A=\|a_0\|=\|b_0\|$. For unit Euclidean input in displacement coordinates, the separate source-norm bounds at the two ITM output vectors are $s_v=2k\sqrt{(rU)^2+(tA)^2}$ and $s_a=2k\sqrt2\,rA$. These follow by splitting exterior and interior displacement inputs and using Cauchy–Schwarz, including the ETM return. Closing first the short path and then the arms gives
$$
 a_*=\frac{s_a+tR s_v/(1-rR)}{1-q},\qquad
 v_*=\frac{s_v+t a_*}{1-rR}
$$
as bounds on the two response norms. Since the returning internal perturbation has norm at most $a_*+2kA$, the force formulas imply
$$
 \|K\|_2\le\frac{2}{c}
 \sqrt{\left[(1+R)U v_*+A(2a_*+2kA)\right]^2+(2Aa_*)^2}.
$$
The same bounds hold for the conjugate sideband continued as the conjugate transfer at conjugate Laplace frequency. Our stable controlled suspension is $\chi_j(s)=1/[m_j(s+2\pi f_s)^2]$. Multiplying the bound by $1/[\min(m_j)(2\pi f_s)^2]$ gives **0.61551** in the main example, below unity. The inverse in (3) therefore converges as a stable feedback expansion. None of these bounds requires the displacement response to be in phase with the drive.

Let $p=H_{\rm cl}W$ and $g_F=d_L F_{\rm cl}W$. The fraction of force PSD remaining under optimal frequency-by-frequency linear regression on the one phase channel is
$$
 R_{\rm miss}=1-\frac{|p g_F^\dagger|^2}{\|p\|^2\|g_F\|^2}.
$$
Indeed one minimizes $\|g_F-\alpha p\|^2$. Equivalently, for $P=I-p^\dagger p/\|p\|^2$, the largest force invisible to phase at unit whitened spectral norm is $\|g_F P\|$, attained by $P g_F^\dagger/\|g_F P\|$ when nonzero. A complex positive-frequency drive is realized with its conjugate at negative frequency. This result requires no Gaussian assumption. It concerns a single linear phase monitor and allows noncausal regression, so a causal linear subtraction on that monitor alone cannot have lower integrated residual power.

## 4. Reproducible operating point

The following choices define an example, independent of measured spectra. Code is in [verify.py](verify.py). Distances are in m, angles in radians. Carrier wavelength is 1064 nm, input power 125 W in the aligned fundamental at the power port. The signal input has zero classical amplitude.

* Use $n$ nodes per axis in a Gauss–Hermite representation. With $x,y$ dimensionless beam coordinates, weight $e^{-x^2-y^2}$, the discrete transform is the tensor product of normalized Hermite polynomials evaluated at the nodes times square roots of quadrature weights. Propagation in this orthonormal basis has diagonal phase $\varphi-\gamma(m+n')+\sigma j$ for transverse orders $m,n'$ and polarization $j=0,1$, plus the one-way audio delay. This describes matched paraxial relays, with Gouy phases given independently of longitudinal carrier tuning. Pixel plates are unitary pointwise. Spatial truncation is checked below.
* X and Y arms have lengths $(4000,3996)$, ITM power transmissions $(0.105,0.13)$, one-way carrier detunings $(0.054,-0.043)$, Gouy phases $(0.64,0.70)$ and zero propagation split. The PR and SR paths have lengths $(56,49)$, mirror amplitude reflections $(0.78,0.62)$, one-way detunings $(0.18,-0.31)$, Gouy phases $(0.17,0.21)$ and one-way polarization splits $(0.51,-0.39)$. The reverse traversal adds the same phases.
* The splitter matrix is $\mathrm{diag}(J(0.19,0.54),J(-0.12,1.04))\,H_2\,\mathrm{diag}(J(0.08,0.11),J(0.14,0.80))$, where $H_2$ is the normalized Hadamard acting on the two paths. The four suspension masses are $(40,42,41,40)$ kg and $f_s=4$ Hz. Only the four test masses move. The splitter and recycling mirrors are rigid references.
* Set $j=0,1$ in arms X,Y respectively. Use $(a,b)=(x,y)$ in X and $(a,b)=(y,-x)$ in Y as spatial arguments in this paragraph only. With $z$ indexed from zero, specify the retardances and axes by
$$
 \begin{aligned}
 U_j&=J(1.27-0.51j+0.33a+0.14b+z_j(1+0.17b),\,0.66+0.64j+0.17b),\\
 C_j&=J([0.33-0.57j+0.052b+0.022a+z_{2+j}(1+0.25a)]/2,\,-0.44+0.67j+0.13a),\\
 M_j&=J(-0.25+0.42j+0.032a-0.018b+z_{4+j}(1-0.21b),\,-0.39+0.54j+0.09b).
 \end{aligned}
$$
* The six one-sided amplitude inputs are $10^{-8}(1,0.9,0.05,0.06,0.04,0.03)$ rad$/\sqrt{\rm Hz}$ in the illustrated band. Denote this vector by $\nu$. Start with $W=\mathrm{diag}(\nu)$, change $W_{1,0}$ to $0.68\nu_1 e^{i\Omega(0.0018\ {\rm s})}$ and $W_{1,1}$ to $\nu_1\sqrt{1-0.68^2}$. This is a correlated substrate example with a delayed common component. Other material physics enters through different $W$ or map coordinates.

## 5. Outputs and checks

At $n=15$ the two external powers sum to 125 W to numerical precision. The rejected external orthogonal polarization carries 3.0212% of the input power. The following are **fractions of each row's power**.

| Carrier field | Power (W) | Cross polarization | Aligned higher modes |
|---|---:|---:|---:|
| X forward | 125.49587 | 0.269673 | 0.0012860 |
| Y forward | 81.96947 | 0.284760 | 0.0002204 |
| Power output | 123.36444 | 0.025277 | 0.0008492 |
| Signal output | 1.63556 | 0.402461 | 0.156314 |

One-sided amplitude spectra at the same resolution, per $\sqrt{\rm Hz}$, follow. The phase from motion and the total phase use the signal-port aligned fundamental.

| Hz | X power (W) | Y power (W) | Total phase (rad) | Phase from motion (rad) | Signed-sum force ASD (N) | Differential motion (m) |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 8.08651e-7 | 6.23536e-7 | 1.03771e-8 | 7.07161e-12 | 6.87947e-15 | 1.04968e-19 |
| 100 | 7.64899e-7 | 6.42233e-7 | 8.64103e-9 | 3.09535e-14 | 6.51397e-15 | 4.06289e-22 |
| 800 | 1.54991e-6 | 1.94589e-6 | 2.27586e-8 | 1.46250e-14 | 2.19447e-14 | 2.12685e-23 |

At 100 Hz the gain is $4.44366\times10^7$ rad/m and the equivalent displacement is $1.94458\times10^{-16}$ m$/\sqrt{\rm Hz}$. Direct optical phase dominates the readout. At 5 Hz the fixed-mirror force is $6.87173\times10^{-15}$ N$/\sqrt{\rm Hz}$ and the phase cross term is $-2.99317\times10^{-20}$ rad$^2$/Hz. The two effects of the same fluctuations are correlated.

[The frequency sweep](spectra.csv) uses $n=9$, 92 frequencies from 5 to 2000 Hz, four settings and no retuning. At 100 Hz the ratios to the full calculation are

| Modification | Phase ASD | Force ASD | Differential motion ASD |
|---|---:|---:|---:|
| Uniform plates at their centers, including drive profiles | 0.77883 | 0.98990 | 0.98902 |
| Set PR/SR polarization splits to zero | 0.92968 | 1.21958 | 1.22496 |
| Replace the splitter by the bare Hadamard | 0.68212 | 0.94495 | 0.94602 |

[The hidden-force test](diagnostic.txt) gives $R_{\rm miss}=0.641886,0.747818,0.276086$ at 5, 100 and 800 Hz. At 100 Hz the six complex physical inputs are printed in the file. Their motion-induced phase cancels a direct phase of about $(1.33359+0.07274i)\times10^{-14}$ radians at unit spectral norm. The differential displacement remains $3.49356\times10^{-22}$ m in that normalization. The very small numerical phase residual measures linear-algebra cancellation, with no claim of such precision in a physical instrument.

**Validation.** [The run log](check_output.txt) reports refinement from 5 through 15 nodes per axis. From 13 to 15 the largest relative change across the twelve response quantities at the three tabulated frequencies is $3.44\times10^{-8}$ or less. For the carrier table it is below $5.1\times10^{-6}$. These are sampled convergence checks. The test suite checks carrier conservation, reciprocity of the mirror blocks, all ten DC derivatives against independent re-solves of (1), agreement with 2,800 successive feedback iterations at 77 Hz, negative-frequency reality, and reduction of uniform plates to one transverse mode. [diagnostic.py](diagnostic.py) independently solves in force coordinates and checks the hidden-force formula using a null-space basis. Code uses central differences of local elements with step $10^{-5}$ rad in retardance or reflected phase. The DC comparison uses $2\times10^{-6}$ rad on the whole interferometer.

This solves the requested classical optical and longitudinal optomechanical modeling task within the specified paraxial, thin-element, small-fluctuation framework. Additional suspension modes, imperfect absorption, quantum input fields, thermal lens feedback, finite optic thickness delays and alignment controls would require their own response data. A site prediction specifically needs calibrated maps, lock settings and temporal cross spectra.


## Two-sided coating perturbation at fixed substrate

For the general ITM replace $U$ in the congruence for $S_i$ by $L=FU$, leaving the **physical** one-pass substrate $U$ fixed. $F$ is a coating half-retarder seen from the substrate side. $C$ is the arm-side half-retarder. For a single coating coordinate $q$ let $F=J((f_0+q f_1)/2,\theta_f)$ and $C=J((c_0+q c_1)/2,\theta_c)$, with spatially varying profiles. No commutation of the substrate with the coating is assumed. If $H_\theta$ denotes the real matrix in the definition of $J$, then $L'=i f_1 H_{\theta_f}L/4$ and $C'=i c_1 H_{\theta_c}C/4$. At zero translation the three distinct block derivatives are
$$
 V'=-r(L'^TL+L^TL'),\quad A'=r(C'^TC+C^TC'),\quad
 B'=t(L'^TC+L^TC').
$$
The reverse transmission derivative is $(B')^T$. Here $B'$ denotes a local ITM transmission derivative only. Insert these four blocks **together** into one column of the source in (2). The same carrier solve, delays, momentum balance and mechanical feedback apply. The full matrix is symmetric and unitary by congruence with unitary plates, hence $S^\dagger S'+S'^\dagger S=0$. With aligned axes the substrate-side and arm-side reflected differential phases are $2\eta_U+f$ and $c$, while transmission has their half-sum. This realizes the phase constraint of [Michimura et al., Eqs. 2–4 and Section IV](https://arxiv.org/pdf/2308.00150), up to the chosen phase reference. Independent sensitivity profiles permit a nonzero coating derivative on either face without changing $U$.

The original tables and spectra specialize to $F=I$. In the added example choose $f_0=0.18-0.02j+0.03b$ and $f_1=0.6c_1$ in arm $j=0,1$, with $\theta_f=\theta_c$, $a,b$ as in the code. These are synthetic coefficients. Run **python3 both.py** for a separate 100 Hz response and analytic versus finite-difference comparisons, including all four scattering blocks, the DC phase and forces, and the 77 Hz echo series. See [output](both.txt).
