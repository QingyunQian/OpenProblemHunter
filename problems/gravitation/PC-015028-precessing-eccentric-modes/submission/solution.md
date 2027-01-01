# PC-15028 · A coherent eccentric and precessing tidal waveform with mode torque and radiative interference

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Dynamical neutron-star tides with orbital eccentricity and spin precession](https://openrsi.foundation/openrsi-physics/commons/p/PC-015028/)

**Full solution**

For the specified eccentric, precessing effective stars, both principal harmonics excite all five projections of the primary lower multiplet. The isolated m = 1 amplitudes at x = 0.09 are 0.002179 and 0.00004652 for N = 2 and 3. At equal time the endpoint twice-orbital phase derivative is +1.07296 rad and the strain phase derivative is −1.07391 rad for the chosen observer. These are weak-tide first variations, not a finite-strength merger forecast.

A leading weak-tide post-Newtonian prediction with specified effective stellar parameters, secular point dynamics and damping. No claim is made about nonlinear locking, detector significance or merger precision. The finite-time waveform integrals retain overlapping components. The simpler stationary-phase energy estimate only applies to isolated crossings.

## Specified binary and approximation

I use the weak-tide, slow-spin post-Newtonian (PN) limit of GR. The stars are specified by response parameters, as in the dynamical-tide effective action. The answer is an analytic time-domain waveform correction by quadrature. The regime is before contact and nonlinear saturation.

Set $G_{\rm Newton}=c=1$, $m_1=m_2=m=1.4M_\odot$, $M=2m$, $\mu=m/2$, $\eta=\mu/M$. Use spherical radii $6m$, moments of inertia $12m^3$, spin $S_1/m^2=0.06$ at tilt $\beta=\pi/3$ and $S_2=0$ initially, with pericentre along the projection of the spin in the orbital plane. Each model star has two quadrupole multiplets. In order of increasing frequency take
$$M\omega_b=(0.04,0.15),\quad \lambda_b/m^5=(0.5,300),\quad c_b=(1/2,1/2),\quad M\gamma_b=(10^{-6},10^{-5}).$$
These are illustrative weak buoyancy and strong fundamental responses, linear inertial spin splittings and internal amplitude decay constants. They specify an effective stellar model without assigning an equation of state to fitted constants. Assume the linear regime. One can scale all $\lambda_b$ by a common parameter $\varepsilon$ to define the precise first-variation prediction below.

Use secular point dynamics through 1PN with leading spin-orbit coupling, Newtonian orbit shapes and tidal gradients, leading spin and clock effects on mode frequencies, and leading quadrupole dissipation and emission. This retains secular phase splittings while dropping nonsecular 1PN corrections to amplitudes, higher point phases, spin squared terms and higher multipoles. It is a multiple-scale approximation, not a uniform high-precision phase template at merger.

Use Delaunay actions $\Lambda=\mu\sqrt{Ma}$, $G=\Lambda j$, $j=\sqrt{1-e^2}$, $x=M/a$, orbital angular momentum $\mathbf L=G\hat l$, and $n=\sqrt{M/a^3}$. Use the corresponding mean anomaly $l$, argument of pericentre and node with their ordinary canonical pairs (the node momentum is $L_z$). Evaluate $\mathbf r$ from eccentric anomaly $u-e\sin u=l$ and the rotating orbital axes. Set the initial mean anomaly to zero, $x=0.03$, $e=0.02$, and evolve up to background $x=0.09$. For example, take inertial axes initially along pericentre, transverse direction and normal, using a nonsingular rotated reference plane for canonical elements if needed. The Hamiltonian for the background is
$$H_0=\mu[-x/2+x^2((15-\eta)/8-3/j)]+K\mathbf L\cdot(\mathbf S_1+\mathbf S_2),\qquad K=\frac{7}{2a^3 j^3}.$$
Spins have angular momentum brackets. Add the leading secular point losses
$$\dot a=-\frac{64\eta M^3}{5a^3 j^7}(1+73e^2/24+37e^4/96),\quad
\dot e=-\frac{304\eta M^3 e}{15a^4 j^5}(1+121e^2/304). \tag{1}$$
These losses change the length of $\mathbf L$ along its axis. Use the Hamiltonian rates for the angles. Thus all background quantities follow from $dt=da/\dot a$, $de/da=\dot e/\dot a$ and rotations. No aligned-spin substitution is made.

## Mode and reaction equations

For each multiplet use a complex symmetric trace-free tensor $A$ with bracket $\{A,A^*\}=-i$ in a real orthonormal STF basis. Let $\mathcal R_v$ rotate both tensor indices infinitesimally by $v\times$, and define $v\cdot J_A=i A^*:\mathcal R_v A$. Define
$$Q=\sqrt{\varepsilon\lambda_b\omega_b}(A+A^*),\quad
E_{ij}=\frac{m}{r^3}(3\hat r_i\hat r_j-\delta_{ij}),\quad z=1-5x/8,\quad
V=K\mathbf L+c_b\mathbf S_{\rm star}/I_{\rm star}.$$
Here $z$ uses the orbit average of $1-m/r-v_{\rm star}^2/2$. Add to $H_0$ the sum
$$H_T=\sum_A\left[z\omega_b A^*:A+V\cdot J_A-\tfrac12 Q:E\right].\tag{2}$$
For a static nonspinning forcing with $z=1$ this gives $Q=\varepsilon\lambda_b E$. The Hamiltonian implies $\dot A=(-iz\omega_b+\mathcal R_V)A+i\sqrt{\varepsilon\lambda_b\omega_b}E/2$. Include $-\gamma_b A$ and deposit $2\gamma_b J_A$ in that star's mean spin. This models internal damping with angular momentum conserved and heat retained. Complementary thermal energy accounts for the mechanical energy loss. If one uses total measured damping rates instead, their radiative part must be removed before coupling to radiation.

Here is a specific dissipative prescription at the same leading radiation order. Write $I_o=\mu\,{\rm STF}(\mathbf r\mathbf r)$, $\mathcal I=I_o+\sum Q$. The Burke–Thorne reaction is generated by
$$H_D=\tfrac15\mathcal I:\mathcal I^{(5)}_{\rm fixed}.$$
In the bracket first hold the second factor fixed, then insert its order-reduced fifth derivative (differentiate with the conservative flow). This sign gives power $-\dot{\mathcal I}:\mathcal I^{(5)}/5$ and hence $-\mathcal I^{(3)}:\mathcal I^{(3)}/5$ up to total derivatives. On orbital variables subtract the point-only term $I_o:I_{o,0}^{(5)}/5$ by the same rule because (1) already contains its average. The subscript 0 means point dynamics at the current elements. In particular the change of the orbital fifth derivative from the tidal force is included. This specifies the choice to average the point losses only. It leaves the interference of orbital and mode radiation. The conservative angular momentum is exactly $\mathbf L+\sum \mathbf S+\sum J_A$ by rotational invariance of (2). Thus the torque need not be projected onto $\hat l$.

For example, an isolated positive-frequency harmonic of inertial frequency $\nu$ gives a rotating-wave amplitude damping contribution $\varepsilon\lambda_b\omega_b\nu^5/5$ from $H_D$, since $(-i\nu)^5=-i\nu^5$. It first affects the weak-tide waveform at the next order for fixed nonzero internal damping and finite observation. In a long-lived isolated line it can be kept in the exponential. It must not also be added as internal heat. At first variation the radiative orbital drive replaces $E$ by
$$E_{\rm eff}=E-\tfrac25 I_{o,0}^{(5)}.$$
All derivatives here may equivalently be taken as leading orbital derivatives for leading PN radiation accuracy.

## Excitation with simultaneous eccentricity and precession

Use a frozen-orbit **forced initial state** at $x_0=0.03$, with the stated spin, eccentricity and angles. On the two-angle torus of the conservative point orbit expand $T_m^*:(P^T E_{\rm eff}P)=\sum_{N,k}D_{Nkm}e^{-i(Nl+k\psi)}$. At the initial angles zero set
$$
a_{bm,0}=\frac{i\sqrt{\lambda_b\omega_b}}2\sum_{N,k}
\frac{D_{Nkm}}{\gamma_b+i(\nu_{bm}-N\dot l-k\dot\psi)} .
$$
This is the unique bounded solution obtained by forcing the frozen system from the infinite past with positive damping. It is an adiabatic initial condition for the evolving problem. It removes the switch-on transient of zero data, without asserting the absence of prior free oscillations in an actual binary. At zeroth tidal order both $\mathbf S_1$ and the orbital plane are carried by a rotating frame $P(t)$ with instantaneous angular velocity $K(\mathbf L+\mathbf S_1)$, even while its direction slowly changes. This follows from $\dot{\mathbf S}_1=K\mathbf L\times\mathbf S_1$ and $\dot{\hat l}=K\mathbf S_1\times\hat l$. In this frame $\hat l$ and the spin axis are fixed. Use normalized tensor harmonics $T_m$ referred to this fixed spin axis with $\mathcal R_{\hat S}T_m=-im T_m$, $m=-2,\ldots,2$ (in this section the harmonic label is distinguished from the stellar mass by its index position). The tensor rotation on the second star also uses the first spin as reference. The mode frequency in this frame is
$$\nu_{bm}=z\omega_b+m\sigma_b,\qquad
\sigma_b=(\delta_{{\rm star},1}c_b/I_1-K)|\mathbf S_1|.$$
Indeed $V-\Omega_P$ is exactly axial. For $a_{bm}=T_m^*:(P^T A P)/\sqrt\varepsilon$ the explicit excitation is
$$a_{bm}(t)=a_{bm,0}e^{-\gamma_b(t-t_0)-i\int_{t_0}^t\nu_{bm}(s)ds}+\frac{i\sqrt{\lambda_b\omega_b}}2\int_{t_0}^t
e^{-\gamma_b(t-t')-i\int_{t'}^t\nu_{bm}(s)ds}
T_m^*:(P^T E_{\rm eff}P)(t')dt'.\tag{3}$$
The unperturbed modal action is $\varepsilon|a_{bm}|^2$, with free rotating-frame modal energy $\varepsilon\nu_{bm}|a_{bm}|^2$. This is a finite chirp calculation and allows coherent interference, including overlap of lines. No stationary resonance approximation is necessary.

In the common rotating frame the pericentre angle $\psi$ from the initial pericentre and the mean anomaly satisfy
$$\dot\psi=3nx/j^2-3K\mathbf L\cdot\mathbf S_1/G-KG,\quad
\dot l=n[1+x(9/j-(15-\eta)/2)]-3K\mathbf L\cdot\mathbf S_1/\Lambda.$$
These are derivatives of $H_0$. In the first formula the $K\mathbf S_1$ rigid rotation of the eccentricity vector minus the frame rotation leaves $-K\mathbf L$. This subtraction also appears in $\sigma_b$. Mixing inertial and rotating frequencies would create fictitious splittings.

For an explicit spectral interpretation of (3) expand the orbital-frame tidal tensor into azimuths $k=0,\pm2$. If $T^{L}_k$ is the corresponding orbital-axis basis, define $C_k=T_k^{L*}:(3\hat x\hat x-1)$ with $\hat x$ the initial pericentre. Write $d_{mk}=T_m^*:T^{L}_k$ and
$$X_{Nk}=\frac1{2\pi}\int_0^{2\pi}(a/r)^3 e^{iNl-ik f(l)}dl,$$
where $f$ is true anomaly. The drive before the small radiation correction is
$$\frac{m_{\rm star}}{a^3}\sum_{N,k}d_{mk} C_k X_{Nk}\exp[-i(Nl+k\psi)].$$
The crossing criterion is $N\dot l+k\dot\psi=\nu_{bm}$. For an isolated simple crossing with slowly changing coefficients and $\gamma_b\ll\sqrt{|\dot\Delta|}$, where $\Delta=N\dot l+k\dot\psi-\nu_{bm}$, the surviving free action just outside the crossing layer, before appreciable decay, is
$$\varepsilon\frac{\pi\lambda_b\omega_b}{2|\dot\Delta|}
\left|\frac{m_{\rm star}}{a^3}d_{mk}C_k X_{Nk}\right|^2.\tag{4}$$
This follows by expanding the phase in (3) to quadratic order and using the Fresnel integral. Replace the drive by its effective coefficient for the small radiative correction. At a finite endpoint use the corresponding truncated integral in (3), with decay. Equation (4) describes the contribution generated by that line. If another passage leaves an incoming free amplitude the two complex amplitudes must be added first.

For the specified tilt, the squared $k=2$ weights in order $m=2,1,0,-1,-2$ are
$$\frac1{256}(81,108,54,12,1).$$
Indeed they are the binomial weights of degree four with factors $\cos^2(\beta/2)=3/4$ and $\sin^2(\beta/2)=1/4$. They sum to one. Eccentricity gives $X_{22}=1+O(e^2)$, $X_{32}=7e/2+O(e^2)$ and $X_{12}=-e/2+O(e^2)$ by $f=l+2e\sin l+O(e^2)$. Thus the third orbital harmonic survives with a squared drive factor $49e^2/4$ at leading eccentric order before the tilt weights and at the local eccentricity. All five projected components of the primary spin multiplet participate. For instance both $N=2$ and $N=3$, $k=2$ cross the lower multiplet of star 1. At $x=0.03$ their dimensionless frequencies are below $0.019$, and at $x=0.09$ both exceed $0.06$, while $M\nu_{bm}$ stays between $0.027$ and $0.051$. This follows directly from the displayed rates and $0<e\le0.02$. At the upper endpoint the $N=3$ frequency remains below $0.11$, while the upper multiplet has $M\nu_{bm}>0.13$, so those two harmonics cannot excite that multiplet resonantly. The bounds on the driving frequencies over the interval follow also by retaining the positive $x^{3/2}$ and $x^{5/2}$ terms and bounding the spin terms by their endpoint magnitude. Higher eccentric harmonics are retained in (3). A crossing need not be a resolvable separate peak. The width in angular frequency is of order $\max(\gamma_b,\sqrt{|\dot\Delta|})$ for an isolated passage. The unitarity sum by itself gives no protection of energy when sweeps, damping and phase coherence differ.

## Explicit orbital back-reaction and waveform

The following final quadrature specifies the full first-order-in-$\varepsilon$ waveform, including the phase perturbation. It avoids representing tidal losses by a prescribed jump in a circular chirp. Write $Y$ for the orbital canonical variables and two spins and $F_0$ for their background rates above, including (1). On the computed background $Y_0$ evaluate
$$B(t)=\lim_{\varepsilon\to0}\frac1\varepsilon
\left[\{Y,H_T+H_D-H_{D,0}\}
+\sum_{A}\mathbf e_{\mathbf S_{\rm star}}(2\gamma_b J_A)\right]_{A=\sqrt\varepsilon P(\sum_m a_{bm}T_m)P^T}.$$
Here $\mathbf e_{\mathbf S}$ inserts a three-vector in the indicated spin slots. The bracket acts before substituting the amplitudes and $H_{D,0}$ is the point subtraction specified above. This is a finite algebraic coefficient prescription. For example the conservative eccentric action rate is obtained from $\dot\Lambda_T=\sum Q:\partial_l E/2$ and $\dot G_T=\sum Q:\partial_{\rm peri}E/2$ since the rotation and clock terms do not depend on those angles. The change in eccentricity follows from $e\,de=-G\,dG/\Lambda^2+G^2d\Lambda/\Lambda^3$. The spin torque from its own splitting is $(c_b/I_{\rm star})J_A\times\mathbf S_{\rm star}$, in addition to the changes of the point motion. To evaluate the fixed fifth derivative inside $B$ use five applications of $\{\,\cdot\,,H_0+H_T\}$ to $\mathcal I$ and retain through $\varepsilon$ after substitution. Thus $B$ needs no perturbed trajectory. Use the analogous point rule on the subtracted term.

Form the ordered exponential $U(t,t')$ of $\partial_YF_0(Y_0)$ from $t'$ to $t$. The orbital and spin perturbation at equal initial elements is $\varepsilon Y_1$ with
$$Y_1(t)=\int_{t_0}^t U(t,t') B(t')dt'.$$
Equivalently $U$ is the derivative of the point flow with respect to its starting elements. The ordered series converges on this finite smooth orbit segment. For a line of sight $\hat N$, distance $D$ and retarded time $t$, the tidal waveform relative to these same point stars is
$$\delta h_{ij}^{TT}(t)=\frac{2\varepsilon}{D}\mathcal P_{ij,kl}^{TT}(\hat N)
\frac{d^2}{dt^2}
\left[(\partial_Y I_o) Y_1+
\sum_{b,{\rm star}}\sqrt{\lambda_b\omega_b}\,
P\left(\sum_m a_{bm}T_m+\text{complex conjugate}\right)P^T\right]_{kl}
+O(\varepsilon^2).$$
Here $\mathcal P^{TT}$ projects on the screen and removes the two-dimensional trace. With $h=h_+-i h_\times$ the change of its argument is $\operatorname{Im}(\delta h/h_0)$ away from zeros of the point strain. The derivatives act also on $P$. For nearly uniform simple precession the inertial rotation consequently produces rank-two sidebands indexed by $-2,\ldots,2$, with some absent in special viewing directions. This separates persistence of excitation in the star from visibility in any one polarization. At zero tilt only the matching azimuth survives per orbital component. At zero eccentricity the $N=3,k=2$ feature disappears. Dropping the $Y_1$ term loses the tidal dephasing and the changes in the polarization frame even when direct mode radiation is small.

## Numerical evaluation for the specified binary

Use [tide.cpp](../tide.cpp), [tidal.py](../tidal.py) and [isolate.py](../isolate.py). From the enclosing problem directory with NumPy and SciPy run

```sh
g++ -O3 -std=c++17 -shared -fPIC tide.cpp -o tide.so
python3 tidal.py 0
python3 tidal.py 1
python3 isolate.py
```

The code sets $M=1$. Cartesian Kepler variables are a canonical change of the Delaunay elements, with $x=2/r-p^2/\mu^2$, $\mathbf L=\mathbf r\times\mathbf p$. For the point flow the radial Hamiltonian part is the Kepler vector field multiplied by $-2\partial_x H_0/\mu$ at fixed angular momentum, plus rigid rotation by $\partial_{\mathbf L}H_0$ at fixed $x$. The loss terms change $a,e$ at fixed mean anomaly and axes. The oscillator arrays are $2\sqrt{\lambda\omega}$ times the real and imaginary parts of $A/\sqrt{\varepsilon}$. A pair of time Taylor series for the point variables and the tidal variation is advanced recursively through degree five using conservative rates. The fifth derivative is $5!$ times the last coefficient. With zero incoming variation for this operation the order-one tidal term contains exactly the change at fixed current point elements required in the subtracted radiation force. The actual incoming variation is restored in the secular evolution. Damping and the fixed radiation terms are applied outside that recursion.

**Which features survive?** The [full output](../check_output.txt) gives $|a|$ at each principal crossing and two sweep times on either side ($\tau=|\dot\Delta|^{-1/2}$) for both stars. To distinguish a line from the coherent sum, the separate integration in isolate.py retains just $(N,k=2)$ in the forcing and uses the corresponding forced start. It evaluates the fifth derivative of that harmonic with the frozen conservative operator $\mathcal R_{\Omega_P}-i(N\dot l+2\dot\psi)$ applied five times to its orbital quadrupole. This includes the rotation back to the inertial frame. The primary lower-multiplet results are

| $m$ | $x_3$ | isolated $\lvert a_3\rvert$ at 0.09 | $x_2$ | isolated $\lvert a_2\rvert$ at 0.09 |
|---:|---:|---:|---:|---:|
| 2 | .057513 | .00003728 | .071330 | .001708 |
| 1 | .053907 | .00004652 | .067003 | .002179 |
| 0 | .050122 | .00003660 | .062443 | .001449 |
| −1 | .046127 | .00001954 | .057610 | .000645 |
| −2 | .041882 | .00000629 | .052449 | .000184 |

Both harmonics persist in all five projections, with the eccentric contribution much smaller. The total $m=1$ amplitude at its second-harmonic crossing rises from $0.000360$ at $-2\tau$ to $0.001081$ at the centre and $0.002553$ at $+2\tau$. The third-harmonic $m=0$ **total** instead goes through $0.0000405,0.0000193,0.0000365$. A nonzero excitation need not give a peak against the other amplitudes. The second star's $N=2$ centres span only $x=0.062419$ to 0.062467. These are superposed projections on the primary spin axis, not five resolved material lines. The reported decomposition targets the two principal crossings. The direct integration keeps all harmonics.

**Dephasing.** Use the fixed initial normal as the viewing direction and the initial pericentre as the plus axis. The orbital column measures twice the in-plane displacement $\hat l\cdot(\mathbf r\times\mathbf r_1)/r^2$. Strain columns give the complex fractional change and the absolute direct contribution alone, all per unit $\varepsilon$ at the time the *point* orbit reaches $x$.

| $x$ | orbital radians | real | imaginary | direct magnitude |
|---:|---:|---:|---:|---:|
| .04 | .02327 | .000076 | −.02325 | .0000129 |
| .05 | .07732 | .000186 | −.07741 | .0000359 |
| .06 | .17891 | .000926 | −.17914 | .0000932 |
| .07 | .35847 | .002389 | −.35892 | .0002103 |
| .08 | .64482 | .005106 | −.64543 | .0004504 |
| .09 | 1.07296 | .012479 | −1.07391 | .0009005 |

The strong phase response is primarily orbital. At the end the first variation is order unity for unit strength. The last rows are derivatives at zero coupling, and should not be read as a controlled waveform at unit strength. The integrated interval is $95119.13962 M$, within $2\,10^{-7}M$ of an independent Peters integration. The two DOP853 runs use maximum steps 12 and 6, relative tolerances $2\,10^{-8}$ and $10^{-9}$, and initial anomaly transforms of 32 and 64 points. The final orbital phase coefficients agree to six decimals. Five-point second derivatives with spacing $0.4 M$ and $0.2 M$ differ in the endpoint complex ratio by about $8.3\,10^{-7}$ using a backward stencil. The final output column gives this check. The isolated-line calculation doubles both the angular and interpolation resolution. The numerical checks assess discretization within the stated truncation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015028/)

- [PC-015028, official expert prompt and earlier results](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/751.json).
- [Dynamical tides in GR](https://arxiv.org/abs/1608.01907) and [spin effects on dynamical tides](https://arxiv.org/abs/2103.06100) for the response-action approach.
- [Eccentric g-mode resonances](https://arxiv.org/abs/2602.15111), [precessing eccentric PN waveforms](https://arxiv.org/abs/2604.11903) and [aligned orbital simulations](https://arxiv.org/abs/2611.31172) for comparison.

## Prior work on this problem

No matching solution was found in the all-state issue search. Earlier work treats eccentric mode passages, precessing waveforms with adiabatic matter terms, and rotating dynamical tides. The calculation here combines those effects in one explicit weak-tide model with a finite-time mode response and orbital first variation.
