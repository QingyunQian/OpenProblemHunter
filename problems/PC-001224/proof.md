# Conditional polarimetry sensitivity at illustrative matter couplings

The example matter scales 400 and 800 GeV fall well below the order 10 TeV spectroscopy and magnetic-moment scales cited by the review. Viability through screening or species dependence is unproved. Extrapolation is invalid because qd > 20 already fails near 2 TeV for the nominal n = 1, 2 cases. A chamber-limited solution would be needed.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10027#issuecomment-8117320138) identifies the external constraints, including [Brax and Burrage, Eq. (25)](https://arxiv.org/abs/1010.5108).

This calculation targets the gas-dominated, large-detuning branch. The prediction is for the demodulated single-pass equivalents, so that one can compare directly to the corrected indices in the [PVLAS-FE final report](https://arxiv.org/abs/2005.12913), equations (159) and (160). Scalar reflection is allowed. The bounded return condition below must be checked or imposed before using a limit. In particular this is a conditional sensitivity calculation.

## Apparatus and static model

Use the reported 3.303 m resonator at 1064 nm, $B_0=2.5$ T and two independently rotating magnets of effective length $L_B=0.82$ m each. Approximate centers by the quarter points. In the glass region use a clear radius 5.25 mm (18 mm outer diameter less two 3.75 mm walls). For each field shape $f=B/B_0$ use a central flat section of 0.73 m and two 0.12 m ramps $\sin^2(\pi s/(2d))$ measured inward with $d=0.12$ m. Thus $\int f^2 dz=L_B$. This is a specified smooth replacement for the measured fringe, not a digitized map.

With $\hbar=c=1$, take $V=\Lambda^{4+n}\phi^{-n}$, $\Lambda=2.4$ meV, and linear positive sources. For molecular mass $m_g$ and pressure $P$ use the ideal gas rest-energy density $\rho=P m_gc^2/(k_B T)$ converted to natural units. Take 28 atomic mass units, 300 K and nominal $2\,10^{-8}$ mbar. The latter is a vacuum scale, not an in situ composition measurement. Set
$$
 A=\rho/M_m,\quad b=B_0^2/(2M_\gamma A),\quad
 \phi_0=(n\Lambda^{4+n}/A)^{1/(n+1)},\quad
 m_0^2=(n+1)A/\phi_0 .
$$
Local minimization of $V+A(1+bf^2)\phi$ gives $m^2=m_0^2(1+bf^2)^p$, $p=(n+2)/(n+1)$. The script uses $1$ T $=195$ eV squared. All distances in phases are converted to inverse eV.

At the nominal $n=1,M_m=400$ GeV point $m_0=0.0290$ eV. Even the lightest benchmark exceeds 0.010 eV. Thus the Compton length is below 20 micrometres, versus a 120 mm ramp. The background follows its minimum with relative bulk corrections of order $b/(m_0 d)^2$ from the static equation. For a constant segment, the wall-induced deficit $w=\phi_{\min}-\phi\ge0$ satisfies $\Delta w\ge m_0^2w$ since $V''$ increases toward smaller field. In a long cylinder the fractional deficit is bounded by $I_0(m_0r)/I_0(m_0R)$ by comparison. Even at three mirror beam radii ($3\times1.21$ mm) the clearance at the chosen bore exceeds 80 Compton lengths at the lightest point. A Gaussian puts only $e^{-18}$ of its power outside that radius. Ends and reflections are treated separately. This assumes a continuous gas source and negligible transverse magnetic variation over the beam. Molecular screening, nonuniform gas and a chamber-limited mass require changes.

## Propagation and error control

At one magnet only the polarization normal to the external field couples. In a rephased scalar basis use the forward equations
$$
 i a'=g s,\qquad i s'=q s+g a,\qquad
 g=g_0 f=B_0 f/(2M_\gamma),\qquad q=q_0(1+bf^2)^p=m^2/(2\omega).
$$
These are the small-mass equations used here (see [Brax et al.](https://arxiv.org/abs/0707.2801) for reflection and mixing). Use a consistent length unit. The leading fractional correction to the dispersion approximation is $m^2/(4\omega^2)$, below 0.001 in the tabulated examples. At second order in mixing the photon amplitude increment for a fresh scalar input of zero is
$$
 D=-\int dz\, g(z)e^{-iQ(z)}\int^z g(y)e^{iQ(y)}dy,\qquad Q'=q .
$$
In particular $\Re D=-|I|^2/2$ where $I=\int g e^{iQ}$. Integration by parts on the inner integral gives
$$
 D=i\Phi+\delta,\qquad
 \Phi=\int g^2/q\,dz,\qquad
 |\delta|\le4a_0^2,\quad a_0=g_0/q_0 .
$$
Indeed $g/q$ vanishes at both ends and rises then falls with total variation at most $2a_0$ for $b\le0.05,\ 1<p\le2$. Exchange order after the first integration. Each remaining partial oscillatory integral back to an endpoint is bounded by $2a_0$ using the same variation. For the end-to-end amplitude a second integration gives
$$
 |I|\le J=\frac{a_0}{q_0d}\left(2\pi+12pb\,\frac{\pi^2}{4}\right).
$$
To check this, differentiate $(g/q)'/q$. Its coefficient of $f''$ divided by $a_0/q_0$ is $(1-(2p-1)bf^2)/(1+bf^2)^{2p+1}$ of modulus at most one. The derivative of this coefficient in $f$ is bounded by $12pb$. The two ramps give $\int|f''|=2\pi/d$ and $\int f'^2=\pi^2/(4d)$.

The four crossings per round trip need not be incoherent. Propagation through gaps and passive reflections has norm at most one. Within a round trip there are six ordered pairs of distinct encounters contributing at most $6J^2$. For previous trips put the scalar return (including reflection phases and any transverse mode transport in the adopted forward subspace) equal to $S$. Require a return sum of norm at most $\mathcal R$, for example $\|(1-S)^{-1}\|\le10$ for constant parameters, also at relevant modulation sidebands. This assumption allows a perfectly reflecting off-resonant scalar. For a scalar phase $\vartheta$ of unit modulus the condition is $2|\sin(\vartheta/2)|\ge0.1$. For a time-dependent system impose the corresponding source-to-return amplitude bound. With at most $4J$ each for injection and readout the correction is at most $16\mathcal R J^2$. This is a single-ray or common paraxial mode approximation inside the magnets, with no incident free chameleon. Rotations are quasi-static during a transit. The neglected mixing orders are small here: even at $M_\gamma=5\,10^4$ GeV the integral of $|g|$ over a round trip is below $10^{-4}$, and the scalar return is bounded.

## What is measured

For an incident linear polarization the leading ellipticity is $\Phi\sin(2\theta)/2$ per pass up to angle convention. At twice one magnet's rotation frequency the other diagonal term has no projection. Two passages add, and converting the round-trip sinusoid back to a one-pass amplitude divides by two. A bounded error has Fourier amplitude at most twice its supremum. Thus the predicted single-pass ellipticity amplitude and rotation satisfy
$$
 \psi=\tfrac12\Phi(1\pm\epsilon),\quad
 \epsilon=\frac{2[16a_0^2+(6+16\mathcal R)J^2]}{\Phi},
 \qquad
 |\theta_{\rm rot}|\le(2+6+16\mathcal R)J^2.
$$
These are envelope bounds within the forward second-order model. They include the scalar return, not experimental calibration errors. To recover ideal cavity amplitudes multiply by $2\mathcal F/\pi$ at low modulation relative to the cavity pole; the calibrated index avoids the need to undo mirror cross-talk a second time.

At $M_\gamma=500000$ GeV, nominal gas, $\mathcal R=10$, $M_m=400$ GeV and $n=1$ I find $\Phi/2=1.36\,10^{-15}$ rad per pass with a 2.15% envelope, rotation at most $2.53\,10^{-19}$ rad and $|\Delta n|=\Phi/(\omega L_B)=5.63\,10^{-22}$ before the envelope. The latter quantity is the birefringence magnitude. For reference the reported dichroism uncertainty alone corresponds to $28\,10^{-23}\omega L_B/2$, well above that rotation.

The report gives $(12\pm17)10^{-23}$ for birefringence. Allowing also $2.5\,10^{-23}$ of either sign for ordinary vacuum birefringence, a conservative Gaussian two-sided comparison uses $4.782\,10^{-22}$ for the new signal. Solve $(1-\epsilon)\Phi/(\omega L_B)$ equal to this cut. At nominal gas the crossings in GeV are

| $n$ | $M_m$ in GeV | $M_\gamma$ in GeV |
|---:|---:|---:|
|1|400|536600|
|1|800|882300|
|2|400|621900|

The crossing compares two illustrative responses under the stated assumptions. For $n=1,M_m=400$ GeV halving the gas density moves the crossing to 882300 GeV. The [numerical record](trace/check.txt) gives all density variations. This dependence is why the crossings should not be treated as unconditional laboratory limits. In particular the scalar resonance windows, the low-density chamber-limited regime and unknown gas composition are not profiled by this calculation.
