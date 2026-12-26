# A timed dark-state pulse on a two-photon Higgs resonance

## Operating point and observables

Take the conventional two-photon regime of [Talkington, Kass and Claassen](https://arxiv.org/abs/2604.15417), using the lower mixed pole of Fig. 3. Energies including widths below are in meV. Tune the cavity to 1.20, half the 2.40 pole. Drive **the material coordinate** resonantly at 2.40 with phase fixed by two coherent Raman tones separated by this frequency. The required rotating-frame force is $-0.0675(b^\dagger+b)$. Here $b$ is the lower normal mode. The force is a specification at this mode, not an estimate of the incident fluence. Start in vacuum, pulse for 45 ps, veto trials with a detected leaking photon during the pulse. The output of interest is the intracavity field at the end. Use independent repeated trials for displaced parity, with the local oscillator phase referenced to the pump.

My test for useful heralded preparation is $\alpha=1.5$ (component overlap 0.0111), even-cat population above 0.8, acceptance above 0.25 and a negative displaced parity. The result in this model is **0.84484, 0.51028 and −0.09089**, respectively, including 20% loss in the parity readout. The last number is for the transmitted state. It is −0.3184 before readout loss. In any incoherent mixture of the two coherent states the expectation is positive, including after loss. For the fidelity test the incoherent benchmark before readout is $(1+e^{-2\alpha^2})/2$.

## Dynamics and physical scales

Use the [two-photon reservoir mechanism](https://arxiv.org/abs/1412.4633). In the rotating frame
$$
 H=g[b^\dagger(a^2-\alpha^2)+(a^{\dagger2}-\alpha^2)b]+\delta n+Kn(n-1),\qquad n=a^\dagger a .
$$
For $\delta=K=0$ either cat tensored with matter vacuum is dark, since both coherent components are eigenvectors of $a^2$ with the **same** eigenvalue. In the absence of cavity loss the drive preserves even parity from vacuum. This explains the choice of pump. It does not imply that the dark state is reached at finite time.

Take $g=0.030$, cavity energy width $k=0.010$ ($Q=120$), and material width $h=0.105$. The last is the weighted linewidth for the two-mode mixing angle $\tan(2\theta)=2(0.55)/(4.84-2.52)$ and widths 0.1, 0.2 in Fig. 3. With the relative sign for the lower eigenmode and Fig. 3 couplings the projection gives $g=\kappa(\cos\theta-\sin\theta/0.58)$, requiring $\kappa\simeq0.051$, close to the studied $0.02\hbar\omega_-$ setting. The upper pole is detuned by 2.56. This uses a resonant lower-pole rotating-wave model, with measured frequencies understood as retuned after static shifts. $g/\omega_{\rm cav}=0.025$ in energy units. A residual Kerr term of order a few thousandths of a meV is relevant. Its value after combining upper-mode, counter-rotating and stabilization terms needs calibration. At 1 K the cavity thermal population is below $10^{-6}$ in equilibrium. Heating during pumping would change this assumption.

For efficiency $\eta$ including escape fraction and collection use the unnormalized density matrix
$$
 \hbar\dot R=-i[H,R]+h{\cal D}[b]R+k{\cal D}[a]R-\eta k aRa^\dagger,
 \quad {\cal D}[c]R=cRc^\dagger-\{c^\dagger c,R\}/2.
$$
Only observed cavity jumps are removed. The material bath is unobserved and always active. This matters since $h$ is comparable to the driven exchange scale. The success probability is $\mathrm{Tr}R$ and the photon state is $\mathrm{Tr}_b R/\mathrm{Tr}R$. The target has real even Fock coefficients proportional to $\alpha^j/\sqrt{j!}$. Measure $D(2z)(-1)^n$ at $z=i\pi/(4\sqrt{u}\alpha)$ following pure readout loss of transmissivity $u$. This puts the two branches at the first destructive fringe. A displacement by $-z$ followed by number parity implements it.

## Numerical controls and decision

[Program](verify.py) and [full table](trace/check.txt). A sparse exponential in row-major vectorization and separate matrix ODE integration at a larger cutoff agree. Increasing photon and material dimensions from 18,8 to 20,9 changes the baseline fidelity by 0.000028. The 18,8 top material population at 45 ps is about 0.000013. The lossy readout uses the binomial Kraus sum. Through 80% readout the **unconditional** 30 ps state loses the negative sign at this test point, even though the ideal parity is −0.096. The herald with $\eta=0.85$ is important.

With $h$ doubled the ideal-readout 45 ps fidelity is still 0.817, with $K=0.002,\delta=-0.008$ it is 0.833. Halving $g$ at the same $\alpha$ and scaling the force with it fails at every sampled time through 60 ps. Halving $k$ lifts the 45 ps fidelity to 0.885.

This gives a feasibility window **in the damped two-mode theory**. It requires a sufficiently coherent Raman force, an effectively cold material bath and efficient time-gated photon collection separated from the pump. The 85% monitor efficiency is a design requirement in the example, not a reported THz detector performance. The calculation establishes neither a pump damage threshold nor routine single-photon parity detection in NbSe₂. It avoids extrapolating a bare-mode jump equation to ultrastrong coupling.
