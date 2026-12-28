# Heralded cat preparation in a damped two-mode model with separate monitoring and readout losses

Partial solution in the driven, damped two-mode model. The model predicts the conditional intracavity state and the parity after extraction. I withdraw the claim of a complete device-level solution. The couplings, drive, thermal occupations, net shifts, collection and readout transmissions below are assumed inputs. No material or cavity is shown to realize them simultaneously.

Use total photon number decay k/ℏ, with k = 2γ = 0.020 meV for the two-sided case in Eq. (5) and Q = 1.20/0.020 = 60. An alternative cavity designed for the Fig. 3 caption value Q = 120 has k = 0.010 meV total, hence 0.005 meV per side for symmetric escape. Keep the same collection fraction of all jumps across both ports. The 32 ps pass at Q = 60 has a small margin within the resonant model.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9841#issuecomment-8113990882) flagged the two-port loss convention and suggested the retuned point. See [Eq. (5) and Fig. 3](https://arxiv.org/pdf/2604.15417).

## Operating point and observables

Take the conventional two-photon regime of [Talkington, Kass and Claassen](https://arxiv.org/abs/2604.15417), using the lower mixed pole of Fig. 3. Energies including widths below are in meV. Tune the cavity to 1.20, half the 2.40 pole. Drive **the material coordinate** resonantly at 2.40 with phase fixed by two coherent Raman tones separated by this frequency. For the Q = 120 control the required rotating-frame force is $-0.0675(b^\dagger+b)$. Here $b$ is the lower normal mode. The effective mode force is specified independently of incident fluence. Start in vacuum, pulse for 45 ps, veto trials with a detected leaking photon during the pulse. The output of interest is the intracavity field at the end. Use independent repeated trials for displaced parity, with the local oscillator phase referenced to the pump.

My test for useful heralded preparation is $\alpha=1.5$ (component overlap 0.0111), even-cat population above 0.8, acceptance above 0.25 and a negative displaced parity. The Q = 120 control result is **0.84484, 0.51028 and −0.09089**, respectively, including 20% loss in the parity readout. The last number is for the transmitted state. It is −0.3184 before readout loss. In any incoherent mixture of the two coherent states the expectation is positive, including after loss. For the fidelity test the incoherent benchmark before readout is $(1+e^{-2\alpha^2})/2$.

## Dynamics and physical scales

Use the [two-photon reservoir mechanism](https://arxiv.org/abs/1412.4633). In the rotating frame
$$
 H=g[b^\dagger(a^2-\alpha^2)+(a^{\dagger2}-\alpha^2)b]+\delta n+Kn(n-1),\qquad n=a^\dagger a .
$$
For $\delta=K=0$ either cat tensored with matter vacuum is dark, since both coherent components are eigenvectors of $a^2$ with the **same** eigenvalue. In the absence of cavity loss the drive preserves even parity from vacuum. This explains the choice of pump. It does not imply that the dark state is reached at finite time.

For the Q = 120 control take $g=0.030$, cavity energy width $k=0.010$ ($Q=120$), and material width $h=0.105$. The last is the weighted linewidth for the two-mode mixing angle $\tan(2\theta)=2(0.55)/(4.84-2.52)$ and widths 0.1, 0.2 in Fig. 3. With the relative sign for the lower eigenmode and Fig. 3 couplings the projection gives $g=\kappa(\cos\theta-\sin\theta/0.58)$, requiring $\kappa\simeq0.051$, close to the studied $0.02\hbar\omega_-$ setting. The upper pole is detuned by 2.56. This uses a resonant lower-pole rotating-wave model, with measured frequencies understood as retuned after static shifts. $g/\omega_{\rm cav}=0.025$ in energy units. A residual Kerr term of order a few thousandths of a meV is relevant. Its value after combining upper-mode, counter-rotating and stabilization terms needs calibration. At 1 K the cavity thermal population is below $10^{-6}$ in equilibrium. Heating during pumping would change this assumption.

For efficiency $\eta$ including escape fraction and collection use the unnormalized density matrix
$$
 \hbar\dot R=-i[H,R]+h{\cal D}[b]R+k{\cal D}[a]R-\eta k aRa^\dagger,
 \quad {\cal D}[c]R=cRc^\dagger-\{c^\dagger c,R\}/2.
$$
Only observed cavity jumps are removed. The material bath is unobserved and always active. This matters since $h$ is comparable to the driven exchange scale. The success probability is $\mathrm{Tr}R$ and the photon state is $\mathrm{Tr}_b R/\mathrm{Tr}R$. The target has real even Fock coefficients proportional to $\alpha^j/\sqrt{j!}$. Measure $D(2z)(-1)^n$ at $z=i\pi/(4\sqrt{u}\alpha)$ following pure readout loss of transmissivity $u$. This puts the two branches at the first destructive fringe. A displacement by $-z$ followed by number parity implements it.

## Two-sided-loss test

The 32 ps trial at $g=.035$ requires the scaled force coefficient $-g\alpha^2=-.07875$ meV, using the same phase, target and efficiencies. With the same mode projection this means $\kappa$ about .060 meV. These are adjustable specifications. All runs below take the same material width and zero Kerr and detuning. The [readout integration](revised.txt) includes both photon / material cutoff pairs.

|g in meV|ps|acceptance 20/9|cat population 18/8|cat population 20/9|observed parity 20/9|
|---|---|---|---|---|---|
|.030|45|.344125|.793460|.793512|−.034957|
|.035|32|.472950|.802054|.802185|−.030958|
|.040|30|.411050|.789060|.789361|−.051644|

The first and third cases fail the population threshold despite a negative fringe. The intermediate pass is narrow enough that uncertainty in the effective parameters could change the decision. The next sensitivity checks apply to the higher-Q control.

## Numerical controls and decision

[Program](verify.py) and [full table](revised.txt). A sparse exponential in row-major vectorization and separate matrix ODE integration at a larger cutoff agree. Increasing photon and material dimensions from 18,8 to 20,9 changes the baseline fidelity by 0.000028. The 18,8 top material population at 45 ps is about 0.000013. The lossy readout uses the binomial Kraus sum. Through 80% readout the **unconditional** 30 ps state loses the negative sign at this test point, even though the ideal parity is −0.096. The herald with $\eta=0.85$ is important.

With $h$ doubled the ideal-readout 45 ps fidelity is still 0.817, with $K=0.002,\delta=-0.008$ it is 0.833. Halving $g$ at the same $\alpha$ and scaling the force with it fails at every sampled time through 60 ps. Halving $k$ lifts the 45 ps fidelity to 0.885.

This gives a feasibility window **in the damped two-mode theory**. It requires a sufficiently coherent Raman force, an effectively cold material bath and efficient time-gated photon collection separated from the pump. The 85% monitor efficiency is a design requirement in this example. A pump damage threshold and single-photon parity detection in NbSe₂ remain unverified. It avoids extrapolating a bare-mode jump equation to ultrastrong coupling.


## Port accounting and scope of the calculation

The quantities $\eta$ and $u$ describe **successive** stages. During the pulse we reject a run on a click. After it, the idealized drive and exchange are switched off, and the retained mode is released into a matched temporal mode for parity measurement. The model assumes instantaneous switching, vacuum in the readout loss ports and no additional waiting loss. There is no double use of a propagating photon. The survival probability is computed dynamically, and the subsequent readout loss acts only on the normalized survivor.

Write $k=k_1+k_2+k_{\rm int}$. A symmetric illustrative budget has $k_1/k=k_2/k=0.48$ and $k_{\rm int}/k=0.04$. Each monitored port has transmission 0.95 and counter quantum efficiency 0.94. A separate release path couples both ports with transmission 0.95 and an effective parity-chain pure-loss transmission of 0.90. The cavity couples to the bright superposition of outputs. For two vacuum output channels proportional to the same annihilator $a$, the normalized bright combination is weighted by $\sqrt{k_i}$, and the orthogonal dark combination carries no cavity signal. Assume mode and phase matching. The effective probabilities are
$$
\eta=\sum_{i=1}^2 (k_i/k)(0.95)(0.94)=0.85728,\qquad
u_{\rm out}=\sum_{i=1}^2(k_i/k)(0.95)(0.90)=0.8208 .
$$
Here $u=u_{\rm out}$. Meeting 0.85 and 0.80 at the assumed escape fraction alone would require downstream products at least $0.85/0.96$ and $0.80/0.96$. The numbers specify requirements for a hypothetical system. We have no evidence of a device achieving this budget at the relevant frequencies. Finite switch delay, dark counts, mode mismatch and extra emission during transfer would require additional modeling.

### Quantitative tests of the assumptions

[Supplementary program](loss_budget.py) and [captured output](loss_budget.txt). These tests use DOP853 with tighter tolerances, the infinite even-cat normalization and exact Fock matrix elements of the displacement within the retained block. For displacement $ib$ with $b=\pi/(2\alpha\sqrt{u})$ the element of $D(ib)$ is
$$
e^{-b^2/2}\sqrt{\frac{l!}{(l+d)!}}(ib)^d L_l^{(d)}(b^2),\qquad
l=\min(j,k),\quad d=|j-k|.
$$
Multiplication of column $k$ by $(-1)^k$ gives the displaced parity. This avoids exponentiating a sharply truncated displacement generator. A finite upper cutoff on the state still remains. With the earlier $(0.85,0.80)$ assumptions the new evaluation gives $(0.4729498,0.8021848,-0.0309577)$ at dimensions 20 and 9, agreeing with the earlier table to its displayed precision.

For a nonzero effective material occupation $\bar n_b$ we replace $h\mathcal D[b]$ by $h(1+\bar n_b)\mathcal D[b]+h\bar n_b\mathcal D[b^\dagger]$. The initial state remains vacuum. A force multiplier $s$ replaces only the drive term by $-sg\alpha^2(b+b^\dagger)$. The target stays at $\alpha=1.5$. The two shifts are parameters of the **net** Hamiltonian during the pulse. All entries below use dimensions 20 and 9 and the illustrative budget, except where explicitly varied.

|Pulse and change|Success|Intracavity cat population|Readout parity|
|---|---:|---:|---:|
|32 ps, two ports|0.47058|0.80547|−0.04202|
|32 ps, monitor just one port|0.65826|0.65752|−0.00825|
|32 ps, release into just one collected port|0.47058|0.80547|+0.04301|
|32 ps, $\bar n_b=0.01$|0.46973|0.80154|−0.04139|
|32 ps, $K=0.002,\ \delta=-0.008$ meV|0.47323|0.79872|−0.03806|
|32 ps, $s=0.95$|0.50478|0.81418|−0.04260|
|45 ps, higher Q|0.50767|0.84855|−0.10735|
|45 ps, higher Q with all three perturbations|0.54056|0.83705|−0.09805|

The 45 ps combined test uses $k=0.010$, $g=0.030$, $h=0.105$ meV with $s=0.95$, $\bar n_b=0.01$ and both shifts as above. At dimensions 22 and 10 the combined population is 0.8370547 and the two-port 32 ps baseline is 0.8054943. This is a cutoff comparison, without a rigorous infinite-dimensional error bound. The individual points give no guarantee over an entire uncertainty region.

The effective lower-pole coupling and force are specifications. Translating them to a material would require mode overlap, pump-to-force transduction, a heating and relaxation model, and calibration of net drive-dependent shifts. The assumed bath occupation is a sensitivity parameter. We have not derived it from deposited energy. Neither pulse establishes experimental feasibility.
