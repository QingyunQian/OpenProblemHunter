# What is the exact finite small-loss reliability exponent for one qubit in one bosonic mode?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Consider a single bosonic mode with annihilation operator $\hat{a}$ ($[\hat{a}, \hat{a}^\dagger] = 1$), photon-number operator $\hat{n} := \hat{a}^\dagger \hat{a}$, and Hilbert space $\mathcal{H} = \operatorname{span}\{|n\rangle\}_{n \ge 0}$. For photon-loss probability $\gamma \in (0, 1)$, the single-mode bosonic pure-loss channel $\mathcal{E}_\gamma$ acts on density operators $\rho$ as
$$\mathcal{E}_\gamma(\rho) = \sum_{\ell = 0}^{\infty} A_\ell \rho A_\ell^\dagger, \qquad A_\ell := \sqrt{\frac{\gamma^\ell}{\ell!}}\,(1 - \gamma)^{\hat{n}/2}\,\hat{a}^\ell,$$
corresponding to mixing the mode with vacuum on a beam splitter of transmissivity $\eta = 1 - \gamma$ and tracing out the reflected environment.

A single-mode bosonic qubit code ($d_L = 2$) is specified by an encoding isometry $V : \mathbb{C}^2 \to \mathcal{H}$ (code subspace $\mathcal{C} = \operatorname{span}\{|\mu_L\rangle = V|\mu\rangle\}_{\mu=0,1}$, projector $P_{\mathcal{C}} = V V^\dagger$, encoding channel $\mathcal{E}_V(\rho_L) := V \rho_L V^\dagger$) with code-averaged mean photon number $\bar{n}(V) := \frac{1}{2}\operatorname{Tr}(P_{\mathcal{C}} \hat{n})$. Following `Albert et al. 2018` and `Zheng–He–Lee–Jiang 2024`, the optimal-recovery entanglement (channel) fidelity of $V$ under $\mathcal{E}_\gamma$ is
$$F_e^{\mathrm{opt}}(\gamma; V) := \sup_{\mathcal{R}\ \mathrm{CPTP}} F_e(\mathcal{R} \circ \mathcal{E}_\gamma \circ \mathcal{E}_V), \qquad F_e(\mathcal{Q}) := \langle \Phi | (\mathcal{Q} \otimes \mathcal{I}_R)(|\Phi\rangle\langle\Phi|) | \Phi \rangle,$$
where $|\Phi\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle)$ is the maximally entangled two-qubit state. Define the finite-energy optimal single-mode entanglement fidelity and its unconstrained single-mode supremum:
$$F_e^\star(\gamma, \bar{n}) := \sup_{\substack{V : \mathbb{C}^2 \to \mathcal{H} \\ \bar{n}(V) \le \bar{n}}} F_e^{\mathrm{opt}}(\gamma; V), \qquad F_e^\star(\gamma) := \sup_{0 < \bar{n} < \infty} F_e^\star(\gamma, \bar{n}).$$

Determine $c_*=\limsup_{\gamma\downarrow0}-\gamma\log(1-F_e^\star(\gamma))$ with natural logarithm. Energy may grow with decreasing loss but every actual code has finite energy. The channel is used only once.

## Best known result

Fan, Eq. (3) and Supplement II.E, gives the one-mode converse $1-F_e^\star(\gamma)\ge e^{-50(1-2\gamma)/\gamma}/12$ in the small-loss regime and the sharper asymptotic ceiling $c_*\le4\ln4$. The theta-series equality in arXiv:2412.06715v1 Eqs. (22) and (178) concerns the limiting perturbative quantity of Eqs. (14)–(15). The formal hexagonal theta exponent $\pi/\sqrt3$ is not taken here as a proved fidelity exponent.

**A conservative achievable bound with normalizable inputs.** Use quadratures with $[Q,P]=i$. Post-amplify with quantum-limited gain $1/(1-\gamma)$. The net channel is classical displacement noise with independent coordinate variances $v=\gamma/(1-\gamma)$, since the two vacuum contributions each have variance $v/2$ and their added quadratures commute. Set $a=\sqrt\pi$. For $j=0,1$ take Zak coordinates
$$Z_j f(q,p)=\sum_{l\in\mathbb Z} e^{-ip(q+(2l+j)a)} f(q+(2l+j)a).$$
On a centered square of side a this is unitary onto two-component functions with measure $dq\,dp/a$ by Fourier inversion in l. Shifts of q by a exchange the components and shifts of p by a act by diagonal phases. Thus any measurable fundamental cell for $a\mathbb Z^2$ works. A physical displacement $(u,v')$ translates the two functions by $(u,v')$ up to the same scalar phase, by direct substitution, as long as one uses their extended coordinates.

Choose an area-preserving linear map S sending the square lattice to the triangular lattice of area $\pi$. Use its metaplectic unitary after encoding and its inverse before Zak decoding, and use the pullback of the triangular Voronoi cell as fundamental cell. Encode a logical vector as that constant vector times a smooth normalized packet supported inside $|S(q,p)|<\delta$ about zero. For small $\delta$ the inverse Fourier coefficients and their q derivatives decay faster than any power in l, with no boundary jumps, so both codewords have finite oscillator energy. A fixed linear canonical transform preserves finiteness. Decode by discarding the continuous register. For displacements of length below $R-\delta$, $R^2=\pi/(2\sqrt3)$ the squared inradius, the translated packet stays in the same cell, so the qubit is transmitted exactly even with a reference. The radial Gaussian tail bounds the error by $\exp(-(R-\delta)^2/(2v))$. Taking the supremum at fixed loss and then $\delta\downarrow0$ gives $c_*\ge\pi/(4\sqrt3)$. This calculation is independent of the perturbative series.

## Why it matters

The question concerns the leading exponential behavior of the optimal Bell error under one channel use, even when oscillator energy is allowed to diverge along a family.

## How an answer can be checked

Give matching upper and lower bounds on the limsup. In particular any optimality proof needs an upper bound on the **limsup** uniform over allowed encoders and recoveries. Achievability requires finite-energy approximants, with a controlled error bound on at least a sequence of losses. A theta comparison alone does not give either direction.

## Sources

- D. Gottesman, A. Kitaev, and J. Preskill, *Encoding a qubit in an oscillator*, Physical Review A **64**, 012310 (2001), https://doi.org/10.1103/PhysRevA.64.012310, https://arxiv.org/abs/quant-ph/0008040.
- M. H. Michael, M. Silveri, R. T. Brierley, V. V. Albert, J. Salmilehto, L. Jiang, and S. M. Girvin, *New Class of Quantum Error-Correcting Codes for a Bosonic Mode*, Physical Review X **6**, 031006 (2016), https://doi.org/10.1103/physrevx.6.031006, https://arxiv.org/abs/1602.00008.
- V. V. Albert, K. Noh, K. Duivenvoorden, D. J. Young, R. T. Brierley, P. Reinhold, C. Vuillot, L. Li, C. Shen, S. M. Girvin, B. M. Terhal, and L. Jiang, *Performance and structure of single-mode bosonic codes*, Physical Review A **97**, 032346 (2018), https://doi.org/10.1103/physreva.97.032346, https://arxiv.org/abs/1708.05010.
- K. Noh, V. V. Albert, and L. Jiang, *Quantum Capacity Bounds of Gaussian Thermal Loss Channels and Achievable Rates With Gottesman-Kitaev-Preskill Codes*, IEEE Transactions on Information Theory **65**, 2563–2582 (2019), https://doi.org/10.1109/tit.2018.2873764, https://arxiv.org/abs/1801.07271.
- U. Chabaud, D. Markham, and F. Grosshans, *Stellar Representation of Non-Gaussian Quantum States*, Physical Review Letters **124**, 063605 (2020), https://doi.org/10.1103/physrevlett.124.063605, https://arxiv.org/abs/1907.11009.
- P. Leviant, Q. Xu, L. Jiang, and S. Rosenblum, *Quantum capacity and codes for the bosonic loss-dephasing channel*, Quantum **6**, 821 (2022), https://doi.org/10.22331/q-2022-09-29-821, https://arxiv.org/abs/2205.00341.
- G. Zheng, W. He, G. Lee, and L. Jiang, *Near-Optimal Performance of Quantum Error Correction Codes*, Physical Review Letters **132**, 250602 (2024), https://doi.org/10.1103/PhysRevLett.132.250602, https://arxiv.org/abs/2401.02022.
- G. Zheng, W. He, G. Lee, K. Noh, and L. Jiang, *Performance and achievable rates of the Gottesman-Kitaev-Preskill code for pure-loss and amplification channels* (preprint, Dec 9, 2024), https://arxiv.org/abs/2412.06715v1 (Eqs. (18)–(22), Lemma 15, Theorem 1).
- R. Wang, A. Udupa, T. Hillmann, U. Chabaud, A. Ferraro, and G. Ferrini, *Bosonic quantum error-correcting codes with finite stellar rank* (preprint, Jul 7, 2026), https://arxiv.org/abs/2607.06404v1.
- [Fan, Eq. (3) and Supplement II.E](https://doi.org/10.5281/zenodo.25314560).
- [GKP encoding](https://arxiv.org/abs/quant-ph/0008040), [Gaussian loss channels](https://arxiv.org/abs/1801.07271) and [Zheng et al.](https://arxiv.org/abs/2412.06715v1).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
