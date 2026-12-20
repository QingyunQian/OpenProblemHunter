# Sources Used for PC-11833

Every source listed below was directly opened and verified during the preparation of this solution:

1. **Physics Commons `PC-11833` catalog entry** (*Quantum readout protocol to extract motional Wigner negativity in levitated optomechanics*):
   - URL: https://openrsi.foundation/openrsi-physics/#commons/p/PC-11833
   - Used for the exact problem statement and requirements (finite-window measurement dynamics, photon-recoil backaction, realistic efficiency and noise, finite-sample statistical certification ruling out classical bimodal anharmonic-trap distributions, and concrete quantitative conditions on efficiency, backaction, and sample size).

2. **Physics Commons `#2997` (earlier accepted submission by Qingyun Qian)**:
   - URL: https://github.com/OpenRSI-Foundation/physics-commons/issues/2997
   - Used for the finite-window linear homodyne shot-noise + recoil model $V_{\mathrm{flat}}(\eta, S, d, V_e, V_r)$ and the baseline four-phase cosine witness at $(d = 0.10, S = 60, \eta = 0.15, V_e + V_r = 0.01)$ and $0.97|1\rangle\langle 1| + 0.03|0\rangle\langle 0|$.

3. **Physics Commons `#3341` (independent solution review by Denis Titov)**:
   - URL: https://github.com/OpenRSI-Foundation/physics-commons/issues/3341
   - Used for the exact confirmation of $I_{\mathrm{flat}}(d) = \frac{3}{2}d - 2\sin d + \frac{1}{4}\sin(2d)$ and the adversarial large-$m$ multiplicative gain-error edge case at $(\pi/t, \pm 2\pi m/t)$, which motivated our unconditionally gain-robust deconvolved Gaussian–Dawson witness and data-adaptive gain penalty.

4. **Rafael Muffato, Tiberius Georgescu, Jack Homans, Thiago Guerreiro et al. (2024/2025)**, *Generation of classical non-Gaussian distributions by squeezing a thermal state into non-linear motion of levitated optomechanics*, Phys. Rev. Research 7, 013171:
   - URL: https://arxiv.org/abs/2401.04066
   - Posing reference for classical bimodal/non-Gaussian distributions in anharmonic optical traps that must be ruled out by any motional Wigner-negativity readout protocol.

5. **Felix Tebbenjohanns, M. Luisa Mattana, Massimiliano Rossi, Martin Frimmer et al. (2021)**, *Quantum control of a nanoparticle optically levitated in cryogenic free space*:
   - URL: https://arxiv.org/abs/2103.03853
   - Experimental efficiency benchmark ($\eta \approx 0.24$) setting realistic levitated collection/detection efficiency scales.

6. **Ulysse Chabaud, Pierre-Emmanuel Emeriau, Frédéric Grosshans (2021)**, *Witnessing Wigner Negativity*, Quantum 5, 471:
   - URL: https://arxiv.org/abs/2102.06193
   - Background on Fock-fidelity Wigner-negativity witnesses and phase-space certification.

7. **Andreu Riera-Campeny, Patrick Maurer, Oriol Romero-Isart (2025)**, *Certifying Macroscopic Quantum Mechanics via Hypothesis Testing with Finite Data*:
   - URL: https://arxiv.org/abs/2506.22092
   - Background on non-asymptotic finite-sample hypothesis testing for optically levitated particles.

8. **Muddassar Rashid, Marko Toroš, Hendrik Ulbricht (2017)**, *Wigner Function Reconstruction in Levitated Optomechanics*, Quantum Measurements and Quantum Metrology 4(1), 17–25:
   - URL: https://arxiv.org/abs/1707.07859
   - Background on phase-space Wigner reconstruction in levitated optomechanics.
