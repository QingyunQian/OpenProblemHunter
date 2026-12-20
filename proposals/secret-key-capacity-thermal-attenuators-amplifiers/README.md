# Exact common secret-key capacity of reciprocal thermal attenuators and amplifiers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3615](https://github.com/OpenRSI-Foundation/physics-commons/issues/3615) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/194856a46b13381ce094ef847a002d6bb2d56df7/proposals/secret-key-capacity-thermal-attenuators-amplifiers)

## Question

For $0<\eta<1$, let a thermal attenuator mix the input $a$ with a fresh thermal mode $e$ of mean photon number $b$ on each use, with output $\sqrt\eta a+\sqrt{1-\eta}e$. The reciprocal amplifier has output $\sqrt\kappa a+\sqrt{\kappa-1}e^\dagger$ with $\kappa=1/\eta$. Eve receives the unused beam-splitter or two-mode-squeezer output and the purifying mode of each initial thermal environment, together with the complete public transcript. The parties have arbitrary adaptive local operations and authenticated two-way public communication. Require vanishing trace distance to an equal uniform key independent of Eve, without a preshared key resource apart from authentication.

Evaluate the common capacity $K(L_{\eta,b})=K(A_{1/\eta,b})$ in bits per use for all $0<b<\eta/(1-\eta)$. Take the supremum over fixed finite mean input energy budgets of asymptotic rates. This targets private key, distinct from the entanglement generation quantity in PC-90134 and #3565.

## Results and scope after review

Let $g(b)=(b+1)\log_2(b+1)-b\log_2 b$. The clipped attenuator RCI and amplifier CI give a common **coherent-information baseline** $[-\log_2(1-\eta)-g(b)]_+$. The PLOB upper bound is $-\log_2(1-\eta)-b\log_2\eta-g(b)$. At $b=0$ the bounds agree and at or above the entanglement-breaking threshold the key rate is zero.

The baseline is not a Gaussian optimum. At $\eta=0.75,b=1$ it vanishes. The trusted noisy homodyne protocol of arXiv:1609.02169 at detection transmissivity $0.8$ and ancillary variance one approaches $0.04853379$ bits per use. Scanning that one-parameter family gives $0.05144054$ near $0.69246$. Both exceed this script's truncated MLG examples of approximately $0.03323$ and $0.03661$. These are achievable comparisons only. See also the Gaussian optimization in arXiv:2512.15502, Sec. II.

For reciprocity use the reverse teleportation simulations and fixed-block argument in the linked QIQCOP Progress section. Fix a target strictly below capacity. Choose one sufficiently accurate finite block at that rate with a finite key alphabet. Simulate that block in the reciprocal channel direction with finite resource squeezing chosen so the total additional trace error is small. The resource thermal noise approaches the desired value in trace norm and a finite hybrid sum controls the block. Use the purified private-state formulation so that secrecy extends to a purifying environment, accounting for public records. Repeat this fixed simulated block independently. Reconciliation and privacy amplification on the resulting classical keys achieve at least $H(X|E)-H(X|Y)$ per block, arbitrarily close per channel use to the original rate by continuity on the finite key alphabet. Resource energy stays fixed throughout repetition. Only after this coding limit do we take the supremum over budgets. Apply both directions.

## Motivation

This specifies the adversary behind the capacity bounds and separates the remaining optimization from the already available reciprocal simulation.

## Evaluation and reproduction

Give matching achievable and converse rates for arbitrary adaptive secret-key generation. The program evaluates covariance, rate and channel-noise benchmarks. It cannot prove optimality. A finite-grid maximum is a lower estimate within that protocol.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- S. Pirandola, R. Laurenza, C. Ottaviani, and L. Banchi, *Fundamental limits of repeaterless quantum communications*, Nature Communications **8**, 15043 (2017), https://doi.org/10.1038/ncomms15043, https://arxiv.org/abs/1510.08863 (Eqs. (23)–(28)).
- R. García-Patrón, S. Pirandola, S. Lloyd, and J. H. Shapiro, *Reverse Coherent Information*, Phys. Rev. Lett. **102**, 210501 (2009), https://doi.org/10.1103/PhysRevLett.102.210501.
- A. S. Holevo, *Entanglement-breaking channels in infinite dimensions*, Problems of Information Transmission **44**, 171–184 (2008), https://doi.org/10.1134/S0032946008030010.
- K. Horodecki, M. Horodecki, P. Horodecki, and J. Oppenheim, *Secure Key from Bound Entanglement*, Phys. Rev. Lett. **94**, 160502 (2005), https://doi.org/10.1103/PhysRevLett.94.160502.
- R. Laurenza, C. Lupo, G. Spedalieri, S. L. Braunstein, and S. Pirandola, *Channel Simulation in Quantum Metrology*, Quantum Measurements and Quantum Metrology **5**, 1–12 (2018), https://doi.org/10.1515/qmetro-2018-0001, https://arxiv.org/abs/1712.06603 (Section 6, Eqs. (52)–(54)).
- F. A. Mele, L. Lami, and V. Giovannetti, *Maximum tolerable excess noise in continuous-variable quantum key distribution and improved lower bound on two-way capacities*, Nature Photonics **19**, 329–334 (2025), https://doi.org/10.1038/s41566-024-01595-9, https://arxiv.org/abs/2303.12867 (Theorem 1, Supplemental Material Secs. V.1–V.2, Theorems S19–S22).
- G. Ortolano, S. Pirandola, and L. Banchi, *Lower Bounding the Secret Key Capacity of Bosonic Gaussian Channels via Optimal Gaussian Measurements* (preprint, December 17, 2025), https://arxiv.org/abs/2512.15502.
- M. Barber and S. Pirandola, *Improved lower bound for the two-way-assisted quantum capacity of the bosonic thermal-loss channel* (preprint, v2 2026), https://arxiv.org/abs/2609.27792.
- S. Pirandola, *Energy-constrained two-way capacities of pure-loss and quantum-limited amplifier channels* (preprint, v3 October 5, 2026), https://arxiv.org/abs/2610.06832.
- M. Barber and S. Pirandola, *PPT-assisted capacities of bosonic Gaussian channels* (preprint, v2 October 26, 2026), https://arxiv.org/abs/2610.26783 (Theorems 1–2).
- S. Pirandola, M. Barber, L. Banchi, and G. Spedalieri, *Two-way quantum and secret-key capacities of bosonic channels* (preprint, December 16, 2026), https://arxiv.org/abs/2612.27191 (Theorems 1 & 4, Corollaries 5 & 6, Table 1, Section VII).
- M. Barber and S. Pirandola, *Beyond reverse coherent information in thermal-loss channels* (preprint, December 17, 2026), https://doi.org/10.5281/zenodo.25343768.
- Catalog pointer: QIQCOP `op_2e91f2de9c41103f`, https://qiqc-op.com/problem/op_2e91f2de9c41103f/.
- Trusted-noise homodyne rate and its detection model, [arXiv:1609.02169](https://arxiv.org/abs/1609.02169), trusted-noise protocol (rate and detection model, Eqs. (22)–(25) in the arXiv PDF).
- [Reciprocal simulation and fixed-block argument](https://qiqc-op.com/problem/op_2e91f2de9c41103f/).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3615#issuecomment-7879695000).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
