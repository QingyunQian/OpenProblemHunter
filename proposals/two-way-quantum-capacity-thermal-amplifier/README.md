# Exact common two-way capacity of a thermal attenuator and reciprocal amplifier (PC-90134 extension)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3565](https://github.com/OpenRSI-Foundation/physics-commons/issues/3565) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/85e1b2c89967b582bd37b9a1752de8ae0da23b10/proposals/two-way-quantum-capacity-thermal-amplifier)

## Question

Please consider this as an exact-value extension of [PC-90134](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90134), or merge it there. For $0<\eta<1$ and a fresh thermal environment mode $e$ of mean photon number $b$ per use, define $L_{\eta,b}$ by $a'=\sqrt\eta a+\sqrt{1-\eta}e$ and $A_{\kappa,b}$ by $a'=\sqrt\kappa a+\sqrt{\kappa-1}e^\dagger$ with $\kappa=1/\eta$. Find the common two-way LOCC entanglement generation capacity in ebits per use, taking the supremum over fixed finite mean input photon budgets, for $0<b<\eta/(1-\eta)$. The parties have free authenticated classical communication, no preshared entanglement and vanishing asymptotic error.

This is the **same unknown** $Q_2(A_{\kappa,b})=Q_2(L_{\eta,b})$. An affirmative resolution of PLOB attainability throughout PC-90134 settles this completely. A negative example there may leave the exact function undetermined. No separate amplifier-only priority is requested.

## Results and scope after review

Pirandola, arXiv:2612.25094, Eq. (20), gives reciprocity. Write $g(b)=(b+1)\log_2(b+1)-b\log_2 b$. Coherent information in the appropriate direction gives the baseline $[-\log_2(1-\eta)-g(b)]_+$ and PLOB bounds the rate above by $-\log_2(1-\eta)-b\log_2\eta-g(b)$. At zero thermal noise the bounds coincide and above or at the entanglement-breaking threshold the rate is zero. Non-Gaussian distillation gives positive rates below that threshold even where the baseline vanishes. The probe-state reduction in arXiv:2612.27191 still requires evaluation of distillable entanglement.

## Motivation

One exact function would determine both devices. The secret-key problem in #3615 permits private-state targets and has a different operational definition.

## Evaluation and reproduction

Supply a capacity formula with a matching achievable entanglement rate and adaptive converse across the open domain, or a rigorous improvement labeled as partial. The script checks the reciprocal bound arithmetic only. A numerical extrapolation of a Gaussian protocol cannot certify the optimum.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- S. Pirandola, R. Laurenza, C. Ottaviani, and L. Banchi, *Fundamental limits of repeaterless quantum communications*, Nature Communications **8**, 15043 (2017), https://doi.org/10.1038/ncomms15043, https://arxiv.org/abs/1510.08863v9 (Eqs. (26)–(28) and Supplementary Note 4).
- A. S. Holevo, *Entanglement-breaking channels in infinite dimensions*, Problems of Information Transmission **44**, 171–184 (2008), https://doi.org/10.1134/S0032946008030010.
- R. Laurenza, C. Lupo, G. Spedalieri, S. L. Braunstein, and S. Pirandola, *Channel Simulation in Quantum Metrology*, Quantum Measurements and Quantum Metrology **5**, 1–12 (2018), https://doi.org/10.1515/qmetro-2018-0001, https://arxiv.org/abs/1712.06603v2 (Section 6).
- F. A. Mele, L. Lami, and V. Giovannetti, *Maximum tolerable excess noise in continuous-variable quantum key distribution and improved lower bound on two-way capacities*, Nature Photonics **19**, 329–334 (2025), https://doi.org/10.1038/s41566-024-01595-9, https://arxiv.org/abs/2303.12867v4 (Supplemental Material Sec. V.2, Theorems S13, S21, S22, Eqs. (S21), (S79), (S99), (S125)–(S130), (S159), (S244)).
- M. Barber and S. Pirandola, *Improved lower bound for the two-way-assisted quantum capacity of the bosonic thermal-loss channel* (preprint, 2026), https://arxiv.org/abs/2609.27792v2.
- S. Pirandola, *Energy-constrained two-way capacities of pure-loss and quantum-limited amplifier channels* (preprint, 2026), https://arxiv.org/abs/2610.06832v3.
- S. Pirandola, *Energy-constrained two-way capacity bounds for noisy Gaussian channels* (preprint, 2026), https://arxiv.org/abs/2610.08786v2.
- M. Barber and S. Pirandola, *PPT-assisted capacities of bosonic Gaussian channels* (preprint, 2026), https://arxiv.org/abs/2610.26783v2 (Theorem 2).
- M. Barber and S. Pirandola, *When does a noisy Bell pair attain the Rains bound?* (preprint, 2026), https://arxiv.org/abs/2611.33317v2.
- S. Pirandola, *Exact quantum capacities of low-noise bosonic Gaussian channels* (preprint, 2026), https://arxiv.org/abs/2612.25094v1 (Section V, Eq. (20)).
- S. Pirandola, M. Barber, L. Banchi, and G. Spedalieri, *Two-way quantum and secret-key capacities of bosonic channels* (preprint, 2026), https://arxiv.org/abs/2612.27191v1 (Theorems 1 & 4, Corollaries 5 & 6, Table 1, Section VII).
- Catalog pointer: QIQCOP `op_709c2048154de463` (https://qiqc-op.com/problem/op_709c2048154de463/).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3565#issuecomment-7874315249).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
