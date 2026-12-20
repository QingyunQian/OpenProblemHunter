# Evaluate the optimized LOCC distillable key of amplitude-damping probe states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3646](https://github.com/OpenRSI-Foundation/physics-commons/issues/3646) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/ab0502707d2958300adfb1aca5dd7bd7a646140d/proposals/two-way-secret-key-capacity-qubit-amplitude-damping)

## Question

For $0<p<1$ let $\mathcal A_p$ have Kraus operators $\operatorname{diag}(1,\sqrt{1-p})$ and $\sqrt p|0\rangle\langle1|$. Evaluate explicitly
$$K_2(\mathcal A_p)=\sup_{\psi_{RA}\ {\rm pure},\,R\simeq A} K_D(({\rm id}\otimes\mathcal A_p)(\psi_{RA})).$$
Here $K_D$ allows asymptotic two-way LOCC distillation from many copies with vanishing trace-distance key error against a purification and public transcript. The channel capacity permits arbitrary adaptive protocols and no preshared private resource. Singh and Wilde, arXiv:2612.25102v1, Thm. 6.2 and Eq. (C.15), already give the probe reduction. The remaining question is the value of the optimized key, distinct from the entanglement-generation task PC-90327.

## Results and scope after review

The endpoint values are 1 and 0. For a benchmark lower bound credit Zhang and Cui [#3269](https://github.com/OpenRSI-Foundation/physics-commons/issues/3269), since distilled ebits yield key. Use their [fixed actions and proof](https://github.com/DelicateNorman/pc-90327/tree/74797320bf36d8e339a2a60f4683a76db141e62b/submission). For $(n,m)$ in
$$(140,58),(140,56),(80,32),(120,48),(132,51),(138,53),(138,52),(60,20),(108,36),(6,2)$$
take the maximum $Y_{\rm rec}$ of $n^{-1}\sum_k\binom mk(1-p)^kp^{m-k}V(n,m,k)$. For $k=0$ or $m=n$ use zero, for $k=m$ use $\log_2\binom nk$. Canonicalize by complemented swap when $m+k>n$. For a stop use positive-part hashing $\log_2[\binom nm/\binom n{m-k}]$ in this orientation. For an action $(f,d,i)$ swap once more if $f=1$, giving $(x,y)$, and sum $V(d,i,j)+V(n-d,x-i,y-j)$ with weights $\binom ij\binom{x-i}{y-j}/\binom xy$.

Their **combined** envelope includes reverse coherent information and the six-site weight-two rate $[(1-p)^2\log_2 15+2p(1-p)\log_2 3]/6$. It exceeds $0.93B(p)$ for $0<p<1$, where $B(p)=\log_2[1+(1-p)p^{p/(1-p)}]$ is the sector upper bound. The uniform guarantee refers to their interval proof over that combined envelope, not to a grid or the small DP alone. At $p=1/2$ the $(132,51)$ plan gives $0.304903168212\ldots$ against $B=\log_2(5/4)$.

## Motivation

An exact solution would quantify how much secret key a dissipative qubit link can support when Eve sees the lost excitation and the public transcript.

## Evaluation and reproduction

Supply an achievable key rate and matching converse for the optimized distillable key. The checker uses the fixed-plan coefficients, reverse coherent information, the small DP and selected analytic bounds, with a mandatory 0.3049031682 floor at the midpoint. It rejects 0.303 and nonfinite values there. Recompute the coefficients with plans.py and the pinned choices.txt. This is numerical screening only.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt). Run python3 regression.py for the review examples. See [regression output](regression.txt). Rebuild roots.json by running python3 plans.py choices.txt with [the original choices.txt](https://github.com/DelicateNorman/pc-90327/blob/74797320bf36d8e339a2a60f4683a76db141e62b/submission/choices.txt) from Zhang and Cui. The script checks the data digest. See [root evaluations](plan-results.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- K. Horodecki, M. Horodecki, P. Horodecki, and J. Oppenheim, *Secure Key from Bound Entanglement*, Phys. Rev. Lett. **94**, 160502 (2005), https://doi.org/10.1103/PhysRevLett.94.160502, https://arxiv.org/abs/quant-ph/0309110.
- S. Pirandola, R. García-Patrón, S. L. Braunstein, and S. Lloyd, *Direct and Reverse Secret-Key Capacities of a Quantum Channel*, Phys. Rev. Lett. **102**, 050503 (2009), https://doi.org/10.1103/PhysRevLett.102.050503, https://arxiv.org/abs/0809.3273.
- R. García-Patrón, S. Pirandola, S. Lloyd, and J. H. Shapiro, *Reverse Coherent Information*, Phys. Rev. Lett. **102**, 210501 (2009), https://doi.org/10.1103/PhysRevLett.102.210501, https://arxiv.org/abs/0808.0210.
- M. Takeoka, S. Guha, and M. M. Wilde, *The Squashed Entanglement of a Quantum Channel*, IEEE Trans. Inf. Theory **60**(8), 4987–4998 (2014), https://doi.org/10.1109/TIT.2014.2330313, https://arxiv.org/abs/1310.0129.
- M. Christandl and A. Müller-Hermes, *Relative Entropy Bounds on Quantum, Private and Repeater Capacities*, Commun. Math. Phys. **353**, 821–852 (2017), https://doi.org/10.1007/s00220-017-2885-y, https://arxiv.org/abs/1604.03448.
- S. Pirandola, R. Laurenza, C. Ottaviani, and L. Banchi, *Fundamental limits of repeaterless quantum communications*, Nature Communications **8**, 15043 (2017; updated arXiv v25, 2026), https://doi.org/10.1038/ncomms15043, https://arxiv.org/abs/1510.08863 (Eqs. (48)–(49), Supplementary Eqs. (S211)–(S232)).
- L. Rigovacca, G. Kato, S. Bäuml, M. S. Kim, W. J. Munro, and K. Azuma, *Versatile relative entropy bounds for quantum networks*, New J. Phys. **20**, 013033 (2018), https://doi.org/10.1088/1367-2630/aa9fcf, https://arxiv.org/abs/1707.05543.
- S. Khatri, K. Sharma, and M. M. Wilde, *Information-theoretic aspects of the generalized amplitude-damping channel*, Phys. Rev. A **102**, 012401 (2020), https://doi.org/10.1103/PhysRevA.102.012401, https://arxiv.org/abs/1903.07747 (Proposition 10, Eqs. (205)–(207)).
- O. Fawzi, A. Shayeghi, and H. Ta, *A Hierarchy of Efficient Bounds on Quantum Capacities Exploiting Symmetry*, IEEE Trans. Inf. Theory **68**, 7346–7360 (2022), https://doi.org/10.1109/TIT.2022.3182101, https://arxiv.org/abs/2203.02127 (PPT/Rains-type $Q_2$ converse comparison).
- C. Harney and S. Pirandola, *End-to-end capacities of imperfect-repeater quantum networks*, Quantum Sci. Technol. **7**, 045009 (2022), https://doi.org/10.1088/2058-9565/ac7ba0, https://arxiv.org/abs/2207.05481 (Sec. IV.A.1, Eqs. (25)–(26)).
- D. Abdelhadi, T. Jochym-O'Connor, V. Siddhu, and J. Smolin, *Adaptive channel reshaping for improved entanglement distillation*, Phys. Rev. Research **8**, 013018 (2026), https://doi.org/10.1103/8kdf-37gp, https://arxiv.org/abs/2410.22295.
- S. Pirandola, *Exact series formulas for the capacities of the amplitude damping channel*, preprint (September 2026), https://arxiv.org/abs/2609.31609, https://doi.org/10.5281/zenodo.22964748.
- S. Pirandola, *Improved two-way capacity upper bounds for amplitude-damping channels*, preprint (v2, December 13, 2026), https://arxiv.org/abs/2611.29650 (Eq. (2), Section VI, Theorem 6, Appendices B–E).
- X. Zhang and Z. Cui, *Splitting excitation sectors for two-way amplitude damping* (accepted partial solution `#3269` to Physics Commons `PC-90327`, December 18, 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/3269.
- Catalog pointer: QIQCOP Zoo record `op_c4726b570e765f51` (https://qiqc-op.com/problem/op_c4726b570e765f51/).
- Singh and Wilde, [arXiv:2612.25102v1](https://arxiv.org/abs/2612.25102v1), Theorem 6.2 and Eq. (C.15).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3646#issuecomment-7880578149).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
