# Verified Sources (`PC-005161`)

Every source listed below was directly opened and inspected during this investigation:

1. **W. W. Ho, T. Mori, D. A. Abanin, and E. G. Dalla Torre**, *Quantum and classical Floquet prethermalization*, `https://arxiv.org/abs/2212.00041` (Annals of Physics 454, 169297 (2023)).
   - Directly opened LaTeX source (`FloquetPrethermalization_v1.tex`). Verified exact setup and local norm definition $\Lambda = \max_{t \in [0,T]} \max_i \sum_{X:|X|\le k, i\in X} \|h_X(t)\|$ (Section 2, Eqs. (1)–(2)), baseline Theorems 1–2 (Section 2.1), Floquet-Magnus and rotating-frame renormalization summaries (Sections 2.2–2.3), extensions and emergent symmetries (Section 5), and the explicit open question on strengthening prethermalization bounds under multiple conservation laws (Section 7, Summary and discussion).

2. **T. Mori, T. Kuwahara, and K. Saito**, *Rigorous Bound on Energy Absorption and Generic Relaxation in Periodically Driven Quantum Systems*, `https://arxiv.org/abs/1509.03968` (Phys. Rev. Lett. 116, 120401 (2016)).
   - Directly opened full LaTeX source including Supplementary Material. Verified exact $k$-local / $g$-extensive definitions, nested commutator inequality (Eqs. (S4)–(S6)), and baseline theorem $\|H_F^{(n_0)}(mT) - H_F^{(n_0)}\| \le 16 g^2 k \, 2^{-n_0} N_V (mT)$ with $n_0 = \lfloor 1/(8 g k T) - 1 \rfloor = \lfloor \Omega / (16\pi k \Lambda) - 1 \rfloor$ (baseline exponent $c_{\mathrm{MKS}} = \frac{\ln 2}{16\pi k}$).

3. **T. Kuwahara, T. Mori, and K. Saito**, *Floquet-Magnus theory and generic transient dynamics in periodically driven many-body quantum systems*, `https://arxiv.org/abs/1508.05797` (Annals of Physics 367, 96–124 (2016)).
   - Directly opened full LaTeX source. Verified $k$-local Floquet-Magnus truncation framework and local-driving / transient-dynamics bounds.

4. **D. A. Abanin, W. De Roeck, W. W. Ho, and F. Huveneers**, *A rigorous theory of many-body prethermalization for periodically driven and closed quantum systems*, `https://arxiv.org/abs/1509.05386` (Commun. Math. Phys. 354, 809–827 (2017)).
   - Directly opened full LaTeX source. Verified potential-norm framework $\|Z\|_\kappa = \sup_x \sum_{S \ni x} e^{\kappa|S|} \sup_t \|Z_S(t)\|$, iterative rotating-frame unitary construction $Y(t) = e^{A_{n_*}(t)} \cdots e^{A_0(t)}$, slow-heating Theorem 2.2, local-observable Lieb-Robinson Theorem 2.3, and static emergent quasi-conservation setup $G = \nu N + H$ (Section 3).

5. **D. A. Abanin, W. De Roeck, W. W. Ho, and F. Huveneers**, *Effective Hamiltonians, prethermalization, and slow energy absorption in periodically driven many-body systems*, `https://arxiv.org/abs/1510.03405` (Phys. Rev. B 95, 014112 (2017)).
   - Directly opened full LaTeX source. Verified single-exponential gauge-transformation formalism $Q(t) = e^{\Omega(t)}$, Duhamel generator transformation formula, and local observable approximation via Lieb-Robinson bounds.

6. **W. W. Ho and W. De Roeck**, *A Rigorous Theory of Prethermalization without Temperature*, `https://arxiv.org/abs/2011.14583` (2020).
   - Directly opened arXiv abstract/metadata page to verify context on emergent global symmetries and quasi-conserved charges in driven many-body systems.

7. **P. Sala, T. Rakovszky, R. Verresen, M. Knap, and F. Pollmann**, *Ergodicity-breaking arising from Hilbert space fragmentation in dipole-conserving Hamiltonians*, `https://arxiv.org/abs/1904.04266` (Phys. Rev. X 10, 011047 (2020)).
   - Directly opened arXiv abstract/metadata page to verify strong vs. weak Hilbert-space fragmentation in dipole-conserving chains and the restoration of thermalizing Krylov sectors upon including longer-range dipole-conserving terms.

8. **W. De Roeck and V. Verreet**, *Very slow heating for weakly driven quantum many-body systems*, `https://arxiv.org/abs/1911.01998` (2019).
   - Directly opened full LaTeX source (`intermediateslow12.tex`). Verified Theorems 1 and 2 (static and periodically driven spin systems $H(t) = H^0(t) + g W(t)$ with $q$ integer-spectrum mutually commuting operators $N^{(\alpha)}$ and Diophantine coupling condition at intermediate frequency $T = O(1)$, yielding stretched-exponential remainder $\|\hat{V}(t)\|_\kappa \le g \exp(-c[gT(1+1/x)]^{-1/p})$ for $p > q + \tau + 1$ and dressed-charge quasi-conservation without a time-independent effective Hamiltonian $H_{\mathrm{eff}}$).
