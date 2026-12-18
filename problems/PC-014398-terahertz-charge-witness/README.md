# Terahertz photon statistics as a diagnostic of electronic order

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14398](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14398) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

This is a **partial result**: the characteristic-function quadrature witness and full-interaction finite-pulse error bound are derived for an **effective transverse-field Ising dimer model coupled to a single cavity mode with no leakage during loading and a calibrated coupling envelope**, rather than a full microscopic protocol in a real correlated solid. In this effective model, the released cavity quadrature bounds the initial zero-momentum charge structure factor $\langle m^2\rangle$, and an explicit finite-shot test separates oriented-domain mixtures from disordered charge even at identical vanishing field mean.

An order-of-magnitude check for a $1\,\mathrm{THz}$ mode ($T=0.50\,\mathrm{ps}$, $d_0 \approx 14.4\,\mathrm{D}$, $V_{\mathrm{eff}} = 10^{-15}\,\mathrm{m}^3$) shows collective $g_{\max} \sim 0.5\,\omega$ with $N \sim 7\times 10^4$ dimers and $\hbar|h| \le 13\,\mu\mathrm{eV}$; however, switching permanent dimer-dipole coupling on and off within half a THz period (without cavity leakage, switch radiation, or higher modes) is an **idealized model assumption** on which the concrete $c=1, 2|h|T\le 0.02$ separation depends. It probes charge alignment and cannot alone certify macroscopic quantum coherence. No fabricated measurements are claimed.

## Sources and relation to previous results

No earlier submission found for PC-14398. Prior work links photon correlations to electronic phases. My construction uses a bounded characteristic-function score with a full-interaction finite-pulse error bound.

[Fluctuation engineering](https://arxiv.org/abs/2604.08666), [electronic phases from photonic correlations](https://journals.aps.org/prx/abstract/10.1103/67zs-hqf3), [polarization-resolved statistics](https://arxiv.org/abs/2606.11550).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A bounded terahertz quadrature witness of charge order with finite-pulse bias control. A specific fluctuation measurement predicting a quantitatively identified feature of charge order, with a detection protocol. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
