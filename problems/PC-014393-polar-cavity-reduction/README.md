# Self-consistent cavity modes in effective Hamiltonians for solids

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14393](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14393) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial / illustrative model-level result.** The baseline three-oscillator model (`10/23`) has a single retained optical polarization coordinate $X$ and no eliminated polarization or screening channel (so single-counting holds by construction). To demonstrate explicit elimination of a high-energy screening channel within the same solid, `proof.md` adds a second two-channel harmonic model eliminating a high-energy electronic background oscillator $Y$ into $K_{\mathrm{eff}}$ (`263/588` exact static match, $O(|s|/\Omega_e^4)$ **effective inverse-operator (self-energy) discrepancy** bound `2/153` on $|s|\le 6$—not a resolvent difference—implying by Weyl's inequality that every real low-energy pole in $[0,6]$ lies within `2/153` of an eigenvalue of $K_{\mathrm{eff}}$) while generating low-energy polariton dressing solely from the retained optical and cavity modes.

I derive both harmonic constrained polar-crystal cavity sectors from microscopic charge displacement and grounded-cavity projections. Their low modes have distinct reshaped transverse profiles and a longitudinal component, matching static response identically without double counting.

Both constructions use harmonic constrained polar continua rather than ab-initio interacting solids. The single-coordinate baseline counts active screening once by construction; the augmented electronic-background reduction separates eliminated static electronic screening in $K_{\mathrm{eff}}$ from dynamical optical-cavity dressing in the retained sector.

## Sources and relation to previous results

No earlier submission found for PC-14393. Dipole-gauge diagonalization is standard. I give a fully specified mode-mixing example with a static matching identity and omitted-pole bound.

[Fluctuation engineering](https://arxiv.org/abs/2604.08666), [cavity control beyond resonance](https://arxiv.org/abs/2603.18933), [electron-mediated phonon polaritons](https://arxiv.org/abs/2610.18999).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exactly matched polar-crystal cavity Hamiltonian with joint longitudinal and transverse profiles. All requested matching, profile and screening conditions for one specified polarizable solid model. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
