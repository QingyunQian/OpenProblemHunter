# PC-007746: The 137-Letter Maximal-Weight Alphabet for Six-Parton MHV Channels with Quarks

## Verdict

**YES.** The 137-letter symbol alphabet $A_{137}$ occurring across the weight-four symbols of the three inequivalent two-loop planar six-gluon MHV hard functions suffices for the weight-four symbols of the maximally-transcendental two-loop planar hard functions in **every** external-quark six-parton MHV channel—across all nine inequivalent planar `2q4g` and `4q2g` channels (both distinct-flavor and identical-flavor) and across every order in the planar $N_f / N_c$ expansion ($N_f^0$, $N_f^1$, and $N_f^2$). Six-quark MHV amplitudes do not exist by chirality conservation.

## Contents

- [`proof.md`](proof.md): Complete, self-contained mathematical proof establishing:
  1. Complete chirality and planar channel classification (6-quark MHV = 0; exactly 9 inequivalent planar leading-color channels across `2q4g`, `4q2gA`, and `4q2gB`; identical-flavor reduction; combinatorial kissing-box proof that $N_f^2 = 0$ at maximal weight four for every external-quark channel).
  2. Exact decomposition of the 30-letter complement $A_{167} \setminus A_{137}$ into the 48-dimensional quotient $E_{48} = V_{\text{full}} / V_{137}^{\text{full}}$, including full accounting of non-cyclic dipole shuffle products arising from missing color-flow dipoles across external quark–antiquark pairs.
  3. Exact $+1$ penta-box pairing $R^{\text{pb}}_{6,jkl} = +R^{\text{pb}}_{6,jlk}$ across all nine external-quark channels (both `2b <-> 2b` and asymmetric `2a <-> 2c` topologies, at both $N_f^0$ and $N_f^1$), verified via exact $\mathbb{Q}[i]$ literal $4 \times 4$ Dirac Ward-verified QCD Feynman-rule 8-cuts, proving that all genuinely two-loop IR-finite prescriptive integrals lie strictly inside $V_{137}$.
  4. The Quotient-$E_{48}$ Inhomogeneous Elimination Theorem over exact $\mathbb{Q}$, combining 53/53 strictly isolated one-loop chiral-box spurious poles, universal two-particle collinear limits, 4D Lorentz-invariant parity-odd triple-collinear vanishing, and the universal soft-gluon limit $p_6 \to 0$ on `4q2gB` ($N_f^1$), eliminating all 48 extra-30 directions unconditionally across every channel.
- [`verify_all.py`](verify_all.py): Self-contained Python 3 (standard-library-only) exact verification suite executing all six verification modules over exact $\mathbb{Q}$, $\mathbb{Q}[i]$, and $\mathbb{F}_P$.
- [`verification_output.txt`](verification_output.txt): Exact captured stdout of `python3 verify_all.py`.
- [`log.md`](log.md): Concise research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted research trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 integrity manifest for all tracked files.

## Reproducibility

```bash
python3 verify_all.py
```

Requires only Python 3.8+ standard library (zero external packages or external data files).
