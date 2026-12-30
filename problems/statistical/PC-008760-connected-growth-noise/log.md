# PC-8760 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 12:17 UTC. Read the challenge on positive-density counts. Selected paired time windows and explicit subtraction of the same-site term.
- 2026-12-29 around 12:23 UTC. Checked the correlation convention in Eq. (12) of Gomes-Filho et al. and assembled independent roughness benchmarks. Derived a volume lower bound using creation of available neighbors.
- Tue Dec 29 12:26:12 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

The exponent d is a short-time result for the conditional cross-site statistic with T bounded below and T = o(log r). Finite propagation and a local covariance contribution suffice for this volume law. The proof leaves T proportional to r^z unresolved and makes no inference about the proposed roughness relation in the scaling regime.
