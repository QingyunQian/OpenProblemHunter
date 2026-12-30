# PC-5993 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 17:40–17:43 UTC. Located the crossover discrepancy in Singh et al. and traced the primary LJ temperatures and K values to Singh and Singh, Table I. Checked their shell count and entropy closure. Consulted the canonical isomorph literature and the KA potential specification in the sources.
- 17:46–17:48 UTC. Recorded two independent NVT-targeted trajectories at each of the three tabulated temperatures. Compared kinetic temperature, unwrapped displacement and the energy decomposition. The slope comparison uses the actual LJ entries, retaining the published power law as a separate control.
- 17:50–17:53 UTC. Repeated each point with a new seed at half step, combined the nine short series and compared the direct covariance regression with a least-squares solve. The two half-series energies showed drift, motivating longer controls.
- 17:53–17:59 UTC. Increased the target-temperature relaxation and sampling time fourfold with another seed. Stored the series separately to keep the sensitivity check independent.
- 18:01 UTC. Confirmed that the common source with a duration argument regenerates both original and extended rows byte for byte for density 1.2, seeds 6051 and 6054.
- Tue Dec 29 17:59:08 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14064#issuecomment-8209178265) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/f3e6735af2542b018dccacbc5b9963e242f5e802/problems/soft-matter/PC-005993-crossover-covariance). I separate the equilibrium MD measurements from the missing microscopic CRC test and give an explicit derivative ambiguity.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
