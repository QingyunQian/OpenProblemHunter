# PC-2034 · A basin entropy identity and a fixed-density KA80:20 closure test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons #3171](https://github.com/OpenRSI-Foundation/physics-commons/issues/3171) · partial result · [Revised statement and proof](proof.md)

With the notation of the proof, $dr/d\log T=[(1-r)D-M-rB]/X$ at fixed pressure, and an analogous identity holds at fixed volume. In constant-density KA80:20 over $T=0.50$ to $1.00$, the primary endpoint estimate is $+0.0260$, the direct moment integral is $-0.00466$ and the smoothed PEL integral is $+0.0144$.

## Changes after review

The direct estimate has the wrong sign and the smoothed comparison is qualitative only. The residual is not an independently measured anharmonic covariance. A material-specific constant-pressure test remains open.

## Reproduction

Run python3 check.py for the embedded-data reanalysis. See replay.txt for every interval, both integrals and the minimax table.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/940d685042afc1f5b87caa7fb9e6c9bc750dd851/problems/PC-002034-basin-entropy-budget) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
