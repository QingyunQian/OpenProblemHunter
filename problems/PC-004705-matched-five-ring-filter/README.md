# Topological disorder protection in compact few-ring photonic devices without a large spatial bulk

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4705](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4705) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A **partial, conditional result**: for two matched five-ring filters sharing an identical nominal complex transfer function, finite loss, and i.i.d. inter-ring coupling errors (chiral-symmetry-preserving disorder), mean carrier drop power rises from 0.782104 to 0.976798 and 95% yield rises from 6/16 to 16/16. However, when Gaussian ring resonance-frequency offsets ($\sigma_\omega \in [0.01, 0.1]$, $g = 0.1$) are added in `check.py`, both five-ring circuits drop similarly in mean carrier power and yield, and a natural single add-drop ring baseline ($0.980296$ nominal, immune to inter-ring coupling disorder) slightly outperforms both five-ring designs on carrier power. No fabrication data or universal superiority over conventional single- or multi-ring layouts is claimed.

## Sources and relation to previous results

No earlier solution found for PC-4705. SSH pinning is known. The contribution is a matched, isoresponse control with exact yield comparison.

[Ring topology review](https://arxiv.org/abs/2007.11807), [theta cavities](https://arxiv.org/abs/2607.09915), [synthetic SSH characterization](https://arxiv.org/abs/2609.21440).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Matched five-ring filters with a disorder yield increase from six to sixteen cases out of sixteen. The requested existence comparison for a specified compact device, fabrication model, calibration and observable. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
