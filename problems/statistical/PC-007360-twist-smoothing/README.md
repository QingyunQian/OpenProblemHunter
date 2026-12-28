# An independent Gaussian component in every subsequential twist limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-7360](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7360) · partial result

For a uniform domino tiling of any even-volume three-dimensional box, the twist distribution is within exponentially small total variation of a convolution with a fair binomial of linearly many trials once the shortest side is large. This gives a linear variance lower bound, square-root anti-concentration and a smooth local limit along every weakly convergent normalized subsequence.

Entropy maximization and patching imply an exponential lower-tail estimate for the number of available trits on a fixed grid. Conditioning on the exterior preserves the independence of their signs, regardless of aspect ratio.

Tightness and Gaussianity of the residual summand have not been proved.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
