# Distinguishing four mechanisms of avalanche criticality in finite neural recordings (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2140](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2140) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result (idealized $64\times 128$ model array under explicit resets and conditioning).** I construct four representative lattice models whose finite censored baseline excursion laws are **identical under explicit resets and conditioning** (Model 4 requires resetting its feedback variable $z = 0$ before each baseline trial, and Model 3 is matched only conditional on pulses that trigger an event), and show different responses to drive interruption, paired pulses, and sustained gain offset. For an **idealized $64\times 128$ array** with calibrated single-site pulses and independent per-bit report flips $\le 0.01$, the combined classification error is below `0.001`.

This is a **partial result**, not a full experimental-preparation error analysis: it does **not** include electrode subsampling, gain-offset calibration uncertainty, spontaneous background input, or nonstationarity of a real MEA slice culture or awake-mouse recording, and under **free-running** feedback at $u=0$ (without resetting $z=0$), Model 4 fluctuates with exact stationary `sd(z) = 0.100250` and `sd(p) = 0.025000` (`P(w1=1) = 0.498750`, `P(w1=2) = 0.250625`), so baseline matching is **not** exact without resets.

## Sources and relation to previous results

No earlier submission found on PC-2140. The sandpile excursion mechanism is established. I use it to match full baseline laws (under the stated reset and conditioning assumptions) before a finite discrimination test on the idealized array.

[Four scenarios](https://pmc.ncbi.nlm.nih.gov/articles/PMC11117095/), [finite network scaling](https://arxiv.org/abs/2211.06296), [directed sandpile background](https://arxiv.org/abs/cond-mat/0202345).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision clarified the idealized-array scope, gain-offset sensitivity, reset/conditioning requirements, and added the exact free-running feedback stationary calculation.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
