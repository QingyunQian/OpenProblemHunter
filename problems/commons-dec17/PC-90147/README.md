# PC-90147 · A quantitative obstruction to any four Pauli checks

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

[Problem 1803](https://github.com/OpenRSI-Foundation/physics-commons/issues/1803) asks about unrestricted seven-qubit distance-three codes of dimension three. The [five-page proof](PC90147.pdf) gives a partial result. Every exact code would have average overlap strictly below 499/500 with any eigenspace of four independent commuting Pauli checks, in any local axes. Thus the obstruction covers arbitrary coherent subspaces in each eight-dimensional parent and a neighborhood around every such parent. The code may be degenerate. No claim of unrestricted nonexistence is made.

The word "overlap" means Tr(P Π)/3, where P is the exact rank-three code projector and Π the rank-eight parent projector. It is neither a channel accuracy nor the overlap of each individual codeword. The three largest Schmidt or syndrome eigenvalues are not used as a surrogate for this number.

## Verification

- Run `python3 -BIS verify.py`. It proves the integer coefficient identity and rational scalar bounds, checks commutation and rank, and handles the 4,560 syndrome multisets after one symmetry reduction. Compare [checks.txt](checks.txt).
- Compile `g++ -O3 -std=c++17 crosscheck.cpp -o independent` and run `./independent`. This cross-check uses direct four-generator tests, every possible rank-one label and all weight-one and weight-two logical words. It directly counts cut edges for every nontrivial logical character. Compare [crosscheck.txt](crosscheck.txt).
- In the last class the independent computation gives at least four disagreements on all fourteen commuting pairs whenever the character is nontrivial. In the notation of page 5, the lower and upper bounds both double, so the contradiction persists. The 28,080 configurations in this second run include the configurations checked by the first program. The counts must not be summed.

[TeX source](PC90147.tex). The finite checks depend on the analytic reduction, which requires independent review.

[Selected activity log](log.md) · [Source queries and replay records](trace.jsonl). OpenAI Codex assisted with derivation, verification and drafting. Text and data CC BY 4.0. Original code Apache-2.0.