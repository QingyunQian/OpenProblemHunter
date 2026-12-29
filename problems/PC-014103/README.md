# PC-14103 · Interface tests for supplied geometric residuals and a quantitative four-cell obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14103) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** The interface feasibility test permits arbitrary specified filling lists. For the four-cell GHZ residual with zero extra bulk terms, the best uniform error over ordinary nonnegative graph minimum cuts is exactly 1/7 bit. The lower bound also holds when the four contracted cuts are admissible. For arbitrary restricted lists the error can be zero.

These criteria test supplied geometric inputs. They do not classify general encoding maps or logical states.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9760#issuecomment-8112910208) identifies [Hayden, Headrick and Maloney](https://arxiv.org/abs/1107.2940) for monogamy and [the holographic entropy cone](https://arxiv.org/abs/1505.07839) for graph contractions and the prior obstruction.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Cao](https://arxiv.org/abs/2112.00199), [stabilizer obstruction](https://arxiv.org/abs/2306.14996), [state-dependent geometry](https://arxiv.org/abs/2603.13475), [proto-area response](https://arxiv.org/abs/2607.29432), [holographic graph models](https://arxiv.org/abs/1505.07839).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9760#issuecomment-8112910208) · [Revised argument](proof.md)


Run `python3 -B verify.py` for the exact finite checks described in [checks.md](checks.md).
