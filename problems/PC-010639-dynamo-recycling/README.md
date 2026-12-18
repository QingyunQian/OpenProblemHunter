# PC-10639 · When reconnection helps a folded dynamo and when it costs growth

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10639) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

A two-population closure gives the exact growth threshold s > k + qr − (1−l)kr/(r+d) and a sign test for the response to faster reconnection. We derive the stability of a saturating equilibrium and a paired energy diagnostic for distinguishing recovered stretching from nonideal loss.

The magnetic energy identity is general under the stated MHD assumptions. The threshold, partial derivative and equilibrium are conditional on a rate model. No fitted plasma parameters or universal Lundquist threshold are claimed.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for this problem.

[Collisionless magnetogenesis](https://arxiv.org/abs/2308.01924), [ion-electron dynamo](https://arxiv.org/abs/2607.04437).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
