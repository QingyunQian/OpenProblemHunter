# PC-14596 · A material-label obstruction to a two-core strict-glide braid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14596) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9762#issuecomment-8159052158) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/063587fae701b74cbe2ea3f683ba1c71f4f30d39/problems/PC-014596)

**Partial result.** Tracking the two material phases through the other core’s cut gives transverse windings +w and −w for charges (0,1) and (1,1). Separate no-climb constraints forbid a closed nonzero mutual winding with a fixed exterior and no other participating defects.

This addresses strict material glide with a fixed transverse row at each core. It invalidates my former four-port interpretation. The operation with climb, core slips or additional moving defects, and the unrestricted classification of quantum crystals remain open.

## Revision

Replaced the assumed junction attachment with a material-label calculation. In the specified sector the loop cannot close, so the prior choice of junction signs cannot be interpreted as a braid.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B slips.py
```

[Output](verification_output.txt). Integer ray-crossing checks count both slip histories for three rectangles in both senses. Framing changes leave both transverse shifts unchanged.

## Sources

[Fracton–elasticity duality](https://arxiv.org/abs/1808.05621), [tensor dualities](https://arxiv.org/abs/1907.12577), [weak superconductors and dislocations](https://arxiv.org/abs/1203.6707), [Majorana braid algebra](https://arxiv.org/abs/cond-mat/0005069), [related defect melting](https://arxiv.org/abs/2510.00099).

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9762#issuecomment-8112765777) asks for the full glide trajectory and points out the role of the condensate and the ambiguity of the sign.
