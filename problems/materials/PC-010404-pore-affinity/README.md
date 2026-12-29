# PC-10404 · A matched-affinity pore test for calcite precipitation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010404/) · Full solution

For a specified calcite slit model an exact rate crossover separates solubility suppression from substrate promotion. At a 120-degree wall the solubility shift wins at 6 and 12 nm, while the wall wins at 24 and 48 nm. The 6 and 48 nm assignments survive the indicated two-parameter sensitivity box.

A conditional capillarity calculation with independently specified pore affinity and contact law. The comparison concerns rates per solution volume in the chosen metastable calcite channel. Width and wall parameters describe model interventions, without fitting a particular rock.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Calcite nucleation thermodynamics](https://eprints.whiterose.ac.uk/id/eprint/86509/8/WRRO_86509.pdf), [thermodynamic and kinetic parameters](https://chemrxiv.org/engage/api-gateway/chemrxiv/assets/orp/resource/item/60c746a4842e6521f3db2851/original/thermodynamic-and-kinetic-parameters-for-calcite-nucleation-on-peptoid-and-model-scaffolds-a-step-toward-nacre-mimicry.pdf), [pore-size and rate considerations](https://doi.org/10.1038/s42004-023-01049-3).

Text and data CC BY 4.0. Code Apache-2.0.
