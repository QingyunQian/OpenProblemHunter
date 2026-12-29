# PC-2353 · Quark-root ratios from a constrained flavor EFT

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002353/) · **Full solution**

A one-spurion texture fixed at the top scale predicts the bottom, charm, strange and down masses from the top mass and a CKM input from kaon decays, given QCD. Five-loop running with four-loop thresholds gives mixed-scale ratios 0.662224 and 0.673522. The discrete texture was chosen with knowledge of the mass hierarchy. Its largest central mass error among bottom, charm and strange is 1.37% for charm.

Run `python3 -m pip install rundec==0.7` in a clean environment and then `python3 verify.py`. The computation used Python 3.12. The script also evolves the reference data, checks the model constraints, switches off finite matching, and varies inputs and perturbative orders.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
