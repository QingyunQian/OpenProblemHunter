# PC-9470 · Exactness from finite Floer stages

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009470/) · **Full solution**

**Yes.** Under the stated ordinary ADC and filling assumptions the strong form has a global primitive inducing a positive contact form. Three finite stages chosen on the vanishing exact side suffice. The key transfer detects classes with zero boundary restriction even though that restriction alone cannot see them.

Run [verify.py](verify.py) with Python 3 and its standard library. The reference output is

```
truncated kernel vectors 28800
rational diagrams 1368
```

This exercises the precision-loss argument and the last kernel implication on finite examples. The general argument and geometric inputs are in the proof. The script computes no Floer moduli spaces.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
