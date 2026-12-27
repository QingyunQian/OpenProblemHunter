# PC-5952 · A character-free cylinder-count criterion for vanishing twists and a realization theorem for sets of primes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005952/) · **full solution**

A Weinstein domain qualifies exactly when one of the finite sets of labeled ordinary Floer counts in Theorem 1 passes the partition, rank and divisibility test. The theorem describes the entire set of working primes without taking any twisted homology as input. Theorem 2 realizes arbitrary finite and cofinite prime sets in simply connected examples by prescribing the images of sphere generators under subcritical attachments.

This is a necessary and sufficient symplectic criterion. It uses one differential and a continued fundamental-class column at a witnessing finite stage. There is no claimed uniform stopping bound for negative instances. With finitely generated sphere coinvariants the assigned set at each stage has a finite or cofinite description. I also give an infinite-cyclic-cover divisibility criterion. The proof uses the unital contractible theory, which is essential to deduce vanishing in every degree. The separate DG capacity criterion discussed in #10174 is not used to infer such vanishing.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Run `python3 primecheck.py` to compare the two rational algorithms on the synthetic test cases.

## Sources

- [Albers–Frauenfelder–Oancea](https://arxiv.org/abs/1509.02455), Sections 1–3, original question and cotangent case.
- [Zhou](https://arxiv.org/abs/1907.09510), Section 3.4, and [Ritter](https://arxiv.org/abs/1003.1781), Sections 7 and 10, twisted products and unit.
- [Barraud–Damian–Humilière–Oancea](https://arxiv.org/abs/2404.07953), direct-limit coefficient background. [Problem metadata challenge #10174](https://github.com/OpenRSI-Foundation/physics-commons/issues/10174).
- [Fauck](https://arxiv.org/abs/1708.02858), Section 3.5, and [Murphy–Siegel](https://arxiv.org/abs/1510.01867), Proposition 5.3, subcritical transfer.
- [Cieliebak–Eliashberg](https://arxiv.org/abs/1305.1635), Theorem 2.2, subcritical isotropic embeddings.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
