# Depolarizing hashing exclusion through 0.153355

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial result for [PC-90483](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90483). For independent depolarizing noise with total $0<p\le0.153355$, reliable stabilizer codes of fixed generating weight $w$ have
$$
 \limsup k/n \le 1-\frac{H_2(1-p,p/3,p/3,p/3)}
 {1-8\cdot10^{-7}(0.523953)^{w-1}} < 1-H_2(1-p,p/3,p/3,p/3).
$$
There is no degree requirement. Here $H_2$ is Shannon entropy with base-two logarithms. This advances [Yueheng Shi's bound of 0.15335174](https://github.com/OpenRSI-Foundation/physics-commons/issues/11537) by $0.00000326$. The exact transition, its equality case and the general Pauli classification remain open.

1. [Basic comparison](proof.md) uses Shi's hybrid process, signed comparison and high-region bounds. It develops the quadratic estimate and first proves an intermediate endpoint of 0.153353.
2. [Refinement](more/proof.md) retains the variance of the three smaller prior weights, integrates a convex second derivative with the corrected Taylor weight, and improves the endpoint to **0.153355**.
3. [Final penalty](penalty.md) uses the improved margins and a local comparison with the syndrome law. Equation (10) applies to the minimum stabilizer weight separately at each active site, including lists without a uniform weight bound.
4. [Reproduction](certificate.md) describes the integer enclosures and [wrapper](reproduce.sh). See the [preliminary program](check.py) and [output](checked.txt), then the [final program](more/check.py) and [output](more/checked.txt). The external source and schedule come from the exact revision linked there.

The integer certificates verify numerical inequalities within the cited mathematical framework. They do not verify all analytical dependencies.

[Work log](log.md) · [Selected dated records](trace/README.md)
