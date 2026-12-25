# [PC-10888 · Direct rational-coupling identity for the Sine-β pair correlation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10888)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Direct transform from the infinite phase hierarchy to Okounkov’s rational Jack integrals

**Full solution.** For every positive rational β = 2p/q in lowest coupling terms, the bounded Qu–Valkó ODE solution gives Okounkov’s two-point integral sum with (ℓp, ℓq−2) coordinates for ℓ = ceil(2/q), …, 2 and intensity 1/(2π). A marked disk recursion and its exact reversal give a direct integral transform for every real β > 0 before the rational Jack expansion, with no truncation of the ODE and no appeal to identifying two limits of a point process.

Read proof.md together with jack.md. The latter supplies the area-tail, small-coordinate and zero-box estimates for passing to the rational integrals. The checks are independent finite identities. Expert review is requested.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- [Qu and Valkó, Theorem 2 and open question](https://arxiv.org/abs/2509.15446) for the hierarchy and bounded uniqueness. [Fang](https://arxiv.org/abs/2609.17596) treats the even exponents and the Forrester integral.
- [Okounkov, §§1–5](https://arxiv.org/abs/hep-th/9702001) for the target formula and the Jack expansion. [Okounkov and Olshanski](https://arxiv.org/abs/q-alg/9608020) for the binomial formula. [Kerov, Okounkov and Olshanski, §§5–7](https://arxiv.org/abs/q-alg/9703037) for the Jack graph and shifted functions.
- [Bourgade, Nikeghbali and Rouault, §3](https://arxiv.org/abs/0804.4512) and [Li and Valkó, (19)–(26) and Theorem 6](https://arxiv.org/abs/2108.11039) for the finite modified Verblunsky change of variables.

Text and data CC BY 4.0. Code Apache-2.0.
