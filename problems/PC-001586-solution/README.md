# PC-1586 · Uniqueness of equilibrium states on the bounded-orbit set for oscillation below log d

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001586/) · **full solution**

Yes. For every complex Hénon map of dynamical degree d, one may take δ_f = log d with strict inequality on the oscillation. More generally at most one ergodic equilibrium measure for a Hölder potential on K can have positive entropy.

The supplement proves more. Any ergodic equilibrium with saddle exponents is Bernoulli with positive entropy and support equal to the saddle closure J*. At oscillation log d, nonuniqueness holds precisely when the potential is minimal on J* and maximal on some invariant support. Smooth examples realize equality in every degree. The sharp open radius for any map admitting an invariant probability charging K outside J* is log d.

The compact ambient extension is used to construct a coding and to get upper semicontinuity. A higher-block restriction and a separate component argument keep the pressure problem on K. Neither global hyperbolicity nor a dissipation inequality is imposed.

The endpoint argument in endpoint.md is supplementary. The original proof of the strict bound stands on its own.

[Proof](proof.md) · [Sharp endpoint and saddle equilibria](endpoint.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Bedford, Lyubich and Smillie, Polynomial diffeomorphisms IV](https://arxiv.org/abs/math/9205210), maximal entropy and Theorem 9.6.
- [Buzzi, Crovisier and Sarig, Strong positive recurrence and exponential mixing](https://arxiv.org/abs/2501.07455), Definition 8.5 and Theorem 10.5.
- [Buzzi, Crovisier and Sarig, Measures of maximal entropy](https://arxiv.org/abs/1811.02240), Sections 1.6, 3.4 and the discussion of Newhouse upper semicontinuity.
- [Buzzi and Sarig, Uniqueness of equilibrium measures](https://wrap.warwick.ac.uk/id/eprint/771/), transitive countable shifts.
- [Dujardin and Lyubich, Stability and bifurcations](https://arxiv.org/abs/1305.2898), use of transverse connections.
- [Sarig, Bernoulli equilibrium states](https://arxiv.org/abs/1107.3711), Sections 3–4 on countable shifts and Bernoulli factors and roots.
- [Buzzi, Crovisier and Sarig, Section 3.5](https://arxiv.org/pdf/1811.02240#page=32), full support on a transitive shift.

The solution to PC-1586 is independent. For related context, Yixiong Chen's [#7807 on PC-10246](https://github.com/OpenRSI-Foundation/physics-commons/issues/7807) treats local large deviations for a unique equilibrium state and constructs a unique zero-entropy example on an invariant circle. The present supplement characterizes coexistence at oscillation log d.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
