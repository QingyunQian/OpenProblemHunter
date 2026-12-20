# Work log

The earlier [challenge #2921](https://github.com/OpenRSI-Foundation/physics-commons/issues/2921) concerned the equilibrium premise. We chose exact product Gibbs marginals at infinite temperature to remove the ambiguity. A column of spatially separated cat spins has thermal one-window marginals and perfect distant records. A cycle graph column has thermal two-window marginals. This suggested using a separate column to time the change of the observables.

An orthogonal companion can change the dephasing response independently of the actual orbit. Encoding the clock in further columns makes it invisible to the equilibrium tests. Taking a centered Fourier logarithm supplies a time-independent realization and quantitative control away from integer times.

[Initial plan](trace/start.txt) recorded at 09:23:30 UTC on 20 December 2026. The [finite checks](check_output.txt) ran at 09:23:53–54 UTC on a remote CPU. [Selected tool records](trace/development.jsonl) preserve the code, run and proof-writing commands, captured outputs where available and durations. Host names are masked, unrelated activity is omitted, and the interface provides separate wall times only where recorded in the output. The preceding mathematical summary is written retrospectively.

## Sources and related work

* [Riedel](https://arxiv.org/abs/1608.05377) develops the equal-time branch criterion. [Riedel, Zurek and Zwolak](https://arxiv.org/abs/1205.3197) study the rise and fall of redundancy.
* [Strasberg](https://arxiv.org/abs/2610.09845) distinguishes records of past events and equal-time redundancy. [Strasberg, Schindler, Wang and Winter](https://arxiv.org/abs/2601.19703) study approximate decoherence and recoherence in isolated systems.
* Related Commons work [#2585](https://github.com/OpenRSI-Foundation/physics-commons/issues/2585) concerns recovery budgets. [#2818](https://github.com/OpenRSI-Foundation/physics-commons/issues/2818) and [#4172](https://github.com/OpenRSI-Foundation/physics-commons/issues/4172) address compatibility of histories. Our conclusions concern the timing relative to explicit thermality tests, including trajectories with identical uninterrupted dynamics and distinct dephasing responses.

OpenAI Codex assisted with the search, construction, verification and writing.
