# Scope, sources and validation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Irani et al.](https://arxiv.org/abs/2111.02999) study search-to-decision reductions and give a quantum oracle obstruction. [Weggemans](https://arxiv.org/abs/2408.03986) obtains classical descriptions of reduced states through decision queries. [Sen](https://arxiv.org/abs/2611.02370) synthesizes states to much higher precision given NP and direct entry access. None of those types of additional access to state data is assumed here.

[Bravyi, DiVincenzo, Oliveira and Terhal](https://arxiv.org/abs/quant-ph/0606140) give a complexity analysis using nonnegative matrices for stoquastic energy decision. [Bravyi and Terhal](https://arxiv.org/abs/0806.1746) address the frustration-free case. The approximate counting step is due to Stockmeyer, see also the [discussion and references in BQP, Meet NP](https://arxiv.org/abs/2401.03943). The appendix spells out the counting argument used here.

The contribution is to count pairs of weighted paths with shared endpoints for coherent preparation of a low-energy physical witness, including signed inputs under a global bound on cancellation. The input contains only Hamiltonian data and the decision promise. This is a restricted result for PC-013096. An uncontrolled sign problem remains outside its scope.

Run `python3 verify.py` with the Python standard library. The checks passed on a single CPU thread, covering 16 sign gauges, signed and unsigned path sums, prefix ratios and a frustrated cycle. These finite identities check the implementation of the counting construction. They neither simulate a decision oracle nor certify complexity bounds.

OpenAI Codex (GPT-6) assisted with literature search, derivation, drafting and validation.
