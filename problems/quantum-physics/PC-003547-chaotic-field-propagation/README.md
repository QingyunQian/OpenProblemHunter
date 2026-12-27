# PC-3547 · Controlled propagation and two periodic-orbit spectral regimes in a chaotic bosonic field

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3547) · full solution

I give an autonomous spatially nonlocal Bose field on a finite interval with a classical horseshoe. For coherent centers on a fixed finite set of modes the norm error is bounded by C N^(−1/2)(exp(C|t|)−1) uniformly in the Fourier cutoff. The continuum amplitude includes the infinite transverse vacuum factor. Elliptic periodic orbits give true spectral points within O(N^(−1/2)) of an action rule with a convergent zero-point shift. At a hyperbolic family every bounded transverse offset is possible to O(1/log N).

This answers the concrete-field formulation, with large mean occupation, explicit coupling scaling, a logarithmic time window, regulator removal and separate periodic-orbit spectral inclusions.

The field is deliberately ultraviolet regular, has number-changing terms and exhibits chaos on an invariant set. This is neither a full-level counting formula nor a claim of ergodicity. The amplitude error is absolute.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Many-body semiclassics](https://arxiv.org/abs/2205.02867), [Bogoliubov norm approximation](https://arxiv.org/abs/1509.04631), [Melnikov criterion](https://www.cds.caltech.edu/~marsden/bib/1982/01-HoMa1982/HoMa1982.pdf), [logarithmic quasimodes](https://aif.centre-mersenne.org/item/10.5802/aif.3137.pdf).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
