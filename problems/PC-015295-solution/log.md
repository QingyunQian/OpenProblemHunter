# PC-15295 · Research log

I compared the local supports for the spherical and modular encodings with the generated row relations in the dichotomy. The fusion relation forces the common operation on simple labels. I then used the symmetry of a product of two rows to test second differences and removed the potentially nonuniform weight of addition. For the converse I checked the radical of the pairing on summed variables and the effects of singleton and unused sorts. Finally I counted independent coordinates and the number of algebraic input entries needed per comparison.

## Generating directions and purification

I checked the legal simultaneous purification definition and tracked ratios of quadratic phases through normalization. I replaced the all-shift loop with generator pairs and compared this implementation with the direct definition, including diagonal pairs, on small tables. See [the initial version](https://github.com/QingyunQian/OpenProblemHunter/tree/c4918264a5c07ef33c859eb9fe0f4122d4842596/problems/PC-015295-solution) for the full-shift bound. The original partial research trajectory remains as a prefix.

The improvement in uniform.md reuses subgroup extensions in two ways. A directional recurrence only has to be tested on the subgroup formed at its own step. In a network a similar chain in the image of a support equation gives all relations on its inputs without enumerating assignments. Prime-power block counts then recover the phase distribution including zero pairings. Direct CPU checks cover all the earlier small scalar tables and separate tests of the counting procedure.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
