# PC-11440 · Research log

I looked for a locally rotated isotropic summand with a PPT remainder. The small mismatch between the nominal target and the actual density matrix matters here. A numerical search parametrized the unitary and mixture weight together by four real components and bounded the smaller of the two minimum eigenvalues. I checked the order-three bound and the two-sided general-measurement theorem, then fixed a rational point below the locality threshold and checked the input, trace, quaternion identities and both shifted matrices exactly. Compactness supplies the simultaneous version of the model.

For the stronger bounds I optimized the residual margin and located a dual operator made of a positive rank-one term and a partially transposed rank-one term. Numerical searches on channel outputs suggested testing the untouched marginal by a traceless correction. A separate calculation located a nearly tangent ball. I then used a linear change of the Werner weight and verified both the inner and outer bounds with strict rational inequalities. The exploratory two-sided channel search does not enter the proof.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
