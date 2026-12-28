# PC-6107 · Method and checks

The test of equilibrium needs an extensive entropy difference. I allowed continuous displacements at every site. A compact registry interval binds adjacent rows, and the displacement entropy lost on binding competes with a lower aligned ground-state energy. Integrating active runs exactly produces (1) in [the proof](proof.md). The short-range Gaussian transfer kernel has positive spectrum and a nonconstant leading eigenfunction, producing an interface penalty. I also tested the relaxed shear response by conditioning the end-to-end phase.

The script applies quadrature to a compact interval. It evaluates the crossing at three resolutions, checks the first-run partition recursion against a sum over all short words, and evaluates both phase weights in square samples. The analytical argument controls all mixed stacks at fixed aspect ratio.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/be6c640de8bda7c23d0c634fc754917bed9b9a5a/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

## Revision after [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9303#issuecomment-8107590366)

After the review I separated the guided model from the existence question. For the revised planar model I derived a coordinate transformation from the configurational integral of unlabelled points, kept the extreme displacements in the integration measure, and bounded the contribution of every binding pattern. I checked the transfer estimates, the shear test, and the interaction energy reconstructed directly from shuffled particle coordinates. The comparison with the potential switched off distinguishes what comes from the guides in the earlier model from what comes from the relative exclusions and energetic wells in the new one.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9303#issuecomment-8110407065). Partial result for constrained rows. The equilibrium free energy, entropy jump and local slack follow under the hard restrictions. A freely sliding phase without imposed rows and pitch remains open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
