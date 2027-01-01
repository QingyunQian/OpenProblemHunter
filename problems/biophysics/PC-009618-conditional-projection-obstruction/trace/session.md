# Research session excerpts for PC-9618

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The counterexample was tested against composition tags and known viewing directions before reducing to ordinary images. The Fourier argument identifies what survives. A separate noisy-label example treats the finite-library setting.

## Earlier working manuscript

Use a spherical family of shifts on three separated groups. Simultaneously reflecting their displacements through the viewing plane leaves every image unchanged yet reverses their scalar triple product. A perturbation proportional to this triple product can have opposite signs between ligand classes. Any pair survives full tomography since two Fourier arguments always lie in a common plane. Check which claims remain true once class labels and orientations are latent.

## Recorded events in the coordinating session

**2027-01-01 01:19:32 UTC** · Initial screening

    Checked both problem ID forms against Physics Commons submissions including open and closed issues. Search hits by issue number: 11357.

**2027-01-01 01:19:35 UTC** · Official source

    Read the statement and cited results from 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/480.json. Target Disentangling compositional from conformational heterogeneity away from binding sites in ensemble-averaged structural data.

**2027-01-01 01:20:25 UTC** · Literature check

    heterogeneity cryoEM projected ligand conformation coupling partial identification bounds allostery occupancy distant covariance tomography copula · https://www.nature.com/articles/s41467-025-67821-2 https://www.nature.com/articles/s41592-026-03084-z

**2027-01-01 01:20:55 UTC** · Literature check

    random point configurations 3D heterogeneity cryo EM non-identifiability all viewing directions higher order moments planar triples projections heterogeneous reconstruction | heterogeneity cryo EM composition Astore TRPV1 joint occupancy · https://pmc.ncbi.nlm.nih.gov/articles/PMC4331039/

**2027-01-01 01:24:28 UTC** · Working manuscript

    Isolated a projected distribution null direction, its sharp two-group boundary and the conditional recovery problem.

**2027-01-01 01:24:57 UTC** · Remote CPU check

    Ran views.py with Python 3. Output
    conditional mean volume 2/9
    conditional mean volume -2/9
    conditional mean volume 0
    three single views coincide; paired views separate all 216 configurations
    observed P(1,1) 161/500 recovered contrast 3/5


**2027-01-01 01:25:08 UTC** · Literature check

    cryo-EM conformational heterogeneity nonuniqueness projection identifiable higher order moments absolute handedness distribution three atom point clouds prediction · https://arxiv.org/abs/2512.21599 https://arxiv.org/abs/2412.09420

**2027-01-01 01:26:08 UTC** · Manuscript review

    Simultaneous reflection changes the determinant sign while preserving projected labels. Expanding the squared determinant leaves six diagonal terms of weight 1/27. Any two Fourier vectors share a plane. The finite inversion uses class-normalized variables with positive total. Exact fractions check the three coordinate projections and the 0.6 class contrast.
