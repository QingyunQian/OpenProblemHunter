# Research session excerpts for PC-15892

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The short-range model was constrained by polarization, layer contrast, restoring slopes and the location of the same-time sign change together. The scaling calculation then kept the displacement variance in the proof to distinguish actual positions from assigned centers.

## Earlier working manuscript

Construct a Gaussian hierarchy on groups of eight. Use P_j for averaging over a group of side 2^j and S=I+c sum 2^{j alpha} P_j for the velocity covariance. In the difference basis of consecutive projections use the Langevin triple y'=v, v'=−y/τ²+h/τ, h'=−(h+v)/τ+noise. A modal period scales as 2^{jz}. This makes the velocity covariance a sum of nested group kernels and introduces actual forces of peers through the two projectors. Lab setting: stop after one level, with independent centers in vertically separated layers and a bounded-below random rate giving exponential acceleration tails. Field setting: follow the hierarchy toward the critical cutoff. For alpha=18/7, z=6/5 the rms position shift grows as L^(69/70), hence the relative error vanishes, albeit very slowly. The connected field response should survive replacing anchors by measured positions.

## Recorded events in the coordinating session

**2027-01-01 01:19:32 UTC** · Initial screening

    Checked both problem ID forms against Physics Commons submissions including open and closed issues. Search hits by issue number: none.

**2027-01-01 01:19:35 UTC** · Official source

    Read the statement and cited results from 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/794.json. Target One interacting-agent model for both quiescent laboratory midge swarms and critical natural swarms.

**2027-01-01 01:20:25 UTC** · Literature check

    midge swarm laboratory vertical layering spring constants velocity confined Vicsek exponent gamma nu model interactive laboratory critical · https://arxiv.org/abs/2611.04046 https://arxiv.org/pdf/2602.10242

**2027-01-01 01:31:18 UTC** · Literature check

    swarm midge layers positions horizontal vertical anisotropy Reynolds spring constants restoring force field veclocity lab midges ·

**2027-01-01 01:40:34 UTC** · Literature check

    "layering" "laboratory swarms" midge vertical spatial positions distributions horizontal location Bonilla layer midge distribution | "laboratory swarms" "layers" Bonilla x z probability velocity positions 2026 · https://arxiv.cnoctave.top/pdf/2611.04046 https://arxiv.org/abs/2602.10242 https://www.nature.com/articles/s41598-021-83303-z

**2027-01-01 01:41:42 UTC** · Working manuscript

    Prepared a common group interaction model. Checked the invariant covariance, time scaling and position broadening exponents.

**2027-01-01 01:44:11 UTC** · Parameter check

    The initial narrowest layer failed the sufficient variance-order test for uniqueness of the laboratory crossing. Used vertical widths 0.22, 0.27 and 0.33 in units of the marker scale.

**2027-01-01 01:44:51 UTC** · Remote CPU check

    Ran swarm.py with Python 3. Output
    critical first zero / side 0.4963002257345886
    N, zero, rms radius, kx, kz 56 3.486936 9.499151 0.064759 0.039902 max change 3.685422634003288e-05
    polarization mean, standard error 0.22441272802282528 0.0013131195821847286
    N, zero, rms radius, kx, kz 72 3.570449 10.275134 0.055469 0.034011 max change 6.733331977182289e-05
    polarization mean, standard error 0.1983040179311902 0.0011726384056520735
    N, zero, rms radius, kx, kz 96 3.663569 11.252027 0.046355 0.028287 max change 0.00011229321155870053
    polarization mean, standard error 0.17226345742402271 0.0010074534299444602


**2027-01-01 01:45:09 UTC** · Literature check

    "1.2" "0.35" susceptibility critical dynamical exponent natural swarms size midge "0.9" first zero exponent Cavagna | swarm critical exponent 1.2 tau midge finite size scaling chi z 1.16 2017 · https://arxiv.org/abs/2107.04432 https://pmc.ncbi.nlm.nih.gov/articles/PMC8298516/

**2027-01-01 01:47:24 UTC** · Remote CPU check

    Ran swarm.py with Python 3. Output
    critical first zero / side 0.4963002257345886
    N, zero, rms radius, kx, kz 56 3.486936 9.499151 0.064759 0.039902 max change 3.685422634003288e-05
    polarization mean, standard error 0.22441272802282528 0.0013131195821847286
    scaled vertical densities at centers and midpoints [0.374558 0.087564 0.341693 0.112202 0.305297]
    N, zero, rms radius, kx, kz 72 3.570449 10.275134 0.055469 0.034011 max change 6.733331977182289e-05
    polarization mean, standard error 0.1983040179311902 0.0011726384056520735
    scaled vertical densities at centers and midpoints [0.392518 0.076278 0.355058 0.102568 0.315162]
    N, zero, rms radius, kx, kz 96 3.663569 11.252027 0.046355 0.028287 max change 0.00011229321155870053
    polarization mean, standard error 0.17226345742402271 0.0010074534299444602
    scaled vertical densities at centers and midpoints [0.4127   0.064581 0.369851 0.092364 0.325789]


**2027-01-01 01:47:46 UTC** · Manuscript review

    In a mode the three rescaled coordinates have equal invariant variances. The first zero uses the correlation after subtracting the instantaneous mean. The laboratory distance integral and five-point vertical density check were evaluated at three sizes. In the field limit the displacement variance exponent is 69/35, below two. The radial polynomial crosses at 0.49630, with the smaller positive terms already absent.
