# Research session excerpts for PC-9643

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I separated achievable optimal decoding from the actual unknown readout, then checked how much baseline calibration forces a behavioral gain. A two-type design and a tunable linear mode illustrate distinct mechanisms. I separated the held-out score test from the replay conditions needed for a causal claim.

## Earlier working manuscript

## A pair of readout tests

Let a and b be the signed joint response masses under the two randomized operating points. For action probability d, baseline excess accuracy over always choosing the negative class is a·d. Keep the observed baseline score fixed. The worst change under decoder stability is the minimum of (b−a)·d over this slice of the unit cube. A multiplier for the score reduces this to independent minima at the response symbols.

In a paired-sign experiment, the two signal types can contribute equally at baseline but unequally after the perturbation. Keeping the sign decision more reliable need not help an animal relying on the weakened type. A slow Gaussian mode measured at fixed latency supplies a second test of the relation between increased susceptibility and noise.

## Recorded events in the coordinating session

**2027-01-01 01:19:34 UTC** · Initial screening

    Checked both problem ID forms against Physics Commons submissions including open and closed issues. Search hits by issue number: none.

**2027-01-01 01:19:41 UTC** · Official source

    Read the statement and cited results from 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/482.json. Target When do neural response gains near criticality improve behavior?.

**2027-01-01 01:20:25 UTC** · Literature check

    neural criticality task performance sensitivity reliability decoding noise decision threshold population Fisher information near criticality finite time · https://pmc.ncbi.nlm.nih.gov/articles/PMC12374783/ https://pmc.ncbi.nlm.nih.gov/articles/PMC13742520/

**2027-01-01 01:20:55 UTC** · Literature check

    free decision threshold near critical decoder information limiting correlations · https://arxiv.org/abs/2602.09491 https://pmc.ncbi.nlm.nih.gov/articles/PMC5636266/

**2027-01-01 02:02:36 UTC** · Literature check

    task sensory reliability cortical criticality finite integration time transfer decoding experimental mediation partial identification sharp bounds ROC distributions awake animal 2026 | Blackwell order risk curve neural information sufficiency comparison statistical experiments decoder readout arxiv reliability criticality · https://arxiv.org/abs/2602.09491 https://pmc.ncbi.nlm.nih.gov/articles/PMC12374783/

**2027-01-01 02:10:58 UTC** · Working manuscript

    Recorded a sharp observable bound, a task with two response types and a tunable relaxation model as distinct tests of the role of reliability.

**2027-01-01 02:11:58 UTC** · Remote CPU check

    Ran check_readout.py with Python 3. Output
    baseline 3/5 drift 0 gain interval -1/20 13/100
    baseline 83/130 drift 0 gain interval 0 36/325
    baseline 17/25 drift 0 gain interval 27/500 9/100
    baseline 17/25 drift 1/20 gain interval 13/500 1/10
    baseline 17/25 drift 27/280 gain interval 0 1/10
    baseline 17/25 drift 1/10 gain interval -1/500 1/10
    exact primal and dual agree


**2027-01-01 02:13:21 UTC** · Focused priority check

    Searched for both ID forms in issue titles across states. Hits:

**2027-01-01 02:13:28 UTC** · Manuscript review

    I checked the multiplier sign against the fixed-score equality and the polygon extrema against the two decision kernels. An exact rational program independently compares the primal and dual endpoints for six baseline and tolerance pairs. I checked the simultaneous penalty on both signed laws and differentiated the finite-latency signal-to-noise ratio using stationary prestimulus variance.
