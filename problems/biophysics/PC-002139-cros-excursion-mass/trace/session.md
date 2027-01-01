# Research session excerpts for PC-2139

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I compared the population observable in the original model with the seed-avalanche scaling assumptions. The submedian result uses deterministic counting of quiet windows and a stationary allocation of area to starts. For the median I checked the graph sampling hypothesis separately and used fresh firing draws to control atoms.

## Earlier working manuscript

## Excursion area as an intensive test

Write m for the population median and c for its multiplier. The positive part of M−cm has mean at least both E M−cm and (1−c)m/2 when c<1. Their envelope gives E[(M−cm)_+] ≥ (1−c) E M/(1+c). Divide the stationary area per time by occupation probability. This equals mean excursion area divided by mean duration, even with dependent consecutive excursions. Single-seed DP would instead give a height L^{z(γ−1)}.

A positive driving rate alone need not be a pointwise lower bound on the firing probability after reset. Use the finite number of sites touched by each spike and the finite quiet interval needed for excitatory recovery. At the median the area estimate degenerates. In a locally diluted graph one can test the event rate of small avalanches using independent excitatory sources and a one-bin concentration bound.

## Recorded events in the coordinating session

**2027-01-01 01:19:33 UTC** · Initial screening

    Checked both problem ID forms against Physics Commons submissions including open and closed issues. Search hits by issue number: 2139.

**2027-01-01 01:19:36 UTC** · Official source

    Read the statement and cited results from 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/106.json. Target Applicability of directed-percolation scaling at the onset of collective spiking oscillations.

**2027-01-01 01:20:25 UTC** · Literature check

    CROS directed percolation avalanches critical oscillations background drive threshold exponents 2026 · https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1006924 https://arxiv.org/abs/2306.05635

**2027-01-01 01:53:21 UTC** · Literature check

    2+1 directed percolation critical exponents z 1.766 delta 0.4505 theta 0.2295 avalanche distribution finite size profile shape DP ·

**2027-01-01 01:54:35 UTC** · Literature check

    2+1 DP spreading exponents order parameter seed survival duration avalanches avalanche shape crackling noise scaling P(T) directed percolation muñoz branching spreading theta · https://arxiv.org/abs/cond-mat/9811287 https://arxiv.org/abs/cond-mat/0309048 https://arxiv.org/abs/2306.05635

**2027-01-01 01:58:29 UTC** · Literature check

    directed percolation 2+1 exponent precision 0.4505 1.7665 Wang Zhou directed percolation site bond 2013 | CROS Poil model connections sample without replacement 7x7 weight inhibitory number local random connection · https://arxiv.org/abs/cond-mat/9811287 https://arxiv.org/abs/1310.1526 https://arxiv.org/abs/cond-mat/0501259

**2027-01-01 01:59:05 UTC** · Literature check

    CROS directed percolation threshold critical avalanches nonzero drive Palm identity avalanche no-go mean size median 2026 · https://arxiv.org/abs/cond-mat/9811287

**2027-01-01 02:00:15 UTC** · Working manuscript

    Recorded the stationary area identity, the distinction between a drive and a pointwise firing bound, and the separate median-threshold test.

**2027-01-01 02:04:18 UTC** · Manuscript review

    The firing argument uses recovery after silence, without assuming an instantaneous noise floor after reset. I checked the two lower bounds for the excess area, cancellation of the start rate and the DP mean powers against the two-dimensional spreading data. At the median, equality atoms require a separate O(1/L) bound. The small-excursion estimate divides by the start rate, not the occupied fraction. The two strict exponent gaps are different.
