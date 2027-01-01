# Research session excerpts for PC-9921

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The test uses annual AMOC output on the hosing ramp and separate constant-forcing continuations. The annual Gaussian recurrence and the scalar Markov order restriction require different tests. The results are stated for those nulls with explicit scoring windows and are not alarm rates.

## Earlier working manuscript

For a scalar autonomous diffusion at constant forcing, two ordered initial conditions driven by the same future noise cannot cross. Predicting an upper threshold one year ahead must therefore obey a monotone probability curve. The curve can be given the entire scoring sample when computing its likelihood bound. A competing predictable forecast can use earlier history but must predict each new value before receiving it. On the hosing ramp also check a cubic conditional mean with a linear forcing term and conditionally Gaussian innovations.

## Recorded events in the coordinating session

**2027-01-01 00:11:42 UTC** · Problem and prior check

    Read the official question and searched both problem-number formats across open and closed issues. No solution title matching this card was returned. Compare literature concerning Early-warning skill of a noise-driven tipping-hysteresis surrogate calibrated to an Earth system model.

**2027-01-01 00:46:30 UTC** · Source search and test design

    Locate the CESM AMOC hosing trajectory, look for an untouched segment, and test restrictions on conditional dependence imposed by a one-variable Markov cubic with white noise.

**2027-01-01 00:48:49 UTC** · Specify nulls and splits

    Use the annual Transport series, one-year direct-state observation. Check a Gaussian one-step cubic recurrence against a predictable richer history model and the order-preserving threshold restriction for a white-noise scalar flow. Score the ramp before the published collapse, and hold-forcing branches separately. Fix the scoring horizon in advance for the ramp at year 1700. In the three stable branches score 500 years after dropping two initial records, use only the first 100 after these two records at 1600, 1650 and 1700. Use a training prefix of one third. No pooled independence assumption across branches.

**2027-01-01 00:51:51 UTC** · Conditional likelihood cross-check

    The 1550 branch has a large monotone-threshold statistic. Recheck all order-restricted maxima by a separate dynamic program over contiguous partitions. Test the primal fit against the upper bound using the sorted data. Verify the Gaussian fits are full rank and all order log statistics are stable.

**2027-01-01 00:52:02 UTC** · Verification method

    The second implementation uses successive longest minimum-mean prefixes instead of enumerating partitions. This is an independent implementation of the lower convex hull rule with exact integer comparisons.

**2027-01-01 00:54:30 UTC** · Manuscript review

    The null likelihood uses the entire scoring sample but the alternative updates only after prediction. The first third supplies standardization and quantiles. The unrestricted cubic design matrices have full column rank. On the constant-forcing branches the Bernoulli maxima agree between adjacent pooling and the minimum-prefix method. The direct-state observation and constant-forcing restrictions are essential.
