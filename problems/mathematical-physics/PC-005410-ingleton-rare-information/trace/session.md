# Research session excerpts for PC-5410

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The proof separates convergence in total variation from entropy convergence. The simultaneous tails of the four marginal surprisals quantify this difference. The last application of the known score inequality estimates the total entropy on those tails.

## Earlier working manuscript

For raw convergence use a rare event in the four-letter product. Bounded entropies give tightness of labels. Conditional regressions on C must agree for predictions of D from the left pair. Almost independence of that pair then gives vanishing total variation for CD. To control the missing information use a tail bound on the smaller marginal surprise in the left pair, obtained by coarse-graining relative entropy to a binary event. Insert the rare-event bit before conditioning to control the entropy cost in each letter.

## Recorded events in the coordinating session

**2027-01-01 00:03:46 UTC** · Literature check

    Review the alpha-delta Ingleton edge, almost entropic conditional inequalities and upper bounds on the possible edge length.

**2027-01-01 00:20:42 UTC** · Near-product question

    Compare continuity results for conditional Ingleton implications, dependence on alphabet size and measures of approximate conditional independence. Target the unscaled converging entropy vectors in PC-5410.

**2027-01-01 00:21:21 UTC** · Joint rare-event bound

    Set W equal to the minimum of four marginal surprisals. Use conditional predictors to obtain total variation convergence of the last two labels. Then localize their mutual information to a rare event and use binary relative entropy for the first pair to bound its mass. Check exact versus approximate independence and the distinction from scaling entropy vectors.

**2027-01-01 00:30:55 UTC** · Manuscript review

    All five zero limits follow directly from the pair and triple coordinates. Conditional Pinsker is averaged before summing over a fixed finite set of labels. In the localization identity the joint divergence enters with a minus sign. Splitting into four minimizing subevents adds at most four vanishing binary-entropy errors. The product-law tail estimate concerns A and B alone. Integration to infinity is used only for exact independence. The score bound is applied to the conditional law itself, with entropy measured in nats.
