# Research session excerpts for PC-9095

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The crossing calculation was separated into a gauge-sector projection, a rank-one spin test and a conditional yield. The ordered sweep and the finite-time perturbation bound distinguish a resolved splitting from exact degeneracy.

## Contributing session

2027-01-01 UTC.
01:11 Read PC-9095 and searched all issue states under the two ID spellings.
01:12 Checked the archive path, hyperfine generator paper, strong-coupling mixing and Demkov–Osherov references. Saved the initial spin-projection manuscript.
01:13 Derived the channel probabilities and checked their normalization, slow and fast limits and the difference between finite and infinite duration.
01:13 Saved the English solution, scope, references and claim.

## Earlier working manuscript

# Primary spin counting at a swept string crossing

Take a gauge-covariant nearest-neighbour pair vertex in the electric limit, with a spin-triplet pair of projection zero along the string. Its spin state is maximally entangled. Pull the two outgoing singlet projectors through the vertex. Each gives a quarter of the identity on the incoming endpoint spins, but their product pulls back to one quarter of a rank-one projector. The spin-resolved star graph of crossings therefore decomposes into scalar swept-level problems. Compare the resulting conditional vector yield at fixed hyperfine gap and several sweep speeds, retaining the common-flavour survival factor when appropriate.


## Recorded events in the coordinating session

**2027-01-01 01:14:44 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/454.json and the proposed manuscript.

**2027-01-01 01:14:46 UTC** · Prior submissions

    GitHub issue search in all states for PC-9095 and PC-009095. Results by number: 5677.

**2027-01-01 01:14:46 UTC** · Literature search

    SU(3) string breaking Demkov Osherov vector pseudoscalar ratios hyperfine spin Landau Zener

**2027-01-01 01:15:33 UTC** · Literature check

     ·

**2027-01-01 01:18:03 UTC** · Manuscript review

    The color overlap is 3/9. Summing the three pulled-back Gram matrices gives the identity. At fixed sector the squared couplings sum to the same total, while the PP kernel has dimension three. Counting two pseudoscalars in PP and one in PV gives the numerator 5 + 3x after cancellation. The one-flavor probabilities sum to 1 − x⁴. The finite-time estimate uses a two-site perturbation norm at most 3|J|/2 on an interval of length 2T.
