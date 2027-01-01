# Research session excerpts for PC-9008

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The gravitational-wave proposal leaves a survey with microlensing selection open. The calculation specifies two coarse-grained initial laws, bounds the surviving mass, and compares the retained-event test with an information bound on the full raw angular catalogue. Its survival probability and the sensitivity window are assumptions.

## Contributing session

2027-01-01 UTC.
00:31 Confirmed PC-9008, an expert problem permitting a spatial discriminator and microlensing survey. Read the prior parametric GW solution #8197 and separated its stated open microlensing branch.
00:31–00:33 Searched for PBH fragmentation, early clustering, microlensing autocorrelation, disruption and optical-depth estimation. Located an earlier dark-cluster angular-pair test (astro-ph/9402027). The proposed advance therefore concerns an efficiency-thinned point process and uniform statistical guarantees for evolved models.
00:33–00:34 Checked a modern optical-depth survey and a halo disruption calculation. Fixed the observing window, angular edge cut, retained group mass, independent-group null and rate-matched low-exposure comparison before writing the final proof.
00:34 Ran a single-CPU arithmetic check remotely on host 152. For q, the duration endpoints in years, the false-pair bound, the surviving interior group mean bound, power and low-exposure total variation bound, obtained 1e-5, 0.1333333333, 0.4131182236, 0.0328008551, 31.79382891, 0.9431836348 and 0.0541879860.
00:34–00:35 Wrote the birth and evolution laws, common mass scale, efficiency-thinning proof and observing design in the second draft. Wrote the full size and power argument and the rate-matched low-exposure converse. Checked the parent-edge integral, direct repeats, motion and time-window constraints. Finalized the record with the conditional nature of the formation and survival predictions explicit.

## Earlier working manuscript

# Mass-proportional sampling of microlensing events

Keep each detected event with a probability proportional to its fitted Einstein time divided by efficiency, on a calibrated time interval. The mean retained multiplicity is then proportional to visible mass at fixed lens and source distances. Bound chance close pairs from independent groups by a homogeneous null first moment and its within-group second mass moment. Bound the alternative from surviving rich groups by Poisson marking. Use a coupling to the one-event parents to obtain a complementary low-exposure bound. Account for possible erasure by dissolution or by formation models sharing the same clustering.


## Recorded events in the coordinating session

**2027-01-01 00:37:40 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/450.json and the proposed manuscript.

**2027-01-01 00:37:42 UTC** · Prior submissions

    GitHub issue search in all states for PC-9008 and PC-009008. Results by number: 8197.

**2027-01-01 00:37:42 UTC** · Literature search

    primordial black holes clustered microlensing angular clustering event pairs rates dark clusters efficiency thinning binary merging lensing

**2027-01-01 00:39:58 UTC** · Independent remote CPU check

    Recompute the lens-duration endpoints, event yield per solar mass, pair bound, qualifying core lower mean, rejection probability and low-exposure total variation estimate using the specified survey.

**2027-01-01 00:39:58 UTC** · Manuscript review

    The retention probability is at most one throughout the detector window. Multiplying the detected strip rate by this probability removes the relative speed. The same-parent factorial term includes two events from one lens. Counting interior parents protects the lower bound against edge losses. The low-exposure coupling uses all raw angular positions, a separate rate match and no time marks. See the auxiliary calculation for numerical substitutions.
