# Near-universality of the maximum polymer drag-reduction limit

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13294](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13294) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I propagate a finite-residual envelope through channel and pipe averaging to a matched bulk Reynolds number friction bound. I also give the sharp minimum slope tolerance for corrected measurements and a necessary spread test when only the envelope is available.

The assumption that a/c stays close to a common value across polymer species, concentrations and flow sizes is unproved. The closure and marginal-state mechanism are credited to Benzi et al. The tests can reject common-slope hypotheses but cannot explain the observed universality by themselves.

## Sources and relation to previous results

No matching solution issue found. Beyond the marginal-balance picture I quantify the tolerable residuals and distinguish common slope, intercept and fixed-bulk-Reynolds-number friction.

[Marginal asymptote theory](https://arxiv.org/abs/nlin/0505010), [polymer drag review](https://arxiv.org/abs/1912.11524).

[Benzi et al. (2005), Eqs. (7), (8), (10) and the marginal-state argument](https://arxiv.org/abs/nlin/0505010).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
