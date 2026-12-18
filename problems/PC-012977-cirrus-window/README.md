# When does adding ice nuclei to cirrus cause net cooling?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12977](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12977) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Combining a deposition competition model, sedimentation and a two-band radiation budget gives an activated-number window and a signed bound on the initially clear fraction. The same concentration changes sign across two example scenes.

A conditional parcel and radiation model with stated illustrative inputs. No universal atmospheric optimum, global forcing estimate or deployment recommendation is implied.

## Sources and relation to previous results

No matching solution issue found. I join finite-time activation and residence effects to a scene inequality including newly cloudy columns.

[Global model sensitivities](https://acp.copernicus.org/articles/24/3217/2024/), [satellite-constrained radiative contrasts](https://acp.copernicus.org/articles/26/523/2026/).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A finite-pulse suppression threshold and a clear-air limit on cirrus cooling. Conditions for cooling versus warming as atmospheric forcing, concentration and clear supersaturated fraction vary. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
