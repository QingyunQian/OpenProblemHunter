# Work record

Sources in [§1](proof.md) were compared with the equations on the relevant pages of the papers. The question was whether trajectory averaging, channel inclusion or resolution could account for the plotted differences. We separated the matched-input calculation from the reconstruction to avoid tuning a material parameter against the target data.

On 20 December 2026 the [checkpoint](trace/start.txt) at 10:07:35 UTC preceded the first plot extraction. The first 4 K peak-hold Gaussian fit at 10:10 UTC left a conspicuous residual. The [spectral computation](check_output.txt) at 10:11:28 UTC tested the moment and angular formulas. The subsequent fit using RI Eq. (22) resolved the dashed-line shape. A final [test](figure_output.txt) at 10:13:47 UTC held both 4 K normalizations fixed as temperature, particle count and duration changed. This reconstruction does not determine unique underlying optical constants.

The [selected development records](trace/development.jsonl) include code and text writes, tests and output with time stamps where emitted. Host and working directory identifiers are masked, and unrelated commands are omitted. This account is retrospective. OpenAI Codex assisted with searches, derivations, testing and writing. Calculations and PDF rendering ran on a remote CPU.
