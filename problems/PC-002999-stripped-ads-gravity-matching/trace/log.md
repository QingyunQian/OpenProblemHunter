# PC-2999 · Research log

Selected public records of tool requests, returned excerpts and proof drafts. UTC on 22 December 2026. The timestamps before the first draft describe approximate windows. Unrelated queries, credentials and machine paths omitted. This file is not a full session export.

## 12:10–12:17 UTC | Prior results and scope

Official contributions and both forms of the all-state issue query returned no matching answer. Read arXiv:2106.10274, (5.55)–(5.64), and arXiv:2512.13780, sections 3–5, 7 and the appendices. The former already gives the effective cutoff 3/(2R). The latter distinguishes the detector scaling and the accuracy needed for the finite term. A sharp transfer cutoff can have a negative transform at very large spin. We need a separate argument for a controlled finite term on the stripped side.

Plan. Take the same improved fixed-transfer functional. Separate off the UV tail beyond a large but finite log energy, use only full-support positivity on the lower interval and a quantitative forward Regge hypothesis for the rest. Compare each moment before dividing by the local one.

## 2026-12-22 12:20:33 UTC

Remote single-thread Python with mpmath, 48 digits. Returned moments 557/15, 0 and -33101/15. The dimensionless prefactor and two exponential constants were 17.63913824057, 0.1855317482309 and 0.1236878321539. For effective cutoff ratios 1e-2, 1e-4 and 1e-6, the difference divided by that ratio was 944.223741366, 625.271125303 and 616.603807863 against the asymptotic 616.460032938. See check.py. These integrals check the regulator comparison only.
