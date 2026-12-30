# PC-15836 · A sharp one-step crossing bound and an audit of four rotation cuts

**Partial result.** The estimates describe the specified numerical cuts. I withdraw the strict all-surface assertion, the Koopman and resistance bounds, the Fokker–Planck ratios and the inference of a unique barrier mechanism.

The reviewer supplied the last-visited equality example. This revision gives a crossing-count identity with equality conditions and reads back the implemented cut results only.

Let a stationary return sequence visit disjoint A and B recurrently, with finite mean intervisit time. Let D contain A and avoid B. Between successive visits to \(A\cup B\) count outcrossings of D. For an A-to-B segment the number is one plus its incrossings, by telescoping the indicator. On every other segment the number is nonnegative. Consequently
\[
 N_{\rm out}-N_{AB}=\sum_{AB}N_{\rm in}+\sum_{\rm other}N_{\rm out}
\]
on complete segments. Equality holds precisely if neither type of excess occurs. The frequency identity follows by stationarity or time averaging on an ergodic component. For a flow use a common elapsed time, accounting for return times. Dividing both fluxes by the **same** effective A occupation gives the corresponding rate bound. This is a transition-frequency rate, without an assumption of exponential survival.

The history label D meaning A was visited last switches out exactly on completion of an A-to-B passage. Its occupation is the effective A volume by definition, and the bound is sharp. For an invertible map the label can be defined on phase points using their past. Following each sample forward and backward to tag a reactive passage is a consistency check, not a rate prediction from surface geometry.

## Explicit finite experiment

Use the archived Check 5 definition of r, one minus the two-sided average absolute rotation in turns over the configured return window (failed returns assigned half a turn). Count returns from \(r\ge c\) to \(r<c\) at c = 0.800, 0.780, 0.765, 0.745. Using the archived effective volume and escape reference, the raw ratio ranges over those four cuts are

|K1|minimum|maximum|
|---|---|---|
|0.2850|2.8|9.3|
|0.2860|4.8|23.5|
|0.2870|5.6|41.9|
|0.2880|52.2|139.3|

These are descriptive ranges across choices, with no confidence-interval interpretation. A finite-window cut need not separate all visits exactly. The proof applies under its stated separation condition and the table reports only measured ratios. At 0.2860 the earlier third resistance share of 35.5% conflicts with the archived 15.8%. I drop that table and its interpretation entirely. No series-chain reduction is used.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015836/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13814#issuecomment-8206815674) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b68647dc57922ca9ee2b61b0d6298e2309071f7a/problems/nonlinear-dynamics/PC-015836-complex-unstable-partial-barrier) · [Sources and checks](README.md)
