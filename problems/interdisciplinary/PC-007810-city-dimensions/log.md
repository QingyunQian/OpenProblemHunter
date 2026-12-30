# PC-7810 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 21:13, checked accessible global raster products and the 100 m Mollweide transform. Several direct regional street extract requests timed out. At 21:15–16, inspected alternatives and located Boeing's version 3 urban street archives through the Harvard Dataverse API. At 21:17–18, retrieved Morocco and Spain geometries and the indicators with their definitions. The two national files contain 59 and 83 city GeoPackages before the population cut.
- By 21:23, checked the height secant against the original supplementary Eq. 13 and the boundary definition against the network project. At 21:23:23, obtained its GHS-UCDB input archive. A pilot crop using street bounding rectangles did not always cover the polygon. At 21:29:39–48, confirmed the mismatch by area intersection and replaced those rectangles with full official polygon bounds and a cell mask.
- At 21:30:03–21:31:11, gathered complete GHSL windows. The occupancy calculation started at 21:30:43 with the first cached windows. By 21:34:35 all 67 retained networks had been processed. At 21:34:41–42, the first statistical run gave minimum street and projected population fit R² values .99861 and .99744, and a six-pair ratio difference of .04052 with descriptive half-width .02928. Doubling the proxy maximum height changed that gap to .04439.
- At 21:35:55–57, launched the combined raw-mode reconstruction using the cached public downloads and original raster windows. At 21:37:20–22, the regenerated and original measured tables had the same SHA-256 as recorded in the README. Checked the original and comparison studies for earlier estimates and the distinction between an individual maximum and a large-city average. No universal plateau is asserted.

[Molinero and Thurner, Supplement Eq. 13](https://arxiv.org/pdf/1908.07470) · [Brazilian centrality study](https://arxiv.org/abs/2502.12006) · [Boeing](https://journals.sagepub.com/doi/full/10.1177/23998083261446991) · [Code and UCDB input link](https://github.com/gboeing/street-network-models) · [UCDB input archive](https://drive.usercontent.google.com/download?export=download&id=1UrHub0mX0LwybpEOKmwHgEvUgrMj0C7y&confirm=t) · [Harvard Dataverse indicators](https://dataverse.harvard.edu/api/access/datafile/11058506) · [Indicator metadata](https://dataverse.harvard.edu/api/access/datafile/11058507) · [Morocco edges](https://dataverse.harvard.edu/api/access/datafile/10962149) · [Spain edges](https://dataverse.harvard.edu/api/access/datafile/10962235) · [GHS-POP](https://registry.opendata.aws/ghs-pop/) · [GHS-BUILT-H](https://registry.opendata.aws/ghs-built-h/)


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14249#issuecomment-8210788228) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/e30754a66b53dc5c6c8492ff188be86bcc03e2a9/problems/interdisciplinary/PC-007810-city-dimensions). I distinguish maxima of cell averages from maximum building levels and give an explicit monotone sensitivity calculation and country-specific crossing thresholds.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
