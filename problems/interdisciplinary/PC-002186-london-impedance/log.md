# PC-2186 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 19:49, read [PC-2186](https://openrsi.foundation/openrsi-physics/commons/p/PC-002186/) and verified the census data and London polygons also used for PC-2185. The new target was to compare competing measures of intervening mass in 2011.
- 19:50–19:53, consulted the road data listing and downloaded Transport Statistics Great Britain 2012. The tables include one in miles and one in kilometres. Verified that the first London occurrence gives 331.8 km for Barking and Dagenham, versus 206.2 miles. Inspected row 47 of the commuting table to separate external and own-zone workers from response flows.
- By 19:56, reviewed network and Thames crossing references. Set up a common choice model and held out entire spatial groups of origins. Richmond upon Thames was retained in the supply geometry and excluded as an endpoint.
- 19:56:51–19:56:56, single-threaded remote run. Parsed 14,800.1 road km. After distance-bin and endpoint controls, log road and job mass retained residual SD 0.138 and 0.274. The distance and single-mass model losses were 2.52347, 2.57036 and 2.57795.
- 19:57:16–19:57:23, added a separate 2001 workplace proxy and direct fold-by-fold comparisons and reran all specifications. The older job map alone gave loss 2.56609. Distance won all eight splits against this earlier map.

[ONS 2001 metadata](https://data.london.gov.uk/dataset/borough-commuting-patterns-census-2001-2npwx) · [SWS103 CSV](https://data.london.gov.uk/download/2npwx/4cef117c-e259-4066-a580-46a45f219368/commuting-patterns-borough.csv) · [ONS 2011 metadata](https://data.london.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority-29jjq) · [WU01UK XLSX](https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx) · [Fixed polygons](https://raw.githubusercontent.com/radoi90/housequest-data/master/london_boroughs.geojson) · [DfT RDL0202a](https://assets.publishing.service.gov.uk/government/uploads/system/uploads/attachment_data/file/71279/tsgb-2012.pdf) · [TfL §3.64–65](https://content.tfl.gov.uk/stt-socio-economic-year-2-final-report-may-2024.pdf) · [Urban scaling review](https://arxiv.org/abs/2111.08365) · [Molinero and Thurner](https://arxiv.org/abs/1908.07470) · [Street centrality](https://arxiv.org/abs/2502.12006)


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14168#issuecomment-8210004409) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/2562f72e16a0c9bd8953ceced31416d08be4f192/problems/interdisciplinary/PC-002186-london-impedance). Following the review, I withdraw the conditional road claim and cross two flexible baselines with three spatial resolutions. The census parsing is shared with PC-2185.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
