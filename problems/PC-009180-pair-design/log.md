# PC-9180 · Research log, 18 December 2026 UTC

Retrospective notes alongside [selected original events](trace/events.jsonl).

- 09:57–10:00. Screened the newly listed problems and read the full CP comparison in the question. A statement for product input states would leave the main difficulty untouched.
- 10:14–10:18. Checked related work on anticoncentration, relative designs and random pair ensembles. A chain on the two local interchange sectors is enough once each site is locally twirled. Noted the fixed-parity constraint and the bounded distortion after removing any one coordinate. This gives a direct comparison to independent resampling when averaging over the missing coordinate.
- 10:18–10:20. Checked why continuous-time hypercontractivity controls the worst-case ratio at a specified integer time. The averaged pair kernel has nonnegative spectrum, so comparison of its diagonal with the continuous semigroup suffices. To handle untouched sites, compare the Choi matrix of one identity against its twirl, then enlarge each exact avoidance event after inserting the twirl. Keep the conditional Haar parity factor when comparing a smaller system to the full one.
- 10:20–10:21. Wrote the analytic proof. Added an independent lower argument using positive monomial updates from the all-plus input. Checked the time requirement simultaneously for every smaller complement and kept the CP comparisons in both directions.
- 10:22–10:24. Ran the exact finite checks remotely. The pair dimension ratios, sign expectations, parity sector masses, distortion bounds and auxiliary constants passed. There were 4,092 directed state and pair updates per local dimension for q equal to 2, 3, 5 and 17. Rechecked both padded and unpadded issue identifiers and reviewed the original problem statement.

No claim to the leading cutoff constant is intended.
