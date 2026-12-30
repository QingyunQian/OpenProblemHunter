# PC-12090 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 06:05 UTC. Reviewed the single-scan benchmark and the vacuum-margin restriction. The challenge title in the issue index flags the three-ramp ambiguity also stated in the question.
* 06:11–06:13 UTC. Checked prior multislice reconstruction work. Derived the first/last scatter matrix and real nuisance projection. The first 16 nm, 128-pixel detector trial returned alpha 0.002777 and beta 0.03197, missing a provisional conditioning target.
* 06:14:00 UTC. Tested 24 nm spacing and 256 readout pixels on one remote CPU thread. Alpha increased to 0.008075 and beta to 0.13745. Both strong-phase examples and the noise bounds passed. The final script checks for loss of rank with conservative regression floors.
* 06:14–06:16 UTC. Completed the independent aperture existence argument using three sets of modes with distinct differences. Reviewed the separation between a discrete numerical demonstration and general rank-conditional recovery.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

The inverse applies to small, known supports meeting the rank conditions. With a full quadratic span, $R$ supported voxels require at least $R^2+2R$ translated positions. The general extended-object problem remains open.
