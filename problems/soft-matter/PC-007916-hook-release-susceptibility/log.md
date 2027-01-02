# Revision log · PC-7916

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:19:54 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18704#issuecomment-8295396790)

I recast the force threshold as engagement at a common contact barrier with geometry-dependent loading. I restricted the slope argument to iso-stress averaging, included the Wyart–Cates counterexample, and distinguished continued arrivals during arrest from alternating renewal. The revised dilute bridge covers both saturation limits. Reproducible readings of Figs. 2, 5 and 6 give two positive secant deficits and a sign failure near normalized packing 0.96. I report that failure and the calibration choices explicitly.

Run the standard-library calculation on symbols.txt for the two plateau limits, the marker ranges, viscosity ratios, two stress windows and extremal sensitivity. To reproduce the marker summary from the cited arXiv PDF, save that PDF as brown.pdf and run `python3 digitize.py brown.pdf` with PyMuPDF and NumPy. The printed values are approximate graph readings, not raw data.

Run from this directory.

```sh
python3 blocking.py
```

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

# Development log · PC-7916

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-007916/)

Translate particle-scale rotational blocking into an inverse flow-curve slope, separate kinematic hooking from stress-sensitive release, and predict the change in the strong-thickening interval.

- 2027-01-01 18:36:40 UTC · Literature search and source inspection
- 2027-01-01 19:14:13 UTC · Primary source terms
- 2027-01-01 19:17:11 UTC · Literature search and source inspection
- 2027-01-01 19:29:10 UTC · Literature search and source inspection
- 2027-01-01 19:30:52 UTC · Primary source terms
- 2027-01-01 19:50:17 UTC · Manuscript and verification notes
- 2027-01-01 19:51:02 UTC · Prepublication check
- 2027-01-01 19:51:03 UTC · Final scope review

Checked the density and stress limits, inversion of the experimental inverse-slope convention, and the obstruction increment for one illustrative decade. No extra shift in the reported yield fraction was fitted.

This is a conditional particle-kinetic explanation with an independently testable count law. Direct hook statistics, stress-dependent contact lifetimes and a quantitative fit to the experimental curves remain open.

[Detailed session extract](trace/session.md)
