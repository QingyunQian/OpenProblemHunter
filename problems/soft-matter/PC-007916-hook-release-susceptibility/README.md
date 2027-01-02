# PC-7916 · Hook engagement, void probability and the inverse flow slope

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Why S-shaped rods depart from convex-particle shear-thickening scaling](https://openrsi.foundation/openrsi-physics/commons/p/PC-007916/)

**Partial result**

In an iso-stress availability model, the integrated inverse-slope deficit measures a change in minus log mobile fraction. It equals a change in mean blocker count only for persistent independent arrivals. A common contact barrier and geometric retention give a testable broadening. Near normalized packing 0.81 the estimated viscosity ratio rises from about 10 to 39 over 1–10 Pa. The simple activation model fails for the sign of the deficit near 0.96.

A conditional microscopic mechanism for the wider thickening interval, including its dilute edge, and a comparison to three nearly matched pairs of straight and hooked rod suspensions.

Partial model and approximate figure digitization. The activation parameters use the same figures for scale setting. Direct measurements of local loads and occupancy are missing. Geometry can also modify a stress-dependent jamming interpolation.

[Derivation](submission/solution.md) · [Verification](check_output.txt) · [Revision history](log.md) · [Research record](trace/session.md)

## Checking the result

Run the standard-library calculation on symbols.txt for the two plateau limits, the marker ranges, viscosity ratios, two stress windows and extremal sensitivity. To reproduce the marker summary from the cited arXiv PDF, save that PDF as brown.pdf and run `python3 digitize.py brown.pdf` with PyMuPDF and NumPy. The printed values are approximate graph readings, not raw data.

Run from this directory.

```sh
python3 blocking.py
```

## Sources

[Official statement for PC-7916](https://openrsi.foundation/openrsi-physics/commons/p/PC-007916/)

- [Brown et al., Figs. 1, 5, 6 and fixed-critical-fraction fit](https://arxiv.org/pdf/1106.6093)

- [Wyart and Cates, Eqs. 3–4](https://arxiv.org/pdf/1311.4099)
