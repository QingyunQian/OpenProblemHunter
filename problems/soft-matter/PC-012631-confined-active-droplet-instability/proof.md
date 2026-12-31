# PC-12631 · Odd internal-flow instabilities with and without interface motion

**Partial result.** Free plates, tension 2, resolution 7. These finite-collocation instabilities already occur for a rigid boundary. They do not establish a distinct interface-driven onset or a first instability.

Following the reviewer I match the azimuthal number and axial parity in the rigid control. I withdraw the inference from the axisymmetric swirl comparison and all unpaired rate claims.

## What a restricted search can show

In a cylindrical expansion of the interface, a transverse translation is independent of height and has even \(m=1\) profile. An odd profile \(h(-z)=-h(z)\) in \(h(z)\cos\theta\) changes sign along the axis, so removing it as a translation is incorrect. At fixed parameters the maximum real growth rate over any subset of modes is a lower bound on the maximum over the complete family. A positive value falsifies stability in that discretization. A negative restricted value cannot certify stability.


## Matched boundaries

Use the helical collocation matrix in verify_all.py. For each radius and the same odd sector solve the three generalized eigenproblems with the rigid, N and P boundary rows. Use equal interior, exterior and vertical orders n. Locate a zero of the largest retained real part by Brent's method on [activity−0.4, activity+0.05]. Each cell shows the test rate followed by the activity at that zero.

|m, radius, activity|n|rigid|N|P|
|---|---:|---|---|---|
|1, 1.9, 3.5|6|.05735 / 3.41351|.06849 / 3.41351|.06276 / 3.41351|
|same|7|.05757 / 3.41305|.06892 / 3.41305|.06315 / 3.41305|
|same|8|.06539 / 3.40046|.07678 / 3.40046|.07137 / 3.40046|
|2, 4.5, 2.5|6|.13039 / 2.35567|.13341 / 2.35567|.13121 / 2.35567|
|same|7|.13010 / 2.35599|.13291 / 2.35599|.13091 / 2.35599|
|same|8|.12992 / 2.35620|.13261 / 2.35620|.13073 / 2.35620|

The within-row differences in neutral activity are much smaller than the variation across n, especially for m=1. We have no resolved shift of the zero, although allowing motion changes the rate above it. The positive rigid rates already suffice to reject the inference of internal stability from a swirl-only calculation. The table supplies no eigenbranch continuation or proof of exact equality of continuum thresholds.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012631/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14307#issuecomment-8231616405) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/702849df10cb301d42bf1d64df26432ab97a3727/problems/soft-matter/PC-012631-confined-active-droplet-instability) · [Sources and checks](README.md)
