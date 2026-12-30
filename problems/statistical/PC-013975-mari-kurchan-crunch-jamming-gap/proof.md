# PC-13975 · Cutoff sensitivity and a fixed-configuration force bound for modified jamming protocols

**Partial result.** I withdraw the convexity, analytic-center, exact ED collapse and universal mechanism claims. These comparisons describe a modified protocol and do not reproduce the published jamming densities.

The review separated empirical contact count from the ideal-gas closure. The corrected curvature calculation and gap accounting below replace the earlier attribution.

## Two different truncations

The contact prescription below Eq. 9 of [arXiv:2304.11100](https://arxiv.org/abs/2304.11100) targets an average of 2d neighbors. Substituting an ideal-gas shell estimate instead sets \(h_c=(1+2/\widehat\varphi)^{1/d}-1\). This prescription can activate around 14 neighbors instead of six in three dimensions. In particular the historical d=3 empirical estimate 3.606 is well below the cited value near 4.07. The closer modified-cutoff value 4.031 is no validation of the published protocol.

Let D,W,C denote ED, the wider ideal cutoff and empirical cutoff under the same LBFGS choice for the latter two. The fraction removed is \((W-C)/(W-D)\). From Table 4.1 the tuple (3.323,4.031,3.606) leaves 39.97% of the gap. From the [archived ten-run output](verification_output.txt) the tuple (3.2807,4.0845,3.5421) leaves 32.52%. The 76.4% in that output concerns a change of barrier exponent at wide cutoff. No universal removal fraction is retained. The separate random Lorentz gas estimate at d=2 accounted for only about 57%, and the d=6,8 ED values were graphical estimates.

## What can be proved

On a fixed minimum-image branch, let \(r=|x|,\ n=x/r,\ h=r/\sigma-1\). The pair Hessian at fixed cutoff is
\[
 u''(h)nn^T/\sigma^2+u'(h)(I-nn^T)/(\sigma r).
\]
Since \(u'(h)=h_c^{-(p+1)}-h^{-(p+1)}<0\) on the active interval, a two-particle transverse variation has negative curvature. For unit diameter, cutoff 0.25 and r=1.1 the log-barrier value is −6/1.1. The nonoverlap domain outside a ball is not convex. No analytic-center argument follows.

There is a limited localization statement. For fixed \(0<h_*<h<h_c\) the magnitude of the pair force relative to that at the smallest gap is
\[
 (h_*/h)^{p+1}\frac{1-(h/h_c)^{p+1}}{1-(h_*/h_c)^{p+1}}\le(h_*/h)^{p+1}.
\]
For any fixed finite set with a strict gap ratio this suppresses the larger-gap pairs exponentially in p. It need not be uniform along the trajectory, and it neither controls vector cancellation nor identifies the optimization path.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013975/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13400#issuecomment-8203179193) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5cd9748d2e1cfdee0a1607e5fda5642c54f6d9a8/problems/statistical/PC-013975-mari-kurchan-crunch-jamming-gap) · [Sources and checks](README.md)
