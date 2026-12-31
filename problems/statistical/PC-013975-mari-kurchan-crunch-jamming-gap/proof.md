# PC-13975 · Matched FIRE and LBFGS cutoff controls in a finite crunch experiment

**Partial result.** Finite d=3 experiment with a logarithmic barrier. The optimizer and cutoff jointly affect this comparison. No large-d limit or identification of the algorithms follows.

I withdraw the untraceable table and its removal fraction. The reviewer suggested the matched FIRE comparison. Every fraction below is recomputed from the same ten initial configurations.

## Paired protocol

Use the contact prescription discussed below Eq. 9 of [the reference](https://arxiv.org/abs/2304.11100). The wide ideal-gas prescription uses $h_c=(1+2/\widehat\varphi)^{1/d}-1$. The empirical option uses the sorted contact gaps in the implementation. Each row of matched.txt starts with a fresh system with d=3, N=64, shift amplitude 1, monodisperse, initial scaled packing 0.2, seed $81001+109m$ for $m=0,\ldots,9$. Clone that system five times. The columns are ED, FIRE wide, FIRE empirical, LBFGS wide, LBFGS empirical. The paired driver calls the exact archived routines with barrier exponent zero and the default stopping criteria. FIRE is the relevant comparison to the paper. LBFGS is a separate control.

|solver|wide W|empirical C|ED D|C−D|(W−C)/(W−D)|
|---|---:|---:|---:|---:|---:|
|FIRE|3.874515|3.412529|3.280658|0.131871|0.77794|
|LBFGS|4.084518|3.542091|3.280658|0.261433|0.67478|

These are ratios of sample means. Deleting one entire row at a time gives ranges [0.7282,0.8238] and [0.6270,0.7216], respectively (rounded outwards). These are sensitivity ranges, without a confidence interpretation. The difference of cutoff effects, (4.084518−3.542091)−(3.874515−3.412529), is about 0.0804. Thus an optimizer change cannot be absorbed by a cutoff-independent additive offset for these sample means. Differences from the published asymptotic value cannot be assigned to this finite test alone.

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

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013975/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13400#issuecomment-8232830458) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/statistical/PC-013975-mari-kurchan-crunch-jamming-gap) · [Sources and checks](README.md)
