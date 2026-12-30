# PC-15885 · Matched-scale calibration and ultraviolet closure of a phenomenological polarization evolution

**Partial result.** This is a family of phenomenological models. No derivation from JIMWLK, universal high-momentum limit of the old kernel or prediction of the fitted data is claimed.

The review supplied an alternative kernel and flagged the mismatch between the two computed curves. The new comparison uses the actual BK grid saturation scales, and the revised tail prescription enforces matching explicitly.

## A nonunique kernel

Write \(N,H\) for the unpolarized and polarized densities and \(D=N-H\). On the discrete grid let \(R\) be the nonnegative real-emission operator, \(R_a\) its version with weights \(a=\cos^{p}\Delta\phi\), and \(A,L\) the coupling and virtual logarithm. The input for H is \(R_a H+(R-R_a)N\). Subtraction gives
\[
\partial_\eta D=R_aD-A(L+N)D+A\gamma NH .
\]
For either p=2 or p=4 the source at D=0 is nonnegative, as is the source for H at H=0 when \(0\le H\le N\) at other nodes. These continuous-time cone conditions and the collinear value a=1 cannot select p. They do not imply that D/N must be small at a large outgoing momentum. Even with zero depletion, the first term transports deficits from lower momenta.

## Matched comparison

[The audit](audit.py) compiles the same finite-grid BK-Gaussian and polarized GLR engines, recording their ratios at identical momenta. Use the reference \(Q_s\) from the radial grid directly. The following pairs are for \(k/Q_s=0.3,1\).

|rapidity|BK-Gaussian|p=2, γ=2|p=2, γ=4|
|---|---|---|---|
|2|.3710, .6305|.46197, .69899|.34784, .63645|
|4|.3750, .6614|.52031, .75275|.36798, .65911|
|6|.4117, .6976|.56958, .78525|.40026, .67992|

Minimize the equally weighted RMS of these six absolute ratio differences over \(\gamma=0,2,3,3.5,4,4.5\) at p=2. The best tested value 4 leaves errors up to 0.0232. At p=4 the best tested value is at the right endpoint, with RMS 0.02509. Neither is an out-of-sample test. Each row of [audit.txt](audit.txt) after the reference rows gives three triples, the two scaled momenta followed by 20 GeV, in increasing rapidity.

## Explicit matching option

For p=2 and γ=2 the ratios at 20 GeV are .90971, .90420, .89916. Even γ=0 gives only .92224, .93493, .95201. The following is one *modified* closure if exact dilute matching is required. Choose two external scales \(K_1<K_2\) and a decreasing window w equal to one below \(K_1\) and zero above \(K_2\), with linear interpolation between. Replace \(a(k,q)\) by \(w(k)a(k,q)\), its complement by \(1-w(k)a(k,q)\), and \(\gamma\) by \(w(k)\gamma\). Initialize \(D_{\rm new}=wD_{\rm old}\). The same cone proof applies. Above the upper scale the exact equation is now \(\partial_\eta D=-A(L+N)D\), so D vanishes identically there at all rapidities. This is a boundary prescription with two external inputs, not a physical explanation of the old tail. It can also affect the lower region through the nonlocal integral. All numerical values above refer to the unmodified kernels.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015885/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13793#issuecomment-8207060701) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d7fc7f62d44b6ce2a2efd2a21f0471345cd1f2c5/problems/high-energy/PC-015885-linearly-polarized-saturation-shower) · [Sources and checks](README.md)
