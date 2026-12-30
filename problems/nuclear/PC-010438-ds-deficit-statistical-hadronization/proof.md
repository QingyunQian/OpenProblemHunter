# PC-10438 · Canonical small-volume expansion and a four-point independent-of-LEP score for open charm

**Partial result.** I withdraw the uniform floor, the baryon evidence, the 18-point fit and the inference that the four points require thermalization. The limiting calculation does not determine a unique production mechanism.

Following the review, only the four hadronic meson points enter the diagnostic. The electron–positron fragmentation level is an input. A local convolution criterion replaces the earlier all-volume claim.

## Canonical expansion

Use the classical ideal-gas generating series at fixed temperature and fixed finite fugacities. Collect all species with the same integer charge vector into density \(a_q\). With \(V=V_C\), let \(Z_q=[z^q]\exp(V\sum_j a_j z^j)\). A species of charge \(q\) in the neutral ensemble carries canonical factor \(Z_{-q}/Z_0\), by marking one occurrence in the exponential. Write \(s=-q_{D_s^+}, u=-q_{D^0}\), both nonzero. With \(b_q=\sum_j a_j a_{q-j}\), one obtains
\[
{Z_s\over Z_u}={a_s\over a_u}\left[1+{V\over 2}
\left({b_s\over a_s}-{b_u\over a_u}\right)+O(V^2)\right].
\]
Indeed the one- and two-particle contributions are \(Va_q\) and \(V^2 b_q/2\). The absolute tail is bounded by \(e^{AV}(AV)^3/6\), \(A=\sum a_j\), so division is justified for \(a_u>0\). The reported 0.57994 uses the earlier spectrum for the leading ratio of compensating charge densities. It is a factor ratio, before multiplying by primordial yields or including feed-down. The neutral sector cancels even in the slope. This limit need not apply if a charm fugacity diverges as volume shrinks.

A necessary condition for the limit to be a global lower bound is \(a_u b_s\ge a_s b_u\). A sufficient condition is the analogous inequality for every convolution power, by termwise comparison. Neutrality alone supplies neither. For instance, in addition to charges \(\pm s,\pm u\) of unit weight introduce a generic pair of compensators \(r,u-r\) and their negatives, all of unit weight, with \(r\) independent of \(s,u\). Then \(b_s=0, b_u=2\) and the ratio initially decreases. This example tests the logic only. Earlier finite-volume scans for the actual spectrum remain numerical observations.

## Four-point comparison

The reference 0.172 is fixed from electron–positron fragmentation, so LEP contributes no test residual. The four ratios and asymmetric uncertainties are transcribed in [audit.py](audit.py) from DATA_DS_D0 in the archived study. These are pp at 5.02, 7 and 13 TeV and p–Pb at 5.02 TeV. No baryon baseline enters. For prediction \(c\) sum the squared residuals using each upper error for \(c>y_i\), otherwise the lower error. Treat the measurements as independent for this diagnostic only. The four contributions at 0.172 are 0.142, 0.008, 0.093 and 1.851. On each interval between data values the score is convex quadratic. Checking the knots and weighted means gives the best constant 0.1909204 and score 1.277617. The maximum gain of 0.816063 is relative to 0.172 **within the constant family**. It does not bound the gain of a volume-dependent model. A discriminating test needs independently fixed volume dependence and correlated uncertainties, preferably a differential trend with the calibration held out.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010438/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14352#issuecomment-8212144764) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8318a025a03ef6edcb9fa722d02641c4786abb63/problems/nuclear/PC-010438-ds-deficit-statistical-hadronization) · [Sources and checks](README.md)
