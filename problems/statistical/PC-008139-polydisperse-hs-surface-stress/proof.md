# PC-8139 · Conditional strain attribution and sensitivity to the assumed mold radius

**Partial result.** I withdraw independent FMT-DFT confirmation and the induction bracket. No converged two-sided strain experiment or calibrated optimal radius is claimed.

The review identified the unconverged slab gradients and zero growth counts. The revision isolates the thermodynamic identity and supplies a conditional sensitivity calculation.

## What the observations constrain

At fixed semi-grand controls, for uniaxial strain u with \(A'(0)=A(0)\), differentiation of the interfacial work \(A(u)\gamma(u)\) gives \(f=\gamma+\gamma'\) per unit initial area. The share of a nonzero stress difference arising from the derivative is therefore \(1-\Delta\gamma/\Delta f\). This is accounting. It cannot itself show that the microscopic cause has been identified.

Use the [archived estimator A rows](verification_output.txt) at p=0 and 0.06. The stress difference is 0.0952−(−0.2400)=0.3352. The surface energy difference is 0.6067−0.5901=0.0166. The radius rule \(r_w^o(p)=0.315 a(p)/a(0)\) is an assumption. Under the two fitted straight lines of slopes −1.298 and −1.614, errors of magnitude at most h at the two endpoints can change the difference by at most \(2.912h\), with equality for opposite extremal shifts. Holding the stress inputs fixed, h=0.005 gives shares [0.9070,0.9939], h=0.010 gives [0.8636,1.0374], and h=0.020 gives [0.7767,1.1242]. The interval is conditional on linearity over the specified shifts. It omits sampling uncertainty and does not put a bound on h itself.

The reported induction trials had zero growth in eight at the tested radii. Under iid Bernoulli trials the exact one-sided 95% upper bound on a growth probability from 0/8 is \(1-0.05^{1/8}=0.31234\) per setting. This supplies no transition bracket between 0.310 and 0.325. The earlier log entry claiming one is retracted.

The slab computation does not establish the requested gradient and normal-pressure conditions or two-sided strain derivative. It supplies no independent evidence for the numerical attribution. A direct check would require separately equilibrated slabs at opposite strains and the same reservoir controls, equality of normal pressure to the corresponding bulk value and a strain-step refinement of \([\gamma(h)-\gamma(-h)]/(2h)\).

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008139/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13544#issuecomment-8204732876) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/dae1ffb8fc5f88acb0c1aeb047331ce5c81b6a8e/problems/statistical/PC-008139-polydisperse-hs-surface-stress) · [Sources and checks](README.md)
