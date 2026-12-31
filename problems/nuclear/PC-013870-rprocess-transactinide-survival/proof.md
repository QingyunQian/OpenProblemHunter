# PC-13870 · Separating half-life tables from excitation-slope sensitivity in a survival network

**Partial result.** A controlled comparison within one absorbing-chain implementation. The cause of the HFB discrepancy and predictive survival probabilities remain open.

The original comparison changed two inputs simultaneously. I withdraw its first-forbidden attribution, the universal neutron-number trend and the claim of reconciliation with Holmbeck et al.

## A two-factor calculation

Starting at $(Z,N)=(96,208)$, solve separately for first arrival at charge 104 or higher and for the specific 290Ds target. For transient branching matrix Q and immediate success vector b, condition on the next event to get $(I-Q)p=b$. For a continuous-time network with no time cutoff, multiplying all rates out of one state by a common positive factor cancels from its branching probabilities. A change of beta half-life alone need not cancel if other clocks compete. Its effect must be measured separately from changing the conditional branch law.

Hold the mass table FRDM2012, barriers FRLDM2015, HF treatment, Karpov spontaneous fission and initial state fixed. The driver sets gamma_gt_override explicitly and avoids the compound switch Mkt16_consistent.

|slope|half-life table|hit Z≥104|hit 290Ds|
|---:|---|---:|---:|
|1.25|M19|2.06518e−12|6.58948e−52|
|1.25|Mkt16|2.06518e−12|1.80815e−51|
|.25|M19|.01007626|7.77090e−53|
|.25|Mkt16|.01007626|2.12949e−52|

The two lifetime choices give indistinguishable displayed results for the broad target and different results for the isotope. The slope is hand-set. The factor of about $4.88\times10^9$ in the broad target is not a measurement of a decay mechanism.

## Source conflict and population summary

With HFB27, HFB14, M19 and slope 1.25 the corresponding numbers are $1.99\,10^{-18}$ and $1.07\,10^{-134}$. [Holmbeck et al., discussion following Fig. 12](https://arxiv.org/pdf/2304.01850) report about 7.6% survival to 290Ds with HFB27, reduced to 1.8% with neutron-induced fission. A path reaching that isotope must first reach charge at least 104, so changing just the reported target cannot reconcile the discrepancy. Comparing like-for-like nuclear branch inputs is necessary before physical inference. The numbers near zero are model outputs, without validation of tail accuracy.

In the archived progenitor sweep, the log10 ratio of medians for initial N=182–192 versus 200–210 is about +2.82, +6.47, +3.72, −1.51 and +4.12 in the printed BeoH, HFB, BSkG3, ETFSI and WS4 rows. In particular FRDM12 with ETFSI has $1.18\,10^{-6}$ versus $3.81\,10^{-5}$. These five alternatives do not define a probability distribution.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013870/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15354#issuecomment-8230747123) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/9e4e59bd04234276da75aa24403017034d462cd0/problems/nuclear/PC-013870-rprocess-transactinide-survival) · [Sources and checks](README.md)
