# PC-11352 · Calibration of the normal-fluid background with the EPAPS orbital helium bins

**Partial result.** This is a background-sensitivity result. I withdraw the digitized normal-side values and the unavailable-data statement. No improved unconditional helium constant is claimed.

The reviewer located the EPAPS data. Both branches now use the deposited binned table in place of graphical reconstruction. I recomputed the joint fits, calibration line, offsets and leverage diagnostics.

## Data and fits

The source is Lipa et al., Phys. Rev. B 68, 174518 (2003), EPAPS E-PRBMDO-68-041341, bin_Cp_040803.TXT, available in [this archive](https://doi.org/10.5281/zenodo.24050416). [extract.py](extract.py) checks the archive hash, reads only the table and takes \(t=|T-2.1768|/2.1768\). The 19 positive-side bins span \(1.21486\,10^{-9}\) to \(1.81975\,10^{-6}\). The old point at about \(1.89\,10^{-6}\) is absent and has been removed. The processed columns are t, heat capacity and its tabulated standard deviation. Earlier graphical extraction code and lower.csv are historical only.

With \(P=(1-A_+/A_-)/\alpha\), use
\[
 C_-=B_-+\frac{A_-}{\alpha}t^{-\alpha}(1+a_ct^{0.529}+b_ct^{1.058}),\quad
 C_+=B_-+\delta B+A_-(1/\alpha-P)t^{-\alpha}.
\]
Use the cold points with \(t<0.01\). Minimize the sum of squared residuals divided by squared scales. The primary scales are the tabulated uncertainties floored at 0.02% of the cold-side observation or 0.6 J/mol/K on the hot side. These are analysis choices. The fit starts at the historical first-row anchor. The HC3 scale is the norm of the P row of the weighted Jacobian pseudoinverse multiplied entrywise by the weighted residuals divided by one minus leverage.

|weights|offset|alpha|P|HC3 scale|weighted RSS|
|---|---|---|---|---|---|
|floors|fixed zero|−.0126268|4.12455|.07986|152.201|
|floors|fitted −.453|−.0126269|4.02610|3.35337|152.199|
|nominal|fixed zero|−.0133238|4.15219|.06513|243.026|
|nominal|fitted 8.130|−.0133235|5.87541|3.50966|239.362|

## Conditional calibration

Fix \((\alpha,A_-,B_-)=(-.01264,5.6537,460.19)\) from Table II. Put \(F=A_-t^{-\alpha}\) and take hot weights W equal to inverse squared floored scales. Regress \(C_+-B_--F/\alpha\) on \(-F\) with the offset fixed. The derivative of P with respect to that offset is \(\sum WF/\sum WF^2\). Thus in J/mol/K units
\[
 P(\delta B)\simeq4.1215+0.217415\,\delta B.
\]
This line conditions on fixed cold parameters and therefore has a different intercept from the joint fit.

|target P|offset|excess weighted RSS over free fit|
|---|---|---|
|4.010|−.5129|.0003|
|4.154|.1494|.0020|
|4.200|.3610|.0042|
|4.400|1.2809|.0224|

Allowing an offset projects out the constant. The fraction of conditional slope information left under the weighting model is \(1-(\sum WF)^2/(\sum W\sum WF^2)=0.000379\). Leaving out one hot bin moves the free estimate from 1.91 to 5.46 across omissions. The small leverage-adjusted scale in the common fit cannot be carried over to the free-background problem. No independence of experimental calibration errors or negligible model error is assumed.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011352/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13882#issuecomment-8207287356) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/07aedb9e1734debf19e8aacc16e939fffea8133f/problems/condensed-matter/PC-011352-helium-background) · [Sources and checks](README.md)
