# PC-15917 · Public activity record

Partial, redacted record of data sources and research activities. Times in UTC on 29 December 2026. [References](README.md) and [checks](check.txt).

* 21:05–21:08. Compared the catalog question with the H1 adaptation literature, including the measured curves and the binary approximation at 2 ms resolution.
* 21:08–21:13. Retrieved Brenner et al. and the Bialek notes. Checked Fig. 6 and distinguished the experimental 10 ms correlation time from the 2 ms in the lecture notes. Chose the two time scales and the independent peak-rate calibration.
* 21:13–21:17. Checked the source figure encoding. It was a raster stencil, so the comparison uses ranges of visible marks, with two pixels of allowance. Extracted the second stencil of page 4, then verified rows 189–317, 56–77 and 693–733 directly from the bit plane.
* 21:17–21:19. Evaluated the entropy bound for four peak rates, and the stripe-code probabilities at four frequencies and both time scales. The first diagnostic printed zero for an underflowed error bound. Replaced it with a conservative floor on the exponential and a log upper estimate. Rechecked the input PDF and outputs.
* 21:19–21:23. Completed the proof for the spike train. The covariance calculation resolves individual Gaussian chaos terms by decay rate. Compactness at long lags yields the fixed-bin comparison for all maximizing sequences.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14230#issuecomment-8210519978) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/20ab83d344796341961db44c921d22f465fabfec/problems/biophysics/PC-015917-h1-information-supremum). Brenner et al. measured projections and Bialek posed the optimization. I add the independent-sample counterexample suggested in review and a lagged-information diagnostic, and withdraw extrapolation to measured near-optimal shapes.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
