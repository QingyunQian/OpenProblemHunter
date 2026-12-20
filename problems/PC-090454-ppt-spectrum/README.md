# PC-90454 · Spectrum dependence of vanishing-error PPT dilution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Check output](check_output.txt) · [Work log](log.md) · [Selected redacted research events](trace/events.jsonl)

We answer **Question 2** of [PC-90454](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90454) for an interval of fidelities. For $15/16\le F<1$ the dephased Bell state costs strictly more to prepare than the two-qubit isotropic state with the same largest Bell probability. The gap exceeds $11(1-F)/(480\ln 2)$ ebits per copy. At $F=0.97$ a separate evaluation of our bounds gives a gap above $0.00467825$. The exact costs in Question 1, including at $F=3/4$, remain open in this work.

A generating function of measured error counts gives a converse that applies to unrestricted output states under vanishing trace error. We compare its log modulus with a Green potential on a slit disk. In the other direction a Fourier extraction of typical error counts gives an explicit completely PPT-preserving channel. These arguments also determine the leading high-fidelity correction uniformly over Bell spectra.

## Verification

Run from this directory with Python 3.10 or later, standard library only, and assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
python3 -B broadcast.py >> actual.txt
diff -u check_output.txt actual.txt
~~~

[verify.py](verify.py) checks exact enclosures and the strict gap, then checks Fourier extraction and positivity of the conjugated channel for two and three pairs using rational upper enclosures of moduli. [broadcast.py](broadcast.py) separately certifies the finite broadcast LP in Section 6 with integers. These programs check the stated finite claims. The arbitrary-block arguments in the proof require expert review.

To reproduce the optional search, run the following commands from the trace directory. The first reports a failed positivity condition. The second finds a feasible binomial mixture. Small deviations in printed floating-point logarithms do not affect the certificate.

~~~sh
python3 -B testiso.py
python3 -B fit.py
~~~

## Context and sources

- Qingyun Qian is also the proposer of [#3591](https://github.com/OpenRSI-Foundation/physics-commons/issues/3591). The calibration code associated with the proposal is separate from this submission.
- [Parentin and Ganardi, All about entanglement cost](https://arxiv.org/abs/2612.27193) supply the finite broadcast LP used for a second certificate. Sections 2–5 give a direct channel proof.
- [Fang, Entanglement cost of quantum depolarization](https://arxiv.org/abs/2610.00187) treats the LOCC comparison in the problem background.
- [PC-90189, submission #2321](https://github.com/OpenRSI-Foundation/physics-commons/issues/2321) also uses complex potential methods, for distillation. We found it in a related-work check and use no result from it.

Original text and output under CC BY 4.0. Original software under Apache-2.0.
