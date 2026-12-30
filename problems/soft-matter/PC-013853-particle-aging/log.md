# PC-13853 · Partial research activity record

Selected public research activities with GPT-6.3 Astra (xhigh). Times are UTC. Source links are in [README.md](README.md).

- 2026-12-29 21:46–21:48. Read PC-13853 and the Edera et al. paper. Checked the contact model, stress definition, reversal test, distinction between experimental and simulation driving, and Fig. 5.
- 21:51–21:55. Piloted sinusoidal feedback amplitudes 0.004 to 0.007. Selected 0.005 near the directly measured low-rate flow scale. Started a 144-box run without conditioning. This is the negative control in the reproduction instructions.
- 21:58–22:01. Added every-cycle particle records and doubled recovery holds. The paired startup curves still differed after training without conditioning. Added two higher-amplitude conditioning cycles, balancing their initial phases independently of the training phase. Every preshear remained positive.
- 22:01–22:10. Generated 129,024 short-test rows and 608,256 particle-cycle rows. Reviewed work on nonaffine motion under training including Chen et al. Corrected the axis order in an array comparison and checked shared labels and stresses.
- 22:06–22:12. Extended the finite-strain startup reference after the short readout showed sensitivity to the post-peak transient. Repeated the same preparations for an additional 110,592 long-readout rows. Checked common stresses through strain 0.3072.
- 22:12–22:15. Computed box bootstrap intervals, two-way tail transport, rank-matched controls and threshold sensitivity. Full and short reference results are both reported. Reran the conditioned and control analyses on the generated text files. The conditioned run passed the paired variance, peak and extended excess checks.
- 22:06–22:18. A separate single-thread run of the combined C++ generator produced all three output files. The files matched the split calculations byte for byte. A separate analysis varied the start of the large-strain reference and the initial stress matching groups. The positive change in overshoot persisted with only the final 24 reference points.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14272#issuecomment-8211027546) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/caf6b8001f8da31de43fc2c36e8895ff9fc26494/problems/soft-matter/PC-013853-particle-aging). The 144-box rerun adds a parity-oriented contrast with box-level uncertainty to the earlier stress-variance and startup decompositions. This directly tests the cancellation identified in review.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
