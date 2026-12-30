# PC-14736 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 15:40–16:15 UTC. Reviewed the question, MHD setup and time–distance diagrams. Retrieved the public PDF and located the density and pressure panels. Full-volume data were not used.
* 16:25 UTC. Checked the period reported in the text and the late current zeros separately.
* 16:27 UTC. A two-frequency fit showed weak and unstable fundamental slopes. The larger half-period signal gave coherent positive outward slopes. Checked conversion as an alternative against the Kumar et al. observation.
* 16:28 UTC. Remote CPU rerun using the PDF and a finite chord model gave .06125 and .00200 for the intensity and velocity amplitudes at 30 degrees. The companion output includes the sensitivity runs.
* 2026-12-30 Revision 1: Extended the Fig. 8 positive-spine harmonic analysis above `z=0.65` across `z=0.20..1.00` (and checked `z=1.05..1.50`) plus start-time sensitivity `t_start=14..20` and pixel-shift checks on remote CPU. Confirmed the reversal above `z=0.65`: at `z=0.70-1.00, t>=14`, flat-response medians are `0.0733 (P)` vs `0.0326 (P/2)` with coherent outward period-`P` speed `0.0833` (RMS `0.142` rad, near `c_s = 0.0913`), while `P/2` stays `<= 0.04` across `z=0.70-1.00` and all tested start times (`t_start=14..20`). Cross-checked Schiavo et al. Sec. III.2.1, Figs. 7–8, and Conclusions verbatim, linking the inner `z<=0.65` `P/2` enhancement to their trapped standing `P/2` modes near `|z|~0.5` and identifying the `z>=0.70` period-`P` slow band (plus period-`P` fast waves outside `|z|~0.5` and fan Alfvén waves along `+/-y`) as the waves leaving the null. Added outer-chord (`z=0.85`, period `P`) velocity/intensity projections, reclassified the claim honestly to `partial result` (acknowledging the idealized isometric converter assumption and absence of an explicit incoming-wave MHD match or 3D datacube evaluation of the discrimination tests), and updated `verify.py`, `check.txt`, `proof.md`, and `README.md`.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13942#issuecomment-8231304096) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/fd37f524df522115d209e234282dce77ec093e3d/problems/plasma/PC-014736-null-wave-spectroscopy). The revision tests periods 7.1, 10 and 14, adds a held-out time block and reports the outermost band. The previous uniform 0.04 bound and the escaping-wave identification are withdrawn.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
