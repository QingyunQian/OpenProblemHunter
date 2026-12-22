# Work record

On 20 December 2026 UTC we compared the published pole parameters and the sharp-resonance prescriptions. We checked the per-star factor numerically before fixing the conventions. The source of each number and the sensitivity to the normalization choice appear in proof.md.

The selected redacted command events cover this factor check, project setup, the numerical conversion from vector marker positions, implementation, grid tests, transfer of the phase curves and a separate inertial-frame calculation. The instrumented run starts at 16:01 UTC after source research. The two verification programs ran at 16:02 and 16:03 UTC. The raw numerical outputs include clock readings. Remote names and working paths are abstracted. This is a partial trajectory. It omits the literature search session and does not provide a continuous native export.

For the left panel of Fig. 1, generate the SVG locally to the paper with the command below using Poppler. The positions in proof.md use this page coordinate system. Check the legend by eye and select the marker transforms, avoiding the low-frequency high-shift region. The type of mark and the original color components identify the series.

```sh
pdftocairo -f 3 -l 3 -svg 2305.08401.pdf f.svg
```

Source PDF SHA-256 c48310299d34af1dc8354c0924720b531e1a04fb3019019dfeb81153a5f7ad22. No source paper is redistributed.

After review, compared analytic and late-slope-matched impulses for Q1. Repeated both coupling scales and both grids with three fit windows. The original 23 and 250 SNR examples use the full analytic impulse, including its transfer magnitude.
