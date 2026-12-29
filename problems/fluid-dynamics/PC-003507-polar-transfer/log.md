# PC-3507 · Partial research activity record

Selected public research activities with GPT-6.3 Astra (xhigh). Times are UTC. Source links are in [README.md](README.md).

- 2026-12-29 19:16–19:19. Read the problem and the polar hydrodynamics review. Checked the difference between velocity spectra and conservative transfer of polarization-gradient energy.
- 19:24. Trial runs at activities 4, 6 and 8 checked numerical stability and occurrence of defects. Selected 8 for a defect-rich regime.
- 19:25:18–19:28:46. Generated four primary histories followed by the smaller-step, finer-grid history. Kept raw field hashes. Checked neutrality and finite amplitudes.
- 19:31–19:33. Implemented the independent analysis. An initial exact-continuum energy assertion failed on saved spectral states. Measured the residual and added a check against the independently evaluated projection term. Compared with polar crossover work and with the published nematic transfer mechanism.
- 19:33:57–19:39:34. Reconstructed the flow and both transfer components from saved polarization fields. Computed localized event measurements, conditional averages and within-run blocks. Corrected the sign of the finite projection residual in the printed net energy rate.
- 19:39–19:40. Completed the five-run check on a remote CPU. The refined projection residual is substantially smaller. [Output](check.txt) records all runs.
