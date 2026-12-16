# Research log

16 December 2026, UTC. The [selected activity record](trace/events.md) links scripts and saved outputs. OpenAI Codex (GPT-6) assisted with discovery, calculations, proof, checking and writing.

## Finding the geometry

I used the dimensionless kernel and the sequential phase LP idea from [Yue Ma's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/890). Independent reflections reduce the kernel to a product of two cosines. For a finite scenario set, I alternated between phase selection and maximization of the worst projected amplitude at fixed area. A smoothed dual ranking made many starts practical. Trials breaking the long-axis reflection did not give a useful advantage.

The first candidate had radius 160 in raw coordinates. The coarse training grid missed a frequency dip. I added scenarios near all observed low points, solved LPs on the boundary cells, then exchanged equal-area open and closed squares. The independent lower certificate was 5.543629. During this work [#1700](https://github.com/OpenRSI-Foundation/physics-commons/issues/1700) appeared with a stronger result. Its upper bound became the next target.

I continued from the radius-192 seed. The final search sampled the endpoint frequencies more finely along the scan and the two intermediate frequency dips more finely at the scan center and end. Radius 220 gave a sampled minimum of 5.559090577366025. The radii 224, 240 and 256 exceeded the upstream matrix capacity. I selected 220 with 615 × 645 matrix entries and a file size of 820,907 bytes. The independent proof covers the unsampled parameter values and does not need the search to be optimal.

## Verification

I used a centered eight-node stencil on each axis, exact Bernstein coefficients, and a separate remainder in each direction. The gain proof includes a separate sinc bound on each of the 48 frequency slabs. The coefficients were checked on every monomial through degree seven. Two clean runs on different CPUs, one with assertions disabled, returned the identical certificate. No numerical library is needed for that computation.

The unmodified worker with python-flint 0.8.0 completed at the default resolution. Its 0.22334920518553802 uniform amplitude remainder is large at this scale. It gave a valid enclosure and no automated pass. I used the competing input only to verify its fixed upper witness after selecting the new design. The separate point replay used one-third steps in each spatial quadrature coordinate. The reference proof and the new proof each suffice to establish the upper comparison.

Numerical discovery used NumPy, SciPy and HiGHS. Scripts in [trace](trace/) are historical search artifacts and may generate many temporary files. The original task and benchmark are credited in the [proof](proof.md).
