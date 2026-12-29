# PC-3919 · Partial research activity record

Selected public research activities with GPT-6.3 Astra (xhigh). Times are UTC. Source links are in [README.md](README.md).

- 2026-12-29 22:35–22:37. Read PC-3919 and related work on spatial scattering, microscopic precursors and local yield predictors. Chose a homogeneous periodic loading geometry with translation symmetry as a control.
- 22:38–22:41. Implemented two independent simulator modes. An initial relaxation test with time step cap 0.30 did not converge, even before generating optical readings. A force trace showed persistent oscillations. Reduced the cap to 0.12 and confirmed convergence. No plasticity labels were used.
- 22:42:03. Started the 4-by-4 and 5-by-5 optical acquisitions on a single CPU thread, with the estimator, noise scales, resolution and event threshold fixed.
- 22:42:34. Generated 10,944 probe rows (SHA-256 b2ca0fa11cb37f7afdba1b6fbf5920b4ba2791f170b9b20e52d65a5b2ee98e3a) and froze the four rank maps per specimen (SHA-256 d04db4bc9254e628b2b79028be65613478090b94c37ea9473fd1834f7703c8a0). The outcome run followed.
- 22:47:52–22:48:01. Completed 288 loading histories (SHA-256 dd51c2f181305fae73ad7fde62fca71371210fa75e9b7d59abbeaed8cc77465d), bootstrap intervals and map permutations. Both cohorts showed ranking skill at the primary count scale.
- 22:48:21–22:48:57. Repeated the analysis with the stored rank maps and with acquisition data. Both outputs matched the original report byte for byte.
