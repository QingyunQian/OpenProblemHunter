# PC-15943 · Kinematic channel threshold and a late-time audit of the subcritical polariton ramp

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015943/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14432#issuecomment-8213048607) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a1968c9d07384bc79fed7c6da8e26779e7d520c/problems/optics-photonics/PC-015943-polariton-hawking-pair-emission)

**Partial result.** For the lossless asymptotic dispersion the threshold for a negative-energy branch can be strictly below the threshold for overlap with propagating upstream modes. Extending the horizonless calculation through time 96 shows a nearly constant occupation proxy and a drifting Planck fit.

I withdraw the inference of decaying horizonless emission, the nonthermal classification and the general surface-gravity accuracy claim. The data do not isolate escaping radiation from static dressing or settle the evolution of pair entanglement.

The new time series uses the original covariance engine and specifies what the positive-part diagnostic measures. A separate channel-overlap test below does not use this proxy.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B series.py with g++ supporting C++17 and OpenMP. It uses the engine in verify_all.py with a replacement driver in a temporary directory. Compare [series.txt](series.txt). The earlier suite conclusions do not supersede this extension.

## Sources

- K. Falque, A. Delhom, Q. Glorieux, E. Giacobino, A. Bramati, and M. J. Jacquet, Polariton Fluids as Quantum Field Theory Simulators on Tailored Curved Spacetimes, Phys. Rev. Lett. 135, 023401 (2025): https://arxiv.org/abs/2311.01392 and https://doi.org/10.1103/t5dh-rx6w
- J. Cao, J. Wang, K. Bazarov, C. Jin, H. Li, A. Nalitov, and A. Kavokin, Acoustic Black Holes in a Shock-Wave Exciton-Polariton Condensate (2025): https://arxiv.org/abs/2512.23744
- C. Barcelo, S. Liberati, S. Sonego, and M. Visser, Hawking-like radiation does not require a trapped region, Phys. Rev. Lett. 97, 171301 (2006): https://arxiv.org/abs/gr-qc/0607008
- C. Barcelo, S. Liberati, S. Sonego, and M. Visser, Minimal conditions for the existence of a Hawking-like flux, Phys. Rev. D 83, 041501(R) (2011): https://arxiv.org/abs/1011.5593
- C. Barcelo, S. Liberati, S. Sonego, and M. Visser, Hawking-like radiation from evolving black holes and compact horizonless objects, JHEP 02 (2011) 003: https://arxiv.org/abs/1011.5911
- A. Fabbri and R. Balbinot, Ramp-up of Hawking radiation in Bose-Einstein condensate analogue black holes, Phys. Rev. Lett. 126, 111301 (2021): https://arxiv.org/abs/2005.04443
- M. J. Jacquet, M. Joly, F. Claude, L. Giacomelli, Q. Glorieux, A. Bramati, I. Carusotto, and E. Giacobino, Analogue quantum simulation of the Hawking effect in a polariton superfluid, Eur. Phys. J. D 76, 152 (2022): https://arxiv.org/abs/2201.02038
- D. Gerace and I. Carusotto, Analog Hawking radiation from an acoustic black hole in a flowing polariton superfluid, Phys. Rev. B 86, 144505 (2012): https://arxiv.org/abs/1206.4276
