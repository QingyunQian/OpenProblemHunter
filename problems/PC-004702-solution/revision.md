# PC-4702 · Response to the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9808#issuecomment-8113639545)

I solved the gain, complex field, rotating frequency, inversion and heat equations again at equal photon number for uniform and Gaussian pump rates. I linearized about each new solution, tested the Jacobian by independent angular differencing and checked pole residues, stability, mesh and basis dependence. I also scanned weak-exchange Gaussian widths and compared the frozen relaxation slope directly to Gladilin and Wouters, Eqs. (6)–(8).

[Revised result](proof.md) · [Verification](output.txt) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/f172362328740b8a3d51b951a1eb41ecc3d45d1b/problems/PC-004702-solution)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
