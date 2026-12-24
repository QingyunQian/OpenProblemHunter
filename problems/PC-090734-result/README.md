# PC-90734 · A uniform positive lower bound for the Coulomb charge gap at filling one

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The skyrmion charge gap of the ν = 1 quantum Hall ferromagnet: does the Coulomb gap at zero Zeeman energy equal √(π/8) e²/εℓ, half the exchange gap?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90734)

**Partial result**. The open lower-bound problem stated at the end of the proposal. The result holds in the entire charged Hilbert space at zero Zeeman energy, with no restriction to trial textures, Slater determinants or bounded numbers of spin flips.

I obtain $`\liminf_{2Q\to\infty}\Delta_c(Q)\ge 1/\sqrt{10e}>0.191`$. The proof transfers the integer occupation defect of a coherent orbital into low angular momenta by estimating the off-diagonal occupation block in a rotated frame. This establishes strict positivity but leaves the proposed sharp value $`\sqrt{\pi/8}`$ open.

The lower bound concerns the charge gap, not a gap above the ferromagnetic ground multiplet at fixed filling. The constant is not optimized.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
