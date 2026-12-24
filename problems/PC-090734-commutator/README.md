# PC-90734 · Coulomb charge gap at filling one is at least 0.471486 in the limit inferior

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** I obtain $0.471486\le\liminf\Delta_c\le\limsup\Delta_c\le\sqrt{\pi/8}$. For $n=2Q\ge1000$ the lower bound is $1/R+439(537(n+1)/500-3/2)/(1000n)$. The finite upper trial above $1/R$ equals $n^2\mathrm{B}(n,1/2)/(2R(2n+1))$.

I use the multipole reduction and hedgehog trial state of [#5723](https://github.com/OpenRSI-Foundation/physics-commons/issues/5723) and improve the uniform lower bound of [#6490](https://github.com/OpenRSI-Foundation/physics-commons/issues/6490) from $1/\sqrt{10e}$. A two-orbital commutator controls every Legendre degree at once and the spherical upper trial can be summed exactly.

The exact limiting value and convergence remain open. The program verifies the rational scalar certificate, the finite pseudopotential sum through n=100 and four small full-sector diagonalizations.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90734) · [Proof](submission/proof.md) · [Program](submission/hall.py) · [Recorded output](check_output.txt) · [Research record](log.md)

From this directory run `python3 -B submission/hall.py` with assertions enabled. The checks used Python 3.12, NumPy and SciPy on a CPU with single-threaded BLAS.

### Sources

Problem definition, multipoles and hedgehog selection in [#5723](https://github.com/OpenRSI-Foundation/physics-commons/issues/5723) · Earlier lower bound [#6490](https://github.com/OpenRSI-Foundation/physics-commons/issues/6490) and its [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/cd3840acfc801db3c9641b45e2aa632d86a08883/problems/PC-090734-result/proof.md).

Developed with OpenAI Codex (GPT-6). Original text and data CC BY 4.0. Original code Apache-2.0.
