# PC-10430 · A coherent hydrogen atom approaching a planar carbon center

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010430/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Two mirror-breaking preparations give measurable numerical impulses in the model, including a case with zero initial transverse force. Resolving the electron momentum separates the impulse of the proton from that of neutral hydrogen. The calculated signed shift of carbon relative to its three ligands stays below 0.003 percent of the oscillator ground-state width over 480 to 160 bohr.

For the molecular inputs rerun [molecule.py](molecule.py) and [response.py](response.py), in that order. Their saved tabulations are [molecule.txt](molecule.txt) and [response.txt](response.txt). These steps use Python 3.12, PySCF 2.11.0, h5py 3.14.0, NumPy 2.2.6 and SciPy 1.15.3. Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to 1. The initial planar optimization can be repeated with `python3 -B -c "from molecule import solve; solve('6-31g*',eps=.008)"`. The two no-argument scripts evaluate the stated reference geometry, so the cc-pVDZ calculation is a basis comparison there. Small electronic-response differences are expected between environments. The atomic calculation embeds the rounded molecular inputs and runs independently.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy, one CPU thread. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Takatsuka, Fig. 14 and accompanying discussion](https://www.mdpi.com/1099-4300/25/1/63) describes the coplanar collision proposal. [Tao et al., §II](https://arxiv.org/html/2311.16995v2) treat the connection and complete-basis limit. The [NIST molecular entry](https://webbook.nist.gov/cgi/inchi?ID=C353491&Mask=800) identifies the neutral parent and its mirror-plane symmetry. The ionic geometry and force constants here are computed. [NIST hydrogen levels](https://physics.nist.gov/PhysRefData/Handbook/Tables/hydrogentable5.htm) and [hydrogen lines](https://physics.nist.gov/PhysRefData/Handbook/Tables/hydrogentable3.htm) supply the splitting and radiative-rate checks.

Text and data CC BY 4.0. Code Apache-2.0.
