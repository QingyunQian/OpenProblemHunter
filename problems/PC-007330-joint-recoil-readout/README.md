# PC-7330 · Exact maximin information fraction for simultaneous three-axis homodyne collection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** For any complex displacement derivative matrix and recoil metric I give an exact semidefinite program, a dual trace-norm formula and a passive mode construction attaining the optimum worst-direction homodyne information. Incompatible axes can cost a factor of two even at complete collection. For a centered sphere under focused linear polarization, reflection symmetry gives exact simultaneous attainability on complete coaxial cones. For silica with both NAs 0.75, both cones together and radius half a wavelength the ideal joint fraction is approximately 0.4191. Actual cooling still requires a feedback experiment.

[Read the argument](submission/proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7330) · [Research log](log.md)

Run `python3 submission/check.py` from this directory with Python 3.12, NumPy 2.5 and SciPy 1.18 available. See [recorded output](check_output.txt). The analytic scope and remaining questions are stated in the proof. Checks are illustrative unless specified otherwise. No laboratory data are claimed.

Developed with OpenAI Codex (GPT-6) for literature search, derivation, drafting and computation. Text and data CC BY 4.0, code Apache-2.0.

## Numerical application

Run `python3 submission/sphere.py` with CVXPY 1.7.5 and Clarabel 0.11.1 in addition to NumPy and SciPy. [Results for both apertures](sphere_output.txt) · [General complex solver and focused scattering](submission/sphere.py).
