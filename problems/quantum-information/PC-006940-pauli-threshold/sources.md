# PC-006940 literature and reproduction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- [Goel, Bernal, Cobucci, McCutcheon, Malik and Tavakoli](https://arxiv.org/pdf/2608.02439), Eq. (7) and Appendix D, establish the induced-cube optimization for the computational Schmidt basis and ask about unrestricted Schmidt bases.
- [Jiang Han, issue #7321](https://github.com/OpenRSI-Foundation/physics-commons/issues/7321), [pinned proof](https://github.com/minalinsky0912/pc-6940-schmidt-witness/blob/a36716e7b8cfa34dbc8dfb77d4fb2874d7bb14a9/README.md), proves the same cutoff for $n=2,\ldots,6$. Section 1 of the present proof uses that reduction, giving a direct Cauchy–Schwarz version. The distributional representation, supporting-line test and uniform estimates in Sections 2–4 address the previously excluded $n\ge7$. This does not settle the other intermediate ranks.
- A targeted search for the anticommuting Pauli-string witness and induced-cube Schmidt bounds did not identify another all-$n$ proof in this case. This search is limited.

## Exact check

A remote single-CPU run of `python3 verify.py` with the Python standard library returned `PASS all n = 2..249, 15438 nonreference frequencies`. Use ordinary Python without optimization because the finite proof checks assertions. The coefficients, integer recurrences and rational remainder bounds in Section 3 are an essential part of the proof. The infinite range has a separate analytic estimate.

OpenAI Codex assisted in deriving and drafting the proof, reading earlier results and producing and running the verification. No formal verification or independent human review is claimed.
