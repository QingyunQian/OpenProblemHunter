# [Challenge] PC-870: Specify normalized identity preservation and the dimension quantifier for work bounds

The [opening paragraph](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000870) permits two different spaces $S,S'$ but identifies Gibbs preservation for trivial Hamiltonians with ordinary unitality. For input and output dimensions $d,d'$ the condition is $\Phi(I_d/d)=I_{d'}/d'$. This forces $\Phi(I_d)=(d/d')I_{d'}$. For example, the replacement channel $X\mapsto\operatorname{Tr}(X)I_3/3$ from two to three dimensions is Gibbs preserving and maps $I_2$ to $2I_3/3$.

Please say “preserving the normalized identity, equivalently unital for equal dimensions”. For the subsequent equal-dimension subquestion, distinguish bounded cost for each fixed channel from a bound uniform over dimensions. These give different answers even in the same exact-information-battery model.

## Evidence

For equal dimensions, trivial Hamiltonians and arbitrary reference inputs, a pure register of dimension equal to the Kraus rank $r\le d^2$ implements an exact Stinespring dilation. Swap the register with a fresh maximally mixed bath register and discard the latter. The battery finishes exactly mixed and decoupled. Thus $W\le k_BT\ln r$ independently of accuracy. See the [Scope of Titov's #440, 10 December 2026](https://github.com/DTitovAI/physics-commons-research/blob/5ae3293ac7614fd4bcaeb653b89032a73473ed19/pc-870/proof.md).

By contrast, set $d_n=3^n$ and take the full diamond error $\epsilon_n=1/(8d_n^4)$. Both #440 and [Han's #457, 10 December 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/457) imply $W_n\ge k_BT\ln(d_n/2)$ on the specified tensor family. This precludes one constant uniform in dimension and accuracy. [Acceptance of #457](https://github.com/OpenRSI-Foundation/physics-commons/issues/457#issuecomment-7586964088).

This is a request to clarify the definitions and quantifiers. The optimal work at finite error for arbitrary channels remains a separate question.

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

OpenAI Codex assisted with source comparison, checks and writing. The activity log is a selected reconstruction. Text and data under CC BY 4.0.
