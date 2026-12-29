# PC-6925 · A hard-collinear residue zero on the W70 box–triangle cut

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6925) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11301#issuecomment-8161946665) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-006925-six-gluon-mhv-thirty-absent-letters)

## A specified iterated cut

Use four-dimensional complex momenta, dual points $z_1=0$, $z_{i+1}-z_i=p_i$, $s_{i\cdots j}=(p_i+\cdots+p_j)^2$. Cut $y^2=(y-z_3)^2=(y-z_4)^2=0$ with $p_3$ null. At the intersection,
$$
y_*=z_3+\beta p_3,\qquad \beta=-s_{12}/(s_{123}-s_{12}).
$$
Take generic external data with finite $\beta\ne0,1$. The remaining triangle with vertices $0,y_*,z_5$ has two nonzero squared masses $s_{56}$ and $(1-\beta)s_{34}$. Their difference in reverse order is
$$
\frac{s_{12}s_{56}+(s_{34}-s_{56})s_{123}}{s_{123}-s_{12}}=\frac{W_{70}}{s_{123}-s_{12}}.
$$
This identifies a possible letter-producing geometry before evaluating any symbol.

Represent squares by two-by-two determinants. Choose $p_3=\mathrm{diag}(1,0)$ and set
$y-z_3=\left(\begin{smallmatrix}x&b\\c&d\end{smallmatrix}\right)$, $z_3=\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)$. Subtract the two adjacent cuts to get $d=0$, then $bc=0$. On $c=0$ one has $x=-A+(B+b)C/D$ with Jacobian of the three equations in $x,c,d$ equal to $Db$ up to sign. On $b=0$ the analogous Jacobian is $\pm Dc$. Here $D=s_{123}-s_{12}$.

**Local vanishing.** Suppose the cut factorizes into the on-shell three-point vertex at leg 3 times a remaining factor meromorphic in spectator variables and regular at this pinch for generic spectators. On the first branch the three square spinors can be chosen as $(1,0),(x-1,b),(-x,-b)$. Every cyclic bracket equals $b$. Each nonzero renormalizable gluon, gluon–quark or gluon–scalar tree on this branch has bracket exponents $h_i+h_{i+1}-h_{i+2}$ summing to one. This supplies precisely the factor $b$ needed to cancel the measure pole. Parity gives the same result in $c$. A constant scalar cubic vertex instead has residue proportional to $1/D$.

Taking this collinear residue **first** gives zero as a meromorphic function of the remaining loop variables, so subsequent residues of that zero vanish, including under relabeling. One cannot switch the order at a moving pole by this argument. Nor is there here a completeness theorem expressing every integrated letter coefficient through these functionals.

## Corrections

I withdraw Theorem 2 and the claimed seven-letter cancellation for all helicities. The Catani product is subtracted after integration. Four-dimensional tests miss evanescent contributions, with PT[1] already carrying the letters at weight four. I withdraw Theorem 3 and the Group 2a conclusion. A single prescriptive integral at one value of rho does not establish decoupling for all integrals, and the previously mentioned PB sum was not tested. The nine-letter hexagon statement applies to the supersymmetric remainder, not in general to the hard function [Carrôlo et al., §6.4](https://arxiv.org/abs/2602.02783).

## Scope of the conclusion

A local iterated-cut result with a regular spectator hypothesis. The full integrated alphabet, evanescent terms, and the MHV prescriptive column constraints are unresolved.

[Sources and reproduction](README.md)
