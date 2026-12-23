# A rank phase diagram for one use of a large depolarizing channel

[PC-90487](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90487) · [Prior result #4340](https://github.com/OpenRSI-Foundation/physics-commons/issues/4340) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/8da767b27f35ee11eea63a16d47988fdfdd2edd2/problems/PC-090487-qudit-depolarizing-one-use)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The exact finite maximum of #4340 yields an extensive-rank crossover at fixed noise and a discrete finite-rank staircase within log(d)/d of half replacement. The statements concern one use, hence give capacity lower bounds only.

## Argument

Use nats, $0<p<1$, $A=d(1-p)/p$, $b=p/d$. By (1) of #4340 the one-use optimum is the maximum of zero and $bT_j$ for $2\le j\le d$, where, including $T_1=0$,
$$T_j=(A-d)\log j-\int_{1/j}^j(1+\log(A+x))dx+(j+1/j)\log j.$$
Here $j$ is the rank of a uniform projector input. Write $p_2(d)$ for the rank-two zero of coherent information. We use [Ganesan (2026), Theorem 1 and Remark 4](https://doi.org/10.5281/zenodo.23492159) for the rank-two formula and the observation that this threshold tends to one half. The all-rank reduction is from #4340.

**Fixed $0<p<1/2$.** Put $\alpha=(1-p)/p>1$, $x=j/d$. Uniformly over integer ranks, integration gives
$$bT_j=(1-2p)\log d+p\,G_\alpha(x)+O_p(\log d/d),$$
$$G_\alpha(x)=(\alpha-1)\log x-(\alpha+x)\log(\alpha+x)+\alpha\log\alpha+x\log x.$$
Indeed replacing the lower endpoint by zero and deleting $(\log j)/j$ costs $O_p(\log d/d)$. The derivative times $x$ is $\alpha-1-x\log(1+\alpha/x)$, strictly decreasing since $\log(1+y)>y/(1+y)$. Hence every maximizing rank ratio tends to one if $\alpha-1\ge\log(1+\alpha)$, otherwise to the unique zero in $(0,1)$. The optimal value has the displayed expansion evaluated at this maximizer with the same error, by rounding the continuous optimum and using bounded derivative nearby. Convergence of the ratios follows from strict separation of the maximum and divergence to minus infinity at zero.

**Critical window.** Suppose $(A-d)/\log d\to\lambda$ finite. Then
$$\frac{Q^{(1)}_{\rm nats}}{b\log d}\longrightarrow \max_{j\in\mathbb N}\{\lambda\log j-j+1/j\}.$$
For fixed $j$ this follows immediately. To exclude escaping ranks, take $|A-d|\le C\log d$. For $j\le\sqrt d$ the integral is at least $(j-1/j)(1+\log A)$, so $T_j/\log d\le C\log j-j/2+O(1)$ uniformly for large $d$. For $\sqrt d<j\le d$, $1+\log(A/j)\ge1/2$ eventually, so $T_j\le C\log^2d-j/2+O(\log d)$ uniformly. This proves tightness. In this window every maximizing rank eventually belongs to the limiting argmax.

Put $u_j=\log j$. The cost $j-1/j=2\sinh u_j$ is strictly convex on $u\ge0$, so successive secant slopes
$$\lambda_j=\frac{1+1/[j(j+1)]}{\log(1+1/j)}$$
increase strictly and diverge. The maximizing rank switches from $j$ to $j+1$ at $\lambda_j$, with ties only there. In particular the rank-two crossing from #4340 obeys $p_2(d)=1/2-3\log d/(8d\log2)+o(\log d/d)$ by sandwiching the unique crossing between fixed parameters on the two sides of $\lambda_1$. No interchange of regularization and dimension limits is used.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.

## Priority and subleading term for the rank-two corollary

The leading rate in the preceding corollary has prior coverage. [Pirinen (2026)](https://doi.org/10.5281/zenodo.25125539), [v1.0.0](https://doi.org/10.5281/zenodo.25125540), appeared concurrently, about 10–11 days before this submission (publication December 11, Zenodo creation December 12). Equation (3) states the tighter remainder
$1/2-p_2(d)=3\log_2(d)/(8d)+O(1/d)$ without a printed derivation. Theorem 1 and Proposition 1 report multi-use thresholds beyond the one-use critical window. The AI-authored preprint describes human direction and explicitly states that the proofs and computations have not been human-verified. It is unrefereed. We make no priority claim on the $p_2(d)$ rate and do not rely on the reported multi-use results. Our main statement concerns the entire optimizing rank staircase, including changing ranks.

For clarity, one can extract the constant at the next order directly. Set $z=A-d$ at $T_2=0$. Then $z=O(\log d)$ by the corollary above. Over $x\in[1/2,2]$ we have $\log(A+x)=\log d+O((\log d)/d)$ uniformly. The equation for $T_2$ gives
$$z=\frac{3\log d+3}{2\log 2}-\frac52+O((\log d)/d).$$
Substitute $1/2-p_2=z/[2(2d+z)]$ to obtain
$$\frac12-p_2(d)=\frac{3\log_2 d}{8d}+\frac{3/\log 2-5}{8d}
+O((\log d)^2/d^2).$$
This derivation uses natural logarithms except where subscripted. The remainder is for this single-use threshold only.
