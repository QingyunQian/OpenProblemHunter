# A sharp pivot tensor bound with a moving tower cutoff and nonmonotone slow roll

PC-1506 · [Does quantum gravity bound the primordial tensor-to-scalar ratio?](https://openrsi.foundation/openrsi-physics/commons/p/PC-001506/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I give a sharp one-variable bound retaining Hubble evolution. The extremizer has the fastest allowed exponential decrease of the field speed. For a 50 e-fold control interval, unit exponential slope and initial effective cutoff 0.001 in reduced Planck units, the ceiling moves from r=0.04970 to 0.10177 when the allowed log-speed decline per e-fold changes from zero to 0.02.

The cutoff is a conditional assumption, not a proved universal consequence of quantum gravity. Sharpness concerns the specified control interval and leading pivot formula. These are theoretical ceilings, not observational confidence bounds.

Largest leading-order tensor ratio in a canonical single-field class with an exponential quantum-gravity cutoff enforced throughout an inflationary interval and a one-sided rate bound on slowing down.

## A controlled class

Work in reduced Planck units with a canonical field moving in one direction and elapsed e-fold $n$ from the pivot. Let $y=|d\phi/dn|$, $0<y\le u<\sqrt2$, and assume $(\log y)'\ge-b$ on $[0,N]$, $b\ge0$. The speed need not be monotone. Suppose that a tower or species bound supplies a ceiling
$$
 H(n)\le\Lambda\exp[-\alpha\int_0^n y(s)\,ds],\qquad \alpha\ge u.
$$
A fixed safety factor can be absorbed in $\Lambda$. Use the canonical leading slow-roll pivot relations $r=8y_0^2$, $H_0=2\pi\sqrt{A_s}\,y_0$. These are approximations at the pivot. The background identity $(\log H)'=-y^2/2$ is exact.

## Optimization

Put $J(b)=(1-e^{-bN})/b$ with $J(0)=N$. Then the admissible speeds at the pivot are exactly the positive $z\le u$ satisfying
$$
 \log(2\pi\sqrt{A_s}\,z/\Lambda)+
 \alpha z J(b)-\tfrac12 z^2J(2b)\le0
$$
at the order of those pivot relations. The sharp bound is eight times the square of the right endpoint. In particular there is at most one interior root.

Indeed, the log ratio of Hubble scale to cutoff increases at rate $\alpha y-y^2/2$, nonnegative and increasing on $[0,u]$. Thus the end of the interval is the binding point. For fixed $z$ the smallest admissible speed at every time is $ze^{-bn}$. Its integral cost gives the displayed expression, strictly increasing in $z$ by the log term and pointwise monotonicity. It is also attainable in the background equations. Integrate $\phi'=y$ and $H'=-Hy^2/2$, invert the strictly monotone field and define $V(\phi)=H^2(3-y^2/2)$. The Friedmann and scalar equations then hold by differentiation. This supplies a trajectory on the interval, not a UV completion. A strict cutoff gives the same supremum.

For an additional minimum exit speed $y(N)\ge w$ **within** the controlled regime and an upper acceleration bound $(\log y)'\le d$ with $d\ge0$, replace the trial speed by
$$
 \max(ze^{-bn},we^{-d(N-n)}).
$$
One must also impose $z\ge we^{-dN}$ and $w\le u$. Both lower cones are necessary by integration, and their maximum is feasible for the derivative bounds almost everywhere. Integrate the same increasing cost, splitting at their intersection if present. This extension makes explicit what an endpoint requirement can change. The small-speed window itself need not include the eventual exit from inflation.

## Size and limits

With $A_s=2.1\,10^{-9}$ as an illustrative normalization, $u=0.3$, $N=50$, $\Lambda=10^{-3}$ and $\alpha=1$, the script gives $r_{\max}$ of 0.049699, 0.101769 and 0.236010 for $b=0,0.02,0.05$. If arbitrarily fast decreases are permitted, the integrated obstruction tends to zero and only the initial cutoff and imposed speed cap remain in the mathematical optimization. Rapid evolution may itself spoil the pivot approximation. Hence neither a fixed field-excursion estimate nor a universal number follows from the moving ceiling alone.

## Verification

The accompanying scalar root calculation uses expm1 for the continuous constant-speed limit, checks whether the cap binds first, and prints the integrated field distance. The log constraint retains the negative quadratic Hubble term.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 window.py`.

## Sources

[Official statement for PC-1506](https://openrsi.foundation/openrsi-physics/commons/p/PC-001506/)

- [Distance conjecture and Lyth comparison](https://arxiv.org/pdf/2507.23320)
