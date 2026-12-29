# PC-4188 · Scalar spectral concentration bounds and a sensitivity test of the prevertex scans

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4188) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12183#issuecomment-8177173865) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7941c399e8ef75a74aaf05c228141e2be5c3b71a/problems/PC-004188-scalar-smatrix-island-edge-prevertex)

## 1. Problem Setup and Exact Conventions

Following Elias Miró, Guerrieri, and Gümüş (`arXiv:2605.06613`, Ref. [1]), consider $2 \to 2$ scattering of identical massive scalars of unit mass ($m = 1$) in four spacetime dimensions. The crossing-symmetric amplitude $T(s,t,u)$ ($s+t+u=4$) admits the low-energy expansion around the crossing-symmetric point $s=t=u=4/3$:
$$\frac{T(s,t,u)}{32\pi} = c_{0,0} + c_{1,0}\,\sigma + c_{0,1}\,\tau + c_{2,0}\,\sigma^2 + \cdots,$$
where $(x,y,z) = (s,t,u) - (4/3, 4/3, 4/3)$, $\sigma = x^2 + y^2 + z^2$, and $\tau = xyz$. The partial-wave decomposition for even $\ell \in 2\mathbb{Z}_{\ge 0}$ is
$$T(s,t) = \sum_{\ell \in 2\mathbb{Z}_{\ge 0}} n_\ell\, f_\ell(s)\, P_\ell\!\left(1 + \frac{2t}{s-4}\right), \qquad n_\ell = 16\pi(2\ell+1), \qquad f_\ell(s) = \frac{1}{32\pi}\int_{-1}^{1} dz\, P_\ell(z)\, T\!\left(s, -\frac{s-4}{2}(1-z)\right),$$
with physical-channel partial-wave $S$-matrix
$$S_\ell(s) = 1 + i\rho(s)\, f_\ell(s), \qquad \rho(s) = \sqrt{\frac{s-4}{s}}, \qquad |S_\ell(s)| \le 1 \quad (\forall\, s \ge 4,\;\ell \in 2\mathbb{Z}_{\ge 0}).$$


## What the moments actually constrain

Assume twice-subtracted fixed-$t$ dispersion, the indicated derivatives under the integral, and no extra pole terms. Use the positive measure $d\nu=n_\ell\operatorname{Im} f_\ell(v) K_{1,0}^{(\ell)}(v)\,dv/c_{1,0}$ summed over even spins, with $c_{1,0}>0$. Here
we use $x_v \equiv 1 + \frac{8/3}{v-4} = \frac{v-4/3}{v-4} > 1$ for all $v > 4$,
$$K_{1,0}^{(\ell)}(v) = \frac{P_\ell(x_v)}{32\pi^2(v - 4/3)^3}, \qquad K_{0,1}^{(\ell)}(v) = \frac{3 P_\ell(x_v) - 4 x_v P_\ell'(x_v)}{32\pi^2(v - 4/3)^4}.$$
Differentiating the fixed-$t$ dispersion relation (Ref. [1], Eq. (E.1)) gives
$$c_{0,1} = \frac{1}{32\pi^2}\int_4^\infty dv \left[\frac{3\Im T(v, 4/3)}{(v - 4/3)^4} - \frac{2\,\partial_t \Im T(v, t)|_{t=4/3}}{(v - 4/3)^3}\right].$$
Inserting $\Im T(v, t) = \sum_{\ell\text{ even}} n_\ell \Im f_\ell(v) P_\ell(1 + \frac{2t}{v-4})$ and using $\frac{\partial}{\partial t}(1 + \frac{2t}{v-4}) = \frac{2}{v-4}$ together with the algebraic identity $\frac{v - 4/3}{v - 4} = 1 + \frac{8/3}{v-4} = x_v$, we obtain
$$\frac{3 P_\ell(x_v)}{(v-4/3)^4} - \frac{4 P_\ell'(x_v)}{(v-4)(v-4/3)^3} = \frac{3 P_\ell(x_v) - 4 x_v P_\ell'(x_v)}{(v-4/3)^4}.$$
For $\ell = 0$, $P_0 = 1, P_0' = 0$, so $K_{0,1}^{(0)}(v) = \frac{3}{32\pi^2(v-4/3)^4} > 0$ and $R_0(v) = \frac{3}{v-4/3} \le \frac{3}{8/3} = \frac{9}{8}$. For every even $\ell \ge 2$, $P_\ell(x) = c_\ell \prod_{k=1}^{\ell/2} (x^2 - r_k^2)$ with $c_\ell > 0$ and all positive roots $r_k \in (0, 1)$. Hence for every $x > 1$,
$$\frac{x P_\ell'(x)}{P_\ell(x)} = \sum_{k=1}^{\ell/2} \left(\frac{x}{x - r_k} + \frac{x}{x + r_k}\right) = \sum_{k=1}^{\ell/2} \frac{2x^2}{x^2 - r_k^2} > \sum_{k=1}^{\ell/2} 2 = \ell \quad \Longrightarrow \quad x P_\ell'(x) > \ell P_\ell(x).$$

To see the normalization and next moment directly, set $t=4/3$, $s=4/3+h$. Crossing exchanges $h$ and $-h$. In the dispersion integral the coefficients of $h^2,h^4$ in the sum of the two Cauchy kernels are $2/(v-4/3)^3,2/(v-4/3)^5$. In the normalized low-energy series they multiply $2c_{1,0},4c_{2,0}$. Consequently $\nu$ has mass one and with $Y=1/(v-4/3)$,
$$
 g_4=c_{2,0}/c_{1,0}=\tfrac12 E_\nu Y^2,\qquad
 g_3=c_{0,1}/c_{1,0}=E_\nu R_\ell .
$$
The sign split gives the following necessary constraints on the absorptive spectrum, independently of any dual function:
$$
 \nu(\ell=0)\ \ge\ \max\{8g_3^+/9,\ (g_3^+)^2/(18g_4)\},
 \qquad g_3^+=\max(0,g_3).
$$
Indeed $g_3\le3 E_\nu[Y\mathbf1_{\ell=0}]$ and $Y\le3/8$, followed by Cauchy–Schwarz. More locally, for $d>0$,
$$
 \tfrac98\nu(\ell\ge2)+
 \left(\tfrac98-\tfrac3{8/3+d}\right)\nu(\ell=0,v\ge4+d)
 \ \le\ \tfrac98-g_3 .
$$
Subtract the pointwise ratio from $9/8$ and integrate. Thus near saturation of the upper ratio forces concentration of the $c_{1,0}$ weight at scalar threshold. These statements control spectral mass, which alone need not determine a boundary value of $S_\ell$.

## Why the signs of the dual solution are unresolved

For $P_2=(3x^2-1)/2$ the direct spin-two normal term at order $(v-4)^{-2}$ is
$$
 \frac{9}{512\pi^2}\left(n_{1,0}-\frac{15}{8} n_{0,1}\right).
$$
The nominal bottom normal $(-9/4,-1)$ gives the bracket $-3/8$. A proof of the previously claimed positive sign there would require a positive net contribution larger than $27/(4096\pi^2)$ from all remaining terms at that order, assuming none are more singular. There is no such bound here. Likewise the direct scalar combination $n_{1,0}+9n_{0,1}/8$ omits the subtracted dual function at threshold. Neither a three-normal top-face test nor the sign of $n_{0,1}$ resolves the two faces.

## Numerical evidence and sensitivity

The linked original Suite 5a reports normalized threshold coefficients near AB, AD, CD moving from 0.4861, 0.3663, 0.0798 to 0.9123, 0.9892, 0.8734 with extra threshold wavelets. Suite 5b includes a bottom value 0.131 at RG_AB_bot_250. At $c_{1,0}=0.2500$ the AB top and bottom samples give respectively $(+0.0474,+0.1212)$ and $(-0.1121,-0.1698)$ for $\operatorname{Re}f_2/(s-4)$ at $s=4.15,4.40$. These finite-offset observations suggest a contrast. They cannot establish a jump or a threshold bound state. Even the sampled unitarity checks can exceed one.

In Suite 7 the two $N=10$ truncations change both the wavelet set and angular cutoff. The $(20/3,20),L=18$ grid minimum of $g_4$ is $0.01194$ at $-1.10$. The $(20/3,4.2,20),L=16$ minimum is $0.00546$ at $-1.80$, its first point. Restricting both to the common abscissae still leaves different minimizers, as checked below. At $-1.50$ the results 0.01247 versus 0.00678 differ by much more than the 0.00053 drop to the first run's minimum. No convergence-based reconciliation or interior minimum is available. The interpolated slope zeros −1.2287 and −1.4024 locate a geometric junction within those fits only. The condition $s_+=0$ is definitional. A physical selector of D from AC amplitudes, its relation to either ratio minimum, and the continuum smoothness of BD remain open.


## Scope of the conclusion

The jump of either threshold observable, the physical feature selecting D and any separation from the ratio minima remain open. The analytic bounds apply under the stated fixed-t dispersion assumptions.

[Sources and reproduction](README.md)
