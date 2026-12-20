# The size and rate of the infrared instability

Qingyun Qian and Huai-Ming Yu

This supplement to [PC-6219, original proof](https://github.com/QingyunQian/OpenProblemHunter/blob/7431e02332b47e0965d164128dbbfa98a4673600/problems/PC-006219-matched-quantum-drag/proof.md) gives a direct boundary calculation and a new double-scaling check. All results below are for the **parallel, purely growing TM branch** of the fully retarded, spatially local Drude model. The maximum is within the branch described here. No exclusion of other instabilities is needed or implied. Speeds refer to the symmetric frame, with one body moving at $+u$ and the other at $-u$.

## Statement

At fixed positive gap a, conductivity $\sigma$ and Drude relaxation, define

$$C=\epsilon_0\sqrt{\mu_0/\sigma},\qquad q_0=C^2u^3/a^2,\qquad x=q/q_0,\qquad \omega=i q u y.$$

As $u\to0^+$ the branch ends at $q_c/q_0\to2$. Its peak growth rate obeys

$$\frac{\max\operatorname{Im}\omega}{q_0u}\longrightarrow \frac3{16},\qquad
\frac{q_{\rm peak}}{q_0}\longrightarrow\frac{108}{24^{3/2}}.$$

In particular a periodic longitudinal extent L admits a nonzero parallel mode on this branch when $2\pi/L<q_c$. With a fixed margin the critical size is asymptotic to $\pi a^2/(C^2u^3)$. The growth time at the continuum peak scales as $u^{-4}$. A low-speed experiment or computation of bounded duration and lateral size can miss both effects. A finite box does not generally sample the exact peak.

## Direct field matching

Use the original conventions and an $e^{iqx-i\omega t}$ dependence. Let $\kappa^2=q^2-\omega^2/c^2$, $\Omega_\pm=\gamma_u(\omega\mp u q)$, $q_\pm=\gamma_u(q\mp u\omega/c^2)$ and
$$m_\pm=\sqrt{q_\pm^2-\epsilon(\Omega_\pm)\Omega_\pm^2/c^2},\qquad Z_\pm=m_\pm/(\kappa\epsilon(\Omega_\pm)),$$
with positive real part for the decay constants. In the vacuum use the state $(E_x,h)$ where $h=\kappa H_y/(i\omega\epsilon_0)$. Under a boost along x the vacuum tangential $E_x$ is unchanged and $H'_y=(\Omega/\omega)H_y$ by $D_z=-q H_y/\omega$ and the field transformation. Thus h can be used on the vacuum side in either rest frame. Maxwell's equation $\partial_z H_y=i\omega\epsilon_0\epsilon E_x$ applied in each metal rest frame gives $E_x=Z_+h$ at the lower surface and $E_x=-Z_-h$ at the upper surface by continuity in that frame. Values at zero lab frequency are limits.

In vacuum the state has transfer matrix with diagonal $\cosh(\kappa a)$ and both off-diagonals $\sinh(\kappa a)$. Start from $(Z_+,1)$, transfer to the top, and require $E_x+Z_-h=0$. Since $Z_-=\overline{Z_+}$ on the chosen axis, the residual is real,

$$F=(1+|Z_+|^2)\sinh(\kappa a)+2\operatorname{Re}(Z_+)\cosh(\kappa a).$$

This calculation uses neither the moving reflection series nor subtraction of nearly equal reflected intensities.

## Low-speed limit and maximization

Write $b=\sqrt x$ and $w=y+i$. Uniformly for $0<b\le\sqrt3$ and $0\le y\le1$, $\Omega_+=i\gamma_u q u w$ and the Drude expansion gives

$$m_+^2=\mu_0\sigma q u w[1+O(u^2)],\qquad
Z_+=a q_0 b\,[w^{3/2}+O(u^2)].$$

Indeed $q^2/(qu)=O(u^2)$, the relative correction from $\gamma_u$ is of that order, and $qu=O(u^4)$. Constants keep the material and units fixed. After extracting the indicated powers, the remaining rational functions and chosen square roots are smooth in b and y up to $b=0$ because w is bounded away from zero and the cut. The errors hold with first derivatives and also locally with higher derivatives. Hence

$$F/(a q_0 b)= b+2 f(y)+O(u^2),\qquad f(y)=\operatorname{Re}(y+i)^{3/2}.$$

Here $2 f(0)=-\sqrt2$, $f(1)>0$, and $f'(y)=(3/2)\operatorname{Re}\sqrt{y+i}>0$. For small u the normalized residual increases in both b and y. There is one positive root in this strip for each $0<b<b_c$, ending at $b_c=\sqrt2+O(u^2)$, and none above that endpoint in the strip. At the lower end $y\to1/\sqrt3$ in the limiting curve. The compact extended curve converges uniformly by the derivative bound. This gives convergence of its maximum, and of the maximizer if unique in the limit.

The limiting growth is $xy=4yf(y)^2$ for $0\le y\le1/\sqrt3$. Write $r=\sqrt{1+y^2}$, $R=\sqrt{(r+y)/2}$. Then $f=R(2y-r)$ and $f+2yf'=R(5y-r)$. The growth vanishes at both endpoints and has its only interior stationary point at $y=1/\sqrt{24}$. Substitution gives $x=108y^3$ and $xy=3/16$.

## Reproduction

Run python3 skin.py with assertions enabled. The columns are u, gap, plasma frequency, damping rate, scaled endpoint, scaled peak wave number and scaled peak growth. The code uses $c=\epsilon_0=\mu_0=1$, the full finite-frequency Drude function and two separately boosted boundaries. It brackets the endpoint and the growing root, scans 159 internal wave numbers and refines the maximum. The [numerical results](skin-output.txt) check three material and gap choices at four speeds. They check implementation and scaling. The monotonicity and maximum statements above come from the analysis.

The first transfer calculation was run on 20 December 2026 at 18:36:39 UTC. This is follow-up validation, after the original issue was posted. It is not counted as a second solution.
