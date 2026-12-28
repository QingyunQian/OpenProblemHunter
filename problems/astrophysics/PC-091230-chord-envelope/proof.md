# Two necessary asymmetries for a large lightcurve

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Here is an exclusion test for the asteroid problem. It works with polyhedral as well as smooth boundaries. It quantifies how far the *midpoints of the chords in a brightest view* must depart from an affine plane. It leaves the unrestricted conjecture open.

Write $D$ for the shadow in a fixed direction, $h$ for the fiber length and $m$ for its midpoint coordinate. With $H=\max h$, set $z=h/H$ and $b=E_D z$, with $E_D$ uniform on $D$. The distribution $\nu$ of projected matter has density $z/b$ relative to this uniform distribution. Let
$$
 s^2=\inf_{l\ {\rm affine}}\int (m-l)^2\,d\nu,\qquad
 \sigma^2=s^2+\frac{H^2 E_D z^3}{12b}.
$$
The last quantity is the least mean squared residual for predicting the line coordinate of a uniform mass point by an affine function of its projection. In any equatorial direction the coordinate has zero covariance with the projection and the same variance by the moment hypothesis. Thus $\sigma$ is common to all those directions. The normalized area $Q=\sqrt{12}\sigma |D|/|K|$ satisfies
$$
 Q^2=\frac{E_D z^3}{b^3}+\frac{12s^2}{H^2b^2},\qquad
 Q^2(1-s^2/\sigma^2)=\frac{E_D z^3}{b^3}.
$$
In particular $Q\ge1$ and $R\le Q$ for a brightest view.

## Two distribution bounds

The length is concave. Write $F(t)=\Pr_D(z\ge t)$ for $0<t<1$. By convexity of the superlevel sets under Minkowski interpolation and planar Brunn–Minkowski, $\sqrt F$ is concave, with left endpoint value 1. Thus $F\ge(1-t)^2$, so $b\ge1/3$. Compare $F$ to $(1-t/(3b))_+^2$, continuing $F$ by zero above 1. Both integrals are $b$. The difference of the square roots is concave up to 1 and starts at zero. The difference can therefore change sign only from positive to negative. Weighting by the increasing function $3t^2$ gives the special Berwald bound
$$
 E_D z^3\le (3b)^3/10 .
$$
Also $F/(1-t)^2$ is nondecreasing by concavity and the nonnegative right endpoint. The derivative $g'(t)=1-4t+3t^2$ of $g(t)=t(1-t)^2$ crosses $3/10$ only once on this interval, from above. Since $\int_0^1(g'-3/10)(1-t)^2dt=0$, weighting by the nondecreasing ratio and integrating yields
$$
 E_D z(1-z)^2\le 3b/10 .
$$
These comparisons allow a plateau of maximal chords. They imply that a violation requires $s^2/\sigma^2>1-27/(10B^2)>0.264$.

## Curvature test

For every segment in the shadow write $J_f=f((1-c)x+cy)-(1-c)f(x)-cf(y)$, $0<c<1$. Let $\delta$ be the least nonnegative constant for which $2|J_m|\le\delta J_h$ on every segment. It is at most one by convexity of the lower endpoint and concavity of the upper endpoint. For smooth profiles it measures the relative imbalance of the two endpoint curvatures along lines.

There is an affine $l$ satisfying $|m-l|\le\delta(H-h)/2$. For $\delta=0$ this is immediate. Otherwise the synthetic fiber body with endpoints $m\pm\delta h/2$ is convex. Its difference body has the vector of the longest vertical chord on the boundary. A supporting normal has positive vertical component since zero is interior. The two parallel support planes touch the ends of that chord and are vertically separated by $\delta H$. Their midplane gives $l$. One may take the closure over the shadow interior, which changes no integrals.

Consequently
$$
 R^2\le Q^2\le 27/10 + \frac{3\delta^2}{b^3} E_D z(1-z)^2
 \le \frac{27}{10}(1+3\delta^2).
$$
Thus $\delta\le\sqrt{(10B^2/27-1)/3}$ suffices for the proposed bound. In particular every brightest view with affine midpoint has $R\le\sqrt{27/10}$. Both tests apply to a single maximizing direction, and neither requires controlling the darkest view beyond its universal lower bound. For $\delta$ near one this estimate loses force.

The verification file additionally checks a weaker coefficient $400/49$ in place of $81/10$ by the inequality $E_D g(z)\le b-7/30$ obtained from $g'\le1$ and $F\ge(1-t)^2$. This gives a separate rational certificate of the sufficient threshold 0.344.
