# Sharp local stability for the complex orthogonality inequality

Let $m=N-1\ge2$. Work on rays in $\mathbb C^{m+1}$ with Haar probability $\mu$. Write a point of the affine chart as $[1:r u]$, $u\in S^{2m-1}$, $r\ge0$. A cap $C_c$ means $r<e^c$. The complementary radii $e^c,e^{-c}$ saturate the cross-orthogonality constraint.

**Theorem.** Fix any finite $c_0$. Let $A,B$ be open radial bodies whose log radii are $C^2$ close to $c_0,-c_0$ in a common chart, and assume no ray of $A$ is orthogonal to any ray of $B$. After a common unitary change of center and adjustment to a nearby $c$, write them as
\[
 A:\ r<e^{c+h(u)},\qquad B:\ r<e^{-c+k(-u)}.
\]
Use normalized spherical averages, put $D=-\int(h+k)$, and let $P_1$ denote projection onto real linear spherical harmonics. Choose $P_1 h=0$ and $\int h=\int k$. With $p=e^{2c}/(1+e^{2c})$, we have
\[
 1-\mu(A)^{1/m}-\mu(B)^{1/m}
 \ \ge\ 2p(1-p)\big(\tfrac12-o(1)\big) D.
 \tag{1}
\]
The error tends uniformly to zero as the initial neighborhood shrinks. The coefficient $1/2$ is sharp for pairs. The right side controls the sum of squared distances in measure to the two normalized caps, with a positive constant depending on $m,c_0$. In particular a single orthogonality-free $C^2$ perturbation of the half cap has measure at most $2^{-m}$, strictly less unless it is a rotated cap. The hypotheses allow arbitrary angular dependence including changes in the complex phase of $u$.

This is a local stability theorem. A proposed global two-set bound is described in [the December 2026 deposit](https://zenodo.org/records/25132741). I do not assume or assess that argument. The local coefficient here concerns the deficit divided by a specified radial slack.

## Normalization

For small center displacements $z\in\mathbb C^m$ take a unitary whose infinitesimal generator has lower left block $z$ and upper right block $-z^*$. The two boundaries remain radial graphs by transversality and compactness. For a cap with parameter $c_0$ the level condition for a displaced center is, to first order,
\[
 1+2r\,\mathrm{Re}(z^*u)=(1+r^2)/(1+e^{2c_0}).
\]
Thus the derivative of the boundary log radius is $(e^{c_0}+e^{-c_0})\mathrm{Re}(z^*u)$, up to reversing the sign for a passive coordinate change. It maps the center parameters isomorphically onto the first harmonics. The implicit function theorem gives the small center displacement killing the first harmonics of the first graph. More explicitly, the projection depends continuously differentiably on $z$ and the input graph by solving the transverse scalar equation along each ray and integrating. The new graphs are still small in $C^2$ by the chain rule. Half the difference of their mean log radii then gives $c$. Put $\eta=\|h\|_{C^2}+\|k\|_{C^2}$.

## Turning avoidance into horizontal energy

Use the Hermitian inner product on the direction sphere. Orthogonality of $[1:r u]$ and $[1:-s v]$ requires $rs\langle u,v\rangle=1$. Consequently the exact constraint for these open bodies is
\[
 h(u)+k(v)\le -\log\langle u,v\rangle
 \quad\text{whenever }\langle u,v\rangle\text{ is positive real}.
 \tag{2}
\]
In particular $d(u)=-h(u)-k(u)\ge0$. Write $\nabla_H$ for the projection of the spherical gradient to the complex perpendicular space of $u$. For a unit horizontal tangent $w$, $v=u\cos t+w\sin t$ is admissible in (2) for small $t$. Take $w$ in the direction of $\nabla_H k(u)$ and $t=|\nabla_H k(u)|$, with the zero case immediate. The Taylor remainder of $k$ is bounded by $\eta t^2/2$ and $-\log\cos t=t^2/2+O(t^4)$. Interchanging $h,k$ gives both pointwise bounds
\[
 d\ge(1/2-O(\eta))|\nabla_H k|^2,\qquad
 d\ge(1/2-O(\eta))|\nabla_H h|^2.
\]
Hence for $E(f)=\int|\nabla_H f|^2$,
\[
 D\ge(1/4-O(\eta))(E(h)+E(k)).
 \tag{3}
\]

For completeness on the degree-$l$ spherical harmonics, the usual energy eigenvalue is $l(l+2m-2)$ by separation of the Euclidean Laplacian on homogeneous harmonic polynomials. The Hopf vector field differentiates the circle action $u\mapsto e^{it}u$, whose frequencies on these polynomials have modulus at most $l$ by writing monomials in $u,\bar u$. Subtracting this vertical energy leaves at least $(2m-2)l$. The degree spaces are orthogonal also for these energies since the circle action preserves them. Harmonics span by the decomposition of polynomials on the sphere. Thus
\[
 E(f)\ge4(m-1)\left(\mathrm{Var}(f)-\|P_1 f\|_2^2\right).
\]
Here $P_1k=-P_1d$, with squared norm at most $\int d^2\le\eta D$. By (3), with $S=\mathrm{Var}(h)+\mathrm{Var}(k)$,
\[
 S\le (1+O_m(\eta))D/(m-1),\qquad
 |\mathrm{Var}(h)-\mathrm{Var}(k)|\le\eta D.
 \tag{4}
\]
The second estimate follows by integrating $(h-k)(h+k)$ and using equal means.

## Volume and equality

A Haar vector's first squared coordinate has the beta law $(1,m)$, e.g. by normalizing independent complex Gaussian coordinates. Thus with $P(s)=e^{2s}/(1+e^{2s})$ we have $\mu(A)=\int P(c+h)^m$, and similarly for $B$. Taylor expansion first under the integral and then of the $m$th root gives
\[
 \mu(A)^{1/m}=p+2p(1-p)\left[\int h+
 (m-(m+1)p)\mathrm{Var}(h)+O_{m,c_0}(\eta D)\right].
\]
Indeed $\int h=-D/2$, $D^2\le\eta D$, and the third absolute moment is bounded by $\eta\int h^2=O_m(\eta D)$ by (4). For $B$ replace $p$ by $1-p$ and $h$ by $k$. The two variance coefficients sum to $m-1$. By (4) their combined contribution is $(m-1)S/2+O_m(\eta D)\le D/2+O_m(\eta D)$. This proves (1).

The measure of the symmetric difference from $C_c$ is at most a fixed multiple of $\int |h|$ by the radial measure formula, and likewise for $B$. Their squared sum is therefore $O_{m,c_0}(D)$. If $D=0$, (4) and the zero means force $h=k=0$. For $A=B$ the normalization gives $c=0$ and $k(u)=h(-u)$, proving the stated single-set conclusion.

## Sharpness and an improvement for one body

Take $Y(u)=\mathrm{Re}(u_1^2)$, a degree-two harmonic with Hopf frequencies $\pm2$, so $E(Y)=4(m-1)\int Y^2$. Set $h_0=tY$ and
\[
 k_0(v)=\inf_{u:\,\langle u,v\rangle>0\ {\rm real}}
 \{-\log\langle u,v\rangle-tY(u)\}.
\]
These graphs satisfy (2). The minimum is uniformly near $v$ as $t\to0$ because the unperturbed cost is positive away from it and diverges at zero overlap. In horizontal normal coordinates $u=v\cos|z|+z\,\sin|z|/|z|$ the cost has identity Hessian at zero. The unique minimizer is smooth by the implicit function theorem in local frames and is $z=t\nabla_HY(v)+O(t^2)$. Consequently
\[
 k_0(v)=-tY(v)-t^2|\nabla_HY(v)|^2/2+O(t^3)
\]
uniformly, with smooth convergence in $C^2$. No center adjustment is needed. Shifting the opposite constants to equalize the means preserves $D$ and variances. Thus $D=t^2 E(Y)/2+O(t^3)$ and $S=2t^2\int Y^2+O(t^3)$. Substitution in the volume expansion gives ratio $1/2+o(1)$ in (1).

For a single body there is a stronger bound. Its even part $[h(u)+h(-u)]/2=-d(u)/2$ has squared norm at most $\eta D/4$. The remaining harmonics have odd degree at least three by normalization. In (4) one can therefore replace $4(m-1)$ in the energy argument by $6(m-1)$ with the same order of error, giving $S\le(2+O_m(\eta))D/[3(m-1)]$. Hence
\[
 1-2\mu(A)^{1/m}\ge \tfrac12(2/3-O_m(\eta))D .
\]
This coefficient inside the parentheses is also sharp. Use $Y=\mathrm{Re}(u_1^3)$ and
\[
 h(u)=tY(u)-\tfrac14 t^2|\nabla_HY(u)|^2-C|t|^3,\qquad k(v)=h(-v).
\]
There is no linear harmonic, since the correction is even. For every admissible pair at angle $\theta=\arccos\langle u,v\rangle$, expand along the same horizontal great circle. For small $\theta$,
\[
 h(u)+k(v)+\log\cos\theta
 \le |t|a\theta-\theta^2/2-t^2a^2/2
 +O(|t|\theta^2+t^2\theta)-2C|t|^3,\qquad a=|\nabla_HY(u)|.
\]
For $\theta\le K|t|$ the square is nonpositive and a fixed large $C$ absorbs the remainders. For larger angles use the global bound $|t|\|\nabla Y\|_\infty\theta-\theta^2/2$ and choose $K>2\|\nabla Y\|_\infty$ first. Thus (2) holds. Here $E(Y)=6(m-1)\int Y^2$, $D=t^2 E(Y)/2+O(|t|^3)$, and the expansion gives the asserted sharpness. No measurable-set compactness or reduction to smooth perturbations has been assumed.
