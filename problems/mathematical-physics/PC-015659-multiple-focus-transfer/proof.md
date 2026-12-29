# Cyclic quantization through several focus points and the exterior obstruction

## 1. What can be quantized from the fiber

Write $P=(P_1,P_2)$, $F$ for its principal symbols and $\Lambda=F^{-1}(c)$. Use the scalar semiclassical calculus with full symbols, self-adjoint strongly commuting realizations for the joint spectrum, and $O(h^\infty)$ spectral accuracy. The negative result below holds already in this setting.

There are two distinct conclusions.

* For the compact component near $\Lambda$, the uniform singular rule is (3)–(4) below. It requires a transfer for **each** pinch and the transport between different pinches. Under uniform spectral localization at this component these conditions characterize the joint spectral pairs in a small fixed window to all orders.
* The question only assumes a compact fiber and discreteness near its value. A rule based just on that fiber, including all of its microlocal data, cannot characterize the full joint spectrum under those hypotheses. Section 5 gives a counterexample. Section 4 gives a precise separation of the fiber rule and an exterior test when localization is unavailable.

Choose two nested relatively compact neighborhoods of $\Lambda$ with the intervening compact shell disjoint from $F^{-1}(c)$. Shrink the energy window about $c$ so that the shell stays disjoint from the characteristic set for every energy there. This is possible by compactness of the shell. All the following constructions concerning the fiber take place inside this shell. Use a smaller closed window in the resulting open energy neighborhood when making uniform statements.

## 2. Transfer data and conditions

Orient the cycle of $m\ge2$ pinches and label them in traversal order. At each pinch use the **local** parameter-dependent quantum focus normal form of Vũ Ngọc for the equations $(P-E)u=0$. It gives, after microlocal conjugation and an elliptic change of the two equations, the pair
$$
 (Q_1-a_j(E,h),Q_2-b_j(E,h)),\qquad
 Q_1=-ih(r\partial_r+1),\quad Q_2=-ih\partial_\theta . \tag{1}
$$
Here $x=(r\cos\theta,r\sin\theta)$, half-densities are in Cartesian coordinates, and the constants have real full expansions for the self-adjoint pair. Use the local theorem including the quantum corrections, rather than substituting the principal normal coordinates into (1). Arrange the traversal to go from the $x$-annulus to the $\xi$-annulus in each chart, interchanging the two by a canonical Fourier change when needed. These annuli are collars on the two ends of the regular cylinder inside the chart at a regular value, and on the two punctured disks at $c$.

Cut each annulus along a ray to choose reference germs at its base point. Use the $x$-side solution
$r^{-1+i a_j/h}\exp(i b_j\theta/h)$ and the $\xi$-side solution
$\rho^{-1-i a_j/h}\exp(i b_j\phi/h)$ in the Fourier representation, $\xi=(\rho\cos\phi,\rho\sin\phi)$. For every intervening regular cylinder let $R_j(E,h)$ be the scalar taking the $\xi$-side coefficient at $j$ to the $x$-side coefficient at $j+1$ along a specified connecting path. Indices are cyclic.

Here is a recipe for computing $R_j$ from the operators. Remove small focus boxes from $\Lambda$. What remains consists of compact truncated cylinders. After small adjustments in their regular collars they persist smoothly at nearby values, by the proper submersion theorem applied to this compact piece with transverse boundary. Continue each chosen path in this family. Cover it by finitely many regular canonical charts flattening the joint equations to $hD_{y_1},hD_{y_2}$ microlocally at $E$. In each use the image of the constant half-density as local generator. On successive overlaps divide the first generator by the next in this one-dimensional solution module. Equivalently apply the inverse of the next normalizing Fourier integral operator to the preceding generator and read off its constant on a smaller connected overlap. Multiply these scalar changes, including both prescribed end germs. This gives $R_j$ to any order by ordinary regular transport, including action, Maslov and subprincipal phases. This use of the regular normal form is the regular microlocal transport of Sections 5–6 of the cited paper. The generators and inverse changes have at most polynomial growth uniformly on the compact paths. No path through a pinch enters this calculation.

For integers $n$ put
$$
 C(a,n;h)=(-i)^{|n|}(2h)^{ia/h}
 \frac{\Gamma((1+|n|+ia/h)/2)}{\Gamma((1+|n|-ia/h)/2)} .
 \tag{2}
$$
Our Fourier kernel is $(2\pi h)^{-1}\exp(-ix\cdot\xi/h)$. With this convention the conditions are
$$
 b_j(E,h)/h=n_j+O(h^\infty),\quad n_j\in\mathbb Z,\quad 1\le j\le m,
 \tag{3}
$$
$$
 \prod_{j=1}^m R_j(E,h)\, C(a_j(E,h),n_j;h)
 =1+O(h^\infty). \tag{4}
$$
One may keep all angular tests, even when they are redundant. This avoids requiring a common preferred normalization of the circle coordinates across different focus charts.

## 3. Why there is exactly one cyclic matching condition

On the $x$ annulus the equations (1) integrate directly. Continuation once around the angle multiplies a generator by $\exp(2\pi i b_j/h)$, giving (3). With (3) imposed replace $b_j/h$ by $n_j$ in the local germs modulo negligible errors. The homogeneous distribution
$$
 r^{-1+ia_j/h} e^{i n_j\theta}
$$
solves the model through the origin. Its Fourier transform is precisely (2) times the displayed $\xi$-generator. This is the homogeneous Fourier calculation of Vũ Ngọc, Proposition 6.11. In polar coordinates the angular integral gives $(-i)^{|n|}J_{|n|}$ with the angular factor restored, and the radial Mellin integral gives the gamma ratio and $2^{ia/h}$. In particular its modulus is one, without a restriction that $a_j/h$ or $n_j$ stay bounded. No large-argument expansion is being used at the transition through zero.

The local uniqueness result (Theorem 6.7 and the local analysis preceding it) means there is no second scalar supported at the pinch that can be attached independently. The full annular continuation on a connecting cylinder imposes no new test once (3) holds on the ends. Indeed its fundamental group is generated by a collar rotation, and the regular solution line is flat. Thus changing a chosen connecting path by winding contributes a trivial factor to all orders. Changing reference germs merely changes the endpoint frames, which cancel in the product.

If $z_j$ is the $x$-side coefficient, the remaining equations are
$$
 z_{j+1}=R_j C(a_j,n_j;h)z_j\pmod{O(h^\infty)}.
$$
Their cyclic determinant is one minus the product in (4). This calculation uses the two ends of each of the $m$ distinct connecting cylinders, also for two pinches with two parallel connections. Separate single-pinch closed-loop conditions would identify the wrong ends.

For sufficiency take $z_1=1$ and propagate. The angular and cyclic conditions give consistent local solutions on a neighborhood of the compact characteristic piece. A microlocal partition of unity glues them modulo $O(h^\infty)$ since the representatives agree on overlaps. Cut off outside the piece in the elliptic shell. The resulting compactly microlocalized joint quasimode has polynomially bounded norm and a polynomial lower bound from the first regular collar. Normalizing therefore preserves all-order errors.

For clarity, the necessity argument for normalized compactly localized joint quasimodes is uniform, including along energy sequences converging to $c$. On the regular compact pieces use the regular generators and their inverses. A nonnegligible coefficient on any regular patch gives one on a collar, by transport. Mass cannot hide solely at a pinch. In (1), if all collar data are negligible, cut off inside the model in a product box in $(x,\xi)$. The commutator errors are negligible since the characteristic portions of the cutoff shell lie in the two regular collars. For the resulting compactly microlocalized $w$ one has $(Q_1-a_j)w=O(h^\infty)$. Commute $Q_1$ with $|x|^2-|hD_x|^2$. The dilation commutator divided by $h/i$ gives up to sign $2(|x|^2+|hD_x|^2)$. Its expectation is negligible. The harmonic oscillator lower bound $2h\|w\|^2$ then forces $w$ negligible. Cutoffs can be taken with compact spatial support and rapidly decaying frequency tails, so these expectations are legitimate.

Consequently on any sequence of normalized quasimodes, after passage to a subsequence some regular coefficient is bounded below by a power of $h$. The finite covering and compactness of the energy window allow using a fixed patch on the subsequence. Carry that bound to an adjacent annulus. The annular monodromy gives (3) at this pinch by division by the coefficient. The local model uniqueness and the unit Fourier factor carry a polynomial lower bound to the other collar, in either direction. Continue around the cycle, obtaining all tests and (4). If any defect were not negligible one could begin with a sequence on which that defect has a polynomial lower bound and obtain a contradiction on the extracted subsequence. This avoids dividing by an arbitrary nonzero formal sequence that might be small on a subsequence.

All the tools used here are local over compact pieces. The regular charts use smooth energy parameters. The focus normal forms apply on fixed small boxes uniformly for nearby energies, and (2) is exact. Thus the conditions describe the whole fixed small window for this part of the spectrum, including regular levels in it.

## 4. The additional test without confinement

Choose a compactly microsupported cutoff $B$ equal to one near the inner characteristic piece, zero outside the shell, with all transitions in the shell. Write
$$
 d_{\rm ext}(E,h)=\inf_{\|u\|=1}
 \left(\|Bu\|^2+\sum_{\ell=1}^2\|(P_\ell-E_\ell)u\|^2\right)^{1/2}
 \tag{5}
$$
on the joint domain. This is an exterior variational test. It uses information away from the fiber. Write $d_{\rm cyc}$ for the maximum of the nearest-integer defects of (3) and the absolute product defect in (4) using those nearest integers. Then, for energy families in the smaller window,
$$
 \operatorname{dist}(E,\operatorname{JointSpec} P)=O(h^\infty)
 \quad\Longleftrightarrow\quad
 \min(d_{\rm cyc},d_{\rm ext})=O(h^\infty).
 \tag{6}
$$

Indeed for joint eigenstates at energies $O(h^\infty)$ from $E$, the commutators with $B$ and $B^2-B$ applied as an operator defect are negligible by elliptic regularity on the shell. More precisely $[P_\ell,B]u$ and $(B^2-B)u$ are negligible. If $\|Bu\|\ge1/2$, normalize $Bu$ and use Section 3. Otherwise normalize $(1-B)u$ and use (5). Conversely, on the subfamily where the cyclic defect is smaller, Section 3 gives normalized quasimodes. On the other subfamily choose near-minimizers in (5) to negligible accuracy. In both cases the spectral theorem bounds the distance to the joint spectrum by the joint residual norm. Discreteness identifies the nearby spectral points as eigenvalues. The same subsequence argument as in Section 3 handles alternating subfamilies.

With a uniform elliptic exterior estimate excluding normalized quasimodes with negligible $Bu$, (5) drops out. For example joint ellipticity at infinity with the usual global parametrix, and compact control of the remainder of the exterior away from the joint characteristic set in this window, give such an estimate. Without this, (5) is an independent exterior problem. There is no general reduction of it to the fiber data.

## 5. Explicit impossibility of a fiber-only rule under the given hypotheses

Use the round sphere with
$$
 J=p_\phi,\qquad H=\tfrac12 |p|^2+z^2,\qquad c=(0,1).
$$
Here $z=\cos\vartheta$ and $J$ generates axial rotations. Away from the poles the critical fiber is $p_\phi=0$, $p_\vartheta=\pm\sqrt2\sin\vartheta$, giving two cylinders, regular because $p_\vartheta\ne0$. Each closes at the two polar equilibria, giving the connected doubly pinched torus. In local Cartesian coordinates $q$ on a polar tangent plane, the quadratic parts are angular momentum and $|p|^2/2-|q|^2$. With $a=\sqrt2$, $u=(p+aq)/\sqrt{2a}$ and $v=(p-aq)/\sqrt{2a}$ they are $u_1v_2-u_2v_1$ and $a\,u\cdot v$ in canonical coordinates. These are focus points.

Take the commuting operators $J_h=-ih\partial_\phi$ and $H_h=-h^2\Delta/2+z^2$ with nonpositive Laplacian. Compare this pair with $(J_h,g_h(H_h))$ where
$$
 g_h(t)=t+(1-\chi(t))(t-1)((1-h^{12}t)^3-1),
$$
and $\chi$ is smooth compactly supported, identically one on a neighborhood of $[0,2]$. This is a polynomial in the elliptic $H_h$ plus terms from smooth compactly supported functional calculus. It is a semiclassical pseudodifferential operator of finite order with the same principal symbol, and agrees microlocally with $H_h$ to **every** order near the critical fiber, by the elliptic functional calculus. Both pairs have discrete joint spectra. Indeed $H_h$ has compact resolvent and $|g_h(t)|\to\infty$ as $t\to\infty$ for fixed $h$. Both are self-adjoint by spectral calculus.

On the $J_h=0$ subspace the ordered eigenvalues $t_l$ of $H_h$ satisfy
$$
 \tfrac12 h^2l(l+1)\le t_l\le\tfrac12 h^2l(l+1)+1,\qquad l=0,1,\ldots,
$$
by the spherical harmonics and the min-max principle. Put $h=1/k$. For $t=k^{12}+k^8x$ with $x$ bounded, exactly
$$
 g_h(t)=1-x^3(1+x/k^4-k^{-12})
$$
for large $k$. In this range $l=O(k^7)$, and successive $t_l$ have gap $O(k^5)$ by the bounds above. The scaled $x_l$ therefore have mesh $O(k^{-3})$ across any fixed bounded $x$ interval, including its ends by taking one more level on each side. The displayed polynomial has uniformly bounded derivative there and covers a fixed interval around one. Thus the modified spectrum on the vertical line $J=0$ is $O(h^3)$-dense in that interval.

The original pair has only $O(h^{-1})$ points on that line in a fixed bounded energy interval. Inside any fixed small subinterval around one there is consequently a gap of length at least a constant times $h$ including possible end gaps. Its midpoint stays at distance at least half the gap length from all original points on the line. Other angular eigenvalues have magnitude at least $h$. A modified point within $O(h^3)$ of the midpoint is therefore at distance $\gtrsim h$ from the original joint spectrum. This works in arbitrarily small fixed windows around $c$.

The two systems give identical local normal forms, transport on the connecting cylinders and all matching data of the compact fiber. Their full spectra differ even at polynomial accuracy. Hence the cyclic conditions solve the multiple-pinch matching problem, while a claim of full spectral determination from those data alone would require an extra hypothesis absent from the question.
