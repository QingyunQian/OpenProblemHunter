# Closing the relative capacity gap at a mixed-noise corner

Set $t=1-2p$, $x=t^2$, and $D(t)=1-h_2((1-t)/2)$ in bits. For $0<g\le x\le1$ I obtain
\[
 0\le D(t)-Q_2(g,p)
 \le Cg\,[1+\log^2(x/g)]
\]
with an absolute constant. In particular for **every** simultaneous limit $t\downarrow0$ and $g=o(t^2)$ the capacity is asymptotic to $t^2/(2\ln 2)$. This includes $g=t^2/\sqrt{\log(1/t)}$. An error of order $g\log(1/g)$ would not give a relative asymptotic on that path.

The converse is the pure-dephasing capacity: the receiver can simulate the remaining damping locally. The lower bound uses excitation counting and bisection as in Czechlewski et al. The step that yields the joint limit is to charge the coherence between excitation counts by an entropy at variance $mx/4$, then sum that cost over the accepted sizes. No optimality of bisection at fixed interior parameters is assumed.

## A balanced conditional state

For each use input half of $\sqrt{1-z}|00\rangle+\sqrt z|11\rangle$ with $z=1/(2-g)$. A damping jump leaves $|10\rangle$. With probability $h=2(1-g)/(2-g)$ the no-jump density matrix on the matching labels $00,11$ is
\[
 \sigma=\tfrac12\begin{pmatrix}1&t\\t&1\end{pmatrix}.
\]
The physical state is the mixture. These alternatives are useful latent labels and are never read from the environment.

On a block of $m$ pairs measure the total excitations separately on each side, preserving coherence within each count. The difference counts jumps exactly. For equal counts stop splitting and apply one-way hashing to repeated blocks of the same size and count. For unequal counts split into equal halves and recurse down to singletons. The starting size is $2^L$. No feedback to the environment or nondemolition measurement of individual excitations is needed.

On a block without jumps, let $\mathcal P_m$ pinch the single-index matrix $\sigma^{\otimes m}$ by Hamming weight. Conditional states are maximally correlated. Their average hashing rate **per pair** is
\[
 F_m=1-\frac1m S(\mathcal P_m(\sigma^{\otimes m}))
 =D(t)-\frac{\Delta_m}{m},\qquad
 \Delta_m=S(\mathcal P_m(\sigma^{\otimes m}))-m S(\sigma).
\]
Indeed Bob has a uniform string before learning its weight. Learning the weight subtracts the same classical entropy from the marginal and joint entropies of the pinched state. $F_1=0$ and $0\le F_m\le D(t)$.

In the tree, if a child is accepted, its parent failed exactly when its sibling contains a jump. Higher ancestors then failed automatically. Ancestor measurements introduce no additional pinching inside an accepted weight block: the measured sums are functions of the terminal counts. For each fixed jump pattern the product input projects onto those terminal counts as a product over leaves. Accepted leaf states at fixed counts do not depend on the unobserved jump pattern elsewhere, so mixing over it does not spoil their use. Repetition of independent trees and grouping leaves of each type implements their average rates with asymptotically negligible shortfall.

A specified use belongs to an accepted block of size $m<2^L$ with probability $h^m(1-h^m)$, or to the accepted root with probability $h^{2^L}$. Singletons with a jump produce zero. Thus, taking the block length limit **after** achievability at fixed tree depth,
\[
 Q_2\ \ge\ \sum_{m=1,2,4,\ldots}(h^m-h^{2m})F_m .
\]
The weights telescope to $h$. This is also a finite-horizon lower bound by retaining any prefix, since the finite tree root has the larger coefficient.

## The variance bound

Pinching costs $\Delta_m=D_{\rm rel}(\sigma^{\otimes m}\Vert\mathcal P_m(\sigma^{\otimes m}))$, with logs base two. Write $\sigma$ as the equal mixture of two pure states with nonnegative amplitudes and probabilities $(u,1-u)$ and $(1-u,u)$, where $u=(1-\sqrt{1-t^2})/2$. Joint convexity bounds $\Delta_m$ by the average pure-input pinching cost. On each pure product this is the entropy of a sum of independent Bernoulli variables with parameters $u$ or $1-u$, all of variance $x/4$. Adding an independent uniform variable on an interval of length one preserves the numerical entropy as differential entropy and increases variance by $1/12$. The Gaussian maximum-entropy inequality therefore gives
\[
 0\le \Delta_m\le \min\{mD(t),\tfrac12\log_2(2\pi e(mx/4+1/12))\}.
\]
The first bound inside the minimum matters at small $mx$. In particular $D(t)\asymp x$ globally by the power series in $t$ with nonnegative coefficients and sum one at $t=1$.

## Summing over scales

The deficit is at most
\[
 (1-h)D(t)+\sum_{m=1,2,4,\ldots} (h^m-h^{2m})\Delta_m/m .
\]
Here $1-h=g/(2-g)\le g$ and $h^m-h^{2m}\le\min(1,mg)$. For $m\le1/x$, sum $mgD(t)$ geometrically to obtain $O(g)$. For $1/x<m\le1/g$, each contribution is at most $Cg[1+\log(mx)]$, hence their sum is $O(g[1+\log^2(x/g)])$. For $m>1/g$, the geometric tail of $(1+\log(mx))/m$ is $O(g[1+\log(x/g)])$. This proves the claim, since $s(1+\log^2(1/s))\to0$ as $s=g/x\to0$.

## An additional fixed-damping estimate

Take instead a uniform maximally entangled pair of strings of length $m$ and fixed weight $k$, and discard the block if Bob receives fewer than $k$ excitations. With probability $(1-g)^k$ the maximally correlated coefficient matrix is $G/\binom mk$ with $G_{ab}=t^{|a\triangle b|}$ on the $k$-subsets. Its diagonal is one. Hashing gives rate $(1-g)^k\mathrm{Tr}(G\log_2G)/(m\binom mk)$. For fixed $m,k$, the order-$x$ off-diagonal matrix joins sets differing by one exchange. Its degree is $k(m-k)$. The normalized trace of its square equals that degree. Expanding at the identity, the linear trace term is identically zero, yielding
\[
 \liminf_{t\downarrow0}\frac{Q_2(g,p)}{t^4}\ge
 \frac{1}{2\ln2}\sup_{k\ge1} k(1-g)^k .
\]
First hold $m,k$ fixed, then send $m$ to infinity for each fixed $k$. Even $k=1$ doubles the leading coefficient of the two-rail lower bound. No matching converse at fixed positive damping is claimed.
