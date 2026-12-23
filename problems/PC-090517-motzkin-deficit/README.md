# PC-90517 · A uniform spin-wave gap at small deficit

**Partial answer.** Use the periodic Hamiltonian and normalization of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3827). Write $m$ for the number of ups minus the number of downs, summed over colors. Set $`d=N-|m|`$ and $`g_N=1-\cos(2\pi/[N(N-1)])`$. For each fixed $s\ge2$ let $`\gamma_d`$ denote the least strictly positive energy at this deficit, including sectors with no zero eigenvalue. Then

$$
\gamma_d=(1+o(1))\,d\,g_N,\qquad
1\le d\le \frac{\log N}{4\log(2s+1)}, \tag{1}
$$

uniformly as $N\to\infty$. Each legal necklace of maximal period $N-d$ separately has the same asymptotic gap. Thus the minimum positive energy over this entire band is **exactly** $`g_N`$ for all sufficiently large $N$, using the known one-flat result. Deficit zero contributes only zero. The question of smaller energies beyond the band remains open.

[Srinivasan, Kundu and Balram, Sections III–IV](https://arxiv.org/pdf/2612.18751v1) give the necklace structure and the one-flat spectrum. Their Fig. 5 and discussion on p. 13 suggest the factor $d$ for multiple flats from small systems. We prove it in the range above. The variable $d$ counts the deficit after flattening matched pairs. The actual flat count need not be conserved.

## 1. Reduction to flat configurations

Reverse the ring and interchange up and down if needed so $`m=N-d>0`$. For the rest of the proof use counting measure. Each undirected local move contributes $`\frac12|f(w)-f(w')|^2`$ to the energy and each exposed color mismatch contributes $`|f(w)|^2`$. Here $f$ denotes a complex amplitude function.

Ignore flats and cancel consecutive up-down pairs around the circle, initially ignoring color. The pairs and surviving sites are unique since two available cancellations are disjoint and commute. The $m$ survivors are ups. No pair can enclose a survivor along its forward matching interval. A legal word has equal colors at both ends of every pair. Flat exchanges preserve this property and the matching of the nonflat symbols. Pair creation inserts a matched pair and deletion removes one. Illegal words form an invariant set.

For an illegal word choose a mismatched pair minimal under inclusion of the forward intervals. Its interval has length at most $d$ and its interior is legal and balanced. Erase the interior pairs inside out by moving the up across intervening flats and replacing the adjacent matched pair by flats. Move the exposed outer up across any remaining flats until the mismatched endpoints are adjacent. This path has length $`O(d^2)`$. Cauchy–Schwarz along the path, including the terminal diagonal penalty, gives

$$
                \|f_{\rm bad}\|^2\le C(d+1)^6(2s+1)^d E_{\rm bad}. \tag{2}
$$

Indeed any used edge or marked terminal penalty determines a bond. At most $`(d+1)^2`$ intervals of length at most $d$ contain it. Outside that interval the starting word is unchanged and inside there are at most $`(2s+1)^d`$ possible initial strings. Even counting repeated visits costs only another path length. This proves (2) with an absolute constant.

Flatten a legal word by keeping the unmatched ups in place and writing a flat in every other position. Fix their cyclic color necklace, of minimal period $p\mid m$. The principal configurations (already flat outside the survivors) comprise a cyclic $`p`$-fold cover of the exclusion graph on the $`d`$-subsets of the ring. A subset $S$ specifies flat locations and the sheet records which rotation of the necklace is read from site zero. A clockwise flat crossing the cut rotates the list by one, with sign fixed by convention. The loop in Section 3 proves this cover connected. Every legal word reaches its principal configuration by the same inside-out erasures as above while staying in its fiber. This proves connectivity for the whole necklace. Its zero space consists of constants.

Each fiber has at most $`B=(2s+1)^d`$ words. Nontrivial fibers require adjacent sites in $S$, since at least one matched pair must occur in a gap. For a normalized positive eigenfunction in this necklace write $b$ for its values on the principal configurations, $\tilde b$ for their constant extension on fibers, and $E$ for the energy. By summing the path inequality within each fiber,

$$
                    \|f-\tilde b\|^2\le C(d+1)^4 B E. \tag{3}
$$

Only $`E\le 2d g_N`$ needs consideration for a lower bound. All estimates below are uniform in the stated range, in particular $B\le N^{1/4}$.

## 2. Mass on the principal graph

We use the ordinary ring exclusion estimate for a scalar function $u$ and its counting mean $\bar u$,

$$
             \sum_S|u(S)-\bar u|^2\le C N^2\sum_{S\to T}|u(T)-u(S)|^2. \tag{4}
$$

The sum uses each available clockwise hop once. For completeness the all-transposition generator $`\sum_{i<j}(I-\tau_{ij})`$ on subsets has gap at least $N$. Indeed on indicators $`h_A(S)=1_{A\subseteq S}`$ of degree $`k=|A|\le d`$ its action is $`k(N-k+1)h_A-(d-k+1)\sum_{a\in A} h_{A\setminus\{a\}}`$. These span through degree $d$, so the filtration and self-adjointness give the estimate. Express each transposition by at most $2N$ adjacent exchanges on a line, each bond used at most twice. Telescope, apply Cauchy–Schwarz and sum over all subsets. Every prefix is a permutation, so each bond costs at most $`O(N^3)`$ times its edge sum after summing the transpositions. Division by $N$ proves (4).

Take $`u(S)`$ to be the Euclidean norm of the $p$ sheet values of $b$. Across any edge the sheet correspondence is a permutation. Thus the edge sum in (4) is at most $2E$. A uniform subset contains neighboring sites with probability at most $`d(d-1)/(N-1)`$ by a union bound. Consequently

$$
\sum_{S\ {\rm with\ neighbors}}u(S)^2
                  \le C(d^2/N+N^2 E).
$$

Multiplying by $B$ still gives $`o(1)`$. By (3) the squared mass outside the principal graph is $`o(1)`$. Hence $`\|b\|^2=1-o(1)`$. In addition the number of nonprincipal words is at most $`B d(d-1)/(N-1)`$ times the principal count. Since $f$ is orthogonal to constants, Cauchy–Schwarz gives $`o(1)`$ squared projection of $b$ on the normalized principal constant.

## 3. Low energy in the cyclic cover

Fourier transform the sheet coordinate unitarily. A character of angle $\theta=2\pi l/p$ with $-\pi\le\theta\le\pi$ initially twists only hops across the cut. By rephasing by a multiple of the sum of occupied positions (the occupied sites here are flats), spread the twist uniformly over the bonds. Indeed the position sum changes by 1 on an ordinary clockwise hop and $1-N$ at the cut. Up to the choice of sign of $\theta$ the scalar energy becomes

$$
          E_\theta(v)=\tfrac12\sum_{S\to T}|v(T)-e^{i\theta/N}v(S)|^2 .
$$

The trivial character off the constants has energy at least $c/N^2$ per unit norm by (4). We claim that for each nontrivial character every unit vector has energy at least $`(1-o(1))d g_N`$. Again suppose $`E_\theta\le 2d g_N`$.

For each initial subset choose an occupied $a$ with $a+1$ empty and park that particle at $a+1$. Move the predecessor of $a$ clockwise into $a$, the preceding particle into the new vacancy, and so on, finally moving the parked particle to the initial position of the successor of $a$. For $d=1$ just continue around the ring. Each spatial bond is used once, the subset returns, and the sheet changes by one. This also proves the connectivity assertion in Section 1 since the base graph is connected.

Each directed configuration edge is used by at most $`C(d+1) N^2`$ such paths. From the tail, remove the moving particle and possibly the parked particle (at most $d+1$ choices), then insert at most two original locations. All remaining particles are at original occupied sites, though perhaps with changed identities. Each path uses the edge at most once. Telescoping with the unit phases around these length-$`N`$ paths and summing gives

$$
|1-e^{i\theta}|^2\le C(d+1)N^3 E_\theta,
\qquad |\theta|=O(d/\sqrt N).
$$

By (4) and the triangle inequality squared, the ordinary variance satisfies

$$
\|v-\bar v\|^2\le C(N^2 E_\theta+d\theta^2)=o(1).
$$

To retain the sharp constant, let $`r(S)`$ be the clockwise outdegree. It equals the indegree since a cyclic binary string has equally many transitions of either type. Project the edge residual onto the constant edge vector. This gives

$$
E_\theta\ge (1-\cos(\theta/N))
          \frac{|\sum_S r(S)v(S)|^2}{\sum_S r(S)} .
$$

The mean outdegree is $`d(N-d)/(N-1)`$ and $r\le d$. Since the variance is $`o(1)`$, the quotient equals $`(1+o(1))d`$ by Cauchy–Schwarz. Finally $`|\theta|\ge 2\pi/p\ge 2\pi/(N-1)`$. This proves the claim. Summing over the characters of $b$ after removing its negligible constant component gives the lower bound in (1), also accounting for (2).

## 4. Matching upper bound

Take a necklace of period $p=m=N-d$, for instance one up of color two and the rest of color one. Use the first nontrivial character with constant scalar function in the uniform gauge and extend its unit-modulus values unchanged over flattening fibers. All rotations have the same fiber size for a given $S$, so the sum of the values is zero. Moves internal to a fiber cost nothing. Only flat exchanges with an unmatched up change the principal word, with phase difference $`\pm 2\pi/(Nm)`$. Indeed moving the flat does not affect the sequence of nonflat symbols, and moving a matched endpoint across a flat leaves the survivors fixed. There are at most $2d$ such outgoing moves per word. Counting edges once gives Rayleigh quotient at most

$$
                 d\left(1-\cos\frac{2\pi}{N(N-d)}\right)
                          =(1+o(1))d g_N .
$$

At $d=1$ each necklace is a cycle of length $Np$, giving the exact minimum $`g_N`$. For $d\ge2$ the uniform lower bound eventually exceeds it. This proves the band assertion.

## Checks and remaining scope

Run **python3 check.py** using the standard library. **check.txt** gives the expected output. It checks winding loops for every subset in the listed examples, enumerates legal components with a marked unmatched up, tests the phase increment including the cut, and confirms reachability of an exposed penalty from every illegal positive-imbalance word at $N=6,s=2$. These are finite combinatorial controls. The asymptotics follow from the estimates above.

No lower bound of the required strength has been shown here in the balanced sector or throughout the intermediate range. The component counting factors in (2) and (3) grow exponentially in the deficit.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
