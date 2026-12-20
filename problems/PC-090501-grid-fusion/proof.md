# Two bridges and an adjustable reserve

We use the exact supplied-photon objective in [proposal #3709](https://github.com/OpenRSI-Foundation/physics-commons/issues/3709). A fresh Bell edge costs two. Each fusion uses a fresh fair coin. On failure both vertices disappear. On success one vertex survives with the symmetric difference of their other neighborhoods. Pauli frame corrections, local complementations, induced-subgraph deletion and relabelling are free.

## Building blocks

Write $S_j$ for a star with $j$ leaves and one center. Build $S_1$ as a Bell edge. To build $S_{i+j}$ from scratch prepare disjoint $S_i,S_j$, fuse their centers and start that operation from scratch after a failure, discarding all of those fragments. The mean is $C_{i+j}=2(C_i+C_j)$. Use balanced splits throughout. Thus $C_1,C_2,C_3,C_4,C_7,C_8$ are $2,8,20,32,104,128$. These are costs of specific recipes.

In a retry that already holds an $S_4$, grow it to $S_8$ by preparing the other $S_4$ and fusing. If that fails pay for a fresh $S_8$. The incremental mean is $32+128/2=96$. Likewise an $S_2$ held in advance saves 8 in expectation by using it in the first balanced subtree. The two stars are grown independently while other stored graphs are left alone.

Fusing two leaves at distinct centers $a,b$ spends one leaf on each side. Failure leaves the centers intact. Success leaves a degree-two bridge between them. We may keep it or, if $a,b$ are nonadjacent, locally complement at the bridge and delete it to make the direct edge $ab$. Denote the probability of getting the direct edge in at most $j$ tries by $p(j)=1-2^{-j}$.

## One quadrant

Use row-major labels 0 through 15. In order top left, top right, bottom left, bottom right take $(a,b,c,d)$ equal to

~~~text
(1,4,0,5)   (2,7,3,6)
(13,8,12,9) (14,11,15,10).
~~~

Start a trial with $S_8$ at each of $a,b$. Try leaf pairs. Keep the first successful bridge as $c$. For every subsequent successful bridge, prepare a fresh $S_7$ and fuse its center to this new bridge. On failure the new bridge and the star center disappear, the isolated leaves can be deleted, and $c$ survives. On success denote the resulting vertex by $d$. The edges are exactly $ac,bc,ad,bd$, with seven leaves on $d$ and some common leaf count $l$ on each of $a,b$. Stop immediately on success.

* If there is no first bridge after four leaf attempts, stop the trial and keep the two $S_4$ for the next trial.
* If there is a first bridge but still no completed square after five leaf attempts, delete that bridge and one more leaf on each side, leaving two $S_2$ for the next trial.

The second rule applies after any required fusion with the fresh star at attempt five. Deleting $c$ by Z measurement creates no edge. All other spent resources remain charged.

Let $u,v$ be the probabilities of still searching with zero bridges and with just $c$, initially $(1,0)$. Before applying the stopping rules, a leaf attempt gives

$$(u',v',\Pr[\mathrm{complete\ here}])=(u/2,u/2+3v/4,v/4).$$

A star is supplied with probability $v/2$ in this step. The total success probability per trial is $P=285/512$. The no-bridge exit has probability $1/16$ and the other exit probability $1-P-1/16$. The conditional distribution $L$ of $l$ on success is

| $l$ | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|
| probability | 13/57 | 4/15 | 16/57 | 64/285 |

Every fusion of a bridge with a star has fair success, and the expected total number of these fusions through completion is two. Equivalently the expected number per trial is $2P$. Renewing after each failed trial and deducting the savings on the next preparation gives a mean from empty of

$$Q=\frac{256-64/16-16(1-P-1/16)}{P}+2\cdot104=61728/95.$$

The savings price already-held fragments once. They never refund supplied photons. A new trial has the same law for the two initial stars regardless of how they were replenished.

## Horizontal and vertical seams

Build two independent quadrants in a row. Connect their $a$ centers with at most the smaller of their leaf counts, and their $d$ centers with at most five attempts. Each connection uses the direct-edge rule, stopping at first success. Discard the whole row on either exhaustion and repeat from empty. Delete unused $a$ leaves. Retain the vertical reserves on both $b$ centers and on both $d$ centers. Reflect the row horizontally if necessary so the smaller $b$ reserve is on the left. This relabelling preserves all required row edges.

For a row trial, add mass

$$ L(i)L(j)\,p(\min(i,j))\,2^{-k} $$

to the outcome $(\min(i,j),\max(i,j),7-k)$ for each ordered pair $i,j$ and $1\leq k\leq5$. Here $k$ is the first successful inner attempt. Call the resulting subprobability $W$ and its sum $R=18552601/20793600$. The row mean is $2Q/R$. Build the second row independently, preserving the first one during all second-row restarts.

Given two successful row types $(a,b,h)$ and $(c,d,j)$, try the outer vertical edges $(4,8),(7,11)$ and inner vertical edges $(5,9),(6,10)$ in that order. Each uses its own remaining leaves until the first success or exhaustion. If any exhausts, discard both rows and start over. The conditional probability of completion is

$$ p(\min(a,c))\, p(\min(b,d))\,p(\min(h,j))^2. $$

All four ports on each side are distinct. No previously acquired edge needs to be toggled again. Delete unused leaves at completion. The four squares give sixteen edges and the eight seam connections give the other eight edges of the specified grid.

Averaging the displayed product over two independent copies of $W/R$ gives $S=268951197382162549/352459779957965824$. The expected total cost is $4Q/(RS)=1026722403316075069440/268951197382162549$. The renewal step uses $E=\mathbb E[\text{trial cost}]+(1-S)E$. It requires a fresh start after failure and permits correlation between trial cost and success. All preparation, row and full-grid loops have positive success probabilities and finite means. The state consists only of bounded graphs, counters and a bounded stack of subrecipes, so this is a finite policy halting almost surely.

## Explicit fixed-reserve alternative

For the compact version always use four leaf attempts per quadrant trial at most and $S_8$ on the new bridge. Any failed trial recovers both four-leaf stars. On success trim $a,b$ to four leaves each. Reserve four leaves on $d$ for each seam direction. Allow four attempts per edge, retaining a completed first row as above. A row failure discards that row alone. A vertical failure discards everything. Successful seam bridges may be contracted together at the end since their neighbors are distinct pairs of centers and none of the bridges touch one another.

The quadrant trial succeeds with $s=1+2^{-4}-2(3/4)^4=55/128$. Its full mean is $Q_f=64+192/s+256$. Two horizontal links per row and four final links give $4Q_f/p(4)^6=2830383448064/626484375$. The factor for the row probability occurs only once because each row is prepared to completion separately.

The generated [policy](policy.json) is checked transition by transition. The adaptive calculation uses [exact.py](exact.py) for the trial law, with a second enumeration of the trial tree. [verify.py](verify.py) also checks all 2,500 pairs of accepted row types and every possible successful position of each final link with its preceding failures. It does not enumerate the full adaptive controller as a single JSON file.
