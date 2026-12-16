# A one-block-per-level extension and its sharp displacement bound

We use the statics model and [thresholds of #1781](https://github.com/OpenRSI-Foundation/physics-commons/issues/1781). The [pilot](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/reconstruction/internal-pilot-d18/stack.json) has $m=904$ unit blocks with a single block meeting the table. Direct rational summation of its block centers gives

$$
c=-\frac{597}{113000000000000},\qquad
D=\frac{74470489111}{8000000000},
$$

where $c$ is its horizontal center of mass and $D$ is its rightmost endpoint. The root's left endpoint is $-5188007891/10000000000$, so $c$ lies strictly inside the root. The [original checker output](pilot_check.txt) and [independent force replay](independent.txt) verify the starting equilibrium.

## Construction

Set $n=1000$ and

$$
s_k=\sum_{j=k+1}^{n}\frac{1}{2j},\qquad m\le k\le n.
$$

Raise the pilot by $n-m$ levels and translate it by $s_m-c$. Keep every internal contact force. At level $n-k$ for $k=m+1,\ldots,n$ place one block with interval $[s_{k-1}-1,s_{k-1}]$.

The original table reaction has resultant $m$ at $c$ by global equilibrium. Replacing it by $m$ at $s_m$ on the translated root therefore preserves its force and moment balance. This is the right endpoint of the contact with the first new block. The contact has positive length because $s_m$ lies strictly inside the root.

At step $k$ the new block receives a downward force $k-1$ at its right endpoint $s_{k-1}$. Its own weight acts at $s_{k-1}-1/2$. The resultant position is

$$
\frac{(k-1)s_{k-1}+s_{k-1}-1/2}{k}
=s_{k-1}-\frac{1}{2k}=s_k.
$$

This is the right endpoint of the contact with the next block, or with the table when $k=n$ and $s_n=0$. Each contact has positive length since $0<1/(2k)<1$. The force there is $k$, with zero at the left endpoint. Thus the new levels are in equilibrium and none overlap. The rightmost endpoint is still on the pilot. In particular

$$
D_{\rm new}=D+\frac{H_{1000}-H_{904}}{2}-c,
\qquad 9.359247558822<D_{\rm new}<9.359247558823 .
$$

Here $H_j=\sum_{i=1}^j1/i$. The gain already exceeds $96/2000$, well above the absolute threshold $10^{-6}$.

## Optimality for this fixed extension family

Keep the upper pilot intact, allowing horizontal translation, and add one unit block per lower level. Let $y_k$ be the center of mass of the top $k$ blocks. If block $k$ has right endpoint $r_k$, equilibrium and nonnegative reactions imply $y_{k-1}\le r_k$. Hence

$$
y_k=\frac{(k-1)y_{k-1}+r_k-1/2}{k}
\ge y_{k-1}-\frac{1}{2k}.
$$

Since the table requires $y_n\le0$, summation gives $y_k\le s_k$ for all $k$. In particular, the displacement of the pilot is at most $s_m-c$. No added block can set a competing reach, since $y_{k-1}\ge r_k-1$ by the same contact argument, so $r_k\le1+s_{k-1}<2$. The construction attains equality in the displacement bound. This argument leaves open all other ways to rearrange the 1,000 blocks.
