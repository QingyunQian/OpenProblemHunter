# Shortest paths after connected-row shortening

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We prove the [path lemma](proof.md#3-a-path-estimate). The starting observation about repetitions is from [the previous two-sided argument](https://github.com/QingyunQian/OpenProblemHunter/blob/a0b77e9fb309fa9f0e68a913b75495da4158f2d5/problems/quantum-information/PC-090155-linear/windows.md). Here Z rows may overlap freely. We show that long repeated stretches cannot persist and exclude additional rows in the other stretches by the first shortening.

Write $p_0,\ldots,p_m$ for the stipulated shortest path. For every edge choose **any** witnessing Z row $T_i$ of $C_2$ through $p_i,p_{i+1}$. The other two sites are its extras. Put $A_i=A(p_i)$. Throughout we use the weight and overlap properties of X rows in $C_0$, even for statements about $C_1,C_2$. For a short zero sum of X columns, minimality and availability in a given list follow whenever it contains a clean heavy site and has size at most four. Indeed three distinct partners are required, so the dependency has size four and is minimal. All its sites must still be present to invoke availability.

No extra can be a path vertex, by shortestness. Nonconsecutive path rows cannot share a heavy site, since that would give a route of length at most two between path vertices at separation at least three. **Consecutive rows meet only at their common path vertex.** Otherwise their sum has weight at most four and contains both outer path vertices. This gives a minimal Z dependency on surviving sites, hence a row in $C_2$ and a chord.

## 1. Tracking the repeated labels

Consider pairs $i<j$ in $[1,m-1]$ at separation at least three with a common X label. Each incident path row at $i$ must use a different partner for this label, neither equal to $p_j$. The same holds at $j$, so the partners are exactly the same two by the four-site bound. Both partners are low since they are shared between nonconsecutive rows. The four path rows are E. The shared X label has just two heavy occurrences.

Each low partner matches the common label to a second label at the corresponding neighbors of $i,j$. Thus the two incident rows at $i$ are paired with those at $j$ in one of two ways.

* Matching left with left gives pairs $(i-1,j-1),(i+1,j+1)$.
* Matching left with right gives pairs $(i-1,j+1),(i+1,j-1)$.

Follow these pairs while both indices are in the interval and their separation is at least three. The incoming low site fixes the pairing at the next pair, since the two partners there are distinct. Hence chains have constant difference or constant sum. All reach an interval endpoint in some direction, for constant sum by moving outward. There are at most six endpoint pairs since each label at either endpoint can have only one other heavy occurrence in such a pair. Thus there are boundedly many chains and each projects onto two index intervals.

Split the index interval at the endpoints of these projections, setting those endpoints aside. Count projections with multiplicity, including both when the two projections of one chain overlap. At a position this counts exactly the number of distinct labels repeated with a distant partner, since a repeated label determines the other heavy position. The count is constant in each remaining interval. Away from the cuts each repeated label continues to a repeated label at each neighbor by a low extra, and conversely. Two such continuations on a row use different extras. Only boundedly many positions are lost for any fixed trimming of all these intervals.

If the count is at least two, both extras on every interior edge are used by such continuations. The shared label of the edge is never a repeated label, since repeated labels have only two distant heavy occurrences. Thus at most two labels repeat, and the third label must agree on both sides at every interior position. One X label cannot contain more than four sites. These intervals have bounded length.

## 2. Intervals with exactly one repeated label per position

Write $R_i$ for that label. Work away from the cuts. We show this interval has bounded length. The constants in this section can for example be implemented by assuming an interval of length at least 100, using its middle 40 positions for the run calculation and its middle 16 positions for the last contradiction.

Each run of a label shared between consecutive positions has length exactly two. Indeed its length is at most four. The two leaving rows must each use an extra for the label. If it were the same extra, it would be low and its second label would repeat at the two outside positions at separation at least three. It is different from the repeated label there, because the continuation of the repeated label already uses the other extra. This is impossible. Two different extras leave room for just two path sites on the label.

Write $x_i$ for the shared label across $T_i$. Thus
$$
 A_i=\{x_{i-1},x_i,R_i\},\qquad
 A(c_i)=\{R_i,R_{i+1}\},\qquad A(d_i)=\{x_{i-1},x_{i+1}\},
$$
where $c_i,d_i$ are the extras. Each $x_i$ has exactly the sites $p_i,p_{i+1},d_{i-1},d_{i+1}$. All local $x$ names are distinct by this saturation, and none is a repeated label. The $d_i$ in this region are distinct by their two labels.

We claim the only $C_1$ rows through an interior $p_i$ are $T_{i-1},T_i$. Let $p_j$ be the distant partner of $R_i$. The three choices of partner for each label on a row through $p_i$ are
$$
 \begin{array}{c|ccc}
 R_i &c_{i-1}& c_i &p_j\\
 x_{i-1} &p_{i-1}& d_{i-2} &d_i\\
 x_i &p_{i+1}& d_{i-1} &d_{i+1}.
 \end{array}
$$
If $c_i$ is used, its other label $R_{i+1}$ forces $p_{i+1}$. Indeed the $d$ sites have only $x$ labels, and $p_{i-1}$ is too close to be the distant partner of $R_{i+1}$. The remaining column is forced by commutation and determines its site uniquely since it has at least two labels. This is $T_i$. The case $c_{i-1}$ gives $T_{i-1}$.

If $p_j$ is used, a K row would need both $p_{i-1},p_{i+1}$, which share no label. Their $x$ labels are distinct, and their repeated labels cannot coincide at separation two. In case E with $j>i$ the partner of $x_{i-1}$ must be $d_{i-2}$ or $d_i$, forcing $x_{i-3}$ or $x_{i+1}$ at $p_j$. Neither has that heavy site by the saturation above. For $j<i$ use the partner of $x_i$ instead, forcing $x_{i-2}$ or $x_{i+2}$. This proves the claim.

Use the Z row sets in $C_1$. By commutation on $x_{i+1}$ and the claim,
$$
              B(d_i)+\{T_i\}=B(d_{i+2})+\{T_{i+2}\}.
$$
Both sides are nonempty since the path rows survived the second shortening. Applying this equality four times would put five distinct $d$ sites in one Z row. Thus no such long interval exists. In particular the set of all positions carrying a repeated label has bounded size.

## 3. Intervals without distant repetitions

Only boundedly many intervals remain. Work within one, dropping a fixed margin. A label shared between consecutive positions again has run length two. A shared extra on the leaving rows would be low by shortestness and give a distant repetition at the two outside positions. Hence two distinct extras are needed, leaving two slots for the run.

There is no label shared between $i,i+2$. Such a label would be absent at $i+1$ by the run rule. As in §1 the two pairs of partners would have to coincide. Consecutive rows cannot share an extra, so $T_{i-1}$ shares with $T_{i+1}$ and $T_i$ with $T_{i+2}$. The shared extras are low. Their other labels occur on the respective pairs $i-1,i+1$ and $i+1,i+3$. Neither can be shared at $i+1$ with an immediate neighbor of that position, by the run rule and absence of distant repetitions. Both must therefore be the third label at $i+1$. This gives a distant repetition between $i-1,i+3$.

Consequently, after trimming ten positions at either end we may write
$$
                       A_i=\{x_{i-1},x_i,y_i\}
$$
with distinct local names, $x_i$ shared with $i+1$. The extras on $T_i$ match $\{x_{i-1},y_i\}$ to $\{x_{i+1},y_{i+1}\}$ in one of two orders. In K they also have a further common label $t_i$ absent from all the local path triples. It cannot occur at either endpoint. At any other interior position its two incident rows would need two distinct partners, neither of which can be a heavy extra of $T_i$ by the consecutive intersection rule or shortestness. This would require five sites. Every $x_i$ is saturated by $p_i,p_{i+1}$ and an extra on each of $T_{i-1},T_{i+1}$.

## 4. An extra row would give a deleted pivot

Center local indices at 0 with at least ten further positions available on each side. Suppose $S$ is a third $C_1$ row at $p_0$. We show first that $p_1$ cannot occur in $S$. If it did, the partner of $x_{-1}$ would also need a label from $p_1$. Its three candidates are $p_{-1}$ and extras on $T_{-2},T_0$. Only the $T_0$ extra qualifies, by the label rules above. Commutation now forces the other extra on $T_0$ since its two or more labels specify its site. This gives $S=T_0$. Likewise $p_{-1}$ cannot occur.

Write $u,v$ for the partners of $x_{-1},x_0$ respectively, and $r$ for the partner of $y_0$. Saturation forces these possibilities for $u,v$, with the matched label in the indicated set.
$$
\begin{array}{c|cc}
       &\text{row containing the extra}&\text{matched label}\\ \hline
 u &T_{-2}&x_{-3}\text{ or }y_{-2}\\
   &T_0&x_1\text{ or }y_1\\
 v &T_{-1}&x_{-2}\text{ or }y_{-1}\\
   &T_1&x_2\text{ or }y_2
\end{array}
$$
In $A(r)=A_0+A(u)+A(v)$ the two matched labels and $y_0$ are distinct. Additional K labels are outside these triples, so must cancel since $r$ has at most three labels. The site $r$ cannot be a local extra, as any heavy extra has a label outside these triples. Nor can it be a local path site, as only $p_0$ carries $y_0$ there. No matched label can be $x$ by saturation. Therefore
$$
              A(r)=\{y_s,y_0,y_h\},\qquad
              s\in\{-2,1\},\quad h\in\{-1,2\}.
$$
Each of these three labels has exactly the four sites $r$, the corresponding path vertex, and its two incident extras carrying that label.

Consider **the time $r$ was tested** during the color pass. The vertex $r$ survived, while $S$ and all the local path rows are still present since they are in $C_1$. All short minimal dependencies on their sites are present as well. We show that the graph of rows at $r$ at that time was connected.

**Three consecutive indices.** Write the triple in increasing order as $a-1,a,a+1$. The two internal path rows $T_{a-1},T_a$ must match crosswise. A match between two of the three $y$ labels would share two labels with $r$. The only possible pairs $(s,h)$ in this case are $(-2,-1),(1,-1),(1,2)$. In each, $S$ uses $p_0$ and one extra on each of the two internal rows by the table.

For clarity, denote by $e_-,f_-$ the extras of $T_{a-1}$ carrying $y_{a-1},y_a$ respectively, and by $f_+,e_+$ those of $T_a$ carrying $y_a,y_{a+1}$ respectively. The three rows
$$
 \{r,p_{a-1}, f_-,e_+\},\qquad
 \{r,p_a, e_-,e_+\},\qquad
 \{r,p_{a+1},e_-,f_+\}
$$
include $S$ (use the row at position 0). Consecutive ones differ by the indicated internal path row. Thus all three commute, are minimal and are present at the test. They are connected by sharing an extra besides $r$. Together they use **all** three possible partners $p_a,f_-,f_+$ of $r$ for $y_a$. Every row through $r$ is therefore in their component.

**Indices $-2,0,2$.** A row through $r$ meeting $S$ only at $r$ must take a partner of $y_{-2}$ from $p_{-2}$ or an extra on $T_{-3}$, a partner of $y_2$ from $p_2$ or an extra on $T_2$, and a partner of $y_0$ from the extras on $T_{-1},T_0$. The first choice contributes $x_{-3}$ if it is $p_{-2}$, and $x_{-4}$ or $y_{-3}$ otherwise. None can cancel on either other choice or on $r$, including any K decorations. Such a row is impossible. Again the family at $r$ is connected.

Every row at $r$ has weight four. In both cases $r$ would have been deleted at its test, contradicting the presence of $S$ in $C_1$. Thus every interior path vertex here has exactly its two path rows in $C_1$, even counting rows that disappear in $C_2$.

## 5. Conclusion

After the constant trimmings above, apply [the projection argument](projection.md) to each of the boundedly many remaining intervals. Apart from boundedly many positions in each, the two incident rows are E, and the vertex column is a sum of nearby surviving low columns. Since there is no third $C_1$ row, these vertices have graph degree two. Together with §§1–2 this proves both parts of the path lemma.
