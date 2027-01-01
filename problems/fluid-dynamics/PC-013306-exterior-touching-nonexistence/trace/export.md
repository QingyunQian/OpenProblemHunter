# PC-13306 · Contributing session, redacted excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement and proof](../submission/solution.md) · [Original draft](input.md) · [Time log and coordinating review](session.md)

## Reading this record

The turn in the archived Codex conversation has start and finish times 1798736713 and 1798739921 (Unix seconds). Only the work on this problem is included. The research prompt is represented by the [public problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013306/). Private conversation, identifiers, unrelated tasks and machine details are omitted.

The ordered entries below are excerpts from the contributing turn. Each entry preserves the query, public assistant message or command result that was retained. The GitHub entries include the status and duration returned in the export. Web and GitHub response bodies are unavailable in this view. The minute range comes from the original session's own notes. File creation and last-write times come from the retained files, converted from UTC+08 to UTC. These times anchor the sequence. No per-message timestamps are present in this export. The [separate review log](session.md#recorded-events-in-the-coordinating-session) carries its own timestamps.

## 2026-12-31 17:53–17:57 UTC · Research before the handoff

**1 · github.fetch_file**

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","path":"commons/p/PC-013306/index.html","start_line":58,"end_line":75}
    completed (574 ms)

**2 · github.search_issues**

    {"query":"\"PC-13306\" OR \"PC-013306\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30,"sort":"updated","order":"desc"}
    completed (533 ms)

**3 · Web**

    {"type":"findInPage","url":"https://arxiv.org/pdf/2509.01687","pattern":"same sign"}

**4 · Web**

    {"type":"findInPage","url":"https://arxiv.org/pdf/2509.01687","pattern":"unstable modes"}

**5 · Web**

    {"type":"search","query":null,"queries":["\"touching\" \"g-SQG\" \"ill-posedness\" patches same sign exterior 2026","modified SQG exterior touching interface Kelvin Helmholtz patches instability 2026 gSQG ill posed","Zlatos unbounded H2 exterior contacts same sign patches g-SQG instability 2026"]}

**6 · Web**

    {"type":"openPage","url":"https://arxiv.org/pdf/2509.01687"}

**7 · Web**

    {"type":"openPage","url":"https://arxiv.org/pdf/2509.01687"}

**8 · Web**

    {"type":"findInPage","url":"https://arxiv.org/pdf/2509.01687","pattern":"ill-posedness"}

**9 · Assistant**

> PC-13306 的原论文给出了同号外接触时曲率瞬时增长的例子。要证明没有局部解，还需控制这一增长在短时间内的演化。我正在写出缩放极限和局部误差估计，重点检查能否仅用题设的 H² 正则性完成证明。

## 2026-12-31 17:57:39 UTC · Manuscript file created

Last write 17:57:39 UTC. The contributing session wrote the manuscript with a here document, exit 0, no standard output. The coordinating session read it with `cat 13306_record.json` (directory removed), exit 0. These are excerpts of its output, decoded from the solution field, in order. The full handoff manuscript is linked [here](input.md).

```text
Jeon and Zlatoš discuss high instantaneous curvature growth in the introduction of that paper. Instantaneous growth alone would not give the result. Below the key step is a necessary *evolution equation* on the scale of a small gap. A hypothetical uniform bound on nonlinear solutions implies a time-independent bound on solutions of this linear limiting equation for **every** finite rescaled time horizon. The latter bound is impossible. A category argument removes the hypothesis of a uniform nonlinear bound.

[…]

Otherwise one set is dense in an open ball about a finite sequence $c^*$. Fix $\varepsilon>0$ small enough that $c^*+\varepsilon e_n$ stays in that ball for all large $n$. Select coefficients $c^{(n)}$ of actual solutions in the set within $1/n$ in $\ell^2$ of $c^*+\varepsilon e_n$. All constants below may depend on $M$ and the fixed data but not on $n$. Write $d=d_n$. Our observation times are $0\le t\le d^p T$ for an arbitrary **fixed** $T<\infty$, taking $n$ large after fixing $T$.

[…]

Pointwise differentiation of $\Delta$ would require extra regularity. Instead fix a nonnegative smooth unit-mass weight $\chi$ supported in $(-1,1)$ and let

[…]

On bounded sets away from $X=Y$, $Q_{ij}^d$ converges uniformly to $K_{|i-j|}'(X-Y)$ by (5) and the slope limit. The self integrand near the diagonal is bounded by $C|X-Y|^{-1/2-p}$ by (7), and the cross integrand is locally bounded by the rescaled separation. Thus the truncated integral passes to the limit by weak-star convergence of $G$, first cutting away the diagonal.

[…]

using the change of the first point and then the tangent change. After multiplication by $C_T+C\sqrt{|Y|}$ the first term is integrable at infinity. The second term, integrated from a large fixed radius out to the chart edge $O(1/d)$, tends to zero since $\sqrt d\int_1^{C/d} y^{-1/2-p}\,dy=O(d^p)$. Thus the differentiated integrals have a valid full-line limit.

[…]

This contradicts (7) and Plancherel on choosing $T$ sufficiently large. The curvature bound there was independent of $T$, and no simultaneous limit in $T$ and $n$ was used. Thus every set in Section 1 is nowhere dense. By the Baire category theorem the complement of their union is residual in the open coefficient ball. Any such coefficient sequence gives the required initial pair with one exterior contact and no local $H^2$ patch evolution.
```

The contributing session's own dated entries are preserved in the [events section](session.md#contributing-session).
