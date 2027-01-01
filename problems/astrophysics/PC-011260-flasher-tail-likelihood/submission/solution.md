# PC-11260 · Split sensitivity of the profile ratio for late He II brackets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separate population or long-duration tail of Type II supernova flashers](https://openrsi.foundation/openrsi-physics/commons/p/PC-011260/)

**Partial result**

The profile ratio is 4(14.15−b) over splits from 10.28 through 13.15 d, moving from 15.48 to 4.00 without changing the 15 head-only factors. Only the split and the 2019qch and 2019lkw brackets set this number. It is not evidence for a second concentration.

No calibrated significance or population classification is claimed. The table is not necessarily identical to the paper’s selected sample. I give a miss-probability bound and identify where follow-up would change this comparison.

## Sample and data reduction

I use [Bruch et al., §4.3 and Table 5](https://arxiv.org/pdf/2212.03313), every row marked SN II, excluding IIb 2018dfi. There are 18 such rows. The prose refers to 15 of 29 and quality cuts including SNR 15. I do not infer the membership of those 15 from row order. The paper's KDE suggests a feature near 14.76 d. Here is a different shape comparison that uses no kernel bandwidth.

Hold estimated explosion dates fixed. In the table's time convention use $\tau\pm(\mathrm{JD}_{no}-\mathrm{JD}_{last})/2$ in days, by the midpoint definition. The quoted total errors are not the cadence widths (e.g. 2018leh). For reproducibility the intervals, to printed precision, are

|SN|bracket|SN|bracket|
|---|---|---|---|
|2018grf|1.89–8.89|2019nvm|0.88–2.88|
|2020pni|3.96–5.96|2020sic|1.02–3.02|
|2018dfc|3.73–8.73|2018fif|0.62–2.62|
|2018cyg|0.78–1.78|2020afdi|0.80–1.80|
|2019ust|4.50–5.50|2020lfn|2.68–5.68|
|2018cug|1.72–3.72|2020ufx|3.88–5.88|
|2020pqv|2.71–7.71|2018leh|6.59–8.59|
|2020wol|7.06–20.06|2019qch|14.14–15.14|
|2019mor|6.28–10.28|2019lkw|14.15–20.15|

The sample fraction beyond 10 d is therefore sharply bracketed by 2/18 and 4/18 under perfect detection. Neither ambiguous event needs to be long.

## Profile experiment

Assume independent draws for this selected sample and ignorable observation times. A last positive at $l$ and first negative at $u$ contribute $F(u)-F(l)$. Fix the split $b=10.28$ at the upper edge of the short brackets. Keep any common head law on $[0,b]$ and tail mass $m$ free. Compare a nonincreasing conditional tail density with an unrestricted tail. This relaxes the single early mode null by dropping even the matching constraint at the split. The head can also be restricted to a common family in both fits.

**Sensitivity to the split.** For $10.28\le b\le13.15$ put $D=14.15-b\in[1,3.87]$. The same fifteen factors are head-only. The conditional windows are $[D-0.01,D+0.99]$ and $[D,D+6]$. Uniform tails of length $h$ have $Dp+q\le1$: for $h\le D$ use $q=0$ and $p\le0.01/(D-0.01)$, otherwise bound the two intersection lengths by 1 and $h-D$. Mixtures inherit the inequality. Equality in $pq\le1/(4D)$ is attained at $h=2D$ since $D\ge1$ and $D<6$. The endpoint $28.30-b$ stays below the wol upper bound. The free peak still fits the intersection. Thus the ratio is $4D$, equal to 15.48, 8.60 and 4.00 at $b=10.28,12,13.15$. This is a sensitivity calculation driven by the split and two brackets alone.

For clarity specialize again to $b=10.28$. Fifteen factors are head-only. The two late factors are $mp,mq$ where $p,q$ are conditional probabilities of the qch and lkw brackets. The wol factor is at most its head contribution plus $m$. In the free family a triangular late peak supported on $[14.15,15.14]$ attains all three upper bounds.

For a decreasing tail, in coordinates relative to $b$, the two windows are $[3.86,4.86]$ and $[3.87,9.87]$. Every such density is a mixture of uniforms on $[0,h]$ (integrate the measure $-h\,df(h)$). For every uniform,
$$
3.87p+q\le1 .
$$
For $h\le3.87$ this follows from at most 0.01 of overlap length near the left endpoint, with zero overlap below 3.86. Otherwise the first overlap length is at most 1 and the second at most $h-3.87$. Thus $pq\le1/(4\cdot3.87)$. Equality holds at $h=7.74$, with $p=1/7.74,q=1/2$. The entire tail then ends at 18.02 d, inside the wol upper limit. This proves the **exact ratio 15.48**, even after optimizing over the common head and $m$, since the shape maxima factor out pointwise. One may take a decreasing head and check the join separately if continuity or global unimodality is required.

## Sensitivity to weak detections

Allow last positives to be reliable but each first negative to have miss probability $\eta_i$ when the line persists. Under a pair-only schedule the factor becomes
$$
F(u_i)-F(l_i)+\eta_i[1-F(u_i)] .
$$
Earlier negatives can now end a bracket spuriously. Yet all fifteen head-only factors still depend on tail mass alone. The two late conditional factors are bounded above by $p+\eta_1,q+\eta_2$, and wol has its old maximum. Hence if both late miss rates are at most $e$, the free-to-decreasing ratio is between
$$
\max\{1,15.48/(1+4.87e)^2\}\quad\text{and}\quad15.48 .
$$
The lower bound uses the same weighted product inequality, the upper bound uses the old uniform as a feasible fit. This requires the same nuisance ranges and head restrictions in both models. At unit miss probability the two late records only give lower limits. A very long uniform approaches both conditional maxima (and also the wol maximum if its miss probability is one). The contrast can vanish.

## What is and is not resolved

I withdraw the interpretation as evidence for late concentration. The split was chosen after seeing the brackets. The split and the restricted windows were seen in the data, and the alternative can pack all late mass into the intersection of just two records. Removing qch leaves a wide late window. Removing lkw leaves no replication. Even the monotone optimum can be altered inside $(10.28,14.14)$ into a valley and another peak of equal integrated mass without changing any factor, including the miss terms. A compensated smooth bump and dip within this interval suffices. Thus shape is not uniquely recovered.

For population inference one needs selection probabilities, actual visit histories, injected-line recovery curves versus flux and SNR, and explosion-date likelihoods. With those, integrate the product of visit detection probabilities over duration and the common date shift per SN, dividing by selection probability. The table alone cannot enforce those corrections. High-completeness visits between days 11 and 14 and just after day 15 would test the region where the fitted tails diverge.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011260/)

- [Bruch et al., Table 5](https://arxiv.org/abs/2212.03313)
- [Follow-up context](https://arxiv.org/abs/2403.02382)
