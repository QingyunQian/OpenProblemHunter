# PC-91162 · Research log

I checked the original packing and focusing bounds of Zhang and Cui and formulated a cell problem retaining the two end offsets of every cut facet. The first counting issue was that a fixed grid can cut every very short facet. Averaging a common translation controls the total without any regularity of the aiming law. In the converse construction, shortening the later interval gives a uniform margin as long as the earlier control law is restricted in place. Reserving a low-load row group allows the unserved parts of every time bin to be filled exactly. I checked all three capacity inequalities and also bounded the cost error directly by differentiating the physical length.

**Endpoint correction.** On returning to the benchmark I found that the increasing assignment used in Section 6 of the original proposal pairs the largest values of both decreasing factors. I had incorrectly cited its endpoint consequence in my closing sentence. I instead bounded the occupied viewing range for every time prefix. The maximizing ranges for height in viewing coordinates grow at both ends, giving a recovery with two facets per bin. The finite deficit follows by testing each prefix against the ceiling at the start of the current facet. I checked the analytic integral and four actual layouts by interval arithmetic. I then used the variable-count convexity argument of Titov with a common extraction scale to propagate the prefix bound into a global regularity estimate.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
