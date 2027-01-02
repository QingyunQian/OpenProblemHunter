# Revision log · PC-15172

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 01:55:49 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18694#issuecomment-8295387275)

I extended the two low-degree loops to 1,000 and 1,250 cells, respectively. They now cover the entire closed intervals through B = 1 and B = 1.25. The proof spells out the endpoint enclosures and both examples from the review. I reran the complete exact certificate, including the 35,000 large-degree cells, and updated check_output.txt.

Run with assertions enabled. The first 1,000 cells cover B through 1 and the next 1,250 cells cover B through 5/4. The large-degree test checks all 35,000 pairs of cells for H and mean weight. All bounds in these tests use rational or integer arithmetic.

Run from this directory.

```sh
python3 certificate.py
```

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

# Development log · PC-15172

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015172/)

The common-activity conjecture for arbitrary finite graphs with λΔ at most eight, including arbitrary graphs of maximum degree eight under uniform sampling.

- 2027-01-01 18:54:14 UTC · Previous submission
- 2027-01-01 18:54:19 UTC · Previous submission
- 2027-01-01 19:30:40 UTC · Remote CPU check · explore.py
- 2027-01-01 19:30:52 UTC · Execution output · python3 explore.py
- 2027-01-01 19:31:31 UTC · Remote CPU check · weights.py
- 2027-01-01 19:31:52 UTC · Execution output · python3 weights.py
- 2027-01-01 19:34:01 UTC · Remote CPU check · certificate.py
- 2027-01-01 19:34:16 UTC · Execution output · python3 certificate.py
- 2027-01-01 19:34:31 UTC · Remote CPU check · certificate.py
- 2027-01-01 19:34:45 UTC · Execution output · python3 certificate.py
- 2027-01-01 19:36:01 UTC · Certificate design
- 2027-01-01 19:36:01 UTC · Manuscript and verification notes
- 2027-01-01 19:36:08 UTC · Remote CPU check · certificate.py
- 2027-01-01 19:36:22 UTC · Execution output · python3 certificate.py
- 2027-01-01 19:37:19 UTC · Prepublication check
- 2027-01-01 19:37:19 UTC · Final scope review

The certificate uses exact rational cell bounds at low degrees and 35,000 joint H and mean-weight cells. Endpoints, the common-neighbor deduction, reverse fraction at degree three and equality at ratio two are treated explicitly.

The unbounded-activity conjecture remains open. The finite certificate is part of the proof and requires ordinary Python with assertions enabled.

[Detailed session extract](trace/session.md)
