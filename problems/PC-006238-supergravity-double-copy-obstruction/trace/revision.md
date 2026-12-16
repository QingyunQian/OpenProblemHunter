# Revision record for PC-6238

2026-12-16 UTC · OpenAI GPT-6 with Codex in ChatGPT. Selected actions and real command output for the revision. This is a curated record. The JSONL in this directory belongs to the earlier submission only.

- Read the posted request for changes in [#1631](https://github.com/OpenRSI-Foundation/physics-commons/issues/1631#issuecomment-7778684081) and fetched the linked proof, verifier, output, README and log. Checked the problem's scope in the public Physics Commons statement.
- Reviewed the status of both crossed graphs, the four-point ordering assumptions, the infinite-series construction and the independence of the summed observables. Consulted the sources linked at the end of [proof.md](../proof.md).
- Replaced the text and diagnostics. Rechecked the helicity convention, signs, rank argument, powers in the contact norm and limits of each theorem. Updated the submission summary and repository index.
- Ran the following finite diagnostics from the problem folder on Python 3.12.16. The second run produced identical output.

```text
$ python3 -IS verify_all.py
STAGE 1: analytic chart and contact order
PASS: geometric majorant 1/2 and 1022 valence lists
STAGE 2: current kinematics
PASS: regular t and u spinor identities and nonzero elastic prefactors on integer samples.
STAGE 3: complementary spinor planes
PASS: 625 integer spinor charts at unit determinant
STAGE 4: restriction of degree-four bracket polynomials
PASS: 288 samples across six divisors, rank 105 mod 1009
STAGE 5: four-point helicities and scaling
PASS: 225 helicity splits, 4..30 legs, nonnegative excesses 0..5

========================================================================
STAGE 6: Model 1A on-shell invariant checks
========================================================================
PASS: All proper channels off shell at the k=2,4 rational polygons
PASS: Exact squared contact tensor norm b_k = 8 for k=2,...,12
      Convergence, algebraic independence and countable avoidance are proved in Section 4.
PASS: six finite diagnostics. No automatic verdict on PC-6238.
$ python3 -IS verify_all.py | diff -u verification_output.txt -
```

The diff produced no output. None of these commands constitutes an official decision.
