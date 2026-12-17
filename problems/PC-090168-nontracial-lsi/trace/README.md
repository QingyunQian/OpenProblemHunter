# PC-90168 · Development of the weighted block estimate

[Machine-readable events](session.jsonl) · [Proof and reproduction](../README.md)

Read [the guide to (1), (4) and (5)](derivation.md) alongside the events. The three proof.md entries are the three successive draft sections. The separate smoke run includes a failed invocation of independent.py from a scratch directory. Both the earlier two-certificate run and the later combined run succeeded.

The JSON lines are a scoped export of the original Codex work, ordered by UTC. File content is taken from the original tool inputs. Commands are shortened to the scientific invocation, with machine-specific wrappers removed. Output times are the times of the corresponding tool returns. The progress excerpts retain the original Chinese and add an English translation. Unrelated work, personal information, private messages and orchestration are excluded. The export covers recorded events and does not fill gaps between them. Any later annotations are outside the historical events.

## Earlier Selected execution records

Edited excerpts from the Codex-assisted work on 17 December 2026. Commands use relative paths. Machine identifiers and unrelated session material have been removed. This is a selection of tool records, not a full session export.

## Scalar exploration

A scratch calculation compared two choices of the interpolation bound. The line below gives the ratio parameter, interval endpoint, approximate minimizer, approximate normalized minimum, near-zero and endpoint values, and the near-zero value when replacing the slope by the interval endpoint.

~~~text
$ python3 try.py | grep '^2 '
2 1.333 1.3333 0.09441 0.22554 0.09441 -0.41348
~~~

This line documents an exploratory comparison. The scratch optimizer is omitted. The final bound and exact checks are self-contained.

## Continuous-domain proofs

~~~text
$ python3 -IS verify.py
verified rectangles 1848
outside domain 184
maximum depth 7
minimum certified margin rounded down to 1e-9 units 190589
$ python3 -IS independent.py
Jensen check passed on 1650 rectangles
~~~

The two methods use distinct integral estimates and subdivisions. See [Section 6](../proof.md) and the saved [output](../proof-checks.txt).

## Optional numerical diagnostic

~~~text
$ python3 smoke.py
saturation tests 160 complex rectangular perturbations 1280
~~~

The sampling seed and dimensions are in [smoke.py](../smoke.py).
