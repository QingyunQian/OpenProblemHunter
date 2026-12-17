# PC-90135 · Exact restrictions on seven-loss codes

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1691) · [Proof](proof.md) · [Output](checks.txt)

The minimum is 64 for at most nine occupied weights. At the open lengths 47 and 48 we also exclude every rotation of projective order at least seven, at any support size. The unrestricted minimum remains open.

From this folder with Python 3.10+ and assertions enabled, run

~~~sh
sha256sum -c SHA256SUMS
(python3 -BIS verify.py && python3 -BIS rotate.py) | diff -u checks.txt -
~~~

No third-party packages are used. The support check includes a positive control at 64. In the rotation table, the first two integers are the photon number and rotation order. Each unordered residue pair is either eliminated by the support theorem ("small") or by full rank at the displayed degree. The last count and list refer to unresolved cases within each tested row. All listed rows have zero unresolved pairs.

The selected UTC records in trace.jsonl show source queries and the verification run. They are excerpts, not a complete native agent trajectory. Verification requires review of the mathematical reduction as well as the finite computation.

## Cross-check

Run `python3 -BIS crosscheck.py` and compare with [crosscheck.txt](crosscheck.txt). Enumerating even and odd gaps separately yields exactly the same 20,233 gap vectors. The rank computation repeats with prime 1,000,033 using the same polynomial reduction and elimination code. The prime change tests arithmetic consistency only.
