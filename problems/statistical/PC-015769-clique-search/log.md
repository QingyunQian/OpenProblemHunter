# PC-15769 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 03:10 UTC, consulted the official statement in the Commons snapshot and searched for the cited random-clique sampling and maximum-clique result. Read [Theorem 3.7 and its proof](https://arxiv.org/pdf/2611.28307#page=13). The missing hypothesis was a distributional guarantee on the output of a search procedure.
- The reduction developed here projects the conditional distribution of the remaining edge bits onto a hidden random induced subgraph. The normalized conditional likelihood is the projected density. The projection loses all but a fraction at most p of its relative entropy. The large-clique transfer uses both possible maximum sizes, including the case in which the upper one has bounded mean.
- At 03:11:17 UTC ran `python3 verify.py` on a remote CPU (the transferred file was named verify15769.py). The exact five-vertex check uses all graphs and all relabelings, favoring edges with the fewest common neighbors. It compares direct enumeration of the refreshed graph against the projected likelihood for both choices of the extra block vertex, conditioning on a fixed complete triple.

```
extra 3 graphs 128 q 1023/5120 TV 2257/12276
extra 4 graphs 128 q 1023/5120 TV 2257/12276
PASS
```

The finite test checks one identity. All asymptotics are proved analytically. No implementation of the hypothetical efficient clique finder is assumed available for the test.
