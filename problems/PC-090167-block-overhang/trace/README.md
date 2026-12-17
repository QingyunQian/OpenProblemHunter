# Selected execution records

Edited Codex tool excerpts from 17 December 2026. Paths are shortened and private details omitted. This is a selection of reproducibility records, not a full session export.

The [assignment comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/1781#issuecomment-7795420018) supplied PC-90167. The [pilot search report](https://github.com/yuema137/physics-commons-tasks/blob/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang/docs/pilot-searches.md) and the internal pilot were inspected before construction.

Exploratory large-stack runs, with private paths removed.

~~~text
$ python3 -u sl67.py 1
L1 35 9.5514814 err 9.38741 LP 9.38741 time 2.697
$ python3 -u ip2.py 1
i1 52 9.75505843 1m3.5e-11 pr3.7e-12 du0.00019 avg1e-10 mu1e-10 4.55s
~~~

[Iteration output](iteration1000.txt) · [Small-stack screen](screen100.txt). The exploratory filenames above refer to development versions. The final generator combines the selected profiles with the sparse search and force correction.

Clean run of the archived programs and unmodified checker, with the two output files linked below.

~~~text
$ python3 generate.py
100 173 2626167567/625000000
1000 1885 97550584339/10000000000
$ python3 -IS audit.py
100 levels 24 contacts 173 reach 2626167567/625000000 margin 54305928443/2500000000000 PASS
1000 levels 102 contacts 1885 reach 97550584339/10000000000 margin 1550584339/10000000000 PASS
$ python3 -IS verifier/check.py n100 --expect-n 100
exit 0
$ python3 -IS verifier/check.py n1000 --expect-n 1000
exit 0
~~~

[100-block JSON verdict](../n100.txt) · [1000-block JSON verdict](../n1000.txt). Both verdicts and both regenerated certificates matched the archived files using `cmp`.
