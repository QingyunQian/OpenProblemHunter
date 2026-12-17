# Computational excerpts

The following commands correspond to the included search outputs. See [the log](../log.md) for the earlier discarded trials.

```sh
python3 -B fit28.py 1000 8000 18 20 22 > ev.log
python3 -B fit28.py 1000 950 25 > odd25.log
python3 -B export28.py > export.log
python3 -IS xy_verify.py > output.txt
```

[Even run](ev.log) · [Odd run](odd25.log) · [Export](export.log) · [Exact results](../output.txt). Each result line starts with depth, iteration count and LSQR flag. Floating point values are diagnostic.

On a separate CPU host, the second check ran as follows.

```text
$ python3 -BIS audit.py
odd.txt.gz 609504 139893786157007282589908 18188603970479513205973732
even.txt.gz 213797 22381828940286293012781004 3098771352521152380
Both integer identities verified by orbit totals.
```

The direct run with `python3 -OIS xy_verify.py` compared equal to [output.txt](../output.txt).
