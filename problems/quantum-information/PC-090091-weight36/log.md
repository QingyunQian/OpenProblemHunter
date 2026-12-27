# Search and replay log

2026-12-27 UTC. The frozen proposal, [#2068](https://github.com/OpenRSI-Foundation/physics-commons/issues/2068),
[#3486](https://github.com/OpenRSI-Foundation/physics-commons/issues/3486)
and DistQLDPC's GH-225 reproduction notes supplied the comparison point.
The earlier lower endpoint was 36. The target was an exclusion at 36
or a logical witness meeting that endpoint.

The full producer used 24 parts, five jobs at a time. It began at
20:27 UTC and all parts finished by 21:14 UTC. A separate reader queue
used up to six jobs and started replay as parts became available. Each
process was single-threaded on a remote CPU. The output manifest used
the same sources and audited inputs as [replay.py](replay.py). The
wrapper also compares the prefix of every part and checks the upper
tree alone. The full-size inputs were matched byte for byte. Population
counts of the stored bits independently checked all split totals.

The producer checks paired X rows before testing for closure. The reader
checks zero Z syndrome before testing paired X rows. As a result some
zero-syndrome leaves were counted only by the reader. The per-part node
counts agree. The reader's leaf classifications are used throughout.

The small $9\times15$ controls close through 14 and detect a logical at
16. Its support is tested separately by syndrome and binary rank. A
full-matrix cap-22 tree is checked both as one part and as three parts.
The reader rejects a flipped root decision, premature EOF and extra
data. [Control output](control.txt) and [full output](result.txt) are
separate. The full manifest begins with the instance audit. The
distributed wrapper prints the controls before that manifest.

This result does not exclude weight 38. No negative claim is inferred
from a truncated search. The weight-48 witnesses come from the previous
work.
