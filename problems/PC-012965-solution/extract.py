# SPDX-License-Identifier: Apache-2.0
"""Optional reconstruction of the count vector using the NLTK archives."""
import re,zipfile,hashlib
from pathlib import Path
from collections import Counter
sha={"brown":"9b275f9b3b95d7bd66ccfb7cd259f445a13bbe5d1f4107aba09fd3e8364bafa6",
     "gutenberg":"2d3c3ab548c653944310f37f536443ec85d0a0ad855fcae217a0c9efdce2d611"}
for name,digest in sha.items():
    assert hashlib.sha256(Path(name+".zip").read_bytes()).hexdigest()==digest
vocab=Counter()
with zipfile.ZipFile("gutenberg.zip") as z:
    for f in z.namelist():
        if f.endswith(".txt"): vocab.update(re.findall(rb"[a-z]+",z.read(f).lower()))
keys=sorted(vocab,key=lambda v:(-vocab[v],v))[:4096]
counts=Counter()
with zipfile.ZipFile("brown.zip") as z:
    fs=[n for n in z.namelist() if re.fullmatch(r"brown/c[a-z]\d\d",n)]
    assert len(fs)==500
    for f in fs:
        for token in z.read(f).lower().split():
            counts.update(re.findall(rb"[a-z]+",token.rsplit(b"/",1)[0]))
print(" ".join(str(counts[k]) for k in keys))
