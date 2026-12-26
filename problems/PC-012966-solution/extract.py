# SPDX-License-Identifier: Apache-2.0
"""Optional extraction of anonymized, unordered count arrays from Brown."""
import base64,hashlib,re,zlib,zipfile
from collections import defaultdict
from pathlib import Path
import numpy as np
def classify(w,t):
    if t in {'at','dt','dti','dts','dtx'}:
        for slot,seq in enumerate(["the","a an","this that these those",
                                   "no every some any each another","either neither"]):
            if w in seq.split():return 0,slot
        return 0,9
    if t in {'in','cs'}:
        if t=='cs':return 1,1
        if w in 'in on at by with of to for from'.split():return 1,0
        return 1,2
    if t=='md':
        if w in 'may must can could will would shall should might'.split():return 2,0
        if w in 'dare need ought'.split():return 2,1
        return 2,9
    if t=='nn':return 3,0
    if t in {'vbn','ben','hvn'}:return 4,int(t!='vbn')
    if t in {'vbz','bez','doz','hvz'}:return 5,int(t!='vbz')
    return 6,0

digest='9b275f9b3b95d7bd66ccfb7cd259f445a13bbe5d1f4107aba09fd3e8364bafa6'
assert hashlib.sha256(Path("brown.zip").read_bytes()).hexdigest()==digest
cnt=defaultdict(lambda:[0,0,0])
with zipfile.ZipFile("brown.zip") as z:
    fs=sorted(f for f in z.namelist() if re.fullmatch(r"brown/c[a-z]\d\d",f))
    assert len(fs)==500
    for i,f in enumerate(fs):
        for tok in z.read(f).decode('latin1').lower().split():
            w,t=tok.rsplit('/',1)
            if not re.fullmatch('[a-z]+',w):continue
            c,s=classify(w,t.split('-')[0])
            cnt[w,c,s][[0,1,0,2][i%4]]+=1
labels=sorted(set(w for w,c,s in cnt),key=lambda s:hashlib.sha256(s.encode()).digest())
num={w:i for i,w in enumerate(labels)}
a=sorted([num[w],c,s,*v] for (w,c,s),v in cnt.items())
mat=np.array(a,dtype='<u4')
print(mat.shape,mat[:,3:].sum(axis=0))
print(hashlib.sha256(mat.tobytes()).hexdigest())
# Store first differences of word IDs (word strings and document order omitted).
mat[1:,0]=np.diff(mat[:,0])
assert mat.max()<65536
encoded=base64.encodebytes(zlib.compress(mat.astype('<u2').T.tobytes(),9))
Path("features.txt").write_bytes(encoded)
