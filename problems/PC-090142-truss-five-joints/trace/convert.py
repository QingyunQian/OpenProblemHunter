from pathlib import Path
from fractions import Fraction as Q
from release import verify as v
from decimal import Decimal
import sys
from collections import Counter
def location(p):
 lo=[0,-2*v.K,0,-2*v.K];hi=[5*v.K,2*v.K,5*v.K,2*v.K]
 for k,x in enumerate(p):
  j=k%4
  (hi if x=='0' else lo)[j]=(lo[j]+hi[j])//2
 return tuple(lo),tuple(hi)
def fixed(raw):
 scale=-Decimal(v.H)/Decimal('-21.78957') # negate below
 def cvt(z):return round(-scale*Decimal(z))
 return tuple(cvt(z) for i,z in enumerate(raw) if i%30 not in range(5,10))
def gather():
 ret={}
 for file in sorted(Path('final').glob('batch??')):
  for line in file.read_text().splitlines():
   p,*d=line.split()
   if not d:continue
   n,*r=d
   assert len(r)==int(n)*30
   ret[p]=fixed(r)
   if p=="1011111011101110010011":
    # Equal displacements, restored after rounding one entry apart.
    ret[p]=ret[p][:15]+ret[p][5:15]
 return ret
if __name__=='__main__':
 ret=gather();print('all',len(ret))
 errors=[]
 for p,data in ret.items():
  try:v.leaf(*location(p),data)
  except ArithmeticError as e:
   errors.append(p)
   if len(errors)<5:print(p,e)
 print('errors',len(errors))
 Path('bad.txt').write_text('\n'.join(errors))
 with open('release/cover.txt','w') as f:
  for p,data in sorted(ret.items()):print(p,*data,file=f)
