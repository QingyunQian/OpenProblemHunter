"""Alternate implementation on the smallest shard of each pair and one long query."""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from dispatch import jobs

if not __debug__:
    raise RuntimeError("Enable assertions")


def generate():
    code=Path('previous.cpp').read_text()
    p=sum(1<<i for i in [20,19,17,16,14,11,10,9,6,4,3,1,0])
    rem=(1<<41)-1
    other=0
    while rem:
        d=rem.bit_length()-p.bit_length()
        assert d>=0
        rem^=p<<d
        other^=1<<d
    assert p!=other and other.bit_length()==21
    code=code[:code.index('constexpr unsigned mod=')]+f'constexpr unsigned mod={other}u;\n'+code[code.index('unsigned rem(W'):]
    code=code.replace('int weight=0;',"""if(str[first]<='4'){
   for(int j=0;j<8;j++)if(str[j]>'0'&&str[j]<=str[first])first=j;
  }
  int weight=0;""")
    code=code.replace('W chunk=1<<24','W chunk=1<<27')
    code=code.replace('0x9e3779b97f4a7c15ULL','0xd6e8feb86659fd93ULL')
    code=code.replace('while(s){int k=high(s);','while(s){int k=W(s)?countr_zero(W(s)):64+countr_zero(W(s>>64));')
    code=code.replace('piv[high(s)]','piv[W(s)?countr_zero(W(s)):64+countr_zero(W(s>>64))]')
    code=code[:code.index('void join(')]+"""
void join(const Product &query,W base){
 auto less=[](Item x,Item y){return x.key<y.key;};
 for(int b=0;b<K;b++){
  auto &l=leftBins.part[b],&r=rightBins.part[b];
  if(!base)sort(l.begin(),l.end(),less);
  sort(r.begin(),r.end(),less);
  size_t i=0;
  for(auto x:r){
   while(i<l.size()&&l[i].key<x.key)i++;
   for(size_t t=i;t<l.size()&&l[t].key==x.key;t++)compare(query,base+x.id,l[t].id);
  }
 }
}
"""+code[code.index("template<bool probe>"):]
    return code


def subset(w):
    work=jobs(w)
    best={}
    for i,(n,f,g,lo,hi) in enumerate(work):
        best[f,g]=min(best.get((f,g),(n,i)),(n,i))
    assert len(best)==28
    selected={i for n,i in best.values()}
    selected.add(next(i for i,(n,*rest) in enumerate(work) if 10**9<n<1100000000))
    return [(i,*work[i]) for i in sorted(selected)]


def replay(w,n):
    with TemporaryDirectory() as tmp:
        src=Path(tmp)/'other.cpp'
        src.write_text(generate())
        binary=Path(tmp)/'other'
        subprocess.run(['g++','-std=c++20','-march=native','-O3',
                        '-D_GLIBCXX_ASSERTIONS',src,'-o',binary],check=True)
        def part(job):
            i,size,f,g,lo,hi=job
            r=subprocess.check_output([binary,*map(str,(w,f,g,lo,hi))],text=True)
            a,b,k,q,c,x,y,z=map(int,r.split())
            assert (a,b,k,q+c)==(f,g,hi-lo,size)
            return [i,f,g,lo,hi,k,q,c,x,y,z]
        with ThreadPoolExecutor(n) as pool:
            for row in pool.map(part,subset(w)):
                print(*row,flush=True)


if __name__=='__main__':
    replay(int(sys.argv[1]),int(sys.argv[2]))
