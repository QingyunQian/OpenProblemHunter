def check(value):
    if not value: raise ArithmeticError("test failed")

# Standalone upper and lower certificates for PC-90831. Python 3.10+, g++ 13.
# Integer-scaled witnesses in data.txt come from Jiewen Wang's dev.json,
# revision fba8c37811a07e0bbe3f1b5dad46887f76405451. See proof.md.
from pathlib import Path
import hashlib
def records():
    b=Path(__file__).with_name("data.txt").read_bytes()
    check(hashlib.sha256(b).hexdigest()=="78e233146570b2e9a924c080c74f455b19d7f047373561e39f9cc41f901a62f4")
    a=[]
    for line in b.decode().splitlines():
        i,ch,*vec=line.split()
        a.append((int(i),ch,tuple(map(int,vec))))
    order=[i for i,ch,row in a[:54]]
    check(sorted(order[:27])==list(range(27,54)))
    check(sorted(order[27:])==list(range(27)))
    check([(i,ch) for i,ch,row in a]==[(i,ch) for ch in "dq" for i in order])
    return a
DATA=records()
BITS=0
def size(p,q):
    if p==0 and q in (8,10):
        return 108
    if (p==0 and q in (4,6,7,9)) or (p==1 and q in (6,8)):
        return 54
    return 27
CPP=r"""
// C++20. Endpoints represent [l,h] times 2^e. Signed right shift
// in C++20 rounds toward negative infinity, used for outward rounding.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using I = int64_t;
using U = __int128_t;
struct V { I l,h; int e; };
const I M = (I(1)<<56);
inline V average(V a,V b) {
    // Both input magnitudes are bounded by 2^56.
    if (a.e<b.e) swap(a,b);
    int k=min(60,a.e-b.e);
    I l=a.l+(b.l>>k), h=a.h-((-b.h)>>k);
    // Preserve all available bits if the numerator is small.
    if (l>=-M && h<=M) return {l,h,a.e-1};
    return {l>>1,-((-h)>>1),a.e};
}
using Table=vector<V>;
using Pair=pair<Table,Table>;
int N;
int sign_of(const Table& a){
    if(a.front().l>0) {
        for(auto v:a) if(v.l<=0) return 0;
        return 1;
    }
    if(a.front().h<0) {
        for(auto v:a) if(v.h>=0) return 0;
        return -1;
    }
    return 0;
}
int edge(const Table& a) {
    bool pos=true,neg=true;
    for(int i=0;i<N;i++){
        pos &= a[i*N].l>0;
        neg &= a[i*N].h<0;
    }
    return int(pos)-int(neg);
}
void split(const Table& a,Table& L,Table& R,bool col){
    L.resize(N*N); R.resize(N*N);
    V v[32];
    int s=col?1:N;
    for(int i=0;i<N;i++){
        int base=col?i*N:i;
        for(int j=0;j<N;j++)v[j]=a[base+s*j];
        for(int j=0;j<N;j++){
            L[base+s*j]=v[0]; R[base+s*(N-1-j)]=v[N-1-j];
            for(int k=0;k<N-1-j;k++)v[k]=average(v[k],v[k+1]);
        }
    }
}

int leaves,prunes,height;
void visit(I x,I X,int r,I v,I Vv,int h,U mask,const vector<Pair>& rows,int side,const vector<int>& ids){
    // x/256/2^r to X/256/2^r.  y = 1 + side * [v,Vv]/2^h.
    // Side -1 is stored with the distance increasing, like side +1.
    auto margin=[](U m){
        int td=int(m&((U(1)<<27)-1));
        int rd=int((m>>27)&((U(1)<<27)-1));
        int tq=int((m>>54)&((U(1)<<27)-1));
        int rq=int(m>>81);
        return min({__builtin_popcount(td)-10,
                    max(__builtin_popcount(td),__builtin_popcount(rd))-11,
                    max(__builtin_popcount(td|tq),__builtin_popcount(rd|rq))-14});
    };
    auto emit=[&](U m){
        cout<<side<<' '<<x<<' '<<X<<' '<<r<<' '<<v<<' '<<Vv<<' '<<h;
        for(int j=0;j<4;j++)cout<<' '<<int((m>>(27*j))&((U(1)<<27)-1));
        cout<<'\n';
    };
    int score=margin(mask);
    height=max(height,r+h);
    U Ymax=(U(1)<<h)+(side>0?Vv:-v);
    U Ymin=(U(1)<<h)+(side>0?v:-Vv);
    if (Ymax*(U(256)<<r) < (U(x)<<h) ||
        (U(x)<<h)+Ymin*(U(256)<<r) > (U(512)<<(r+h))){
        emit(0);leaves++; prunes++; return;
    }
    vector<int> need;
    for(int i=0;i<(int)rows.size();i++){
        int a=sign_of(rows[i].first),b=sign_of(rows[i].second);
        if(a*b==1){ mask |= U(1)<<ids[i];score=margin(mask); }
        if(score>=0) {emit(mask);leaves++;return;}
        if(a*b==0)need.push_back(i);
    }
    if (score+(int)need.size()<0 || r>=51 || h>=60)
        {cerr<<"uncertified "<<side<<' '<<x<<' '<<X<<' '<<r<<' '<<v<<' '<<h<<' '<<score<<' '<<need.size()<<endl;exit(1);}
    bool col = X<=2*x && U(Vv-v)*x>U(X-x)*v;
    if(v==0){
        U edgeMask=mask;
        for(int i:need)if(edge(rows[i].first)*edge(rows[i].second)==1)edgeMask |= U(1)<<ids[i];
        col=(margin(edgeMask)>=0);
    }
    if (side<0 && 2*v>=(I(1)<<h)) col=(h<=r+1);
    vector<int> next;
    for(int i:need) next.push_back(ids[i]);
    vector<Pair> L(need.size()),R(need.size());
    for(int k=0;k<(int)need.size();k++){
        const auto &z=rows[need[k]];
        split(z.first,L[k].first,R[k].first,col);
        split(z.second,L[k].second,R[k].second,col);
    }
    if(col){
        visit(x,X,r,2*v,v+Vv,h+1,mask,L,side,next);
        visit(x,X,r,v+Vv,2*Vv,h+1,mask,R,side,next);
    }else{
        visit(2*x,x+X,r+1,v,Vv,h,mask,L,side,next);
        visit(x+X,2*X,r+1,v,Vv,h,mask,R,side,next);
    }
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int p,q,k;
    while(cin>>p>>q>>k){
        N=1+p*q+max(p,q);
        if(N<1||N>31||k<3||k>108) return 1;
        leaves=prunes=height=0;
        for(int side:{-1,1}){
            vector<Pair> rows(k);
            for(auto& z:rows)for(Table* t:{&z.first,&z.second}){
                t->resize(N*N);
                for(auto& w:*t)
                    if(!(cin>>w.l>>w.h>>w.e)||w.l < -M||w.h > M||w.h<w.l||
                       w.e<0 || w.e>10000)return 1;
            }
            vector<int> ids;
            for(int i=0;i<k;i++)ids.push_back(i);
            visit(1,256,0,0,1,0,0,rows,side,ids);
        }
        cout<<p<<' '<<q<<' '<<leaves<<' '<<prunes<<' '<<height<<endl;
    }
}
"""
from math import comb, factorial
from fractions import Fraction
from functools import lru_cache
def entry(line):
    v=list(map(Fraction,line))
    # Use a common scale for all coefficients and both endpoints.
    import math
    scale=5*math.lcm(*(f.denominator for f in v))
    return [int(f*scale) for f in v]

def pair(a,E,p,q):
    # Fraction-free elimination on the q Toeplitz rows and one
    # evaluation row, carried out as q columns and two RHS instead.
    sums=[sum(a[:max(0,p+1-j)]) for j in range(q+1)]
    m=[[a[i-j] if i>=j else 0 for i in range(p+1,p+q+1)] +
       [sums[j]-4*E//5, sums[j]-6*E//5] for j in range(q+1)]
    last=sgn=1
    for k in range(q):
        if not m[k][k]:
            u=next((i for i in range(k+1,q+1) if m[i][k]),None)
            if u is None:
                return 0,0
            m[k],m[u]=m[u],m[k]
            sgn=-sgn
        t=m[k]
        b=t[k]
        for i in range(k+1,q+1):
            z=m[i]
            r=z[k]
            for j in range(k+1,q+2):
                z[j],rem=divmod(b*z[j]-r*t[j],last)
                check(rem==0)
        last=b
    return sgn*m[q][q],sgn*m[q][q+1]

@lru_cache(None)
def mat(D,hi):
    # Lagrange nodes 0,...,D. hi=0 for x or +/-1 for y.
    cols=[]
    for k in range(D+1):
        row=[(-1)**(D-k)*comb(D,k)]
        for j in range(D+1):
            if j!=k:
                a,b=(1-256*j,256*(1-j)) if hi==0 else (1-j,1+hi-j)
                nxt=[0]*(len(row)+1)
                for i,t in enumerate(row):
                    nxt[i]+=a*t
                    nxt[i+1]+=b*t
                row=nxt
        cols.append(row)
    return [[c[i]*(factorial(D)//comb(D,i)) for c in cols] for i in range(D+1)]

def apply(B,M):
    # Act on each column and transpose.
    return [[sum(t*v for t,v in zip(r,col)) for r in M] for col in zip(*B)]

@lru_cache(100000)
def co(row,x,y):
    # Horner expansion in 6xy*t / ((1-(1-x)t)(1-(1-y)t))
    z=[0]
    a,b=2-x-y,(1-x)*(1-y)
    for c in row[-2::-1]:
        nxt=[0]
        for v in z:
            nxt.append(6*x*y*v+a*nxt[-1]-(b*nxt[-2] if len(nxt)>=2 else 0))
        nxt[0]=c
        z=nxt
    return z

def charts(p,q,row):
    D=p*q+max(p,q)
    A,B=[],[]
    for x in range(D+1):
        r,s=[],[]
        for y in range(x):
            r.append(A[y][x])
            s.append(B[y][x])
        for y in range(x,D+1):
            u,v=pair(co(row,x,y),row[-1],p,q)
            r.append(u)
            s.append(v)
        A.append(r)
        B.append(s)
    C=[apply(H,mat(D,0)) for H in (A,B)]
    return [[apply(H,mat(D,side)) for H in C] for side in (-1,1)]


def encode(v):
    global BITS
    BITS=max(BITS,abs(v).bit_length())
    e=max(0,abs(v).bit_length()-56)
    return f"{v>>e} {-((-v)>>e)} {e}"

def stream(p,q,rows):
    pool=[charts(p,q,row) for row in rows]
    independent(p,q,rows[0],pool[0])
    yield f"{p} {q} {len(rows)}"
    for i in (0,1):
        for charts_pair in pool:
            for chart in charts_pair[i]:
                for row in chart:
                    yield ' '.join(map(encode,row))

def independent(p,q,row,T):
    # Alternative expansion by the binomial theorem.
    # Test both polynomial charts at their centers with rational arithmetic.
    D=p*q+max(p,q)
    for sign,AB in zip((-1,1),T):
        x,y=Fraction(257,512),1+Fraction(sign,2)
        a=[row[0]]
        for n in range(1,p+q+1):
            a.append(sum(row[k]*(6*x*y)**k*sum(
                comb(k+i-1,i)*comb(n-i-1,n-k-i)*(1-x)**i*(1-y)**(n-k-i)
                for i in range(n-k+1)) for k in range(1,n+1)))
        for factor,B in zip((4,6),AB):
            # Direct determinant of the non-transposed evaluation matrix.
            m=[[Fraction(a[i-j]) if j<=i else Fraction()
                for j in range(q+1)] for i in range(p+1,p+q+1)]
            m.append([Fraction(sum(a[:max(p+1-j,0)])-factor*row[-1]//5)
                      for j in range(q+1)])
            det=1
            for k in range(q+1):
                pivot=next((i for i in range(k,q+1) if m[i][k]),None)
                if pivot is None:
                    det=0
                    break
                if k!=pivot:
                    m[k],m[pivot]=m[pivot],m[k]
                    det=-det
                det*=m[k][k]
                for i in range(k+1,q+1):
                    w=m[i][k]/m[k][k]
                    for j in range(k+1,q+1):
                        m[i][j]-=w*m[k][j]
            mid=sum(comb(D,i)*comb(D,j)*B[i][j]
                    for i in range(D+1) for j in range(D+1))
            check(det*256**D*factorial(D)**4*4**D==mid)

def provenance(path):
    import json, hashlib
    data=path.read_bytes()
    check(hashlib.sha256(data).hexdigest()==
        "575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620")
    dev=json.loads(data,parse_float=str)
    check(sum(z['geom']=='tilt' for z in dev)==27)
    for i,ch,row in DATA:
        z=dev[i]
        check(z['geom']==('tilt' if i>=27 else 'rect'))
        c=z['coeff'][ch][:]
        if i>=27 and ch=='d':
            c[1]='0'
        check(tuple(entry(c+[z['exact']['6'][ch]]))==row)

def witnesses(rows):
    F=Fraction
    for q,x,y,claimed in [
        (10,F(39,256),F(465,256),(15,13,13,13)),
        (8,F(25,128),F(111,64),(16,16,11,16)),
        (10,F(1364633,8388608),F(22847017,16777216),(17,5,15,5))]:
        s,c=(1-y)/(1-x),6*x*y/(1-x)
        check(0<x<1 and -1<=s<=1 and F(1,20)<=c<=100)
        # [0/q] is the reciprocal of the truncated reciprocal series.
        passed=[set() for j in range(4)]
        for i,row in enumerate(rows):
            a=co(row,x,y)
            check(a[0]>0)
            h=[F(1,a[0])]
            for j in range(1,q+1):
                h.append(-sum(a[k]*h[j-k] for k in range(1,j+1))/a[0])
            if sum(h)!=0 and abs(1/sum(h)/row[-1]-1)<=F(1,5):
                passed[i//27].add(i%27)
        td,rd,tq,rq=passed
        counts=tuple(map(len,(td,rd,td&tq,rd&rq)))
        print("witness [0/%d]"%q,"s",s,"c",c,"counts",counts)
        check(counts==claimed)

def run():
    from pathlib import Path
    import argparse, hashlib, subprocess, tempfile
    parser=argparse.ArgumentParser()
    parser.add_argument('--audit',type=Path)
    parser.add_argument('--write-cover',type=Path)
    opt=parser.parse_args()
    if opt.audit:
        provenance(opt.audit)
    rows=[row for i,ch,row in DATA]
    check(all(len(row)==12 and row[-1]>0 and row[-1]%5==0 for row in rows))
    check(all(row[1]==0 for row in rows[:27]))
    witnesses(rows)
    cover=bytearray()
    H=total=pruned=0
    with tempfile.TemporaryDirectory() as work:
        source=Path(work)/'verify.cpp'
        binary=Path(work)/'verify'
        source.write_text(CPP)
        subprocess.run(['g++','-O3','-std=c++20',str(source),'-o',str(binary)],check=True)
        for n in range(11):
            for q in range(n+1):
                p=n-q
                payload='\n'.join(stream(p,q,rows[:size(p,q)]))+'\n'
                verified=subprocess.run([str(binary)],input=payload,text=True,
                    stdout=subprocess.PIPE,check=True).stdout.splitlines()
                P,Q,num,prune,depth=map(int,verified.pop().split())
                check((p,q)==(P,Q) and len(verified)==num)
                H=max(H,depth)
                total+=num
                pruned+=prune
                area={-1:0,1:0}
                empty=0
                for leaf in verified:
                    side,x,X,r,v,V,h,*m=map(int,leaf.split())
                    check(0<=r<=51 and 0<=h<=60 and r+h<=depth)
                    check(X-x==255 and V-v==1 and 0<=v<V<=2**h and
                          2**r<=x<X<=256*2**r)
                    area[side]+=1<<(depth-r-h)
                    check(len(m)==4 and all(0<=w<(1<<27) for w in m))
                    check(not any(m[size(p,q)//27:]))
                    if any(m):
                        td,rd,tq,rq=m
                        check(td.bit_count()>=10)
                        check(max(td.bit_count(),rd.bit_count())>=11)
                        check(max((td|tq).bit_count(),(rd|rq).bit_count())>=14)
                    else:
                        empty+=1
                        lo,hi=sorted((2**h+side*v,2**h+side*V))
                        check(hi*256*2**r<x*2**h or
                              x*2**h+lo*256*2**r>512*2**(r+h))
                    cover.extend(f'{p} {q} {leaf}\n'.encode())
                check(empty==prune and area[-1]==area[1]==2**depth)
                print(p,q,num,prune,depth)
    print("leaves, pruned, depth, coefficient bits",total,pruned,H,BITS)
    print("sharp worst-cluster joint 13, worst-cluster d 16, tilt d 17")
    print("cover SHA256",hashlib.sha256(cover).hexdigest())
    if opt.write_cover:
        with opt.write_cover.open('xb') as f:
            f.write(cover)
if __name__=='__main__':
    run()
