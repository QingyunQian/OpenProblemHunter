"""Build the second solver for a cross-check of elimination and pruning."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
src = (ROOT/"tag.cpp").read_text()
a = src.index("struct Solver {")
b = src.index("W hash_syn",a)
src = src[:a]+"""
// Insert the physical columns in reverse order in each source. Use all
// 432 syndrome bits, low pivots first, with no local kernel preprocessing.
struct Solver {
    struct Aug:Mask {
        bitset<432> syn{};
        void add(const Aug& y){Mask::add(y);syn^=y.syn;}
    };
    array<Aug,432> piv{};
    vector<Mask> ker;
    unsigned possible=0;
    void free_block(const vector<Edge>& e,int j){
        for(int k=47;k>=0;k--){
            Aug x;
            x.syn=(bitset<432>(e[k].b)<<(12*e[k].r)) |
                  (bitset<432>(e[k].a)<<(216+12*e[k].l));
            x.m[j]=W(1)<<k;
            x.t=e[k].t;
            for(int i=0;i<432;i++)if(x.syn[i]){
                if(!piv[i].syn[i]){piv[i]=x;break;}
                x.add(piv[i]);
            }
            if(x.syn.none()){ker.push_back(x);possible|=x.t;}
        }
    }
    Row project(const Edge& a)const{
        Aug x;
        x.syn=bitset<432>(a.a)<<(216+12*a.l);
        x.t=a.t;
        for(int i=0;i<432;i++)if(x.syn[i])x.add(piv[i]);
        Row out;
        out.m=x.m;out.t=x.t;
        for(int i=0;i<216;i++){
            assert(!x.syn[i]);
            out.h[i]=x.syn[216+i];
        }
        return out;
    }
};
""" + src[b:]
src = src.replace("W t=0,s=0;", "W t=0,s=1752411;")
# Disable the per-block degree floor in the recursive bound.
src = src.replace("max(floorwt,popcount(v.m[j]&fixed[i][j]))","popcount(v.m[j]&fixed[i][j])")
if sys.argv[1]=="build":
    Path(sys.argv[2]).write_text(src)
elif sys.argv[1]=="compare":
    x,y = [Path(f).read_text().splitlines() for f in sys.argv[2:]]
    assert len(x)==len(y)==2856
    for xi,yi in zip(x,y):
        u,v = xi.split(),yi.split()
        assert len(u)==len(v)==28
        assert all(u[j]==v[j] for j in range(28) if j<4 or j%3!=0)
    print("All 2856 masks, nullities, tag flags and both family counts per stage agree")
else:
    raise ValueError(sys.argv[1])
