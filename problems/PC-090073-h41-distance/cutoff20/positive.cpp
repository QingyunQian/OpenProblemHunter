// Positive controls for the actual search engine. Run via positive.py.
// The driver strips the CLI main from a private copy of search.cpp.
#include <sstream>
#include <set>
#include "search.cpp"

using Support = vector<int>;
int moved(int x, int t) { return 41*(x/41)+(x%41+t)%41; }
Support moved(Support v, int t) {
    for(int &x:v) x=moved(x,t);
    sort(v.begin(),v.end());
    return v;
}
W mask(const Support& v,int i) {
    W x=0;
    for(int h:v) if(h/41==i) x|=W(1)<<(h%41);
    return x;
}
Support unpack(W w) {
    Support v;
    while(w) { v.push_back(expand(w)); w>>=8; }
    sort(v.begin(),v.end());
    return v;
}
// Use a table of retained columns independent of expand and lists.
W pack(const Support& v) {
    int label[328]{}, n=0;
    for(int x=0;x<328;x++) if(x/41!=ff && x/41!=gg) label[x]=++n;
    assert(n==246 && v.size()<=8);
    W w=0;
    for(int x:v) { assert(label[x]); w=(w<<8)|label[x]; }
    assert(unpack(w)==v);
    return w;
}
W signature(const Support& v) {
    W s=0;
    for(int x:v) s^=sig[x];
    return s;
}
void verify_word(const Support& v) {
    assert(v.size()==24 && is_sorted(v.begin(),v.end()));
    assert(adjacent_find(v.begin(),v.end())==v.end());
    // Direct row parity on columns.txt, without rot, col, determinant or pivots.
    for(int k=0;k<3;k++) for(int t=0;t<41;t++) {
        int parity=0;
        for(int x:v) {
            assert(0<=x && x<328);
            parity^=(blocks[x/41][k]>>((t+41-x%41)%41))&1;
        }
        assert(!parity);
    }
}
void indices() {
    int pairs=0,labels=0;
    for(int f=0;f<8;f++) for(int g=f+1;g<8;g++) {
        prep(f,g);
        reset_lists();
        int next=0;
        for(int i=0;i<8;i++) if(i!=f && i!=g) {
            lists(i,0,0,0,0,0,1);
            assert(raw[i][1].size()==41 && norm[i][1].size()==1);
            for(int j=0;j<41;j++) {
                Elem e=raw[i][1][j];
                int x=41*i+j;
                assert(e.w==W(++next) && expand(e.w)==x);
                assert(e.s==sig[x] && digest(e.w)==sig[x]);
                for(int t=0;t<41;t++) {
                    assert(rotcol(col[x],t)==col[moved(x,t)]);
                    assert(rot(e.s,t)==sig[moved(x,t)]);
                    assert(canonical(e.s)==canonical(sig[moved(x,t)]));
                }
            }
        }
        assert(next==246);
        labels+=next;
        pairs++;
    }
    assert(pairs==28 && labels==6888);
    // In particular exercise the orientation fallback for zero residues.
    for(W s:{W(0),W(mod),M}) for(int t=0;t<41;t++) {
        assert(rem(s)==0 && canonical(s)==canonical(rot(s,t)));
    }
    cout<<"checked "<<pairs<<" free pairs, "<<labels<<" singleton labels, "
        <<41*labels<<" rotated columns and signatures, zero-residue orientations\n";
}

// Use the real list generator, retaining one measured item per factor.
// This exercises packing in stream() without a huge Cartesian product.
struct Half { Support v; string profile; int shift; };
Half restrict_lists(Support v) {
    string a(8,'0');
    for(int x:v) a[x/41]++;
    int anchor=-1;
    for(int i=0;i<8;i++) if(a[i]>'0' && (anchor<0 || a[i]<a[anchor])) anchor=i;
    assert(anchor>=0);
    int shift=0;
    for(int t=1;t<41;t++)
        if(mask(moved(v,t),anchor)<mask(moved(v,shift),anchor)) shift=t;
    v=moved(v,shift);
    for(int i=0;i<8;i++) if(a[i]>'0') {
        int d=a[i]-'0';
        assert(d<=4);
        lists(i,0,0,0,0,0,d);
        auto &seq=(i==anchor?norm[i][d]:raw[i][d]);
        Support target;
        for(int x:v) if(x/41==i) target.push_back(x);
        W w=pack(target);
        auto pos=find_if(seq.begin(),seq.end(),[&](Elem e){return e.w==w;});
        assert(pos!=seq.end() && pos->s==signature(target));
        Elem e=*pos;
        seq.assign(1,e);
    }
    return {v,a,shift};
}

// In the second pass only the output threshold and abort in report() change.
// Parse every printed word instead of trusting the completion counters.
void check_reports(const string& text,const Support& expected,int copies) {
#ifdef SHOW24
    istringstream in(text);
    string line;
    int n=0;
    while(getline(in,line)) {
        const string prefix="CLASSICAL WORD 24 support:";
        assert(line.starts_with(prefix));
        istringstream row(line.substr(prefix.size()));
        int x;
        Support got;
        while(row>>x) got.push_back(x);
        sort(got.begin(),got.end());
        assert(got==expected);
        n++;
    }
    assert(n==copies);
#else
    assert(text.empty());
#endif
}
void fixture(const Support& v,int f,int g,set<int> query_blocks,int qsize,int isize) {
    verify_word(v);
    prep(f,g);
    reset_lists();
    Support u,w;
    for(int x:v) if(x/41!=f && x/41!=g)
        (query_blocks.contains(x/41)?w:u).push_back(x);
    assert(int(w.size())==qsize && int(u.size())==isize);
    Half a=restrict_lists(u), b=restrict_lists(w);
    auto expected=moved(v,a.shift);
    verify_word(expected);
    W s=signature(a.v), r=signature(b.v);
    int t=(41+a.shift-b.shift)%41;
    assert(rot(r,t)==s && s!=0 && s!=M);
    unsigned code=hash_of(s);
    assert(code>255u && hash_of(r)==code);
    ostringstream output;
    auto *out=cout.rdbuf(output.rdbuf());
    init(1);
    generate<false>(a.profile);
    assert(nodes.size()==1 && nodes[0].hash==code && unpack(nodes[0].w)==a.v);
    assert(digest(nodes[0].w)==s);
    W before=matches, solved=consistent, total=solutions;
    generate<true>(b.profile);
    assert(q==1 && qbuf[0].s==r && unpack(qbuf[0].w)==b.v);
    assert(digest(qbuf[0].w)==r);
    // Regression for accidental truncation of the full 32-bit query hash.
    assert(qbuf[0].code==code);
    flush();
    assert(matches==before+1 && consistent==solved+1);
    assert(solutions==total+(1u<<kernel.size()));
    // Bury the real hit under distinct pair labels with colliding slots.
    // 287 queries exercise rollover of both halves of the circular buffer.
    init(247);
    insert(s,pack(a.v));
    unsigned slot=code>>(32-bits);
    int same_slot=0;
    for(int x=0;x<328 && same_slot<16;x++) if(x/41!=f && x/41!=g)
        for(int y=x+1;y<328 && same_slot<16;y++) if(y/41!=f && y/41!=g) {
            W pair_sig=sig[x]^sig[y];
            unsigned h=hash_of(pair_sig);
            if(h==code || (h>>(32-bits))!=slot) continue;
            same_slot++;
            insert(pair_sig,pack({x,y}));
        }
    assert(same_slot==16);
    for(int j=0;j<287;j++) {
        auto vq=moved(b.v,j%41);
        W word=pack(vq), z=signature(vq);
        assert(digest(word)==z && hash_of(z)==code);
        query(z,word);
        assert(qbuf[(q-1)&127].code==code);
    }
    flush();
    assert(matches==before+288 && consistent==solved+288);
    assert(solutions==total+288*(1u<<kernel.size()));
    cout.rdbuf(out);
    check_reports(output.str(),expected,288);
    cout<<"free "<<f<<","<<g<<" query+insert "<<qsize<<"+"<<isize
        <<" shift "<<t<<" full hash "<<code<<" slot collisions "<<same_slot
        <<" consistent "<<consistent-solved<<" completions "<<solutions-total<<"\n";
#ifdef SHOW24
    cout<<"recovered 288 times at weight 24, normalized support";
    for(int x:expected) cout<<" "<<x;
    cout<<"\n";
#endif
}
int main() {
    start();
    indices();
    fixture({12,27,31,32,104,113,141,151,155,159,160,202,206,211,216,225,226,234,238,262,267,281,297,326},
             3,5,{0,2,7},8,4);
    fixture({21,35,44,50,91,106,126,142,148,169,173,183,190,202,215,222,269,274,285,290,294,297,309,326},
             4,7,{0,1,3},7,7);
    fixture({48,73,78,79,95,111,116,120,131,140,141,170,181,183,185,189,199,243,245,249,299,300,308,324},
             1,4,{5,6,7},7,7);
    cout<<"PASS\n";
}
