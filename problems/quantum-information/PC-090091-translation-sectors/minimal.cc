// All inclusion-minimal nonempty closed supports through a weight cap.
// Branch on the first still odd check with fewest candidates.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using Checks=bitset<135>;
using Points=bitset<270>;
Points rowSupport[135];
Checks adjacent[135], col[270];
long long visits, hits;
int limit;
void visit(int depth,Checks odd,Points used,Points excluded){
    visits++;
    if(odd.none()) {
        hits++;
        cout<<"C";
        for(int i=0;i<270;i++) if(used[i]) cout<<' '<<i;
        cout<<'\n';
        return;
    }
    if(depth>=limit||int(odd.count())>3*(limit-depth))return;
    auto tmp=odd;
    int cost=depth;
    while(tmp.any()){
        int i=tmp._Find_first();
        tmp&=~adjacent[i];
        if(++cost>limit)return;
    }
    int best=-1,k=7;
    for(int i=odd._Find_first();i<135;i=odd._Find_next(i)){
        int val=(rowSupport[i]&~excluded).count();
        if(val<k){k=val;best=i;}
    }
    auto choices=rowSupport[best]&~excluded;
    for(int q=choices._Find_first();q<270;q=choices._Find_next(q)){
        excluded.set(q);
        used.set(q);
        visit(depth+1,odd^col[q],used,excluded);
        used.reset(q);
    }
}
int main(){
    assert(cin>>limit);
    for(int i=0;i<135;i++){
        for(int j=0;j<6;j++){
            int q;
            assert(cin>>q && q>=0 && q<270 && !rowSupport[i][q]);
            rowSupport[i].set(q);col[q].set(i);
        }
    }
    for(int q=0;q<270;q++){
        assert(col[q].count()==3);
        for(int r=0;r<135;r++)if(col[q][r])adjacent[r]|=col[q];
    }
    Points forbidden,chosen;
    forbidden.set(0);chosen.set(0);
    visit(1,col[0],chosen,forbidden);
    chosen.reset();chosen.set(135);
    for(int j=0;j<=135;j++)forbidden.set(j);
    visit(1,col[135],chosen,forbidden);
    cerr<<visits<<" visits, "<<hits<<" closures\n";
}
