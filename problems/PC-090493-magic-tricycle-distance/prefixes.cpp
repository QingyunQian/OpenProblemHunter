// Compare the serial prefix export with the other program's immutable states.
// Run the latter only as far as the partition boundary.
#define PREFIX_COMPARE_ONLY
#include "second.cpp"
#include <fstream>

int main(){
    setup();
    Replay<8,8> alt(Z,X,38);
    Count ct;
    for(int i=0;i<3;i++){
        State s;
        s.chosen.set(i*160);
        for(int j=0;j<=i*160;j++)s.ban.set(j);
        s.odd=alt.syndrome[i*160];
        alt.visit(s,37,ct,true);
    }
    ifstream in("prefixes");
    for(const auto &s:alt.jobs){
        Bits w,syndrome;
        for(int k=0;k<6;k++){
            int q;
            assert((in>>q) && q>=0 && q<480 && !w[q]);
            w.set(q);
            syndrome^=alt.syndrome[q];
        }
        assert(w==s.chosen && syndrome==s.odd);
    }
    string extra;
    assert(!(in>>extra) && in.eof() && alt.jobs.size()==8939);
    cout<<"matched "<<alt.jobs.size()<<" X prefixes with direct replay"<<endl;
}
