// Read only binary rows. Enumerate all stabilizers and use characters.
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace std;
constexpr int n=245, r=22, D=1<<r;
using Word=bitset<n>;
void check(bool b){if(!b)throw runtime_error("spectrum check failed");}
int main(){
    ifstream f("rows.txt");
    string row;
    array<Word,r> x,z;
    for(int i=0;i<r;i++){
        check(bool(f>>row) && row.size()==2*n && row.find_first_not_of("01")==string::npos);
        for(int j=0;j<n;j++){
            x[i][j]=row[j]=='1';
            z[i][j]=row[j+n]=='1';
        }
    }
    check(!(f>>row));
    Word u,v;
    u.set(0).set(11); v.set(1).set(5).set(11).set(57);
    for(int i=0;i<r;i++){
        check(!(((u&z[i])^(v&x[i])).count()&1));
        for(int j=0;j<r;j++)
            check(!(((x[j]&z[i])^(z[j]&x[i])).count()&1));
    }
    array<int64_t,n+1> A{};
    Word a,b;
    for(int i=0;i<D;i++){
        if(i){
            int j=__builtin_ctz(unsigned(i));
            a^=x[j]; b^=z[j];
        }
        A[(a|b).count()]++;
    }
    check(A[0]==1);
    int first=1;
    while(first<=n && !A[first])first++;
    check(first>5 && first<=n);
    cout<<"Stabilizer minimum "<<first<<", multiplicity "<<A[first]<<'\n';
    // In ascending degrees multiply linear factors, truncated after degree 5.
    array<int64_t,6> T{};
    for(int w=0;w<=n;w++) if(A[w]){
        array<int64_t,6> h{1};
        for(int j=0;j<n;j++)
            for(int k=5;k;k--)h[k]+=(j<w?-1:3)*h[k-1];
        for(int k=0;k<=5;k++)T[k]+=A[w]*h[k];
    }
    cout<<"Normalizer counts 0..5";
    for(int k=0;k<=5;k++){
        check(T[k]%D==0);
        cout<<" "<<T[k]/D;
        check(k==5 ? T[k]>0 : T[k]==(k?0:D));
    }
    cout<<"\nPASS\n";
}
