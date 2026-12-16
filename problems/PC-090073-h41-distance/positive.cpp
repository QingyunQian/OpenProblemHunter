// A positive control for the two-free-polynomial search and orientation.
#include "classical.cpp"
int main(){
    start();
    prep(1,4);
    W left=0,right=0,a=0,b=0;
    // Use the witness from instance.py, removing free blocks 1 and 4.
    for (unsigned x: {95,111,116,120,131,140,141}) {
        left=(left<<9)|(x+1);
        a^=sig[x];
    }
    for (unsigned x: {243,245,249,299,300,308,324}) {
        unsigned y=x/41*41+(x%41+17)%41;
        right=(right<<9)|(y+1);
        b^=sig[y];
    }
    init(1);
    insert(a,left);query(b,right);flush();
    return 1;
}
