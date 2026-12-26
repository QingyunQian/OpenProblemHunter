// SPDX-License-Identifier: Apache-2.0
#define AS_LIBRARY
#include "classical.cpp"
int main(){
    std::puts("N K1000 b100 du stream M begin end hits outer outer2 either either2 core core2");
    for(int K:{280,290})for(int n:{882,1250})run(K,n,90,0,7,16384,7);
}
