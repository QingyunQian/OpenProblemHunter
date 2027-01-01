# Research session · PC-91696

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:17:10 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/4584.json) · PC-091696

Consider twelve orthonormal bases of $\mathbb C^{11}$. Require $|\langle u,v\rangle|^2=1/11$ whenever $u$ and $v$ belong to different bases. Two families are equivalent if a single unitary on $\mathbb C^{11}$ takes one to the other, allowing permutations of the bases, independent permutations within each basis and arbitrary phases on individual vectors.

Write $\zeta=e^{2\pi i/11}$ and label the computational basis by $|x\rangle$ for $x\in\mathbb F_{11}$. For each $a\in\mathbb F_{11}$ define
$$
B_a=\left\{\frac{1}{\sqrt{11}}\sum_{x\in\mathbb F_{11}}
\zeta^{a x^2+jx}|x\rangle:\ j\in\mathbb F_{11}\right\}.
$$
**Is every such family equivalent to the computational basis together with the eleven bases $B_a$?** No restriction on the phases or symmetry of the unknown bases is imposed.

## 2027-01-01 19:11:29 UTC · Literature search and source inspection

```text
dimension eleven mutually unbiased bases standard triple computational Fourier chirps uniquely extends vectors cyclic 11 roots 2026
Clifford stabilizer MUB triple unextendible p prime Yang mutually unbiased bases dimension 7
site:github.com/OpenRSI-Foundation/physics-commons "PC-91696" solution
https://arxiv.org/abs/2612.23626
https://arxiv.org/abs/1004.3348
No complete set of mutually unbiased bases in dimension ten contains the Fourier pair or three product bases (https://arxiv.org/abs/2611.21188)
Small sets of complementary observables (https://pure.mpg.de/rest/items/item_3248929_1/component/file_3248930/content#page=4)
UnextendibleMUBs.dvi (https://users.wpi.edu/~martin/MEETINGS/LINESTALKS/Grassl.pdf#page=3)
Small Unextendible Sets of MUBs (https://people.isy.liu.se/jalar/discrete_structures_in_qm/contributions/GRASSL_UnextendibleMUBs_2016-06-22.pdf#page=13)
Mutually Unbiased Bases are Complex Projective 2-Designs (https://www.microsoft.com/en-us/research/wp-content/uploads/2016/11/Mutually-Unbiased-Bases-are-Complex-Projective-2-Designs.pdf#page=1)
Quantum Neural Architecture Search (https://openreview.net/pdf?id=n4_RjCTbS_2#page=11)
5.2. MUTUALLY UNBIASED BASES 51 (https://kups.ub.uni-koeln.de/50465/1/dissertation_heinrich.pdf#page=61)
Mutually unbiased bases as minimal Clifford covariant 2-designs (https://journals.aps.org/pra/abstract/10.1103/PhysRevA.91.060301)
```

## 2027-01-01 19:14:10 UTC · Primary source terms

```text
https://arxiv.org/pdf/2612.23626
eleven, triples, dimension 11, 11
```

## 2027-01-01 19:14:32 UTC · Remote CPU check · rank.cpp

```text
#include <bits/stdc++.h>
using namespace std;
using V=vector<int>;
const int p=23;
int mod(int i){return (i%11+11)%11;}
int wt(V m){return mod(accumulate(m.begin(),m.begin()+m.size()/2,0)-accumulate(m.begin()+m.size()/2,m.end(),0));}
V shift(V m,int t){
 for(int& i:m)i=mod(i+t);
 sort(m.begin(),m.begin()+m.size()/2);
 sort(m.begin()+m.size()/2,m.end());return m;
}
pair<V,int> repr(V m){
 V r=shift(m,0);int k=0;
 for(int j=1;j<11;j++){V z=shift(m,-j);if(z<r)r=z,k=j;}
 return {r,k};
}
void gen(int d,V m,vector<V> *out){
 int n=m.size();
 if(n==2*d){if(repr(m).first==m)out[wt(m)].push_back(m);return;}
 for(int x=(n%d?m.back():0);x<11;x++){m.push_back(x);gen(d,m,out);m.pop_back();}
}
int main(){
 vector<V> base[11],cols[11]; gen(2,{},base);gen(3,{},cols);
 int powr[12]={1};for(int i=1;i<=11;i++)powr[i]=powr[i-1]*2%p;
 assert(powr[11]==1);
 int total=0;
 map<V,V> entry;
 vector<V> eq;
 for(int a=0;a<11;a++){
  int n=cols[a].size();assert(n==676);
  map<V,int> ids;for(int j=0;j<n;j++)ids[cols[a][j]]=j;
  vector<array<pair<int,int>,11>> terms;
  for(int u=0;u<11;u++)for(int v=0;v<11;v++){
   if((u==0&&v==0)||(u&&v&&mod(2*u+v)))continue;
   for(auto m:base[mod(a-u)]){
    array<pair<int,int>,11> row;
    for(int i=0;i<11;i++){
     V t=m;t.insert(t.begin()+2,mod(i+u));t.push_back(i);
     auto [r,k]=repr(t);row[i]={ids.at(r),100*k+mod(v*i)};
    }
    terms.push_back(row);
   }
  }
  assert(terms.size()==1080);
  for(int b=0;b<11;b++){
   vector<V> piv(n);int rank=0;
   for(auto& row:terms){
    V x(n);
    for(auto [j,e]:row)x[j]+=powr[mod(e%100+b*(e/100))];
    for(int i=0;i<n;i++)if(int z=x[i]%p){
     if(piv[i].empty()){
      int l=1;while(l*z%p!=1)l++;
      for(int j=i;j<n;j++)x[j]=x[j]*l%p;
      piv[i]=move(x);rank++;break;
     }
     const int* y=piv[i].data();
     for(int j=i;j<n;j++)x[j]+=(p-z)*y[j];
    }
    if(rank==n)break;
   }
   for(int f=0;f<n;f++)if(piv[f].empty()){
    V z(n);z[f]=1;
    for(int i=n-1;i>=0;i--)if(!piv[i].empty()){
      int s=0;for(int j=i+1;j<n;j++)s+=piv[i][j]*z[j];
      z[i]=(p-s%p)%p;
    }
    for(int i=0;i<n;i++)if(z[i])for(int k=0;k<11;k++){
      V m=shift(cols[a][i],k);
      m.insert(m.begin()+3,mod(-a));
      auto &line=entry[m];line.resize(total+f-count_if(piv.begin(),piv.begin()+f,[](const V& q){return !q.empty();})+1);
      line.back()=z[i]*powr[mod(k*b)]%p;
    }
   }
   cout<<n-rank<<(b==10?'\n':' ');total+=n-rank;
  }
 }
 cout<<"degree (3,3) quotient dimension "<<total<<endl;
 // slot 3 is the distinguished extra x variable.
 // Equate coefficient functionals with the same sorted four x indices.
 vector<V> reduced(total);int rr=0;
 for(auto& [m,val]:entry){
  for(int l=0;l<3;l++){
   V t=m;swap(t[l],t[3]);sort(t.begin(),t.begin()+3);
   V x(total);
   for(int j=0;j<int(val.size());j++)x[j]=val[j];
   if(entry.count(t)){
    const V& v=entry.at(t);
    for(int j=0;j<int(v.size());j++)x[j]+=p-v[j];
   }
   for(int i=0;i<total;i++)if(int z=x[i]%p){
    if(reduced[i].empty()){
     int s=1;while(s*z%p!=1)s++;
     for(int j=i;j<total;j++)x[j]=x[j]*s%p;
     reduced[i]=move(x);rr++;break;
    }
    for(int j=i;j<total;j++)x[j]+=(p-z)*reduced[i][j];
   }
  }
 }
 cout<<"weight zero (4,3) dimension "<<total-rr<<" total "<<11*(total-rr)<<endl;
}

```

## 2027-01-01 19:15:00 UTC · Execution output · g++ -std=c++17 -O3 rank.cpp -o rank && ./rank

```text
15 0 0 0 0 0 0 0 0 0 0
0 5 0 1 5 1 1 1 1 5 1
0 1 5 1 0 1 1 5 5 1 1
0 5 1 5 1 5 0 1 1 1 1
0 1 1 5 5 5 1 1 0 1 1
0 5 1 1 1 5 1 1 1 5 0
0 0 5 1 1 1 5 1 1 1 5
0 1 1 0 1 1 5 5 5 1 1
0 1 1 1 1 0 5 1 5 1 5
0 1 1 5 5 1 1 0 1 5 1
0 1 5 1 1 1 1 5 1 0 5
degree (3,3) quotient dimension 225
weight zero (4,3) dimension 9 total 99

```

## 2027-01-01 19:15:12 UTC · Remote CPU check · rank.cpp

```text
#include <bits/stdc++.h>
using namespace std;
using V=vector<int>;
#ifndef PRIME
#define PRIME 23
#endif
const int p=PRIME;
static_assert(p==23 || p==89);
int mod(int i){return (i%11+11)%11;}
int wt(V m){return mod(accumulate(m.begin(),m.begin()+m.size()/2,0)-accumulate(m.begin()+m.size()/2,m.end(),0));}
V shift(V m,int t){
 for(int& i:m)i=mod(i+t);
 sort(m.begin(),m.begin()+m.size()/2);
 sort(m.begin()+m.size()/2,m.end());return m;
}
pair<V,int> repr(V m){
 V r=shift(m,0);int k=0;
 for(int j=1;j<11;j++){V z=shift(m,-j);if(z<r)r=z,k=j;}
 return {r,k};
}
void gen(int d,V m,vector<V> *out){
 int n=m.size();
 if(n==2*d){if(repr(m).first==m)out[wt(m)].push_back(m);return;}
 for(int x=(n%d?m.back():0);x<11;x++){m.push_back(x);gen(d,m,out);m.pop_back();}
}
int main(){
 vector<V> base[11],cols[11]; gen(2,{},base);gen(3,{},cols);
 int powr[12]={1};for(int i=1;i<=11;i++)powr[i]=powr[i-1]*2%p;
 assert(powr[11]==1);
 cout<<"modulus "<<p<<endl;
 int total=0;
 map<V,V> entry;

 for(int a=0;a<11;a++){
  int n=cols[a].size();assert(n==676);
  map<V,int> ids;for(int j=0;j<n;j++)ids[cols[a][j]]=j;
  vector<array<pair<int,int>,11>> terms;
  for(int u=0;u<11;u++)for(int v=0;v<11;v++){
   if((u==0&&v==0)||(u&&v&&mod(2*u+v)))continue;
   for(auto m:base[mod(a-u)]){
    array<pair<int,int>,11> row;
    for(int i=0;i<11;i++){
     V t=m;t.insert(t.begin()+2,mod(i+u));t.push_back(i);
     auto [r,k]=repr(t);row[i]={ids.at(r),100*k+mod(v*i)};
    }
    terms.push_back(row);
   }
  }
  assert(terms.size()==1080);
  for(int b=0;b<11;b++){
   vector<V> piv(n);int rank=0;
   for(auto& row:terms){
    V x(n);
    for(auto [j,e]:row)x[j]+=powr[mod(e%100+b*(e/100))];
    for(int i=0;i<n;i++)if(int z=x[i]%p){
     if(piv[i].empty()){
      int l=1;while(l*z%p!=1)l++;
      for(int j=i;j<n;j++)x[j]=x[j]*l%p;
      piv[i]=move(x);rank++;break;
     }
     const int* y=piv[i].data();
     for(int j=i;j<n;j++)x[j]+=(p-z)*y[j];
    }
    if(rank==n)break;
   }
   int next=total;
   for(int f=0;f<n;f++)if(piv[f].empty()){
    V z(n);z[f]=1;
    for(int i=n-1;i>=0;i--)if(!piv[i].empty()){
      int s=0;for(int j=i+1;j<n;j++)s+=piv[i][j]*z[j];
      z[i]=(p-s%p)%p;
    }
    for(int i=0;i<n;i++)if(z[i])for(int k=0;k<11;k++){
      V m=shift(cols[a][i],k);
      m.insert(m.begin()+3,mod(-a));
      auto &line=entry[m];line.resize(next+1);
      line.back()=z[i]*powr[mod(k*b)]%p;
    }
    ++next;
   }
   assert(next==total+n-rank);
   cout<<n-rank<<(b==10?'\n':' ');total+=n-rank;
  }
 }
 cout<<"degree (3,3) quotient dimension "<<total<<endl;
 // slot 3 is the distinguished extra x variable.
 // Equate coefficient functionals with the same sorted four x indices.
 vector<V> reduced(total);int rr=0;
 for(auto& [m,val]:entry){
  for(int l=0;l<3;l++){
   V t=m;swap(t[l],t[3]);sort(t.begin(),t.begin()+3);
   V x(total);
   for(int j=0;j<int(val.size());j++)x[j]=val[j];
   if(entry.count(t)){
    const V& v=entry.at(t);
    for(int j=0;j<int(v.size());j++)x[j]+=p-v[j];
   }
   for(int i=0;i<total;i++)if(int z=x[i]%p){
    if(reduced[i].empty()){
     int s=1;while(s*z%p!=1)s++;
     for(int j=i;j<total;j++)x[j]=x[j]*s%p;
     reduced[i]=move(x);rr++;break;
    }
    for(int j=i;j<total;j++)x[j]+=(p-z)*reduced[i][j];
   }
  }
 }
 assert(total-rr==9);
 cout<<"weight zero (4,3) dimension "<<total-rr<<" total "<<11*(total-rr)<<endl;
}

```

## 2027-01-01 19:15:48 UTC · Execution output · g++ -std=c++17 -O3 rank.cpp -o rank && ./rank && g++ -DPRIME=89 -std=c++17 -O3 rank.cpp -o rank89 && ./rank89

```text
modulus 23
15 0 0 0 0 0 0 0 0 0 0
0 5 0 1 5 1 1 1 1 5 1
0 1 5 1 0 1 1 5 5 1 1
0 5 1 5 1 5 0 1 1 1 1
0 1 1 5 5 5 1 1 0 1 1
0 5 1 1 1 5 1 1 1 5 0
0 0 5 1 1 1 5 1 1 1 5
0 1 1 0 1 1 5 5 5 1 1
0 1 1 1 1 0 5 1 5 1 5
0 1 1 5 5 1 1 0 1 5 1
0 1 5 1 1 1 1 5 1 0 5
degree (3,3) quotient dimension 225
weight zero (4,3) dimension 9 total 99
modulus 89
15 0 0 0 0 0 0 0 0 0 0
0 5 0 1 5 1 1 1 1 5 1
0 1 5 1 0 1 1 5 5 1 1
0 5 1 5 1 5 0 1 1 1 1
0 1 1 5 5 5 1 1 0 1 1
0 5 1 1 1 5 1 1 1 5 0
0 0 5 1 1 1 5 1 1 1 5
0 1 1 0 1 1 5 5 5 1 1
0 1 1 1 1 0 5 1 5 1 5
0 1 1 5 5 1 1 0 1 5 1
0 1 5 1 1 1 1 5 1 0 5
degree (3,3) quotient dimension 225
weight zero (4,3) dimension 9 total 99

```

## 2027-01-01 19:16:31 UTC · Manuscript and verification notes

## Reduction of the triple

Label the computational basis by $\infty$. The diagonal quadratic phase gates translate finite labels and fix infinity. The Fourier transform exchanges zero with infinity and takes $a\ne0$ to $-1/(4a)$ by completing the square. Relabelling coordinates by multiplication scales the finite labels by squares. Conjugation changes their signs. As $-1$ is nonsquare modulo eleven, these operations take any standard triple to $\infty,0,1$ by moving the first two and then scaling the third. Conjugation is used only as a bijection of the classification problem. Undoing the transformation returns the original standard set.

## Linear relations in a polynomial ring

Use independent homogeneous variables $x_i,y_i$ for $i\in\mathbb F_{11}$. For a common unbiased unit vector substitute its coordinates and their conjugates, respectively. For each nonzero pair $(u,v)$ on the three lines $u=0$, $v=0$, $v=-2u$, impose
$$
F_{uv}=\sum_i \zeta^{vi}x_{i+u}y_i=0 .
$$
These are necessary by discrete Fourier transform of the probabilities within each basis. In a chirp basis of label $a$ the coefficient of separation $u$ is proportional to $F_{u,-2au}$. No phase assumption has been made.

Let $H_{d,e}$ be the dimension of the bidegree $(d,e)$ polynomial space modulo the multiples of these thirty equations. The key computed bound is
$$
H_{4,3}\le99 .
$$

## Why this rank suffices

The 99 known rays are common zeros by ordinary quadratic Gauss sums (squaring the modulus and summing over the base index kills every nonzero separation). Their evaluation functionals are independent already at $(2,2)$. On the ray with coordinates $\zeta^{a i^2+ji}/\sqrt{11}$,
$F_{u,-2au}=\zeta^{au^2+ju}$
and the same form vanishes at all other slopes if $u\ne0$. Products of two such forms with both shifts nonzero give every Fourier character in $j$, supported on just this slope, since their sum can be arbitrary. Thus there are interpolators for the 99 points.

Multiplying by powers of $x_0,y_0$ keeps independence in larger bidegrees. If an extra ray existed, evaluation there at $(4,3)$ would be a linear combination of known evaluations. For each known point take its $(2,2)$ interpolator times a linear form in $x$ vanishing at the extra ray and nonzero at that point, then multiply by $x_0y_0$. This forces the corresponding coefficient to vanish. Yet $x_0^4 y_0^3$ is nonzero at the extra ray by flatness. This contradicts the computed bound. Finally two rays of different remaining bases are never orthogonal, so orthonormal completion forces precisely the nine bases claimed.

## Reproducible dimension certificate

The supplied C++17 program works in the dual space. Coefficients are cyclotomic integers. Reduction by $\zeta\mapsto 2$ modulo either prime is valid since $2^{11}-1=23\cdot89$. Rank after reduction is a lower bound on characteristic-zero rank by minors, so quotient dimension gives an upper bound. There is no assumption about lifting individual solutions.

1. Give a monomial weight $\sum i_x-\sum i_y$ modulo eleven. Translation $T$ adds one to every index. At $(3,3)$ it preserves weight and every orbit has length eleven. Choose the lexicographically smallest sorted index pair in each orbit. On functionals satisfying $f(Tm)=2^b f(m)$ only representative values are needed. All eleven eigenspaces split because the characteristic differs from eleven. Each weight and translation character has 676 columns.
2. For every selected $F_{uv}$ multiply by every representative at $(2,2)$ of weight $a-u$ for the target weight $a$. Each product gives one row by evaluating its eleven terms using the above translation rule. Translated multipliers add no restrictions since $TF_{uv}$ is scalar times $F_{uv}$. There are 1080 rows per block. Row reduction and back substitution give dual bases. The printed nullities sum to 225.
3. To represent a weight-zero functional at $(4,3)$, fix a distinguished extra $x_j$. On the remaining monomials of weight $a$ this forces $j=-a$. Hence start with one copy of each preceding dual basis vector, giving 225 unknowns across the sectors. For a monomial $m$ in that sector, the table entry for $(m,x_{-a})$ is its evaluation on these basis vectors. The code puts the distinguished index in slot 3 counting from zero, so the first three indices are sorted and the last three encode $y$. Equate these rows after swapping the distinguished index with each of the other three and sorting those three. Missing rows have zero evaluation. This precisely imposes independence of the choice of distinguished variable. Every required multiple is tested because a multiplier of bidegree $(3,2)$ factors off an $x$ on each monomial. The resulting dimension is nine.
4. At $(4,3)$ translation increases weight by one and preserves the ideal. All eleven weight spaces have dimension nine over the test fields.

The calculations use nonnegative delayed modular reduction. Even with modulus 89 a pivot column accumulates at most $11\cdot88+676\cdot88^2$ before normalization and multiplication by at most 88. The second reduction has only 225 columns. These and the back-substitution sums fit signed 32-bit integers. No tolerances enter.

Remote CPU execution of rank.cpp returned 225 at (3,3) and nine per weight at (4,3) using both moduli. Either final rank suffices. Analytic interpolation checks the opposite dimension bound and proves that no additional complex ray can occur.

## 2027-01-01 19:17:15 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:17:15 UTC · Scope after checks

Classify every individual common unbiased vector, with unrestricted phases, for any three bases from the standard family. This rules out every inequivalent complete family containing even one such triple up to equivalence.

Remote CPU execution of rank.cpp returned 225 at (3,3) and nine per weight at (4,3) using both moduli. Either final rank suffices. Analytic interpolation checks the opposite dimension bound and proves that no additional complex ray can occur.
