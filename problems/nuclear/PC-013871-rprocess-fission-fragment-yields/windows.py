import csv,collections
y=collections.defaultdict(lambda:collections.defaultdict(float))
for r in csv.DictReader(open("data/frldm2020_selected_yields.csv")):
 y[int(r["z_cn"]),int(r["a_cn"])][int(r["a"])]+=float(r["y_pri"])
def hit(S,D):
 return (S-D)%2==0 and max(S-220,300-S)<=D<=min(S-210,330-S)
for L in range(321):
 for H in range(L,321):
    assert hit(H+L,H-L)==(105<=L<=110 and 150<=H<=165)
for (z,a),t in sorted(y.items()):
 if (z,a) not in [(94,291),(96,286),(96,304)]:continue
 print(z,a,sum(t.values()),max(abs(t.get(a-m,0)-f) for m,f in t.items()))
 for nu in [10,16,20,24,30,36]:
    def possible(m):
        return max(105,m-nu,a-nu-165)<=min(110,m,a-nu-150)
    def sure(m):
        return m>=nu and 105<=m-nu and m<=110 and 150<=a-m-nu and a-m<=165
    for m in t:
        assert possible(m)==any(105<=m-j<=110 and 150<=a-m-(nu-j)<=165 for j in range(nu+1))
    print(nu,sum(f for m,f in t.items() if possible(m)),sum(f for m,f in t.items() if sure(m)))
