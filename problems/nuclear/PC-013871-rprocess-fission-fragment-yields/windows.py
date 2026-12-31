from decimal import Decimal as D
from pathlib import Path
import sys, csv, hashlib, zipfile, collections
parents=[(94,291),(96,286),(96,304)]
digest="273a5c29a11dd8bf2021fd92b8d5d1872fad90bae1cb5790673de350d8bf7669"
def readzip(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
    rows=['z_cn,a_cn,a,yield_sum,entries,entries_below_2e_5']
    with zipfile.ZipFile(path) as archive:
        for Z,A in parents:
            name=f'ascii_table/frldm_Z{Z:03d}A{A}.dat'
            lines=archive.read(name).decode('ascii').splitlines()
            assert f'= {Z},{A} ' in lines[0] and lines[1].split()==['Z','A','Y(Z,A)']
            data={}
            mass=collections.defaultdict(list)
            for line in lines[2:]:
                z,m,y=line.split()
                z,m,y=int(z),int(m),D(y)
                assert (z,m) not in data and y>=0
                data[z,m]=y
                mass[m].append(y)
            assert len(data)==len(lines)-2
            for m,ys in sorted(mass.items()):
                rows.append(f'{Z},{A},{m},{sum(ys):f},{len(ys)},{sum(y<D("2e-5") for y in ys)}')
    return '\n'.join(rows)+'\n'

def hit(S,Dm):
    return (S-Dm)%2==0 and max(S-220,300-S)<=Dm<=min(S-210,330-S)
def main():
    file=Path('data/primary_mass_sums.csv')
    if len(sys.argv)>1:
        assert len(sys.argv)==2
        assert file.read_text()==readzip(Path(sys.argv[1]))
    for L in range(321):
        for H in range(L,321):
            assert hit(H+L,H-L)==(105<=L<=110 and 150<=H<=165)
    print('Mumpower et al. 2020 full ASCII tables, no cuts or rescaling')
    print('input archive SHA256',digest)
    for Z,A in parents:
        with file.open() as f:
            rows=[row for row in csv.DictReader(f) if (int(row['z_cn']),int(row['a_cn']))==(Z,A)]
        ys={int(r['a']):D(r['yield_sum']) for r in rows}
        assert len(ys)==len(rows) and min(ys)>39 and max(ys)<A-39
        n=sum(int(r['entries']) for r in rows)
        small=sum(int(r['entries_below_2e_5']) for r in rows)
        asym=max(abs(ys.get(A-m,0)-y) for m,y in ys.items())
        print('parent',Z,A,'entries',n,'below',small,'total',sum(ys.values()),'max complementary difference',asym)
        print('loss min max first_mass last_mass')
        for nu in range(40):
            S=A-nu
            # A final light mass l must satisfy both final windows.
            lo=max(105,S-165)
            hi=min(110,S-150)
            lower=upper=D(0)
            for m,y in ys.items():
                feasible=[105<=m-j<=110 and 150<=A-m-nu+j<=165 for j in range(nu+1)]
                poss=lo<=hi and lo<=m<=hi+nu
                sure=lo+nu<=m<=hi
                assert any(feasible)==poss==(max(105,m-nu,S-165)<=min(110,m,S-150))
                assert all(feasible)==sure
                if poss:upper+=y
                if sure:lower+=y
            # Independent prefix-sum form, with no call to the allocation predicate.
            def cdf(k):return sum((y for m,y in ys.items() if m<=k),D(0))
            assert upper==(cdf(hi+nu)-cdf(lo-1) if lo<=hi else D(0))
            assert lower==(cdf(hi)-cdf(lo+nu-1) if lo+nu<=hi else D(0))
            print(nu,lower,upper,lo if lo<=hi else '-',hi+nu if lo<=hi else '-')
if __name__=='__main__':main()
