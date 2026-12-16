from pathlib import Path
from itertools import combinations
counts=[0]*6
with Path('classical.log').open('w')as out:
 for a,b in combinations(range(8),2):
    f,g,*row=map(int,Path(f'pair{a}{b}').read_text().split());assert (f,g)==(a,b) and len(row)==6
    counts=[x+y for x,y in zip(counts,row)]
    print(f,g,*counts,file=out)
