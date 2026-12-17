from pathlib import Path
import re
t=Path('release/trace')
small=(t/'small.log').read_text().splitlines()
records=Path('collect.log').read_text().splitlines()
for d in [6535,6536,6537]:
 line=next(l for l in records if l.split()[1]==str(d))
 sizes,n=re.search(r'\[(.*?)\] after rank (\d+)',line).groups()
 rows=Path(f'r{d}.txt').read_text().splitlines()
 assert len(rows)==int(n)
 small.append('|'.join([str(d),sizes.replace(' ',''),n]+rows))
(t/'sieve.log').write_text('\n'.join(sorted(small))+'\n')
print(len(small))
