"""Research scope and public source inventory for the PEPS milestone."""
import json
from pathlib import Path
d=json.loads(Path('../../bank/cat26.json').read_text())['91541']
print(d['title'], d['verification'])
print(*[p['url'] for p in d['sources']],sep='\n')
print('Scope: interacting class in milestone 2. Local virtual bond operators can be non-Hermitian.')
print('Check two identities separately: one physical charge tested on a ket insertion gives an ordinary rather than a Hermitian product. In the opposite order it gives the conjugate. Test the boundary restrictions by clustering.')
