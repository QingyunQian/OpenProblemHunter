"""Collect per-shard records, retaining the checked plan ranges."""
from pathlib import Path
import sys

from dispatch import jobs


def collect(w, subset=False):
    directory=Path(f'run{w}')
    if list(directory.glob('*.fail')):
        raise RuntimeError('Search failure or witness, inspect .fail files')
    for i,(size,f,g,lo,hi) in enumerate(jobs(w)):
        path=directory/f'{i:04}.out'
        if subset and not path.exists():
            continue
        a,b,k,x,y,m,r,v=map(int,path.read_text().split())
        assert (a,b,k,x+y)==(f,g,hi-lo,size)
        print(i,f,g,lo,hi,k,x,y,m,r,v)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    assert sys.argv[2:] in ([],['--subset'])
    collect(int(sys.argv[1]),len(sys.argv)==3)
