"""Replay an entire exclusion or run the cheaper controls and consistency tests."""
import argparse
from hashlib import sha256
from pathlib import Path
from shutil import copy
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Assertions required")
source=Path(__file__).resolve().parent
spectrum=source.parent/'spectrum'
plans={
    21:'f81d53fe9c83fe1dae682b892fd4bf767d830fb6bd4f6df3db06c332192f9530',
    22:'86f3e0e9a576627907a6e592e86b0bf7a0feafe2a8816da7e02fb8ecb858ccf9',
    23:'dbe84cd8f4e08f418b3535635d707a6b09ae9ffe6638bf1058c7e2e091b7765d',
}
solvers={21:'previous',22:'fast',23:'align'}


def verify(work,w,mode,jobs):
    def run(*cmd,match=None):
        p=subprocess.run([sys.executable,'-BS',*map(str,cmd)],cwd=work,check=True,
                         stdout=subprocess.PIPE)
        if match and p.stdout!=(source/match).read_bytes():
            raise ValueError(f"Output differs from {match}")
        return p.stdout
    for p in source.iterdir():
        if p.suffix in {'.py','.txt','.cpp','.log'}:
            copy(p,work/p.name)
    if (source/'columns.txt').read_bytes()!=(spectrum/'columns.txt').read_bytes():
        raise ValueError('Mismatched inputs')
    if w==21:
        run('builder21.py',w)
    else:
        run('replan.py',200000000,w)
        (work/f'new{w}.txt').rename(work/f'plan{w}.txt')
    if sha256((work/f'plan{w}.txt').read_bytes()).hexdigest()!=plans[w]:
        raise ValueError('Schedule hash mismatch')
    print(run('independent.py',spectrum,match='independent.txt').decode(),end='')
    expected=(source/'bounds.txt').read_bytes().splitlines(keepends=True)
    if run('limits.py',w)!=b''.join(expected[2*(w-21):2*(w-20)]):
        raise ValueError('Counter bound mismatch')
    print(run('audit.py',w,spectrum,match=f'check{w}.txt').decode(),end='')
    print(run('reject.py',w).decode(),end='')
    if mode=='audit':
        print('Inputs and records passed. No exclusion was rerun.')
        return
    if mode=='alternate':
        if w!=23:
            raise ValueError('Sample belongs to the cutoff-23 run')
        run('sample.py',23,jobs,match='sample23.txt')
        print('Sorted matching sample passed.')
        return
    cpp=['g++','-std=c++20','-O3','-march=native','-D_GLIBCXX_ASSERTIONS','-Wall','-Wextra']
    subprocess.run([*cpp,solvers[w]+'.cpp','-o','bucket'],cwd=work,check=True)
    copy(spectrum/'plan12.txt',work/'plan12.txt')
    run('dispatch.py',12,1,0,1)
    rows=run('collect.py',12).decode().splitlines()
    actual=sorted(tuple(map(int,line.split())) for line in rows)
    by_pair=sorted(row[1:3]+row[5:] for row in actual)
    reference=[tuple(map(int,s.split())) for s in (work/'check12.log').read_text().splitlines()]
    assert by_pair==reference
    print(run('control.py',match='control.txt').decode(),end='',flush=True)
    print(run('planted.py').decode(),end='',flush=True)
    if mode=='controls':
        print('Cutoff-12 and weight-24 controls passed.')
        return
    subprocess.run(['sh','run.sh'],cwd=spectrum,check=True)
    run('dispatch.py',w,jobs,0,1)
    run('collect.py',w,match=f'records{w}.txt')
    print(f'Full H41 exclusion passed through weight {w} in both sectors.')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=('audit','controls','alternate','full'))
    p.add_argument('--cutoff',type=int,choices=tuple(plans),default=23)
    p.add_argument('--jobs',type=int,default=2)
    args=p.parse_args()
    if args.jobs<1:
        p.error('jobs must be positive')
    with TemporaryDirectory() as tmp:
        verify(Path(tmp),args.cutoff,args.mode,args.jobs)


if __name__=='__main__':
    main()
