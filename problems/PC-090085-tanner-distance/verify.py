"""Run PC-90085 offline or audit the recorded calculations."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SIZES = dict(early=range(4,8), middle=[8], nine=[9], high=[10,11])
SYSTEMS = {4:(73073,None),5:(52052,52052),6:(78988,78988),7:(89544,89544),
           8:(217217,246246),9:(26,26),10:(26,26),11:(26,26)}
SUMMARY = {'early': ((514241,8724,11523),(514241,3215,3742)),
           'middle': ((463463,2222288,11885864),(463463,2010439,6596410)),
           'nine': ((52,989414,3362813),(52,748681,1122677)),
           'high': ((104,373671,685906),(104,149079,237748))}
MATCH_COUNTS = {9:(474439680,6002586432),10:(201277440,9661317120),
                11:(138018816,138018816)}

def execute(command, cwd, reference=None):
    print('Running',Path(command[0]).name,reference or '',flush=True)
    got = subprocess.check_output(command, cwd=cwd, text=True)
    if reference:
        expected = (ROOT/reference).read_text()
        if got != expected:
            print(got)
            raise RuntimeError('Transcript mismatch for '+reference)
    print(got,end='',flush=True)
    return got

def detail_check(name, sector, ori, size, fields):
    detail = 'nine-trace.txt' if name == 'nine' else 'trace.txt'
    data = [row.split() for row in (ROOT/'trace'/detail).read_text().splitlines()]
    part = [list(map(int,row[2:])) for row in data
            if row[0]==sector+ori and int(row[1])==size]
    assert sorted(row[0] for row in part)==list(range(26))
    assert all(len(row)==6 for row in part)
    assert all(row[3]==row[2]*(1<<row[1]) for row in part)
    assert (len(part),max(row[1] for row in part),
            *[sum(row[k] for row in part) for k in range(2,6)]) == fields

def validate(name, text):
    sizes = SIZES[name]
    wanted = {(sector,s,ori) for sector in 'XZ' for s in sizes
              for ori in 'LR' if s>4 or ori=='L'}
    lines = text.strip().splitlines()
    assert len(lines) == len(wanted)+1
    assignments = dict(X=0,Z=0)
    totals = {c:[0,0,0] for c in "XZ"}
    for line in lines[1:]:
        sector, bound, size, ori, *rest = line.split()
        s = int(size)
        wanted.remove((sector,s,ori))
        systems,dimension,matches,trials,hits,weight34,*counts = map(int,rest)
        assert bound == '33' and hits == 0 and weight34 >= 0
        assert 0 <= dimension < 48 and trials >= matches >= 0
        assert trials <= (matches << dimension)
        assert systems == SYSTEMS[s]['LR'.index(ori)]
        assert tuple(counts) == MATCH_COUNTS.get(s,())
        if name in ('nine','high'):
            detail_check(name,sector,ori,s,(systems,dimension,matches,trials,hits,weight34))
        assignments[sector] += trials
        for j,value in enumerate((systems,matches,trials)):
            totals[sector][j]+=value
    assert not wanted
    assert tuple(tuple(totals[c]) for c in 'XZ') == SUMMARY[name]
    print(name,'validated',len(lines)-1,'rows. Affine assignments',assignments,flush=True)

def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    ap = argparse.ArgumentParser()
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument('--quick',action='store_true',help='check inputs, schedules and transcripts only')
    mode.add_argument('--only',choices=['early','middle','nine','high','positive'],
                      help='recompute just this stage after auditing all transcripts')
    args = ap.parse_args()
    os.environ.setdefault('OMP_NUM_THREADS','2')
    with TemporaryDirectory() as location:
        work = Path(location)
        graph = work/'graph504.txt'
        witness = work/'504X.txt'
        execute([sys.executable,'-IS',str(ROOT/'graph.py'),str(graph),str(witness)],
                work,'graph.txt')
        for part in ['check_small','check_high']:
            execute([sys.executable,'-IS',str(ROOT/(part+'.py')),str(graph)],work,part+'.txt')
        for name in SIZES:
            validate(name,(ROOT/(name+'.txt')).read_text())
        if args.quick:
            print('Input, coverage and recorded totals checked. C++ searches were not repeated.')
            return
        for name in ['positive','early','middle','nine','high']:
            if args.only and name!=args.only:
                continue
            binary = work/name
            subprocess.run(['g++','-std=c++20','-O3','-march=native','-fopenmp',
                            '-Wall','-Wextra',str(ROOT/(name+'.cpp')),'-o',str(binary)],
                           cwd=work,check=True)
            command = [str(binary),str(graph)]
            if name == 'positive':
                command.append(str(witness))
            if name in ('early','middle'):
                sizes = SIZES[name]
                command += [str(min(sizes)),str(max(sizes)),'XZ']
            output = execute(command,work,name+'.txt')
            if name!='positive':
                validate(name,output)
        if args.only:
            print('Single stage reproduced:',args.only)
        else:
            print('PASS d_X = 34, d_Z >= 34, d = 34')

if __name__ == '__main__':
    main()
