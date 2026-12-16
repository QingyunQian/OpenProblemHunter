"""Run PC-90088 offline or audit the recorded calculations.
Adapted from PC-90086 for new counts, stages and per-system replay."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SIZES=dict(small=[7],eight=[8],high=[9,10])
SYSTEMS={7:(140,0),8:(140,140),9:(40,40),10:(3,3)}
MATCH_COUNTS={7:(140*13*(948+228),140*(13*948+78*228**2)),
              8:(400276800,)*2,9:(729907200,)*2,10:(39813120,)*2}
SUMMARY={'small': ((140, 9678, 29313), (140, 12359, 88911)), 'eight': ((280, 374963, 1192507), (280, 534220, 4322186)), 'high': ((86, 5372, 5897), (86, 543, 15824))}

def execute(command, cwd, reference=None):
    print('Running',Path(command[0]).name,reference or '',flush=True)
    out = subprocess.run(command,cwd=cwd,check=True,capture_output=True,text=True)
    got = out.stdout
    stage = Path(reference).stem
    if stage in ('small','eight','high'):
        detail = (ROOT/'trace'/(stage+'.trace')).read_text().splitlines()
        assert sorted(out.stderr.splitlines()) == sorted(detail)
    elif out.stderr:
        print(out.stderr,end='',file=sys.stderr,flush=True)
    if reference:
        expected = (ROOT/reference).read_text()
        if got != expected:
            print(got)
            raise RuntimeError('Transcript mismatch for '+reference)
    print(got,end='',flush=True)
    return got

def detail_check(name, sector, ori, size, fields):
    detail = name+'.trace'
    data = [row.split() for row in (ROOT/'trace'/detail).read_text().splitlines()]
    part = [list(map(int,row[2:])) for row in data
            if row[0]==sector+ori and int(row[1])==size]
    assert sorted(row[0] for row in part)==list(range(SYSTEMS[size][0]))
    assert all(len(row)==6 for row in part)
    assert all(0 <= row[1] < 48 and min(row) >= 0 for row in part)
    assert all(row[3]==row[2]*(1<<row[1]) for row in part)
    assert (len(part),max(row[1] for row in part),
            *[sum(row[k] for row in part) for k in range(2,6)]) == fields

def validate(name, text):
    sizes = SIZES[name]
    wanted = {(sector,s,ori) for sector in 'XZ' for s in sizes
              for ori in 'LR' if s>7 or ori=='L'}
    lines = text.strip().splitlines()
    assert len(lines) == len(wanted)+1
    assignments = dict(X=0,Z=0)
    totals = {c:[0,0,0] for c in "XZ"}
    for line in lines[1:]:
        sector, bound, size, ori, *rest = line.split()
        s = int(size)
        wanted.remove((sector,s,ori))
        systems,dimension,matches,trials,hits,weight31,*counts = map(int,rest)
        assert bound == '30' and hits == 0
        assert weight31 == 0
        assert 0 <= dimension < 48 and trials >= matches >= 0
        assert trials <= (matches << dimension)
        assert systems == SYSTEMS[s]['LR'.index(ori)]
        assert tuple(counts) == MATCH_COUNTS.get(s,())
        if name in ('small','eight','high'):
            detail_check(name,sector,ori,s,(systems,dimension,matches,trials,hits,weight31))
        assignments[sector] += trials
        for j,value in enumerate((systems,matches,trials)):
            totals[sector][j]+=value
    assert not wanted
    assert len((ROOT/'trace'/(name+'.trace')).read_text().splitlines()) == sum(
        sum(SYSTEMS[s])*2 for s in sizes)
    assert tuple(tuple(totals[c]) for c in 'XZ') == SUMMARY[name]
    print(name,'validated',len(lines)-1,'rows. Affine assignments',assignments,flush=True)

def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    ap = argparse.ArgumentParser()
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument('--quick',action='store_true',help='check inputs, schedules and transcripts only')
    mode.add_argument('--only',choices=['small','eight','high','positive'],
                      help='recompute just this stage after auditing all transcripts')
    args = ap.parse_args()
    os.environ.setdefault('OMP_NUM_THREADS','2')
    with TemporaryDirectory() as location:
        work = Path(location)
        graph = work/'graph612.txt'
        witness = work/'witness.txt'
        execute([sys.executable,'-IS',str(ROOT/'graph.py'),str(graph),str(witness)],
                work,'graph.txt')
        for part in ['check']:
            execute([sys.executable,'-IS',str(ROOT/(part+'.py')),str(graph)],work,part+'.txt')
        for name in SIZES:
            validate(name,(ROOT/(name+'.txt')).read_text())
        if args.quick:
            print('Input, coverage and recorded totals checked. C++ searches were not repeated.')
            return
        for name in ['positive','small','eight','high']:
            if args.only and name!=args.only:
                continue
            binary = work/name
            subprocess.run(['g++','-std=c++20','-O3','-march=native','-fopenmp',
                            '-Wall','-Wextra',str(ROOT/(name+'.cpp')),'-o',str(binary)],
                           cwd=work,check=True)
            command = [str(binary),str(graph)]
            if name == 'positive':
                command.append(str(witness))
            output = execute(command,work,name+'.txt')
            if name!='positive':
                validate(name,output)
        if args.only:
            print('Single stage reproduced:',args.only)
        else:
            print('PASS d_X >= 31, 31 <= d_Z <= 40, 31 <= d <= 40')

if __name__ == '__main__':
    main()
