# SPDX-License-Identifier: Apache-2.0
"""Replay every fixture in isolated Python processes. No external packages."""
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parent


def require(ok, label):
    if not ok:
        raise RuntimeError(label)


def run(*args, mode='-I', exit_code=0, output=None):
    p = subprocess.run([sys.executable, mode, *args], cwd=BASE,
                       stdout=output or subprocess.PIPE, stderr=subprocess.PIPE)
    require(p.returncode == exit_code and not p.stderr,
            (args, mode, p.returncode, p.stdout, p.stderr))
    return p.stdout


def accepted(name, *args, expected, modes=('-I', '-IO')):
    for mode in modes:
        result = json.loads(run('verify.py', *args, mode=mode))
        require(result['valid'] is True and result['strict_target'] is False, name)
        require(all(result[key] == val for key, val in expected.items()), (name, result))
    print(name, ','.join(modes), json.dumps(result, sort_keys=True))


def rejected(name, *args, reason):
    for mode in ('-I', '-IO'):
        result = json.loads(run('verify.py', *args, mode=mode, exit_code=1))
        require(result['valid'] is False and result['reason'].startswith(reason), (name, result))
    print(name, '-I,-IO rejected', reason)


def main(work):
    expected = 'PASS 4 positives, 13 rejections'
    text = run('verify.py', '--self-test')
    require(text == run('verify.py', '--self-test', mode='-IO'), 'inconsistent tests')
    require(text.decode().endswith(expected + '\n'), expected)
    print('verify.py --self-test -I,-IO')
    print(text.decode(), end='')
    require(run('verify.py', '--example') == (BASE / 'example.json').read_bytes(),
            'example reproduction')
    print('verify.py --example matches example.json')
    accepted('example.json', 'example.json', expected=dict(
        mu_upper='2699/1000', states=28986, edges=65329,
        ratio_max='62834774384904079693/23281517431664167438'))
    accepted('r6.json', 'r6.json', expected=dict(
        mu_upper='2691/1000', states=393760, edges=866858,
        ratio_max='254873794533/94731567605'), modes=('-I',))
    for name, error in [('reject-empty.json', 'fields'), ('reject-invalid.json', 'Expecting'),
                        ('reject-extra.json', 'fields')]:
        rejected(name, name, reason=error)
    accepted('reset.jsonl', '--cover', 'reset.jsonl', expected=dict(
        states=4, edges=13, traps=0, tail=0, mu_upper='10/3', ratio_max='10/3',
        improves_record=False))
    require(run('make_cover.py', 'history', '7') == (BASE / 'history.jsonl').read_bytes(),
            'history reproduction')
    print('make_cover.py history 7 matches history.jsonl')
    accepted('history.jsonl', '--cover', 'history.jsonl', expected=dict(
        states=427, edges=1174, traps=3, tail=1, mu_upper='113036336591540/41187122533673',
        ratio_max='113036336591540/41187122533673', improves_record=False))
    cases = json.loads((BASE / 'adversarial.json').read_text(encoding='utf-8'))
    require(len(cases) == len({c['id'] for c in cases}) == 35, 'case count')
    case = work / 'case.jsonl'
    for item in cases:
        case.write_bytes(item['certificate'].encode('utf-8'))
        rejected(item['id'], '--cover', case, reason=item['expected'])
    large = work / 'scale.jsonl'
    with large.open('wb') as stream:
        run('make_cover.py', 'scale', '450001', output=stream)
    require(large.stat().st_size > 8000000, 'scale file size')
    accepted('make_cover.py scale 450001', '--cover', large, expected=dict(
        states=450001, edges=1350004, traps=0, tail=0, mu_upper='3/1', ratio_max='3/1',
        improves_record=False), modes=('-I',))
    print('PASS all checks')


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        main(Path(tmp))
