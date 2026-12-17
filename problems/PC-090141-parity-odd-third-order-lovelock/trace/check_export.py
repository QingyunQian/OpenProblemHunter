"""PC-90141. Read the trajectory as data. Never execute its commands."""
import json
import re
from collections import Counter
from datetime import datetime
from pathlib import Path

here = Path(__file__).resolve().parent
package = here.parent
events = [json.loads(line) for line in
          (here / 'session_trajectory_redacted.jsonl').read_text(encoding='utf-8').splitlines()]
steps = {event['source_step']: event for event in events}
assert __debug__ and len(events) == len(steps) == 177
assert list(steps) == sorted(steps)
times = [datetime.fromisoformat(event['utc'].replace('Z', '+00:00')) for event in events]
assert times == sorted(times)
assert Counter(x['tool'] for x in events) == {
    'run_command': 98, 'read_file': 67, 'search_web': 6, 'write_file': 2, 'edit_file': 4}
print('177 timestamped tool events parsed in order')

source = steps[381]['input']['Content']
replacements = 0
for event in events:
    if event['tool'] != 'edit_file':
        continue
    call = event['input']
    edits = json.loads(call['Edits']) if 'Edits' in call else [call]
    for edit in edits:
        assert source.count(edit['Target']) == 1
        source = source.replace(edit['Target'], edit['Replacement'], 1)
        replacements += 1
assert replacements == 7
assert source.encode('utf-8') == (package / 'verify_all.py').read_bytes()
print('Seven replacements reproduce verify_all.py byte for byte')

draft = steps[409]['input']['Content']
final = (package / 'proof.md').read_text(encoding='utf-8')
assert len(draft.splitlines()) == len(final.splitlines()) == 269
assert [i for i, (a, b) in enumerate(zip(draft.splitlines(), final.splitlines()), 1)
        if a != b] == [30, 141, 151]
lines = draft.splitlines(keepends=True)
lines[29] = lines[29].replace(r'\star T^', r'\star \widehat{T}^')
assert ''.join(lines).replace('verify_pc90141.py', 'verify_all.py') == final
print('Proof differences limited to the operator hats and verifier filename')

def without_duration(text):
    return re.sub(r'in [0-9.]+s!', 'in <time>!', text.replace('\r\n', '\n').strip())

last = steps[410]['output']
assert 'Command exited with code 0.' in last
assert without_duration(last.split('Command output:', 1)[1]) == without_duration(
    (package / 'verification_output.txt').read_text(encoding='utf-8'))
print('Final recorded output matches the packaged checks apart from timing')
