"""Trace direct ELF call sites for the six reviewed domain procedures."""
from pathlib import Path
import hashlib
import json
import re
import subprocess

root = Path(__file__).resolve().parents[2]
elf = root / 'vendor/isobyu/iso'
bundle = Path(__file__).with_name('domain-review-20261218.json')
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
symbols = {}
for line in subprocess.check_output(['nm', '-n', elf], text=True).splitlines():
    if m := re.fullmatch(r'([0-9a-f]+) [Tt] (.+)', line):
        symbols[int(m[1],16)] = m[2]
seen = []
for record in json.loads(bundle.read_bytes())['records']:
    if record.get('operation') != 'read_function_instructions':
        continue
    assert record['subject']['identity']['sha256'] == sha(elf)
    if record['provider']['id'] != 'ghidra':
        continue
    name = record['parameters']['procedure']
    lines = record['normalized_result']['instructions']
    start = int(lines[0].split(':')[0],16)
    assert symbols[start] == name
    raw = subprocess.check_output(['objdump','-d','--disassemble='+name,elf], text=True)
    direct = {int(a,16):int(b,16) for a,b in re.findall(
        r'^\s*([a-f0-9]+):[^\n]*?\bcallq?\s+([a-f0-9]+)\b',raw,re.M)}
    mapped = {int(m[1],16):int(m[2],16) for s in lines if
              (m := re.fullmatch(r'(0x[0-9a-f]+): CALL (0x[0-9a-f]+)',s))}
    assert direct == mapped, (name, set(direct.items()) ^ set(mapped.items()))
    calls = [{'site':hex(site),'target':hex(t),'symbol':symbols.get(t)} for site,t in sorted(mapped.items())]
    seen.append(dict(symbol=name, entry=hex(start), evidence_id=record['evidence_id'], calls=calls))
assert len(seen)==len({x['symbol'] for x in seen})==6
out = dict(date='2026-12-18', target=str(elf.relative_to(root)),target_sha256=sha(elf),
           bundle=str(bundle.relative_to(root)), bundle_sha256=sha(bundle),
           scope='Direct calls. Ghidra addresses cross-checked by nm and objdump. No inferred semantics.',
           observations=sorted(seen,key=lambda x:x['entry']))
(root/'results/domain-calls-20261218.json').write_text(json.dumps(out,indent=2)+'\n', encoding='utf8')
print(sum(len(x['calls']) for x in seen), 'confirmed direct calls')
for x in seen:
    print(x['symbol'],sorted(set(c['symbol'] or c['target'] for c in x['calls'] if not (c['symbol'] or '').startswith('_gfortran'))))
