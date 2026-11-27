"""Index source-bound native function bodies and unresolved control transfers.

This records machine-code facts and links existing REA evidence. It neither
implements scientific algorithms nor treats symbol names as recovered semantics.
"""
import argparse
from bisect import bisect_right
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import struct

try:
    from .audit_native_coverage import parse_objdump_symbols, PROGRAMS
except ImportError:
    from audit_native_coverage import parse_objdump_symbols, PROGRAMS

ROOT = Path(__file__).resolve().parents[1]
EXPORT = ROOT / 'evidence/native/full-static-20261023/export'
RUN = '20261023T051204057539Z-67b75245'
STATIC = ROOT / 'evidence/native/coverage-20261023-final'


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


class ElfBytes:
    def __init__(self, raw):
        if raw[:6] != b'\x7fELF\x02\x01':
            raise ValueError('Only little-endian ELF64 is admitted')
        self.raw = raw
        phoff = struct.unpack_from('<Q', raw, 32)[0]
        phsize, phnum = struct.unpack_from('<HH', raw, 54)
        if phsize < 56 or phoff + phsize * phnum > len(raw):
            raise ValueError('Invalid ELF program headers')
        self.segments = []
        for i in range(phnum):
            kind, flags, off, va, _, size, memsize, _ = struct.unpack_from('<IIQQQQQQ', raw, phoff+i*phsize)
            if kind == 1:
                if off + size > len(raw):
                    raise ValueError('Truncated load segment')
                self.segments.append((va, va+size, off, flags, memsize))

    def read(self, address, size):
        candidates = [(lo, off) for lo, hi, off, _, _ in self.segments
                      if lo <= address and address + size <= hi]
        if len(candidates) != 1:
            raise ValueError('Address range is not uniquely file-backed: '+hex(address))
        lo, off = candidates[0]
        return self.raw[off+address-lo:off+address-lo+size]


def assembly_records(text):
    """Retain wrapped byte rows; ignore headings, never invent missing bytes."""
    records = []
    for number, line in enumerate(text.splitlines(), 1):
        match = re.match(r'^\s*([0-9a-fA-F]+):\t([0-9a-fA-F ]+)(?:\t(.*))?$', line)
        if not match:
            continue
        address, raw, instruction = match.groups()
        raw = bytes.fromhex(raw)
        if not raw:
            continue
        records.append({'address': int(address, 16), 'bytes': raw,
                        'instruction': (instruction or '').strip(), 'line': number})
    if not records:
        raise ValueError('No GNU objdump byte rows parsed')
    return records


def transfer(instruction):
    # Prefixes can precede x86 calls/jumps; comment addresses are not destinations.
    match = re.match(r'(?:(?:bnd|notrack|repz|repnz)\s+)*(callq?|jmpq?|j[a-z]+|loop[a-z]*)\s+(.+)', instruction)
    if not match:
        return None
    opcode, operand = match.groups()
    operand = operand.split('#', 1)[0].strip()
    direct = re.match(r'^([0-9a-fA-F]+)(?:\s+<([^>]+)>)?$', operand)
    return {'opcode': opcode, 'operand': operand,
            'kind': 'direct' if direct else 'indirect_or_unresolved',
            'target': hex(int(direct[1], 16)) if direct else None,
            'display_symbol': direct[2] if direct else None}


def build(binary):
    target = ROOT/'vendor/isobyu'/binary
    target_raw = target.read_bytes()
    elf = ElfBytes(target_raw)
    manifest_path = EXPORT/'runs'/RUN/(binary+'.manifest.json')
    manifest_raw = manifest_path.read_bytes()
    manifest = json.loads(manifest_raw)
    if manifest['target']['sha256'] != digest(target_raw):
        raise ValueError('Target identity mismatch: '+binary)
    symbol_path, asm_path = STATIC/(binary+'.symbols.txt'), STATIC/(binary+'.asm.txt')
    symbol_raw, asm_raw = symbol_path.read_bytes(), asm_path.read_bytes()
    symbols = parse_objdump_symbols(symbol_raw.decode('utf-8'))
    entries = {}
    for symbol in symbols:
        key = symbol['address']
        item = entries.setdefault(key, {'address': key, 'names': [], 'sizes': [],
            'assembly_byte_rows': 0, 'assembly_bytes': 0, 'transfers': [],
            'semantic_status': 'not_established_by_inventory'})
        if symbol['name'] not in item['names']: item['names'].append(symbol['name'])
        if symbol['size'] not in item['sizes']: item['sizes'].append(symbol['size'])
    starts = sorted(int(a, 16) for a in entries)
    rows = assembly_records(asm_raw.decode('utf-8'))
    parsed_bytes = 0
    unowned = []
    for row in rows:
        address, raw = row['address'], row['bytes']
        if elf.read(address, len(raw)) != raw:
            raise ValueError(f'Disassembly/ELF byte mismatch {binary}:{address:#x}')
        parsed_bytes += len(raw)
        pos = bisect_right(starts, address)-1
        owner = entries[hex(starts[pos])] if pos >= 0 else None
        if owner is not None and address + len(raw) > starts[pos] + max(owner['sizes']):
            owner = None
        t = transfer(row['instruction'])
        if owner is not None:
            owner['assembly_byte_rows'] += 1
            owner['assembly_bytes'] += len(raw)
        if t is not None:
            t.update(site=hex(address), assembly_line=row['line'], bytes=raw.hex())
            dest = entries.get(t['target'])
            t['target_entry_names'] = dest['names'] if dest else []
            t['within_owner_range'] = (owner is not None and t['target'] is not None and
                int(owner['address'],16) <= int(t['target'],16) < int(owner['address'],16)+max(owner['sizes']))
            (owner['transfers'] if owner else unowned).append(t)
    for address, item in entries.items():
        success = manifest['successes'].get(address)
        item['rea'] = ({k: success[k] for k in ('evidence_id','name','raw_file','raw_sha256',
                           'derived_file','derived_sha256')} if success else None)
        item['fortran_name_candidate'] = any(n.endswith('_') and not n.startswith('_') for n in item['names'])
        item['embedded_source_references'] = []
        item['pseudocode_warnings'] = []
        if success and item['fortran_name_candidate']:
            raw = (EXPORT/success['derived_file']).read_bytes()
            if digest(raw) != success['derived_sha256']:
                raise ValueError('Derived pseudocode fingerprint mismatch')
            code = raw.decode('utf-8')
            item['embedded_source_references'] = sorted(set(re.findall(r'\.\./source/[^\s\"\']+\.f(?:90)?', code)))
            item['pseudocode_warnings'] = re.findall(r'/\* WARNING: (.*?)\*/', code, re.S)
        item['direct_call_sites'] = sum(t['kind']=='direct' and t['opcode'].startswith('call') for t in item['transfers'])
        item['unresolved_transfer_sites'] = sum(t['kind']!='direct' for t in item['transfers'])
        item['symbol_range_bytes_not_decoded'] = max(item['sizes'])-item['assembly_bytes']
    counts = dict(functions=len(entries), fortran_name_candidates=sum(x['fortran_name_candidate'] for x in entries.values()),
        functions_with_rea=sum(x['rea'] is not None for x in entries.values()), verified_objdump_byte_rows=len(rows),
        verified_objdump_bytes=parsed_bytes, direct_call_sites=sum(x['direct_call_sites'] for x in entries.values()),
        unresolved_transfer_sites=sum(x['unresolved_transfer_sites'] for x in entries.values()),
        candidate_unresolved_transfer_sites=sum(x['unresolved_transfer_sites'] for x in entries.values() if x['fortran_name_candidate']),
        unowned_transfers=len(unowned), candidate_warning_functions=sum(bool(x['pseudocode_warnings']) for x in entries.values() if x['fortran_name_candidate']))
    return {'binary': binary, 'target_sha256': digest(target_raw), 'counts': counts,
            'sources': [{'path':p.relative_to(ROOT).as_posix(),'sha256':digest(raw)} for p,raw in
                        [(target,target_raw),(manifest_path,manifest_raw),(symbol_path,symbol_raw),(asm_path,asm_raw)]],
            'functions': list(entries.values()), 'unowned_transfers': unowned,
            'limitations': ['Static instructions are not executed paths.', 'Symbol ranges may include padding or data; nondecoded bytes remain explicit.',
                           'Fortran-name candidates are a naming filter, not proven application/runtime attribution.',
                           'Indirect transfers remain unresolved; return instructions are not enumerated as call targets.',
                           'No scientific semantic completion claim is made.']}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args(); out=args.output.resolve()
    if not out.is_relative_to(ROOT) or out.is_relative_to(ROOT/'vendor'):
        parser.error('Output must be inside the research workspace, outside vendor')
    out.mkdir(parents=True,exist_ok=False)
    summary={'created_utc':datetime.now(timezone.utc).isoformat(),'scope':'Static function/control-transfer index, not complete semantics',
             'tool_sha256':digest(Path(__file__).read_bytes()),'binaries':{}}
    for binary in PROGRAMS:
        report=build(binary)
        (out/(binary+'.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        summary['binaries'][binary]=report['counts']
        print(json.dumps({'binary':binary,**report['counts']}),flush=True)
    (out/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
