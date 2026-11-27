"""Verify the 25 local distribution files against the frozen source manifest.

External source paths in the manifest are provenance only: this tool never
opens the CRIS worktree, its Git metadata, or its regression counter. It writes
only a new caller-selected evidence directory inside CRIS_REA.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / 'evidence/environment/source_manifest.json'
VENDOR = ROOT / 'vendor/isobyu'


def verify_distribution(manifest_path=MANIFEST, vendor=VENDOR):
    raw = manifest_path.read_bytes()
    manifest = json.loads(raw.decode('utf-8-sig'))
    if not isinstance(manifest, list) or len(manifest) != 25:
        raise ValueError('Expected the frozen 25-file distribution manifest')
    names = set()
    resources = []
    for entry in manifest:
        if not isinstance(entry, dict):
            raise ValueError('Invalid distribution manifest entry')
        name = entry.get('name')
        if (not isinstance(name, str) or not name or name in names or
                name in {'.', '..'} or '/' in name or '\\' in name or ':' in name):
            raise ValueError('Invalid or duplicate distribution filename')
        names.add(name)
        expected = entry.get('sha256')
        length = entry.get('length')
        if (not isinstance(expected, str) or not re.fullmatch(r'[a-f0-9]{64}', expected)
                or type(length) is not int or length < 0):
            raise ValueError('Invalid frozen fingerprint or size for ' + name)
        path = vendor / name
        row = {'name': name, 'path': str(path.resolve()), 'expected_sha256': expected,
               'expected_bytes': length, 'matches_frozen_distribution': False}
        try:
            if path.is_symlink():
                raise ValueError('Distribution member must be a regular local file')
            data = path.read_bytes()
            actual = hashlib.sha256(data).hexdigest()
            row.update(actual_sha256=actual, actual_bytes=len(data),
                       matches_frozen_distribution=actual == expected and len(data) == length)
        except (OSError, ValueError) as error:
            row['error'] = str(error)
        resources.append(row)
    passed = all(row['matches_frozen_distribution'] for row in resources)
    return {'at_utc': datetime.now(timezone.utc).isoformat(),
            'scope': 'Local distribution byte identity against its frozen original manifest only',
            'limitations': 'Does not inspect or establish the current state of any external CRIS worktree',
            'manifest_path': str(manifest_path.resolve()),
            'manifest_sha256': hashlib.sha256(raw).hexdigest(),
            'resource_count': len(resources), 'distribution_matches_frozen_manifest': passed,
            'resources': resources}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path, help='New evidence directory')
    args = parser.parse_args(argv)
    destination = args.output.resolve()
    if (not destination.is_relative_to(ROOT) or destination.is_relative_to(ROOT / 'vendor')
            or destination.exists()):
        parser.error('output must be a new directory inside CRIS_REA, outside vendor')
    record = verify_distribution()
    record['verifier_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    destination.mkdir(parents=True, exist_ok=False)
    target = destination / 'distribution-verification.json'
    with target.open('x', encoding='utf-8') as handle:
        json.dump(record, handle, ensure_ascii=False, indent=2)
        handle.write('\n')
    print(json.dumps({'distribution_matches_frozen_manifest': record['distribution_matches_frozen_manifest'],
                      'files': record['resource_count'], 'record': str(target)}))
    return 0 if record['distribution_matches_frozen_manifest'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
