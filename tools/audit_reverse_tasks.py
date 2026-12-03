"""Find unfinished research requirements and new gap statements; never certify semantics by count."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
GAP = re.compile(r'尚未|未完成|未闭合|仍未|仍需|未知|inconclusive|剩余|not_verified')
STATUSES = {'open', 'in_progress', 'awaiting_review', 'partially_recovered', 'blocked_external', 'closed'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reports(root):
    return sorted([*root.glob('docs/NATIVE_*.md'), root / 'docs/DATABASE_FORMATS.md',
                   root / 'docs/INVESTIGATION.md', root / 'docs/DEVELOPMENT_PLAN.md', root / 'README.md'])


def requirement(task):
    return {key: task[key] for key in ('id', 'program', 'question', 'completion_evidence_required')}


def requirement_fingerprint(task):
    return hashlib.sha256(json.dumps(requirement(task), sort_keys=True, ensure_ascii=False).encode()).hexdigest()


def gap_statements(root):
    result = []
    for path in reports(root):
        name = path.relative_to(root).as_posix()
        for line, text in enumerate(path.read_text(encoding='utf-8-sig').splitlines(), 1):
            if GAP.search(text):
                result.append({'id': hashlib.sha256((name + '\0' + text.strip()).encode()).hexdigest(),
                               'path': name, 'line': line, 'text': text.strip()})
    return result


def audit(root, ledger):
    errors = []
    if type(ledger.get('schema_version')) is not int or ledger['schema_version'] != 1 or type(ledger.get('tasks')) is not list:
        raise ValueError('Unsupported task ledger')
    tasks = ledger['tasks']
    names = [t['id'] for t in tasks]
    if not names or any(type(name) is not str or not name for name in names) or len(set(names)) != len(names):
        raise ValueError('Nonempty unique requirements required')
    by_id = {t['id']: t for t in tasks}
    binding = ledger.get('requirements_baseline', {})
    baseline_path = (root / binding.get('path', '')).resolve()
    if not baseline_path.is_relative_to(root.resolve()) or not baseline_path.is_file() or sha(baseline_path) != binding.get('sha256'):
        errors.append({'error': 'Missing or stale immutable requirement baseline'})
    else:
        baseline = json.loads(baseline_path.read_text(encoding='utf-8-sig'))
        originals = baseline.get('requirements', [])
        if not originals or len({t['id'] for t in originals}) != len(originals):
            errors.append({'error': 'Empty or duplicate original requirements'})
        for original in originals:
            if original['id'] not in by_id or requirement(by_id[original['id']]) != original:
                errors.append({'error': 'Original requirement removed or narrowed', 'task': original['id']})
    for task in tasks:
        if task.get('status') not in STATUSES or any(type(task.get(key)) is not str or not task[key].strip()
                                                 for key in ('program','question','completion_evidence_required')):
            errors.append({'task': task['id'], 'error': 'Missing scope, criterion or status'})
        dependencies = task.get('depends_on', [])
        if not isinstance(dependencies, list) or any(d not in by_id or d == task['id'] for d in dependencies):
            errors.append({'task': task['id'], 'error': 'Invalid dependencies'})
            continue
        if task['status'] == 'closed':
            closure = task.get('closure_review', {})
            if closure.get('scope_matches_original_requirement') is not True or type(closure.get('reviewer')) is not str or not closure['reviewer'].strip() or closure.get('remaining') != []:
                errors.append({'task': task['id'], 'error': 'Closure lacks explicit full-scope independent review'})
            if type(task.get('author')) is not str or not task['author'].strip() or closure.get('reviewer') == task.get('author') or closure.get('result') != 'accepted_full_requirement':
                errors.append({'task': task['id'], 'error': 'Closure author/reviewer/result not independent and explicit'})
            if closure.get('requirement_fingerprint') != requirement_fingerprint(task):
                errors.append({'task': task['id'], 'error': 'Closure does not bind the original requirement text'})
            bindings = closure.get('sources', [])
            if not bindings:
                errors.append({'task': task['id'], 'error': 'Closure lacks evidence'})
            for binding in bindings:
                path = (root / binding['path']).resolve()
                if not path.is_relative_to(root.resolve()) or not path.is_file() or sha(path) != binding['sha256']:
                    errors.append({'task': task['id'], 'error': 'Stale or absent closure evidence', 'binding': binding})
            if any(by_id[d]['status'] != 'closed' for d in dependencies):
                errors.append({'task': task['id'], 'error': 'Dependency remains open'})
    def visit(name, active, done):
        if name in active:
            raise ValueError('Dependency cycle')
        if name in done:
            return
        active.add(name)
        for other in by_id[name].get('depends_on', []):
            if other in by_id:
                visit(other, active, done)
        active.remove(name)
        done.add(name)
    done = set()
    for name in names:
        visit(name, set(), done)
    actual = gap_statements(root)
    recorded = {entry['id']: entry for entry in ledger.get('gap_statements', [])}
    if len(recorded) != len(ledger.get('gap_statements', [])):
        errors.append({'error': 'Duplicate gap statement identities'})
    unmapped = []
    for entry in actual:
        previous = recorded.get(entry['id'])
        if previous is None:
            unmapped.append(entry)
        elif not previous.get('task_ids') or any(name not in by_id for name in previous['task_ids']):
            errors.append({'error': 'Gap has no valid owning requirement', 'gap': entry['id']})
        elif previous['path'] != entry['path'] or previous['text'] != entry['text']:
            errors.append({'error': 'Gap text/identity drift', 'gap': entry['id']})
        elif all(by_id[name]['status'] == 'closed' for name in previous['task_ids']):
            errors.append({'error': 'Current gap text remains despite every owning task being closed', 'gap': entry['id']})
    for report, owners in ledger.get('report_owners', {}).items():
        if not isinstance(owners, list) or not owners or any(owner not in by_id for owner in owners):
            errors.append({'error': 'Report has no valid requirement ownership', 'report': report})
    evidence_gaps = []
    for source in ledger.get('evidence_gap_sources', []):
        path = (root/source['path']).resolve()
        if not path.is_relative_to(root.resolve()) or not path.is_file() or sha(path) != source['sha256']:
            errors.append({'error': 'Stale structured gap source', 'path': source['path']})
            continue
        value = json.loads(path.read_text(encoding='utf-8-sig'))
        for key in source['json_keys']:
            value = value[key]
        if not isinstance(value, list) or not source.get('task_ids') or any(x not in by_id for x in source['task_ids']):
            errors.append({'error': 'Invalid structured gap mapping', 'path': source['path']})
            continue
        if value:
            evidence_gaps.append({'path': source['path'], 'json_keys': source['json_keys'], 'remaining': value, 'task_ids':source['task_ids']})
            if all(by_id[name]['status'] == 'closed' for name in source['task_ids']):
                errors.append({'error': 'Structured evidence still has unresolved work despite closed tasks', 'path':source['path']})
    unseen_reports = sorted(p.relative_to(root).as_posix() for p in reports(root)
                            if p.relative_to(root).as_posix() not in ledger.get('report_owners', {}))
    pending = [t for t in tasks if t['status'] != 'closed']
    return {'status': 'invalid_ledger' if errors else 'continue_required' if pending or unmapped or unseen_reports or evidence_gaps
            else 'ready_for_manual_full_scope_completion_audit',
            'automatic_semantic_completion_claim': False, 'errors': errors,
            'pending_tasks': pending, 'new_gap_statements': unmapped, 'unregistered_reports': unseen_reports,
            'structured_evidence_gaps': evidence_gaps,
            'current_gap_statements': actual, 'registered_tasks': len(tasks),
            'text_scan_limit': 'Gap vocabulary is a triage aid. Absence of text matches does not prove all code, inputs or consumers are understood.'}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, help='Research checkout containing the ledger and its sources')
    parser.add_argument('--ledger', type=Path, help='Ledger file within the research root (default: docs/REVERSE_TASKS.json)')
    parser.add_argument('--output', required=True, type=Path, help='New report file')
    args = parser.parse_args(argv)
    root = (args.root or ROOT).resolve()
    ledger_path = args.ledger or root / 'docs/REVERSE_TASKS.json'
    if args.root is not None and not ledger_path.is_absolute():
        ledger_path = root / ledger_path
    ledger_path = ledger_path.resolve()
    output = args.output.resolve()
    if not root.is_dir():
        parser.error('Research root must be an existing directory')
    if not ledger_path.is_relative_to(root) or not ledger_path.is_file():
        parser.error('Provide an existing --ledger file within the research root')
    if output.exists():
        parser.error('Use a new report file')

    try:
        ledger = json.loads(ledger_path.read_text(encoding='utf-8-sig'))
        report_paths = reports(root)
        if any(not path.resolve().is_relative_to(root) for path in report_paths):
            raise ValueError('A research document resolves outside the research root')
        result = audit(root, ledger)
        candidates = [ledger_path, *report_paths]
        baseline = ledger.get('requirements_baseline', {}).get('path')
        if baseline:
            candidates.append(root / baseline)
        candidates.extend(root / source['path'] for source in ledger.get('evidence_gap_sources', []))
        sources = []
        for candidate in candidates:
            path = candidate.resolve()
            if path.is_relative_to(root) and path.is_file():
                sources.append({'path': path.relative_to(root).as_posix(), 'sha256': sha(path)})
        tool = Path(__file__).resolve()
        sources.insert(0, {'path': tool.relative_to(root).as_posix() if tool.is_relative_to(root) else tool.name,
                           'sha256': sha(tool)})
        result.update(created_utc=datetime.now(timezone.utc).isoformat(), sources=sources)

        with output.open('x', encoding='utf-8') as handle:
            json.dump(result, handle, ensure_ascii=False, indent=2)
            handle.write('\n')
    except (OSError, ValueError, TypeError, KeyError, AttributeError) as error:
        parser.error(str(error))

    print(json.dumps({'status': result['status'], 'pending_tasks': len(result['pending_tasks']),
                      'new_gap_statements': len(result['new_gap_statements']),
                      'unregistered_reports': len(result['unregistered_reports']), 'errors': result['errors']},
                     ensure_ascii=False))
    return int(bool(result['errors']))


if __name__ == '__main__':
    raise SystemExit(main())
