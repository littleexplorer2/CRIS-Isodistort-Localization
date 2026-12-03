"""Guard against accidentally closing partial research or dropping original scope."""
from contextlib import redirect_stderr, redirect_stdout
import copy
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
import audit_reverse_tasks as audit


class ResearchLifecycleTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name).resolve()
        (self.root/'docs').mkdir()
        for path in ['docs/DATABASE_FORMATS.md','docs/INVESTIGATION.md','docs/DEVELOPMENT_PLAN.md','README.md']:
            (self.root/path).write_text('Fixture research index\n')
        task={'id':'A','program':'iso','question':'Every declared branch','completion_evidence_required':'All branches reviewed','status':'open','depends_on':[],'progress_evidence':[]}
        second=copy.deepcopy(task);second.update(id='B',question='Every consumer')
        baseline=self.root/'baseline.json'
        baseline.write_text(json.dumps({'requirements':[audit.requirement(task),audit.requirement(second)]}))
        self.ledger={'schema_version':1,'tasks':[task,second],'requirements_baseline':{'path':'baseline.json','sha256':audit.sha(baseline)},
                     'report_owners':{p.relative_to(self.root).as_posix():['A'] for p in audit.reports(self.root)},'gap_statements':[],'evidence_gap_sources':[]}
        (self.root/'proof.json').write_text('{"scope":"independently reviewed fixture"}\n')

    def close(self,index):
        task=self.ledger['tasks'][index];task.update(status='closed',author='author')
        task['closure_review']={'scope_matches_original_requirement':True,'reviewer':'reviewer','remaining':[],
            'result':'accepted_full_requirement','requirement_fingerprint':audit.requirement_fingerprint(task),
            'sources':[{'path':'proof.json','sha256':audit.sha(self.root/'proof.json')}]}

    def result(self):
        return audit.audit(self.root,self.ledger)

    def test_open_requirement_requires_continuation(self):
        self.assertEqual(self.result()['status'],'continue_required')

    def test_one_finished_batch_keeps_other_requirement(self):
        self.close(0);result=self.result()
        self.assertEqual(result['status'],'continue_required')
        self.assertEqual([x['id'] for x in result['pending_tasks']],['B'])

    def test_all_reviewed_still_needs_manual_package_audit(self):
        self.close(0);self.close(1);result=self.result()
        self.assertEqual(result['status'],'ready_for_manual_full_scope_completion_audit')
        self.assertIs(result['automatic_semantic_completion_claim'],False)

    def test_empty_ledger_is_not_completion(self):
        self.ledger['tasks']=[]
        with self.assertRaises(ValueError):self.result()

    def test_removed_original_requirement(self):
        self.ledger['tasks'].pop()
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_narrowed_original_requirement(self):
        self.ledger['tasks'][0]['question']='One convenient sample'
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_stale_requirement_baseline(self):
        (self.root/'baseline.json').write_text('{}')
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_false_string_not_review_approval(self):
        self.close(0);self.ledger['tasks'][0]['closure_review']['scope_matches_original_requirement']='false'
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_author_self_review_does_not_close(self):
        self.close(0);self.ledger['tasks'][0]['closure_review']['reviewer']='author'
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_scope_fingerprint_does_not_match(self):
        self.close(0);self.ledger['tasks'][0]['closure_review']['requirement_fingerprint']='0'*64
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_stale_closure_evidence(self):
        self.close(0);(self.root/'proof.json').write_text('{"scope":"changed"}')
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_open_dependency_blocks_closure(self):
        self.close(0);self.ledger['tasks'][0]['depends_on']=['B']
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_dependency_cycle(self):
        self.ledger['tasks'][0]['depends_on']=['B'];self.ledger['tasks'][1]['depends_on']=['A']
        with self.assertRaises(ValueError):self.result()

    def test_new_report_gap_is_automatically_queued(self):
        (self.root/'docs/NATIVE_NEW.md').write_text('尚未解析下游消费者\n',encoding='utf-8')
        result=self.result()
        self.assertEqual(result['unregistered_reports'],['docs/NATIVE_NEW.md'])
        self.assertEqual(len(result['new_gap_statements']),1)

    def test_registered_gap_cannot_disappear_behind_closed_task(self):
        (self.root/'docs/INVESTIGATION.md').write_text('剩余调用未完成\n',encoding='utf-8')
        entry=audit.gap_statements(self.root)[0];entry.update(task_ids=['A'])
        self.ledger['gap_statements']=[entry];self.close(0)
        self.assertEqual(self.result()['status'],'invalid_ledger')

    def test_structured_remaining_survives_prose_without_keywords(self):
        p=self.root/'remaining.json';p.write_text('{"remaining":["Unexamined callback writers"]}')
        self.ledger['evidence_gap_sources']=[{'path':'remaining.json','sha256':audit.sha(p),'json_keys':['remaining'],'task_ids':['A']}]
        self.close(0);self.close(1)
        result=self.result();self.assertEqual(result['status'],'invalid_ledger');self.assertEqual(len(result['structured_evidence_gaps']),1)

    def test_bool_schema_version_rejected(self):
        self.ledger['schema_version']=True
        with self.assertRaises(ValueError):self.result()

    def test_cli_writes_report_from_separate_research_root(self):
        ledger = self.root / 'local-ledger.json'
        ledger.write_text(json.dumps(self.ledger), encoding='utf-8')
        report = self.root / 'audit.json'
        arguments = ['--root', str(self.root), '--ledger', ledger.name, '--output', str(report)]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(audit.main(arguments), 0)
        payload = json.loads(report.read_text(encoding='utf-8'))
        self.assertEqual(payload['status'], 'continue_required')
        self.assertFalse(payload['automatic_semantic_completion_claim'])
        self.assertIn('local-ledger.json', [source['path'] for source in payload['sources']])
        unchanged = report.read_bytes()
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as failure:
            audit.main(arguments)
        self.assertEqual(failure.exception.code, 2)
        self.assertEqual(report.read_bytes(), unchanged)

    def test_cli_records_missing_baseline_as_invalid(self):
        ledger = self.root / 'local-ledger.json'
        self.ledger['requirements_baseline']['path'] = 'missing.json'
        ledger.write_text(json.dumps(self.ledger), encoding='utf-8')
        report = self.root / 'audit.json'
        with redirect_stdout(io.StringIO()):
            code = audit.main(['--root', str(self.root), '--ledger', str(ledger), '--output', str(report)])
        self.assertEqual(code, 1)
        self.assertEqual(json.loads(report.read_text(encoding='utf-8'))['status'], 'invalid_ledger')


if __name__=='__main__':
    unittest.main()
