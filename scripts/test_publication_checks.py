#!/usr/bin/env python3
"""Regression checks for concrete publication-integrity failures."""
from pathlib import Path
import hashlib,json,shutil,subprocess,sys,tempfile,unittest
from publication_common import input_hashes,input_fingerprint,PublicationInputError
SCRIPTS=Path(__file__).resolve().parent

class PublicationChecks(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='publication-check-regression-')
        self.root=Path(self.tmp.name)/'checkout'
        for folder in ['scripts','manuscripts/example','notes','supplements','catalog','verification']:
            (self.root/folder).mkdir(parents=True,exist_ok=True)
        for name in ['check_publication.py','publication_common.py']:
            shutil.copyfile(SCRIPTS/name,self.root/'scripts'/name)
        self.source=self.root/'manuscripts/example/main.tex'
        self.source.write_text('\\documentclass{article}\n\\input{child}\n\\begin{document}Example.\\end{document}\n')
        (self.source.parent/'child.tex').write_text('\\newcommand{\\example}{Example}\n')
        self.source.with_suffix('.pdf').write_bytes(b'%PDF-1.7\nA test fixture; never a publication.\n%%EOF\n')
        (self.root/'verification/inputs.json').write_text('[]')
        (self.root/'verification/dependencies.json').write_text('[]')
        (self.root/'verification/certificate-inputs.sha256').write_text('')
        (self.root/'catalog/results.json').write_text('[]')
        (self.root/'catalog/publications.json').write_text(json.dumps([{'source':'manuscripts/example/main.tex','pdf':'manuscripts/example/main.pdf'}]))
        self.record()
    def tearDown(self):
        self.tmp.cleanup()
    def record(self):
        row={'source':'manuscripts/example/main.tex','success':True,
             'source_sha256':hashlib.sha256(self.source.read_bytes()).hexdigest(),
             'inputs':input_hashes(self.root,self.source),
             'input_fingerprint':input_fingerprint(self.root,self.source),
             'pdf_sha256':hashlib.sha256(self.source.with_suffix('.pdf').read_bytes()).hexdigest()}
        (self.root/'catalog/build.json').write_text(json.dumps([row]))
    def check(self):
        process=subprocess.run([sys.executable,str(self.root/'scripts/check_publication.py')],cwd=self.root,capture_output=True,text=True)
        report=json.loads((self.root/'build/publication-check.json').read_text())
        return process.returncode,{entry['kind'] for entry in report['errors']}
    def test_valid_fixture(self):
        self.assertEqual(self.check(),(0,set()))
    def test_omitted_declared_input_is_rejected(self):
        path=self.root/'catalog/build.json';rows=json.loads(path.read_text())
        del rows[0]['inputs']['manuscripts/example/child.tex']
        path.write_text(json.dumps(rows))
        code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('stale-input-binding',kinds)
    def test_changed_recursive_input_is_rejected(self):
        (self.source.parent/'child.tex').write_text('\\input{grandchild}\n')
        grandchild=self.source.parent/'grandchild.tex';grandchild.write_text('Original.')
        self.record();grandchild.write_text('Changed.')
        code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('stale-input-binding',kinds)
    def test_escape_link_is_rejected_even_when_target_exists(self):
        (self.root.parent/'outside.pdf').write_bytes(b'Exists outside the checkout')
        self.source.write_text(self.source.read_text()+'\\href{../../../outside.pdf}{Outside}\n')
        self.record();code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('out-of-checkout-link',kinds)
    def test_percent_encoded_url_does_not_become_a_comment(self):
        self.source.write_text(self.source.read_text()+'\\href{https://example.org/a%20b.pdf}{Reference}\n')
        self.record();self.assertEqual(self.check(),(0,set()))
    def test_numeric_fragment_is_not_a_macro_exemption(self):
        self.source.write_text(self.source.read_text()+'\\href{missing.pdf#123}{Missing}\n')
        self.record();code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('missing-link',kinds)
    def test_duplicate_build_record_is_rejected(self):
        path=self.root/'catalog/build.json';rows=json.loads(path.read_text())
        path.write_text(json.dumps(rows+rows))
        code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('duplicate-build-record',kinds)
    def test_publication_coverage_is_required(self):
        (self.root/'catalog/publications.json').write_text('[]')
        code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('publication-coverage',kinds)
    def test_graphicspath_and_implicit_graphic_extension_are_bound(self):
        figures=self.source.parent/'figures';figures.mkdir()
        (figures/'diagram.png').write_bytes(b'Image input')
        self.source.write_text(self.source.read_text()+'\\graphicspath{{figures/}}\n\\includegraphics{diagram}\n')
        self.assertIn('manuscripts/example/figures/diagram.png',input_hashes(self.root,self.source))
    def conditional_fixture(self,scope,notice):
        self.source.write_text(self.source.read_text()+'\\hypertarget{example-result}{}\\n'+notice+'\\n')
        row={'result':'example-result','title':'Example','source':'manuscripts/example/main.tex',
             'proof':'manuscripts/example/main.pdf#nameddest=example-result','scope':scope}
        (self.root/'catalog/results.json').write_text(json.dumps([row]))
        (self.root/'verification/dependencies.json').write_text(json.dumps([{'result':'example-result','availability':'unavailable input'}]))
        self.record()
    def test_missing_input_requires_conditional_scope(self):
        self.conditional_fixture('proof included','Conditional finite input')
        code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('unqualified-missing-input',kinds)
    def test_missing_input_requires_notice_at_statement(self):
        self.conditional_fixture('deferred; conditional deductions retained','')
        code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('missing-conditional-notice',kinds)
    def test_conditional_statement_is_retained(self):
        self.conditional_fixture('deferred; conditional deductions retained','Conditional finite input')
        self.assertEqual(self.check(),(0,set()))
    def test_spectral_cutoff_link_corruption_is_rejected(self):
        self.source.write_text(self.source.read_text()+r'\(v\le1\)\_\href{https://example.org/source}{Reference}'+'\n')
        self.record();code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('malformed-math-link',kinds)
    def test_auxiliary_private_paths_are_rejected(self):
        path=self.root/'verification/auxiliary.json'
        for reference in [
            'prior/current_session/agents/replay/source.py',
            'gp_recovery/history/source.py',
            'gp_pass_20261111/scripts/source.py',
        ]:
            with self.subTest(reference=reference):
                path.write_text(json.dumps({'dependency':reference}))
                row={'file':'verification/auxiliary.json',
                     'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
                (self.root/'verification/inputs.json').write_text(json.dumps([row]))
                code,kinds=self.check()
                self.assertNotEqual(code,0)
                self.assertIn('private-input-locator',kinds)
        path.write_text(json.dumps({'dependency':'source.py'}))
        row['sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
        (self.root/'verification/inputs.json').write_text(json.dumps([row]))
        self.assertEqual(self.check(),(0,set()))
    def available_dependency_fixture(self):
        self.conditional_fixture('proof included','')
        payload=self.root/'verification/data.json'
        payload.write_text('{"coefficient":3}')
        digest=hashlib.sha256(payload.read_bytes()).hexdigest()
        (self.root/'verification/inputs.json').write_text(json.dumps([
            {'file':'verification/data.json','sha256':digest}]))
        row={'result':'example-result','availability':'available data',
             'input_name':'data.json','expected_digest':digest,
             'files':['verification/data.json']}
        (self.root/'verification/dependencies.json').write_text(json.dumps([row]))
        return row
    def test_program_cannot_stand_in_for_its_named_output(self):
        row=self.available_dependency_fixture()
        row['input_name']='producer.py'
        (self.root/'verification/dependencies.json').write_text(json.dumps([row]))
        code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('dependency-input-identity',kinds)
    def test_nearby_artifact_digest_is_not_a_payload_binding(self):
        row=self.available_dependency_fixture()
        row['expected_digest']='0'*64
        (self.root/'verification/dependencies.json').write_text(json.dumps([row]))
        code,kinds=self.check()
        self.assertNotEqual(code,0);self.assertIn('dependency-expected-digest',kinds)
    def test_input_path_escape_is_rejected(self):
        (self.root.parent/'outside.tex').write_text('External input')
        self.source.write_text(self.source.read_text()+'\\input{../../../outside}\n')
        with self.assertRaises(PublicationInputError):input_hashes(self.root,self.source)

if __name__=='__main__':
    unittest.main(verbosity=2)
