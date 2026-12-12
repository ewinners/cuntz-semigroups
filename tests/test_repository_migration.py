"""Regression coverage for migrated URLs and emitted PDF navigation."""
from pathlib import Path
import json
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
from check_repository_migration import CANONICAL_URL, check

try:
    import fitz
except ImportError:
    fitz = None


class MigrationFixture(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.addCleanup(self.temporary.cleanup)
        self.write("catalog/publication-metadata.json", json.dumps({
            "repository_url": CANONICAL_URL, "source": "tex/project-metadata.tex"}))
        self.write("CITATION.cff",
                   'repository-code: "' + CANONICAL_URL + '"\nurl: "' + CANONICAL_URL + '"\n')
        self.write("tex/project-metadata.tex",
                   r"\href{" + CANONICAL_URL + r"}{repository}")

    def write(self, name, text):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def result(self, pdfs=False):
        return check(self.root, pdfs=pdfs)

    def kinds(self, pdfs=False):
        return {error["kind"] for error in self.result(pdfs)["errors"]}


class RepositoryMigrationTests(MigrationFixture):
    def test_canonical_metadata_passes(self):
        self.assertTrue(self.result()["success"])

    def test_metadata_disagreement_fails(self):
        self.write("catalog/publication-metadata.json", json.dumps({
            "repository_url": "https://github.com/example/wrong"}))
        self.assertIn("repository-metadata", self.kinds())

    def test_citation_disagreement_fails(self):
        self.write("CITATION.cff",
                   'repository-code: "https://github.com/example/wrong"\nurl: "' +
                   CANONICAL_URL + '"\n')
        self.assertIn("repository-citation", self.kinds())

    def test_shared_tex_must_have_canonical_url(self):
        self.write("tex/project-metadata.tex", "Missing collection URL.")
        self.assertIn("repository-tex-metadata", self.kinds())

    def test_active_former_and_private_repository_urls_fail(self):
        cases = [
            ("https://github.com/ewinners/gardella-perera-publication", "former-repository-url"),
            ("https://api.github.com/repos/ewinners/gardella-perera-publication/contents",
             "former-repository-url"),
            ("https://raw.githubusercontent.com/ewinners/gardella%2Dperera-publication/main/x",
             "former-repository-url"),
            ("https://github.com/ewinners/gardella-perera/blob/main/proof.tex",
             "private-archive-url"),
        ]
        for value, expected in cases:
            with self.subTest(value=value):
                self.write("README.md", "[Collection](" + value + ")")
                self.assertIn(expected, self.kinds())

    def test_private_source_urls_fail_without_exposing_url(self):
        secret_url = "https://chatgpt.com/space/page_private?token=example-sensitive-value"
        self.write("catalog/example.json", json.dumps({"source": secret_url}))
        report = self.result()
        self.assertIn("private-locator", {e["kind"] for e in report["errors"]})
        self.assertNotIn("example-sensitive-value", json.dumps(report))

    def test_historical_names_and_exact_receipts_are_preserved(self):
        old_url = "https://github.com/ewinners/gardella-perera-publication"
        self.write("README.md", "Former repository name: gardella-perera-publication.")
        receipt = self.write("verification/revision-reproduction.json",
                             json.dumps({"repository": old_url}))
        original = receipt.read_bytes()
        self.write("tests/intentional_fixture.txt", old_url)
        self.assertTrue(self.result()["success"])
        self.assertEqual(receipt.read_bytes(), original)

    def test_new_verification_inputs_are_not_blanket_exempted(self):
        self.write("verification/new-input.json", json.dumps({
            "url": "https://drive.google.com/file/d/private/view"}))
        self.assertIn("private-locator", self.kinds())


@unittest.skipIf(fitz is None, "PDF checks require PyMuPDF")
class RepositoryMigrationPDFTests(MigrationFixture):
    def pdf(self, name="manuscripts/example/main.pdf", action=None,
            metadata=None, destination_name=None):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with fitz.open() as document:
            page = document.new_page()
            page.insert_text((50, 50), "PDF navigation regression fixture.")
            if metadata:
                document.set_metadata(metadata)
            if destination_name:
                names = ("<< /Dests << /Names [" + fitz.get_pdf_str(destination_name) +
                         " [" + str(page.xref) + " 0 R /XYZ 0 0 0]] >> >>")
                document.xref_set_key(document.pdf_catalog(), "Names", names)
            if action:
                xref = document.get_new_xref()
                document.update_object(
                    xref, "<< /Type /Annot /Subtype /Link /Rect [50 50 200 70] /A " +
                    action + " >>")
                document.xref_set_key(page.xref, "Annots", "[" + str(xref) + " 0 R]")
            document.save(path)
        return path

    def uri_action(self, uri):
        return "<< /S /URI /URI " + fitz.get_pdf_str(uri) + " >>"

    def remote_action(self, target, destination):
        return "<< /S /GoToR /F " + fitz.get_pdf_str(target) + " /D " + destination + " >>"

    def test_canonical_and_literature_pdf_uris_pass(self):
        for value in [CANONICAL_URL, "https://doi.org/10.4171/EMSS/84"]:
            with self.subTest(value=value):
                self.pdf(action=self.uri_action(value))
                self.assertTrue(self.result(pdfs=True)["success"])

    def test_pdf_metadata_old_repository_and_machine_path_fail(self):
        for value in ["https://github.com/ewinners/gardella-perera-publication",
                      "/Users/private-person/research/internal"]:
            with self.subTest(value=value):
                self.pdf(metadata={"subject": value})
                self.assertIn("private-or-obsolete-PDF-metadata", self.kinds(pdfs=True))

    def test_pdf_private_uri_fails(self):
        self.pdf(action=self.uri_action("https://docs.google.com/document/d/private"))
        self.assertIn("private-locator", self.kinds(pdfs=True))

    def test_encoded_current_repository_file_uri_is_checked(self):
        self.pdf(action=self.uri_action(
            CANONICAL_URL + "/blob/main/manuscripts/absent%20file.pdf"))
        self.assertIn("missing-link", self.kinds(pdfs=True))

    def test_uri_named_destination_is_checked(self):
        self.pdf(name="manuscripts/example/target.pdf", destination_name="result-good")
        self.pdf(action=self.uri_action("target.pdf#nameddest=result-missing"))
        self.assertIn("missing-PDF-destination", self.kinds(pdfs=True))

    def test_correct_raw_remote_named_destination_passes(self):
        self.pdf(name="manuscripts/example/target.pdf", destination_name="result-good")
        self.pdf(action=self.remote_action("target.pdf", fitz.get_pdf_str("result-good")))
        self.assertTrue(self.result(pdfs=True)["success"])

    def test_raw_remote_destination_is_not_uri_normalized(self):
        self.pdf(name="manuscripts/example/target.pdf", destination_name="result-good")
        self.pdf(action=self.remote_action(
            "target.pdf", fitz.get_pdf_str("nameddest=result-good")))
        self.assertIn("missing-PDF-destination", self.kinds(pdfs=True))

    def test_remote_page_array_is_range_checked(self):
        self.pdf(name="manuscripts/example/target.pdf")
        self.pdf(action=self.remote_action("target.pdf", "[0 /Fit]"))
        self.assertTrue(self.result(pdfs=True)["success"])
        self.pdf(action=self.remote_action("target.pdf", "[1 /Fit]"))
        self.assertIn("invalid-PDF-page", self.kinds(pdfs=True))

    def test_remote_array_grammar_and_view_arguments_are_required(self):
        self.pdf(name="manuscripts/example/target.pdf")
        invalid = ["[0 0 R /Fit]", "[0]", "[0 /Bogus]", "[0 /Fit 1]",
                   "[0 /XYZ 0 0]", "[0 /FitH]", "[0 /FitR 0 0 null 1]"]
        valid = ["[0 /Fit]", "[0 /XYZ null null 0]", "[0 /FitH null]",
                 "[0 /FitV -1.5]", "[0 /FitR 0 0 1 1]", "[0 /FitB]",
                 "[0 /FitBH 0]", "[0 /FitBV 0]"]
        for array in invalid:
            with self.subTest(array=array):
                self.pdf(action=self.remote_action("target.pdf", array))
                self.assertIn("invalid-PDF-destination", self.kinds(pdfs=True))
        for array in valid:
            with self.subTest(array=array):
                self.pdf(action=self.remote_action("target.pdf", array))
                self.assertTrue(self.result(pdfs=True)["success"])

    def test_local_array_requires_a_page_object_reference(self):
        path = self.pdf(action="<< /S /GoTo /D [0 /Fit] >>")
        self.assertIn("invalid-PDF-destination", self.kinds(pdfs=True))
        with fitz.open(path) as document:
            page = document[0]
            xref = page.annot_xrefs()[0][0]
            document.xref_set_key(xref, "A/D", "[" + str(page.xref) + " 0 R /Fit]")
            document.saveIncr()
        self.assertTrue(self.result(pdfs=True)["success"])

    def test_current_pdf_named_destination_is_checked(self):
        self.pdf(action="<< /S /GoTo /D (result-good) >>", destination_name="result-good")
        self.assertTrue(self.result(pdfs=True)["success"])
        self.pdf(action="<< /S /GoTo /D (result-missing) >>", destination_name="result-good")
        self.assertIn("missing-PDF-destination", self.kinds(pdfs=True))

    def test_file_escape_and_absolute_file_action_fail(self):
        self.pdf(action=self.remote_action("../../../outside.pdf", "[0 /Fit]"))
        self.assertIn("out-of-checkout-link", self.kinds(pdfs=True))
        self.pdf(action=self.remote_action("https://example.org/file.pdf", "[0 /Fit]"))
        self.assertIn("unsafe-PDF-file-action", self.kinds(pdfs=True))

    def test_launch_and_javascript_actions_fail(self):
        for action in ["<< /S /Launch /F (target.pdf) >>",
                       "<< /S /JavaScript /JS (app.alert('x')) >>"]:
            with self.subTest(action=action):
                self.pdf(action=action)
                self.assertIn("unsafe-PDF-action", self.kinds(pdfs=True))

    def test_raw_file_specification_does_not_absorb_uri_fragment(self):
        self.pdf(name="manuscripts/example/target.pdf", destination_name="result-good")
        self.pdf(action=self.remote_action("target.pdf#nameddest=result-good", "(result-good)"))
        self.assertIn("unsafe-PDF-file-action", self.kinds(pdfs=True))


if __name__ == "__main__":
    unittest.main()
