"""Regression tests for publication bibliography coverage and native citations."""
import copy
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

CHECKER = Path(__file__).resolve().parents[1] / "scripts" / "check_bibliography.py"
spec = importlib.util.spec_from_file_location("publication_bibliography_check", CHECKER)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

class BibliographyIntegrityTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        (self.root / "catalog").mkdir()
        (self.root / "paper").mkdir()
        self.source = self.root / "paper" / "main.tex"
        self.source.write_text(r"""
\documentclass{article}
\begin{document}
The cited statement is \href{https://doi.org/10.1000/example}{Theorem 2}~\cite[p.~2]{Work}.
% BEGIN STANDARD BIBLIOGRAPHY
\begin{thebibliography}{9}
\bibitem{Work} A. Author, \emph{An identified work}, Journal 1 (2000), 1--9.
\end{thebibliography}
% END STANDARD BIBLIOGRAPHY
\end{document}
""")
        self.registry = {
            "works": {"work": {"title": "An identified work", "authors": ["A. Author"],
                       "type": "article", "year": "2000", "doi": "10.1000/example",
                       "ids": ["doi:10.1000/example"], "source_urls": ["https://doi.org/10.1000/example"]}},
            "documents": [{"source": "paper/main.tex", "entries": [{"key": "Work", "work_id": "work"}],
                           "navigation_urls": []}]}
        (self.root / "catalog" / "publications.json").write_text(json.dumps([{"source": "paper/main.tex"}]))

    def tearDown(self):
        self.temp.cleanup()

    def result(self):
        (self.root / "catalog" / "bibliography.json").write_text(json.dumps(self.registry))
        return module.check(self.root)

    def kinds(self):
        return {x["kind"] for x in self.result()["problems"]}

    def test_numbered_reference_and_preserved_pinpoint_pass(self):
        self.assertTrue(self.result()["ok"])

    def test_percent_encoded_targets_preserve_native_citations(self):
        target = "https://example.org/a%20b.pdf"
        self.registry["works"]["work"]["ids"] = [target]
        self.registry["works"]["work"]["source_urls"] = [target]
        original = self.source.read_text()
        previous = r"\href{https://doi.org/10.1000/example}{Theorem 2}"
        for command in ("href", "url", "nolinkurl"):
            with self.subTest(command=command):
                link = "\\" + command + "{" + target + "}"
                if command == "href":
                    link += "{Theorem 2}"
                self.source.write_text(original.replace(previous, link))
                self.assertTrue(self.result()["ok"], self.result()["problems"])

    def test_url_target_protection_does_not_hide_label_or_body_comments(self):
        target = "https://example.org/a%20b.pdf"
        self.registry["works"]["work"]["ids"] = [target]
        self.registry["works"]["work"]["source_urls"] = [target]
        previous = r"\href{https://doi.org/10.1000/example}{Theorem 2}"
        link = (r"\href% an ordinary comment before the URL argument" + "\n"
                + "{" + target + "}"
                + r"{Theorem 2% ignored } \cite{CommentOnly}" + "\n}")
        text = self.source.read_text().replace(previous, link)
        text += "\n" + r"% \href{https://example.org/ignored%20target}{Ignored} \cite{CommentOnly}" + "\n"
        self.source.write_text(text)
        self.assertTrue(self.result()["ok"], self.result()["problems"])

    def test_undefined_citation_after_percent_encoded_target_is_rejected(self):
        target = "https://example.org/a%20b.pdf"
        self.registry["works"]["work"]["ids"] = [target]
        self.registry["works"]["work"]["source_urls"] = [target]
        self.source.write_text(self.source.read_text()
                               .replace("https://doi.org/10.1000/example", target)
                               .replace(r"\cite[p.~2]{Work}", r"\cite[p.~2]{Missing}"))
        self.assertIn("undefined-citation", self.kinds())

    def test_missing_document_is_rejected(self):
        self.registry["documents"] = []
        self.assertIn("corpus-coverage", self.kinds())

    def test_missing_author_is_rejected(self):
        del self.registry["works"]["work"]["authors"]
        self.assertIn("missing-authorship", self.kinds())

    def test_private_locator_is_rejected(self):
        self.registry["works"]["work"]["source_urls"].append("/Users/example/research/cache.pdf")
        self.assertIn("private-bibliography-metadata", self.kinds())

    def test_removed_numbered_citation_is_rejected(self):
        self.source.write_text(self.source.read_text().replace(r"~\cite[p.~2]{Work}", ""))
        self.assertIn("unnumbered-scholarly-link", self.kinds())

    def test_undefined_two_optional_citation_is_rejected(self):
        self.source.write_text(self.source.read_text().replace(r"\end{document}", r"\citep[see][p.~2]{Missing}" + "\n" + r"\end{document}"))
        self.assertIn("undefined-citation", self.kinds())

    def test_legacy_starred_cite_override_is_rejected(self):
        self.source.write_text(r"\renewcommand*{\cite}[1]{[#1]}" + "\n" + self.source.read_text())
        self.assertIn("legacy-citation-override", self.kinds())

    def test_legacy_let_cite_override_is_rejected(self):
        self.source.write_text(r"\let\cite\foo" + "\n" + self.source.read_text())
        self.assertIn("legacy-citation-override", self.kinds())

    def test_malformed_tex_group_is_rejected(self):
        self.source.write_text(self.source.read_text().replace(r"\cite[p.~2]{Work}", r"\cite[p.~2]{Work"))
        self.assertIn("bibliography-parse", self.kinds())


    def test_bare_scholarly_url_is_rejected(self):
        self.source.write_text(self.source.read_text().replace(r"\end{document}", "https://arxiv.org/pdf/1702.01588\n" + r"\end{document}"))
        self.assertIn("bare-scholarly-url", self.kinds())

    def test_plain_scholarly_pinpoint_is_rejected(self):
        self.registry["documents"][0]["plain_citation_aliases"] = {"Rob": "Work"}
        self.source.write_text(self.source.read_text().replace(r"\end{document}", r"{[}Rob, Theorem 1.2{]}" + "\n" + r"\end{document}"))
        self.assertIn("unnumbered-plain-citation", self.kinds())

    def test_literal_known_key_pinpoint_is_rejected(self):
        original = self.source.read_text()
        for pinpoint in ("p.~2", "Lemmas~2--3", "equation~(7)"):
            with self.subTest(pinpoint=pinpoint):
                self.source.write_text(original.replace(
                    r"\end{document}", "See [Work, " + pinpoint + "].\n" + r"\end{document}"))
                self.assertIn("unnumbered-plain-citation", self.kinds())

    def test_nonnumeric_optional_bibliography_label_is_rejected(self):
        self.source.write_text(self.source.read_text().replace(
            r"\bibitem{Work}", r"\bibitem[GP]{Work}"))
        self.assertIn("nonnumeric-bibliography-label", self.kinds())

    def test_mathematical_bracket_class_is_allowed(self):
        self.source.write_text(self.source.read_text().replace(r"\end{document}", r"The class {[}E{]} is fixed." + "\n" + r"\end{document}"))
        self.assertTrue(self.result()["ok"])

    def test_duplicate_registry_binding_is_rejected(self):
        self.registry["documents"][0]["entries"].append({"key": "Work", "work_id": "work"})
        self.assertIn("duplicate-bibliography-key", self.kinds())

    def test_private_library_locator_without_file_id_is_rejected(self):
        self.registry["works"]["work"]["source_urls"].append("https://chatgpt.com/library")
        self.assertIn("private-bibliography-metadata", self.kinds())

if __name__ == "__main__":
    unittest.main()
