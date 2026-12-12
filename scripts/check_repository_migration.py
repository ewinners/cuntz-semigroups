#!/usr/bin/env python3
"""Check canonical repository URLs and actual PDF navigation, without networking."""
from pathlib import Path
import argparse
import collections
import html
import json
import re
import subprocess
import urllib.parse

ROOT = Path(__file__).resolve().parents[1]
CANONICAL_URL = "https://github.com/ewinners/cuntz-semigroups"
REPOSITORY = ("ewinners", "cuntz-semigroups")
# These immutable, commit-specific records describe earlier executions.
HISTORICAL_RECORDS = frozenset({
    "verification/release-reproduction.json",
    "verification/revision-reproduction.json",
    "verification/auxiliary-reproduction.json",
    "verification/visual-review.json",
    "verification/revision-visual-review.json",
})
TEXT_SUFFIXES = {".md", ".tex", ".json", ".cff", ".yml", ".yaml", ".txt",
                 ".bib", ".py", ".sh", ".js", ".mjs"}
URL_PATTERN = re.compile(
    r"(?:https?[:]//|file[:]//|page[:]//|oai-library[:]//|library-file[:]|mcp-resource[:])"
    r"[^\s<>\"'{}]+", re.I)


def normalize_text(value):
    for old, new in [(r"\allowbreak{}", ""), (r"\_", "_"), (r"\#", "#"),
                     (r"\%", "%"), (r"\&", "&")]:
        value = value.replace(old, new)
    return html.unescape(value)


def locator_problem(value):
    """Classify forbidden locators, returning no locator or credential contents."""
    value = normalize_text(value)
    for _ in range(2):
        value = urllib.parse.unquote(value)
    try:
        url = urllib.parse.urlsplit(value)
    except ValueError:
        return "malformed-link"
    host = (url.hostname or "").lower()
    if url.scheme.lower() in {"file", "page", "oai-library", "library-file", "mcp-resource"}:
        return "private-locator"
    if host in {"chatgpt.com", "chat.openai.com", "docs.google.com", "drive.google.com"}:
        return "private-locator"
    parts = url.path.strip("/").split("/")
    if host == "api.github.com" and parts[:1] == ["repos"]:
        parts = parts[1:]
    if host in {"github.com", "www.github.com", "raw.githubusercontent.com",
                "codeload.github.com", "api.github.com"} and len(parts) >= 2:
        owner, name = parts[0].lower(), parts[1].lower().removesuffix(".git")
        if owner == REPOSITORY[0] and name == "gardella-perera-publication":
            return "former-repository-url"
        if owner == REPOSITORY[0] and name == "gardella-perera":
            return "private-archive-url"
    if re.search(r"(?:/Users/|/workspace/|/mnt/data/|(?<![A-Za-z0-9])[A-Za-z]:[\\/])", value):
        return "private-locator"
    return None


def input_paths(root):
    """Use Git's distributed files; also inspect new, nonignored migration files."""
    try:
        result = subprocess.run(
            ["git", "-C", str(root), "ls-files", "-z", "--cached", "--others",
             "--exclude-standard"], capture_output=True, check=True)
        return sorted(set(Path(p) for p in result.stdout.decode().split("\0") if p))
    except (OSError, subprocess.CalledProcessError):
        return sorted(p.relative_to(root) for p in root.rglob("*")
                      if p.is_file() and not {".git", "build"}.intersection(p.parts))


def check(root=ROOT, pdfs=False, paths=None):
    """Return a JSON-compatible report; this function never writes input files."""
    root = Path(root).resolve()
    paths = list(input_paths(root) if paths is None else map(Path, paths))
    errors, counts = [], collections.Counter()
    pdf_cache = {}

    def fail(kind, source, detail, page=None, xref=None):
        item = {"kind": kind, "file": str(source), "detail": detail}
        if page is not None:
            item["page"] = page
        if xref is not None:
            item["xref"] = xref
        errors.append(item)

    def inside(source, target, **where):
        target = target.resolve()
        if not target.is_relative_to(root):
            fail("out-of-checkout-link", source, "Link leaves the checkout.", **where)
            return None
        if not target.exists():
            fail("missing-link", source, str(target.relative_to(root)), **where)
            return None
        return target

    def scan_text(source, text, **where):
        normalized = normalize_text(text)
        for match in URL_PATTERN.finditer(normalized):
            kind = locator_problem(match.group().rstrip(").,;"))
            if kind:
                fail(kind, source, "Forbidden or obsolete repository locator.", **where)

    metadata_path = root / "catalog/publication-metadata.json"
    try:
        metadata = json.loads(metadata_path.read_text())
    except (OSError, ValueError):
        metadata = {}
    if metadata.get("repository_url") != CANONICAL_URL:
        fail("repository-metadata", "catalog/publication-metadata.json",
             "repository_url must equal the canonical publication URL.")
    citation = root / "CITATION.cff"
    citation_text = citation.read_text() if citation.is_file() else ""
    fields = re.findall(r"(?m)^\s*(repository-code|url):\s*[\"']?([^\s\"']+)",
                        citation_text)
    if not {"repository-code", "url"}.issubset({key for key, value in fields}) or any(
            value != CANONICAL_URL for key, value in fields):
        fail("repository-citation", "CITATION.cff",
             "Citation repository-code and collection URLs must be canonical.")
    common = root / metadata.get("source", "tex/project-metadata.tex")
    if (not common.resolve().is_relative_to(root) or not common.is_file()
            or CANONICAL_URL not in normalize_text(common.read_text())):
        fail("repository-tex-metadata", "tex/project-metadata.tex",
             "Shared LaTeX metadata must link to the canonical repository.")

    for rel in paths:
        name = rel.as_posix()
        if name in HISTORICAL_RECORDS:
            counts["preserved_historical_records"] += 1
            continue
        if rel.parts[:1] == ("tests",):
            continue
        if rel.suffix.lower() in TEXT_SUFFIXES or rel.name == "LICENSE":
            path = root / rel
            if not path.is_file():
                continue
            try:
                content = path.read_text()
            except UnicodeError:
                fail("unreadable-text", name, "Expected UTF-8 publication input.")
                continue
            counts["text_files"] += 1
            scan_text(name, content)

    if pdfs:
        import fitz

        def pdf_info(path):
            if path not in pdf_cache:
                with fitz.open(path) as document:
                    pdf_cache[path] = {
                        "names": document.resolve_names(),
                        "pages": len(document),
                        "page_xrefs": {document.page_xref(i) for i in range(len(document))},
                    }
            return pdf_cache[path]

        def named_destination(source, target, name, **where):
            info = pdf_info(target)
            if name not in info["names"]:
                fail("missing-PDF-destination", source, name, **where)
            elif not 0 <= info["names"][name].get("page", -1) < info["pages"]:
                fail("invalid-PDF-destination", source, name, **where)
            counts["named_destinations_checked"] += 1

        def destination(source, target, kind, value, remote=False, **where):
            info = pdf_info(target)
            if kind in {"string", "name"}:
                name = value[1:] if kind == "name" else value
                # A GoToR /D string is an exact name, never a URI fragment.
                named_destination(source, target, name, **where)
            elif kind == "array":
                # Remote arrays use a page number; local arrays use a page-object
                # reference. Merely recognizing their first integer is insufficient.
                prefix = (r"\[\s*(?P<page>\d+)\s*" if remote else
                          r"\[\s*(?P<page>\d+)\s+\d+\s+R\s*")
                match = re.fullmatch(
                    prefix + r"/(?P<view>[A-Za-z]+)\b(?P<args>.*?)\s*\]",
                    value, re.S)
                arities = {"XYZ": 3, "Fit": 0, "FitH": 1, "FitV": 1,
                           "FitR": 4, "FitB": 0, "FitBH": 1, "FitBV": 1}
                number = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)"
                valid = False
                if match:
                    view = match["view"]
                    arguments = match["args"].split()
                    valid = (view in arities and len(arguments) == arities[view]
                             and all(re.fullmatch(number, item) or
                                     (item == "null" and view != "FitR")
                                     for item in arguments))
                if not valid:
                    fail("invalid-PDF-destination", source,
                         "Invalid explicit PDF destination array.", **where)
                elif remote and not 0 <= int(match["page"]) < info["pages"]:
                    fail("invalid-PDF-page", source, "Remote page is outside target PDF.", **where)
                elif not remote and int(match["page"]) not in info["page_xrefs"]:
                    fail("invalid-PDF-page", source, "Page reference is not in this PDF.", **where)
                counts["page_destinations_checked"] += 1
            else:
                fail("invalid-PDF-destination", source,
                     "Unsupported or missing explicit PDF destination.", **where)

        def fragment(source, target, frag, **where):
            if not frag or target.suffix.lower() != ".pdf":
                return
            params = urllib.parse.parse_qs(frag)
            if "nameddest" in params:
                named_destination(source, target, params["nameddest"][0], **where)
            elif "page" in params:
                page = params["page"][0]
                if not page.isdigit() or not 1 <= int(page) <= pdf_info(target)["pages"]:
                    fail("invalid-PDF-page", source, "URI page is outside target PDF.", **where)
            elif "=" not in frag:
                named_destination(source, target, urllib.parse.unquote(frag), **where)

        def local_uri(source, value, **where):
            url = urllib.parse.urlsplit(value)
            if url.netloc or url.scheme or url.path.startswith(("/", "\\")):
                fail("unsafe-PDF-file-action", source,
                     "File action requires a relative path inside this checkout.", **where)
                return None
            target = inside(source, (root / source).parent / urllib.parse.unquote(url.path),
                            **where) if url.path else root / source
            if target:
                fragment(source, target, url.fragment, **where)
                counts["local_links_checked"] += 1
            return target

        def uri(source, value, **where):
            kind = locator_problem(value)
            if kind:
                fail(kind, source, "Forbidden or obsolete PDF locator.", **where)
                return
            url = urllib.parse.urlsplit(value)
            scheme = url.scheme.lower()
            if not scheme and not url.netloc:
                local_uri(source, value, **where)
                return
            if scheme not in {"https", "http", "mailto"}:
                fail("unsafe-PDF-URI", source, "Unsupported URI scheme.", **where)
                return
            parts = urllib.parse.unquote(url.path).strip("/").split("/")
            host = (url.hostname or "").lower()
            if host in {"github.com", "www.github.com"} and tuple(parts[:2]) == REPOSITORY:
                counts["repository_links_checked"] += 1
                if len(parts) == 2:
                    return
                if len(parts) >= 5 and parts[2] in {"blob", "tree", "raw"} and parts[3] == "main":
                    target = inside(source, root.joinpath(*parts[4:]), **where)
                    if target:
                        fragment(source, target, url.fragment, **where)
                # Commit, Actions and other GitHub pages need the online migration audit.
                return
            if host == "raw.githubusercontent.com" and tuple(parts[:2]) == REPOSITORY:
                counts["repository_links_checked"] += 1
                if len(parts) >= 4 and parts[2] == "main":
                    target = inside(source, root.joinpath(*parts[3:]), **where)
                    if target:
                        fragment(source, target, url.fragment, **where)

        for rel in paths:
            if rel.suffix.lower() != ".pdf":
                continue
            path = root / rel
            source = rel.as_posix()
            try:
                with fitz.open(path) as document:
                    counts["PDF_files"] += 1
                    counts["PDF_pages"] += len(document)
                    pdf_info(path.resolve())
                    scan_text(source, json.dumps(document.metadata))
                    scan_text(source, document.get_xml_metadata())
                    for value in document.metadata.values():
                        if value and locator_problem(value):
                            fail("private-or-obsolete-PDF-metadata", source,
                                 "PDF metadata contains a forbidden locator.")
                    if re.search(r"(?:/Users/|/workspace/|/mnt/data/|(?<![A-Za-z0-9])[A-Za-z]:[\\\\/])",
                                 document.get_xml_metadata()):
                        fail("private-PDF-metadata", source,
                             "XMP metadata contains a machine path.")
                    for page in document:
                        for xref, annotation_type, annotation_id in page.annot_xrefs():
                            if annotation_type != fitz.PDF_ANNOT_LINK:
                                continue
                            counts["PDF_links"] += 1
                            where = {"page": page.number + 1, "xref": xref}
                            if not xref:
                                fail("uninspectable-PDF-link", source,
                                     "Link lacks an annotation object.", **where)
                                continue
                            action_type, action_value = document.xref_get_key(xref, "A")
                            axref = int(action_value.split()[0]) if action_type == "xref" else xref
                            prefix = "" if action_type == "xref" else "A/"
                            get = lambda key: document.xref_get_key(axref, prefix + key)
                            action = get("S")[1]
                            if document.xref_get_key(xref, "AA")[0] != "null" or get("Next")[0] != "null":
                                fail("unsafe-PDF-action", source,
                                     "Additional or chained actions require review.", **where)
                            if action == "/URI":
                                uri(source, get("URI")[1], **where)
                            elif action == "/GoToR":
                                fkind, target_name = get("F")
                                if fkind in {"dict", "xref"}:
                                    if fkind == "xref":
                                        fxref = int(target_name.split()[0])
                                        fkind, target_name = document.xref_get_key(fxref, "UF")
                                        if fkind == "null":
                                            fkind, target_name = document.xref_get_key(fxref, "F")
                                    else:
                                        fkind, target_name = get("F/UF")
                                        if fkind == "null":
                                            fkind, target_name = get("F/F")
                                if fkind != "string":
                                    fail("unsafe-PDF-file-action", source,
                                         "Missing ordinary file specification.", **where)
                                    continue
                                problem = locator_problem(target_name)
                                if problem:
                                    fail(problem, source, "Forbidden PDF file locator.", **where)
                                    continue
                                file_url = urllib.parse.urlsplit(target_name)
                                if (file_url.scheme or file_url.netloc or file_url.query
                                        or file_url.fragment or target_name.startswith(("/", "\\\\"))
                                        or "\\\\" in target_name):
                                    fail("unsafe-PDF-file-action", source,
                                         "GoToR requires a plain relative PDF file specification.",
                                         **where)
                                    continue
                                target = inside(source, path.parent / target_name, **where)
                                counts["local_links_checked"] += 1
                                if target:
                                    if not target.is_file() or target.suffix.lower() != ".pdf":
                                        fail("unsafe-PDF-file-action", source,
                                             "GoToR target must be a repository PDF.", **where)
                                    else:
                                        destination(source, target, *get("D"), remote=True, **where)
                            elif action == "/GoTo":
                                destination(source, path.resolve(), *get("D"), **where)
                            elif action == "null":
                                destination(source, path.resolve(),
                                            *document.xref_get_key(xref, "Dest"), **where)
                            else:
                                fail("unsafe-PDF-action", source,
                                     "Only URI, GoTo and GoToR link actions are accepted.", **where)
            except Exception as exc:
                fail("PDF-inspection", source, type(exc).__name__)

    return {
        "success": not errors,
        "canonical_repository": CANONICAL_URL,
        "scope": "Offline current-file metadata and PDF navigation check; no network reachability or mathematical proof certification.",
        "counts": dict(counts),
        "errors": errors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--pdfs", action="store_true")
    parser.add_argument("--output", default="build/repository-migration-check.json")
    args = parser.parse_args()
    report = check(args.root, pdfs=args.pdfs)
    output = args.root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"success": report["success"], "counts": report["counts"],
                      "errors": len(report["errors"]), "report": args.output}, indent=2))
    for error in report["errors"][:15]:
        print(json.dumps(error, ensure_ascii=False))
    return 0 if report["success"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
