#!/usr/bin/env python3
"""Offline integrity checks for conventional numbered publication bibliographies."""
from __future__ import annotations
import argparse
import json
import re
from pathlib import Path
from urllib.parse import unquote, urlsplit, urlunsplit

def _escaped(text, pos):
    count = 0
    pos -= 1
    while pos >= 0 and text[pos] == "\\":
        count += 1
        pos -= 1
    return count % 2 == 1

def _uncomment(text):
    """Mask TeX comments without treating percent-encoded URL targets as comments."""
    result = list(text)

    def comment_end(pos):
        end = text.find("\n", pos)
        end = len(text) if end < 0 else end
        result[pos:end] = " " * (end - pos)
        return end

    def skip_ignored(pos):
        while pos < len(text):
            if text[pos].isspace():
                pos += 1
            elif text[pos] == "%" and not _escaped(text, pos):
                pos = comment_end(pos)
            else:
                break
        return pos

    url_command = re.compile(r"\\(?:href|url|nolinkurl)\b")
    pos = 0
    while pos < len(text):
        if text[pos] == "%" and not _escaped(text, pos):
            pos = comment_end(pos)
            continue
        match = url_command.match(text, pos) if not _escaped(text, pos) else None
        if match:
            arg = skip_ignored(match.end())
            if arg < len(text) and text[arg] == "*":
                arg = skip_ignored(arg + 1)
            while arg < len(text) and text[arg] == "[":
                # Optional arguments use ordinary TeX comment rules.
                opening, depth = arg, 0
                while arg < len(text):
                    if text[arg] == "%" and not _escaped(text, arg):
                        arg = comment_end(arg)
                        continue
                    if text[arg] == "[" and not _escaped(text, arg):
                        depth += 1
                    elif text[arg] == "]" and not _escaped(text, arg):
                        depth -= 1
                        if depth == 0:
                            arg += 1
                            break
                    arg += 1
                if depth:
                    raise ValueError(f"Unbalanced TeX group at offset {opening}")
                arg = skip_ignored(arg)
            target, end = _group(text, arg)
            if target is not None:
                # The URL argument is read with URL-specific character handling;
                # the following href label still obeys normal TeX comment rules.
                pos = end
                continue
        pos += 1
    return "".join(result)

def _group(text, pos, opening="{", closing="}"):
    while pos < len(text) and text[pos].isspace():
        pos += 1
    if pos >= len(text) or text[pos] != opening:
        return None, pos
    start, depth = pos, 0
    while pos < len(text):
        if text[pos] == opening and not _escaped(text, pos):
            depth += 1
        elif text[pos] == closing and not _escaped(text, pos):
            depth -= 1
            if depth == 0:
                return text[start + 1:pos], pos + 1
        pos += 1
    raise ValueError(f"Unbalanced TeX group at offset {start}")

def _commands(text):
    text = _uncomment(text)
    result = []
    pattern = re.compile(r"\\(href|url|nolinkurl|bibitem|cite(?:p|t|alp|author|year|yearpar)?)\b")
    for match in pattern.finditer(text):
        pos = match.end()
        while pos < len(text) and text[pos].isspace():
            pos += 1
        optional = None
        if pos < len(text) and text[pos] == "*":
            pos += 1
        while pos < len(text) and text[pos].isspace():
            pos += 1
        while pos < len(text) and text[pos] == "[":
            optional, pos = _group(text, pos, "[", "]")
            while pos < len(text) and text[pos].isspace():
                pos += 1
        first, end = _group(text, pos)
        if first is None:
            continue
        second = None
        if match[1] == "href":
            second, end = _group(text, end)
        result.append({"name": match[1], "start": match.start(), "end": end, "first": first, "second": second, "optional": optional})
    return result

def _canonical(raw):
    for before, after in [(r"\_","_"),(r"\%","%"),(r"\#","#"),(r"\&","&"),(r"\textasciitilde{}","~")]:
        raw = raw.replace(before, after)
    raw = re.sub(r"\\(?:allowbreak|hspace)\{[^}]*\}", "", raw)
    raw = re.sub(r"\s+", "", raw)
    parsed = urlsplit(raw)
    if parsed.netloc.lower() in {"doi.org", "dx.doi.org", "www.doi.org"}:
        return "doi:" + unquote(parsed.path.lstrip("/")).lower()
    if parsed.netloc.lower() in {"arxiv.org", "www.arxiv.org", "export.arxiv.org"}:
        return "arxiv:" + re.sub(r"\.pdf$", "", re.sub(r"^/(?:abs|pdf|html)/", "", parsed.path))
    return urlunsplit((parsed.scheme.lower(), parsed.netloc.lower(), parsed.path.rstrip("/"), parsed.query, ""))

def check(root: Path, registry_path: Path | None = None):
    root = Path(root).resolve()
    registry_path = registry_path or root / "catalog" / "bibliography.json"
    problems = []
    def fail(kind, source, detail):
        problems.append({"kind": kind, "source": source, "detail": detail})
    try:
        publications = json.loads((root / "catalog" / "publications.json").read_text())
        registry = json.loads(Path(registry_path).read_text())
    except (OSError, ValueError) as exc:
        return {"ok": False, "documents": 0, "works": 0, "bibliography_entries": 0, "problems": [{"kind": "bibliography-registry", "source": str(registry_path.name), "detail": str(exc)}]}
    expected = {p["source"] for p in publications}
    documents = registry.get("documents", [])
    actual = [d.get("source") for d in documents]
    if len(set(actual)) != len(actual):
        fail("duplicate-document", "catalog/bibliography.json", "A document occurs more than once.")
    if set(actual) != expected:
        fail("corpus-coverage", "catalog/bibliography.json", {"missing": sorted(expected - set(actual)), "extra": sorted(set(actual) - expected)})
    works = registry.get("works", {})
    payload = json.dumps(registry, ensure_ascii=False).replace(r"\\_", "_")
    if re.search(r"/(?:Users|workspace|home)/|revision-20261212|metadata-batch|_provenance_file|gp_recovery/|prior_history/|current_session/|this_pass/|history_audit/|gp_research/|libfile_|chatgpt\.com/(?:library|space)|app://", payload):
        fail("private-bibliography-metadata", "catalog/bibliography.json", "The public registry contains a private locator or processing label.")
    for wid, work in works.items():
        typ = work.get("type", "")
        if not work.get("title"):
            fail("missing-title", wid, "A bibliography work has no title.")
        if typ == "internal":
            continue
        if typ == "retained-bibliography":
            if not work.get("bibliography_text") or not work.get("author_text"):
                fail("incomplete-retained-reference", wid, "Retained conventional reference lacks identifiable authorship/text.")
            continue
        if not work.get("authors") or any(not str(x).strip() for x in work.get("authors", [])):
            fail("missing-authorship", wid, "An external scholarly work has no identified author or credited organization.")
        if not work.get("year") and typ not in {"notes", "misc", "software", "webpage", "talk-abstract", "abstract", "preprint", "manuscript"}:
            fail("missing-publication-date", wid, "A published work has no publication date.")
        if work.get("pages") in {"199–199", "199-199", "0-0", "000–000"}:
            fail("placeholder-pagination", wid, "Placeholder publication pages are not bibliographic metadata.")
        if not work.get("source_urls") and not work.get("doi") and not work.get("arxiv"):
            fail("missing-source-locator", wid, "No source locator is supplied.")
    total_entries = 0
    for doc in documents:
        rel = doc.get("source")
        path = root / rel
        try:
            text = path.read_text()
            clean = _uncomment(text)
            commands = _commands(text)
        except (OSError, ValueError) as exc:
            fail("bibliography-parse", rel, str(exc))
            continue
        if re.search(r"\\(?:renewcommand|newcommand|providecommand)\*?\s*\{?\\cite\b|\\(?:def|gdef|edef|xdef|let)\s*\\cite\b|\\bibcite\s*\{", clean):
            fail("legacy-citation-override", rel, "Native numbered citation behavior is overridden.")
        entries = doc.get("entries", [])
        keys = {e["key"] for e in entries}
        if len(keys) != len(entries):
            fail("duplicate-bibliography-key", rel, "One document binds the same citation key more than once.")
        total_entries += len(entries)
        bibkeys = [c["first"] for c in commands if c["name"] == "bibitem"]
        for command in commands:
            if (command["name"] == "bibitem" and command["optional"] is not None
                    and not re.fullmatch(r"\d+", command["optional"].strip())):
                fail("nonnumeric-bibliography-label", rel, command["optional"])
        if set(bibkeys) != keys or len(bibkeys) != len(keys):
            fail("bibliography-binding", rel, {"expected": sorted(keys), "actual": bibkeys})
        for entry in entries:
            if entry.get("work_id") not in works:
                fail("unknown-work", rel, entry.get("work_id"))
        if entries and (text.count("% BEGIN STANDARD BIBLIOGRAPHY") != 1 or text.count("% END STANDARD BIBLIOGRAPHY") != 1):
            fail("bibliography-block", rel, "Expected one maintained conventional bibliography block.")
        link_ranges = [(c["start"], c["end"]) for c in commands if c["name"] in {"href", "url", "nolinkurl"}]
        for bare in re.finditer(r"https?://[^\s]+", clean):
            if not any(a <= bare.start() < b for a, b in link_ranges):
                fail("bare-scholarly-url", rel, bare.group(0))
        aliases = doc.get("plain_citation_aliases", {})
        raw_pinpoint = re.compile(
            r"\[([A-Za-z][A-Za-z0-9_-]*)\s*,\s*"
            r"((?:(?:pp?|eqs?)\.|(?:Theorems?|Lemmas?|Propositions?|Corollar(?:y|ies)|Sections?|Definitions?|Tables?|Chapters?|Equations?)\b)"
            r"[^\]\n]{0,160})\]", re.IGNORECASE)
        for plain in raw_pinpoint.finditer(clean):
            if (plain[1] in keys and not _escaped(clean, plain.start())
                    and not any(c["start"] <= plain.start() < c["end"] for c in commands)):
                fail("unnumbered-plain-citation", rel, plain.group(0))
        for plain in re.finditer(r"\{\[\}([^\n]*?(?:\n[^\n]*?){0,3})\{\]\}", clean):
            content = plain[1].replace(r"\allowbreak{}", "").strip()
            if len(content) > 220:
                continue
            keymatch = re.match(r"([A-Za-z][A-Za-z0-9_-]*)(?:[,;]|\s*$)", content)
            if not keymatch:
                continue
            key = keymatch[1]
            recognized = key in aliases
            pinpoint = bool(re.search(r"\b(?:Theorem|Lemma|Proposition|Corollary|Section|Definition|Table|Chapter)\b", content))
            if recognized and len(key) == 1 and "," not in content:
                prefix = clean[clean.rfind("\n", 0, plain.start()) + 1:plain.start()].strip()
                recognized = prefix in {"", r"\textbf{"}
            if recognized or pinpoint:
                fail("unnumbered-plain-citation", rel, plain.group(0))
        for command in commands:
            if command["name"].startswith("cite"):
                for key in command["first"].split(","):
                    if key.strip() not in keys:
                        fail("undefined-citation", rel, key.strip())
        start = clean.find(r"\begin{thebibliography}")
        end = clean.find(r"\end{thebibliography}", start)
        nav = {_canonical(u) for u in doc.get("navigation_urls", [])}
        work_keys = {}
        for entry in entries:
            work = works.get(entry["work_id"], {})
            for ident in work.get("ids", []):
                canonical = _canonical(ident) if ident.startswith(("http:", "https:")) else ident
                work_keys.setdefault(canonical, set()).add(entry["key"])
        for command in commands:
            if command["name"] not in {"href", "url", "nolinkurl"}:
                continue
            if start >= 0 and start <= command["start"] <= end:
                continue
            if not command["first"].startswith(("http:", "https:")):
                continue
            if any(c["name"] == "href" and c["start"] < command["start"] < c["end"] for c in commands):
                continue
            ident = _canonical(command["first"])
            if ident in nav:
                continue
            allowed = work_keys.get(ident, set())
            following = re.match(r"\s*~?\\cite(?:\[[^]]*\])?\{([^}]+)\}", clean[command["end"]:])
            cited = set(following[1].split(",")) if following else set()
            if not allowed.intersection(cited):
                fail("unnumbered-scholarly-link", rel, command["first"])
    return {"ok": not problems, "documents": len(documents), "works": len(works), "bibliography_entries": total_entries, "problems": problems}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--registry", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    result = check(args.root, args.registry)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["ok"] else 1

if __name__ == "__main__":
    raise SystemExit(main())
