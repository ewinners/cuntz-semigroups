"""Approved project attribution and PDF creator-metadata validation."""
from pathlib import Path
import hashlib,json,re
from publication_common import inside,PublicationInputError

class PublicationMetadataError(ValueError):
    pass

def valid_orcid(value):
    if not re.fullmatch(r"https://orcid\.org/\d{4}-\d{4}-\d{4}-\d{3}[\dX]",value):
        return False
    digits=value.rsplit("/",1)[1].replace("-","")
    total=0
    for char in digits[:-1]:
        total=(total+int(char))*2
    check=(12-total%11)%11
    return digits[-1]==("X" if check==10 else str(check))

def read_metadata(root):
    root=Path(root)
    path=root/"catalog/publication-metadata.json"
    try:
        data=json.loads(path.read_text())
    except (OSError,ValueError) as exc:
        raise PublicationMetadataError("The approved publication metadata record is missing or invalid.") from exc
    if data.get("schema_version")!=1:
        raise PublicationMetadataError("Unsupported publication metadata version.")
    state=data.get("status")
    if state=="pending":
        if data.get("pdf_author","")!="":
            raise PublicationMetadataError("Pending attribution must not provide a PDF author.")
        return data
    if state!="approved-curatorial-attribution":
        raise PublicationMetadataError("Unrecognized attribution status.")
    for key in ["display_name","display_role","affiliation","email","orcid","github","pdf_author","source"]:
        if not isinstance(data.get(key),str) or not data[key].strip():
            raise PublicationMetadataError("Approved metadata is missing "+key+".")
    if not valid_orcid(data["orcid"]):
        raise PublicationMetadataError("Invalid ORCID URI or checksum.")
    if not re.fullmatch(r"[^@\s]+@[^@\s]+\.[^@\s]+",data["email"]):
        raise PublicationMetadataError("Invalid correspondence email.")
    if data.get("mathematical_sole_authorship_asserted") is not False or data.get("institutional_endorsement_asserted") is not False:
        raise PublicationMetadataError("The approved curatorial scope must remain explicit.")
    if data["display_name"] not in data["pdf_author"] or "curator" not in data["pdf_author"].lower():
        raise PublicationMetadataError("The PDF attribution must identify the approved curator role.")
    for filename,key in [
        (data["source"],"source_sha256"),
        ("CITATION.cff","citation_sha256"),
        ("AI_ASSISTANCE.md","methodology_sha256"),
        ("LICENSE","license_sha256"),
    ]:
        try:
            p=inside(root,root/filename)
        except PublicationInputError as exc:
            raise PublicationMetadataError(str(exc)) from exc
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=data.get(key):
            raise PublicationMetadataError("Approved attribution input is absent or changed: "+filename)
    expected=r"\hypersetup{pdfauthor={"+data["pdf_author"]+"}}"
    if expected not in (root/data["source"]).read_text():
        raise PublicationMetadataError("The TeX metadata does not supply the approved PDF attribution.")
    return data

def pdf_author_error(actual,data):
    actual=(actual or "").strip()
    expected=data.get("pdf_author","").strip()
    if actual==expected:
        return None
    if data.get("status")=="pending":
        return "unapproved-PDF-author"
    return "PDF-author-metadata-mismatch"
