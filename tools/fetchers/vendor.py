"""Generic URL fetcher: vendor documents (10x Genomics CDN, BD, Illumina support PDFs, a
raw GitHub file, ...) declared by URL in catalogue/extra_sources.tsv.

The file name normally uses the URL's last path segment. Accession-based CGI URLs
retain their record identity and scope, and an explicit export format supplies its
suffix. The download is validated
like every other (a vendor's bot wall or 404 page becomes a `(manual)` row, not a .pdf).
Vendor documents stay the vendor's copyright: they are fetched into $CHEM_DATA for
reading, never into the repository.
"""
from __future__ import annotations

import urllib.parse
import re

from . import register


def url_filename(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    path = parsed.path
    parts = path.strip("/").split("/")
    if (parsed.netloc.lower() in {"rcsb.org", "www.rcsb.org"}
            and len(parts) == 4 and parts[:2] == ["fasta", "entry"]
            and re.fullmatch(r"[0-9][A-Za-z0-9]{3}", parts[2]) and parts[3] == "display"):
        return f"pdb-{parts[2].upper()}.fasta"
    if parsed.netloc.lower() == "api.genome.ucsc.edu" and path == "/getData/sequence":
        pairs = urllib.parse.parse_qsl(parsed.query.replace(";", "&"))
        sequence = dict(pairs)
        if (len(pairs) == 4 and set(sequence) == {"genome", "chrom", "start", "end"}
                and all(re.fullmatch(r"[A-Za-z0-9_.-]+", sequence[key]) for key in ("genome", "chrom"))
                and all(re.fullmatch(r"[0-9]+", sequence[key]) for key in ("start", "end"))):
            return "ucsc-{genome}-{chrom}-{start}-{end}.json".format(**sequence)
    # Addgene shares the sequences path across distinct plasmid IDs.
    if parsed.netloc.lower() in {"addgene.org", "www.addgene.org"} and len(parts) == 2 and parts[0].isdigit() and parts[1] == "sequences":
        return f"addgene-{parts[0]}-sequences.html"
    # GEO identifies the original in its query, not the shared acc.cgi path.
    # Keep the requested record scope too: series-only and family metadata differ.
    if parsed.netloc.lower() in {"ncbi.nlm.nih.gov", "www.ncbi.nlm.nih.gov"} and path == "/geo/query/acc.cgi":
        query = dict(urllib.parse.parse_qsl(parsed.query))
        accession = query.get("acc", "").upper()
        if re.fullmatch(r"G(?:SE|SM|PL|DS)\d+", accession):
            target = re.sub(r"[^a-z0-9_-]", "_", query.get("targ", "self").lower())
            view = re.sub(r"[^a-z0-9_-]", "_", query.get("view", "full").lower())
            form = query.get("form", "html").lower()
            suffix = "txt" if form == "text" else "html"
            return f"geo-{accession}-{target}-{view}.{suffix}"
    if parsed.netloc.lower() == "eutils.ncbi.nlm.nih.gov" and path == "/entrez/eutils/efetch.fcgi":
        query = dict(urllib.parse.parse_qsl(parsed.query))
        accession = query.get("id", "").upper()
        if query.get("db") == "sra" and query.get("retmode") == "xml":
            record_type = query.get("rettype", "")
            if record_type == "full" and re.fullmatch(r"[SED]R[RX]\d+", accession):
                return f"sra-{accession}-full.xml"
            if record_type in {"", "full"} and re.fullmatch(r"\d+(,\d+)*", accession):
                ids = accession.replace(",", "-")
                return f"sra-uid-{ids}-{record_type or 'default'}.xml"
        suffix = {"fasta": ".fasta", "gb": ".gb"}.get(query.get("rettype"))
        if (query.get("db") == "nuccore" and query.get("retmode") == "text"
                and re.fullmatch(r"[A-Z]{2}_\d+\.\d+", accession) and suffix):
            return f"refseq-{accession}{suffix}"
    # Nature article ids contain dots (nprot.2013.038), and figure pages end in a bare
    # number shared by every article: name both pages by the article id.
    if parsed.netloc.lower() in {"nature.com", "www.nature.com"} and parts[0] == "articles":
        if len(parts) == 2 and not parts[1].lower().endswith(".pdf"):
            return parts[1] + ".html"
        if len(parts) == 4 and parts[2] == "figures":
            return f"{parts[1]}-figure-{parts[3]}.html"
    name = urllib.parse.unquote(path.rstrip("/").rsplit("/", 1)[-1]) or "index.html"
    if (parsed.netloc.lower() == "genetics.bwh.harvard.edu"
            and path == "/courses/Biophysics205_2017_archive/Papers/All_papers/Ingolia_2009_supp.pdf"):
        return "Ingolia_2009_supp_Biophysics205_2017_archive.pdf"
    # Documentation projects reuse these generic chapter names. Preserve their
    # project identity while keeping established descriptive oligo filenames stable.
    if (parsed.netloc.lower() == "support-docs.illumina.com"
            and len(parts) >= 3 and parts[0] == "SHARE"
            and name.lower() in {"overview.htm", "revisionhistory.htm"}):
        return parts[1] + "-" + name
    if parsed.netloc.lower() in {"ebi.ac.uk", "www.ebi.ac.uk"} and path.startswith("/ena/browser/api/xml/"):
        return name if name.lower().endswith(".xml") else name + ".xml"
    if parsed.netloc.lower() == "db.genomics.cn":
        scope = re.fullmatch(r"/cnsa/ajax/(run|experiment)/public_view/?", path)
        accession = dict(urllib.parse.parse_qsl(parsed.query)).get("q", "")
        if scope and scope[1] == "run" and re.fullmatch(r"CNR\d+", accession):
            return f"cnsa-{accession}-run-summary.json"
        if scope and scope[1] == "experiment" and re.fullmatch(r"CNX\d+", accession):
            return f"cnsa-{accession}-experiment.json"
    if parsed.netloc.lower() in {"ebi.ac.uk", "www.ebi.ac.uk"}:
        study = re.fullmatch(r"/biostudies/api/v1/studies/(S-[A-Z]+[0-9]+)", path)
        if study:
            return f"biostudies-{study[1]}.json"
    if parsed.netloc.lower() == "data.mendeley.com":
        dataset = re.fullmatch(r"/public-api/datasets/([a-z0-9]+)/files", path)
        query = dict(urllib.parse.parse_qsl(parsed.query))
        version = query.get("version", "")
        folder = query.get("folder_id", "")
        if dataset and re.fullmatch(r"[0-9]+", version) and re.fullmatch(r"[a-z0-9-]+", folder):
            return f"mendeley-{dataset[1]}-v{version}-{folder}.json"
    if "." not in name:
        requested = dict(urllib.parse.parse_qsl(parsed.query)).get("format", "").lower()
        suffix = requested if requested in {"csv", "docx", "pdf", "tsv", "xlsx", "xml", "zip"} else "html"
        name += "." + suffix
    return name


def vendor_prefix(url: str) -> str:
    host = urllib.parse.urlparse(url).netloc.lower()
    for key, tag in (("10xgenomics", "10x"), ("bdbiosciences", "bd"), ("bd.com", "bd"),
                     ("illumina", "illumina"), ("bio-rad", "biorad"), ("githubusercontent", "gh")):
        if key in host:
            return tag + "_"
    return ""


@register("url", doc="any URL: download as its last path segment, validated by type")
def fetch(job, arg: str, what: str = "") -> None:
    name = vendor_prefix(arg) + url_filename(arg)
    job.folder.save(name, arg, what or "extra source (catalogue/extra_sources.tsv)")

