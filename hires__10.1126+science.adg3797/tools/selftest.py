#!/usr/bin/env python3
"""Source-transcription checks for HiRES.

GAT5 and RNA-P7 are exact graph states covered by tools/selftest_source_oligos.py.
GAT5-RT and GAT5-7N carry N windows, so they are checked here against the
Bio-protocol materials list (item 43), with its PDF line wrap rejoined.
"""
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import data_root
import chem as P
from build_page import render
from presentation_audit import placeholder_outputs, sequencing_end_problems
from checks import Check, Source, have

c = Check()
protocol = Source(data_root() / "sources" / H.parent.name / "bio-protocol4886.pdf.txt",
                  "https://doi.org/10.21769/BioProtoc.4886 (PDF, converted by tools/doctext.py)")
if have(c, protocol, label="HiRES Bio-protocol primer transcription"):
    text = protocol.path.read_text(encoding="utf-8")
    start = text.index("43. Primers")
    block = text[start:text.index("Solutions", start)]
    printed = {}
    for name, seq in re.findall(r"^([A-Z0-9-]+): ([ACGTNVBDHRYKMSW \n]+?)(?=^[A-Z0-9-]+:|\Z)",
                                block, re.M):
        printed[name] = re.sub(r"\s+", "", seq)
    c("GAT5-RT matches Bio-protocol item 43", P.GAT5_RT, printed.get("GAT5-RT"))
    c("GAT5-7N matches Bio-protocol item 43", P.GAT5_7N, printed.get("GAT5-7N"))
    c("RNA-P7 matches Bio-protocol item 43", P.RNA_P7, printed.get("RNA-P7"))
geo = Source(protocol.path.with_name("GEO_GSM6998595_self_brief.txt"),
             "Study sample GSM6998595, extract protocol and data processing")
if have(c, geo, label="HiRES study-specific RNA-P7 source corroboration"):
    text = geo.path.read_text(encoding="utf-8")
    c("Study sample RNA-P7 matches the published order", P.RNA_P7 in text, True)
    motif = re.search(r"specific sequence\s+\(([ACGT]+)\) within the GAT5-RT primer", text)
    c("Modelled site matches the study's stated GAT5-RT motif", motif[1] if motif else None, P.RNA_P7_SITE)
table_s2 = Source(protocol.path.with_name("science.adg3797_table_s2.xlsx.txt"),
                  "Science Table S2 (science.adg3797_tables_s1_and_s2.zip), embryo per-cell metadata")
if have(c, table_s2, label="HiRES Science Table S2 selected-cell metadata"):
    rows = [line.rstrip("\n").split("\t") for line in table_s2.path.read_text(encoding="utf-8").splitlines()
            if not line.startswith("## ")]
    head, cells = rows[0], {r[0]: r for r in rows[1:]}
    cell = cells.get("GasaE751001")
    c("GSM6998595 cell is an E7.5 embryo row with DNA and RNA reads in Table S2",
      cell and (cell[head.index("Stage")], float(cell[head.index("DNAreads")]) > 0,
                float(cell[head.index("RNAreads")]) > 0), ("E75", True, True))
graph = P.protocol_graph()
pool = graph.materials["joint_library"].state
rna = P.Construct(pool.strands["transcript DNA library"].segs)
contact = graph.sequencing["joint_library"].library
for name, library in (("contact", contact), ("transcript", rna)):
    c(f"{name} carries both source-matched flow-cell arms",
      (library.top().startswith(P.il.P5), library.top().endswith(P.il.P7_RC)), (True, True))
    c(f"{name} has two physical 10-base index windows",
      [len(part) for part in library if part.feature in (P.I5_FEATURE, P.I7_FEATURE)], [10, 10])
    c(f"{name} has two inward mate contacts",
      [P.sp.locate(library, primer).strand for primer in P.SEQ_PRIMERS], ["bottom", "top"])
reverse_arm = P.revcomp(rna.top())
read2_start = len(P.il.P7) + 10 + len(P.nx.ADAPTOR_S7)
c("RNA classifier and N8 immediately follow the Read 2 contact",
  reverse_arm[read2_start:read2_start + len(P.RNA_P7_SITE) + 8], P.RNA_P7_SITE + "N" * 8)
page = render()
c("both terminal diagrams have both ends supported by open production", sequencing_end_problems(page), [])
c("each open production output contains sequence", placeholder_outputs(page), [])
c.report()
