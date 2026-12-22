#!/usr/bin/env python3
"""Source transcription against cached originals; source absence skips these checks."""
from pathlib import Path
import csv
import re
import sys
from zipfile import ZipFile
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check, Source, have
from chemdraw import Construct, complement_segments, revcomp
from pcr import PrimerExtension
from presentation_audit import sequencing_end_problems
from build_page import render
import seqprimers as sp
from storage import sources_root
import chem as P
c=Check()
root=sources_root()/H.parent.name
s=Source(root/"protocolsio_creating-sci-space-grids-for-spatial-barcoding-5qpvoy58bg4o.pdf.txt","Cited bm64k9gw,13Feb2021,ID42940,step7.1")
if have(c,s,label="cited2021gridhash source"):
 text=re.sub(r"\s+","",s.path.read_text())
 c("cited DOI identity preserved despite normalized cache name","10.17504/protocols.io.bm64k9gw" in text and "ProtocolIntegerID:42940" in text and "LastModified:February13,2021" in text,True)
 c("source hash scaffold incl Banchor/A32",P.HASH_PREFIX+"[10bp-barcodesequence]-B"+"A"*32 in text,True)
s=Source(root/"caltech_abb9536-Srivatsan-SM.pdf.txt","Published2021SupplementMethodspp4–5")
if have(c,s,label="study-native identifier widths"):
 text=re.sub(r"\s+","",s.path.read_text())
 umi,rt=map(int,re.search(r"Read1:(\d+)cycles\((\d+)base-pairUMIand(\d+)base-pairRTbarcode",text).groups()[1:])
 c("UMI/RTwidths from published native read declaration",(len(P.rt_end()[1].top),len(P.rt_end()[2].top)),(umi,rt))
 idx=[int(re.search(r"Index"+str(i)+r":\d+cycles\((\d+)base-pairPCRindex"+str(i),text)[1]) for i in (1,2)]
 c("native PCRindex widths explicitly stated separately fromcycles",[len(s.top) for s in P.FINAL_LIBRARY if s.feature in (P.IDX5,P.IDX7)],idx)
for kind, identity in (("spot", P.SPOT), ("sector", P.SECTOR)):
 parts = [piece for piece in P.copy_parts(kind) if piece.feature == identity]
 c(kind + " anchored primer contributes one base to the ten-base barcode",
   [(piece.name, len(piece.top)) for piece in parts],
   [("N anchor", 1), ("remaining nine bases of the copied " + kind + " barcode", 9)])
guide = Source(root/"protocolsio_single-cell-rna-sequencing-library-preparation-2-l-36wgq4n3kvk5.pdf.txt",
               "Cited bquamwse v1, steps 49–51")
if have(c, guide, label="cited two-level PCR oligo orders"):
    body = guide.path.read_text().split("Each well should contain:")[-1]
    forward = P.P5_PRIMER.top().replace("N"*10, "[i5]")
    reverse = P.P7_PRIMER.top().replace("N"*10, "[i7]")
    printed_p5 = re.search(r"P5 primer \(5′([ACGT]+\[i5\][ACGT]+)\s+protocols.io.*?\f([ACGT]+)-3′",
                           body, re.DOTALL)
    c("printed P5 order includes the page-break TCT",
      "".join(printed_p5.groups()) if printed_p5 else None, forward)
    c("printed P7 order including N7 binding arm", reverse + "-3′)" in body, True)

cao = Source(root/"biostudies_NIHMS956226-supplement-supplement_1.pdf.txt",
             "Cao et al. 2017 supplementary methods pp. 37–39, two-level indexing")
if have(c, cao, label="recovered Cao 2017 Science supplement"):
    methods = cao.path.read_text().split("Sample processing", 1)[-1]
    methods = methods.split("sci-RNA-seq with three-level indexing", 1)[0]
    orders = re.sub(r"\s+", "", re.sub(r"(?m)^\d+$", "", methods))
    c("Cao RT order confirms the indexed handle and dT30VN",
      P.RT_HANDLE + "N"*8 + "[10bpindex]" + "T"*30 + "VN" in orders, True)
    c("Cao ordered P5 and P7 ends agree with the selected PCR families",
      [primer.top().replace("N"*10, index) in orders
       for primer, index in ((P.P5_PRIMER, "[i5]"), (P.P7_PRIMER, "[i7]"))], [True, True])

layout = Source(root/"Oligo_layout_2.zip", "Zenodo published v2 grid layout")
if have(c, layout, label="author v2 map and oligo table"):
    with ZipFile(layout.path) as archive:
        mapping = archive.read("Oligo_layout_2/oligo_plate_layout_2.tsv").decode()
        orders = archive.read("Oligo_layout_2/all_hashes.tsv").decode()
    # The author table writes a leading row ID with no corresponding header field.
    header, *mapping_rows = mapping.splitlines()
    example = next(csv.DictReader(mapping_rows, ["row_id", *header.split("\t")], delimiter="\t"))
    order, = [fields for fields in csv.reader(orders.splitlines(), delimiter="\t")
              if fields[2] == example["hash"]]
    c("v2 mapped spot and sector", (example["plate"], example["well"], example["hash"], example["sector"]),
      ("Plate18", "L4", "RT_1261", "sector16"))
    c("v2 order carries the complete N7 arm and example spot barcode", tuple(order[3:]),
      (P.HASH_PREFIX, P.V2_EXAMPLE))

workbook = Source(root/"all_plates_for_ordering.xlsx.txt", "Exact grid guide step 7.1 workbook")
if have(c, workbook, label="author grid order workbook"):
    orders = dict((fields[1], fields[2])
                  for fields in csv.reader(workbook.path.read_text().splitlines(), delimiter="\t")
                  if len(fields) == 3 and fields[1].startswith("Hash_oligo_"))
    c("ordered v2 spot includes the complete N7 arm and A32 scaffold", orders["Hash_oligo_1261"],
      P.HASH_PREFIX + P.V2_EXAMPLE + "B" + "A" * 32)

graph = P.protocol_graph()
tagged = graph.materials["tagment_out"].state
transcript = tagged.strands["transcript"]
short_me = tagged.strands["short ME strand"]
c("retained transcript stays gapped after tagmentation", short_me.col - transcript.end(), 9)
for kind in ("spot", "sector"):
    c(kind + " can carry its unchanged copied N7 arm through tagmentation",
      tagged.strands[kind].segs, P.copy_parts(kind))
geometry = graph.steps["pcr"].geometry
for i, kind in enumerate(("transcript", "spot", "sector")):
    p5_copy, p7_copy = geometry.bindings()[2*i:2*i+2]
    library = P.final_library(kind)
    p7_daughter = PrimerExtension(Construct(complement_segments(list(library))), P.P5_PRIMER,
                                  len(P.RT_HANDLE), geometry.statement).product()
    p5_daughter = PrimerExtension(library, P.P7_PRIMER, len(P.N7[0].top), geometry.statement).product()
    c(kind + " P5 contact retains the copied opposite arm",
      PrimerExtension.matches_reference(p5_copy.product(), Construct(list(library)[:-2])), True)
    c(kind + " reciprocal PCR preserves completed library",
      p7_daughter.top().upper(), library.top().upper())
    c(kind + " P7 contact contributes the ordered primer",
      p7_copy.product().top()[:len(P.P7_PRIMER)], P.P7_PRIMER.top())
    c(kind + " P7 daughter preserves reverse library",
      p5_daughter.top().upper(), Construct(complement_segments(list(library))).top().upper())
    c(kind + " gives all four compatible NextSeq contacts",
      [sp.locate(library, primer) is not None for primer in P.SEQ_PRIMERS], [True] * 4)
spot = P.final_library("spot")
spot_copy = "".join(part.top for part in spot if part.feature == P.SPOT)
c("Read 2 encounters the full v2 spot barcode in original order", revcomp(spot_copy), P.V2_EXAMPLE)
page = render()
c("open readout distinguishes reported section hash reads from inferred physical contacts",
  "Read 2 bases 1–10 and checks for poly(A) at bases 12–16" in page, True)
section = Construct(P.section_library_parts())
c("Section PCR daughter carries the actual ordered family ends",
  (section.top()[:len(P.P5_PRIMER)], section.top()[-len(P.P7_PRIMER):].upper()),
  (P.P5_PRIMER.top(), revcomp(P.P7_PRIMER.top())))
c("The named section daughter retains both PCR ends from amplification to loading",
  [graph.materials[key].state.strands["section"].segs
   for key in ("amplified", "retained_library", "nextseq_loading_library")],
  [P.section_library_parts()] * 3)
c("Section has the inherited Read 1 and Index 2 contacts only",
  [bool(sp.locate(section, primer)) for primer in P.SEQ_PRIMERS], [True, False, True, False])
c("Open readout matches the fixed PCR ends in the visible route", sequencing_end_problems(page), [])
c.report()
