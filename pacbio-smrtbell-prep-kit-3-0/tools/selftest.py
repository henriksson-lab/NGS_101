#!/usr/bin/env python3
"""Source-boundary checks for SMRTbell prep kit 3.0."""
from __future__ import annotations
import re
import sys
from zipfile import ZipFile
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))
import smrtbell as S
from build_page import render
from chemdraw import HairpinCapVisual, revcomp
from presentation_audit import sequencing_end_problems
from checks import Check, Source, have, run_common
from storage import sources_root
check = Check()
check.section("PacBio kit 3.0 protocol choices")
check("repair/end-prep incubations", S.END_PREP_TIMES, ((37, 30), (65, 5)))
check("adapter ligation", S.LIGATION, (20, 30))
check("nuclease cleanup", S.NUCLEASE, (37, 15))
source = Source(sources_root() / HERE.parent.name / "SMRTbell_adapter_indexes.fasta_.zip",
                "PacBio official FASTA for SMRTbell adapter index plates 96A through 96D")
if have(check, source, label="vendor index FASTA"):
    with ZipFile(source.path) as archive:
        fasta = archive.read("SMRTbell_adapter_indexes.fasta").decode()
    entry = next(item for item in fasta.split(">") if item.startswith("bc2002\n"))
    check("Plate 96A bc2002 arm including the pad and dT matches the vendor FASTA",
          entry.splitlines()[1], S.PLATE_96A_BC2002.top + S.PAD.top + S.ADAPTER_DT.top)
primer_insert = Source(sources_root() / HERE.parent.name / "Insert-Revio-SPRQ-polymerase-kit.pdf.txt",
                       "PacBio Revio SPRQ insert 103-548-900 Rev02")
if have(check, primer_insert, label="official current Standard primer stock"):
    match = re.search(r"Standard\s+sequencing primer\s+(\d{3}-\d{3}-\d{3})", primer_insert.path.read_text())
    check("The selected Revio SPRQ stock matches the exact kit insert", match[1] if match else None,
          S.STANDARD_PRIMER_STOCK)
graph = S.protocol_graph()
for material in ("closed", "library", "library_for_plate"):
    check(f"{material} retains both covalent hairpin paths",
          sum(isinstance(visual, HairpinCapVisual)
              for row in graph.materials[material].state if isinstance(row.visual, tuple)
              for visual in row.visual),
          2)
check("Both closed caps carry the paired barcode and pad in the source-facing orientation",
      (S.CAP[:S.CAP_STEM], S.CAP[-S.CAP_STEM:]),
      (revcomp("GTGCATGTCATGAGTA"), "GTGCATGTCATGAGTA"))
check("The complete same-plate hairpin reconstructs the printed loop and bc2002 stem",
      S.CAP + S.ADAPTER_DT.top,
      "TACTCATGACATGCACTTTTCCTCCTCCTCCGTTGTTGTTGTTGTGCATGTCATGAGTAT")
check("The complete traversal preserves both distinct dA and dT bases at each closure",
      S.FINAL_LIBRARY.top(),
      "T" + S.INSERT.top() + "A" + S.CAP + "T" + revcomp(S.INSERT.top()) + "A" + S.CAP)
check("The loaded template is the sequenced dumbbell and both junctions pass the visible ends audit",
      (graph.materials["library_for_plate"].chemical_state, sequencing_end_problems(render())),
      (S.SMRTBELL, []))
run_common(check)
check.report()
