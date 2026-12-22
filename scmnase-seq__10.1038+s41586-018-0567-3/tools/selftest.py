#!/usr/bin/env python3
"""Exercise the complete source-owned graph; no independent oligo transcription claimed."""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import scmnase_seq as S
from build_page import render
from checks import Check
from presentation_audit import measure
from seqprimers import ensure_read_content
graph = S.protocol_graph()
geometry = graph.steps["adapter_ligation"].geometry
fragment, stock = geometry.scenes
adapter = stock
c = Check()
c("The full conditional vendor adapter is the stock view at ligation",
  (geometry.availability, graph.materials["adapters"].state is stock,
   graph.materials["adapters"].inferred),
  ("known", True, True))
c("Full vendor phosphorylated adapter strand",
  "".join(part.top for part in adapter.strands["top"].segs),
  "GATCGGAAGAGCACACGTCT")
c("Full vendor 3′ dT adapter strand",
  "".join(part.top for part in adapter.strands["bottom"].segs),
  "ACACTCTTTCCCTACACGACGCTCTTCCGATCT")
c("Vendor InPE 2.0 and index-primer orders are distinct",
  tuple("".join(part.top for part in oligo)
        for oligo in (S.p7_preindex_primer(), S.indexed_p7_primer())),
  ("GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT", "CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTC"))  # kit PCR Primer, Index 1
c("The adapter candidate has one contact for each recipient end",
  tuple(recipient.strand for _, recipient in geometry.contact_pairs), ("top", "bottom"))
c("Source-type ligation uses one inferred 3′ dT donor end",
  [(end.polarity, adapter.strands[end.strand].segs[-1].top,
    adapter.strands[end.strand].segs[-1].inferred) for end in adapter.ligation_ends],
  [("3-prime", "T", True)])
c("Both substrate ends are explicitly shown",
  [(end.owner, end.polarity) for end in fragment.ligation_ends],
  [("substrate", "3-prime"), ("substrate", "3-prime")])
page = render()
first_view = measure(page)
c("The sequencing readout precedes the visible, sequence-bearing walkthrough",
  (first_view["visible_steps_before_readout"], first_view["visible_sequence_gate"]), (0, True))
c("Bench notes and other material outcomes are closed in the first view",
  (first_view["visible_reaction_note_lists"], first_view["visible_material_outcomes"]), (0, 0))
c("The site build uses the supplied read layout without adding a fallback",
  ensure_read_content(page, "Missing read layout") == page, True)
c.report()
