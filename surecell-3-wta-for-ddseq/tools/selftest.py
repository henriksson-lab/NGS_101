#!/usr/bin/env python3
"""Check the evidence-scoped SureCell PBMC route and its rendered readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from checks import Check, Source, have
from chemdraw import revcomp
from protocol_graph import StepKind
from storage import sources_root
from build_page import render
import surecell as S

c = Check()
graph = S.protocol_graph()
c("SureCell graph is publishable", graph.publishable, True)
c("The duplex enters a tagmentation step", graph.steps["tagment"].kind, StepKind.TAGMENTATION)
tagged = graph.materials["tagmented_cdna"].state
bead = tagged.strands["bead-derived strand"]
c("The transferred end leaves a recessed 9-base gap",
  tagged.strands["mosaic-end complement"].col - bead.end(), 9)
for material in ("tagmented_cdna", "stopped_tagmentation"):
    state = graph.materials[material].state
    c(f"{material} carries the s7 and mosaic-end arm",
      "".join(part.top for part in state.strands["transferred strand"].segs[:2]),
      S.nextera.ADAPTOR_S7)
library = graph.materials["library"].state
c("Library retains the observed N712/P7 region", library.top().endswith(
    S.nextera.INDEX1_PRIMER + S.N712_COPIED + S.illumina.P7_RC), True)
c("The left end retains the phased same-kit P5 and bead-handle interval",
  library.top().startswith(S.illumina.P5 + S.BEAD_READ1), True)
c("Both cleanups retain the complete indexed product",
  graph.materials["amplified_library"].state.top(), library.top())
contact, = graph.steps["library_pcr"].geometry.contacts
c("The candidate bead-end primer starts on the actual transferred strand",
  (contact.strand, contact.anneal_nt), ("transferred strand", len(S.BEAD_READ1)))
c("N712 orientations agree", revcomp(S.N712), S.N712_COPIED)
plan = graph.sequencing["library"]
c("The inferred SP contact enters the variable phase block",
  S.sp.locate(plan.library, S.SP_CANDIDATE).reads_from, "phase block")
page = render()
c("Open workflow precedes sequencing readout", page.index("How the bead-derived") <
  page.index('id="sequencing-readout"'), True)
source = Source(
    sources_root() / HERE.parent.name / "scg_illumina-adapter-sequences-1000000002694-14.pdf.txt",
    "Illumina Adapter Sequences #1000000002694 v14",
)
if have(c, source):
    text = " ".join(source.path.read_text().split())
    c("Source prints the N712 pair", "[H/N]712 TCCTCTAC GTAGAGGA" in text, True)
    c("Source prints the Nextera index primer family",
      S.illumina.P7 + "[i7]" + S.nextera.S7 in text, True)
patent = Source(
    sources_root() / HERE.parent.name / "WO2017123770A1.pdf.txt",
    "Bio-Rad WO2017123770A1 printed p. 34, original visual transcription of SEQ ID 11",
)
if have(c, patent, label="manufacturer bead-side base transcription"):
    text = patent.path.read_text()
    c("Patent visibly prints the full candidate local arm", "CTACAC" + S.BEAD_READ1 + "G" in text, True)
c.report()
