#!/usr/bin/env python3
"""Published-image bridge transcription and defining-run source checks."""
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from checks import Check, Source, have
from storage import data_root
c=Check()
sources=data_root()/"sources"/H.parent.name
image=Source(sources/"eLife.27024_PMC5962340_supplementary.zip",
             "published eLife Figure1–figure supplement1 JPG inside original PMC supplement ZIP")
if have(c,image,label="published bridge figure original"):
    # Literal transcriptions are pinned to the visually read published figure,
    # not a text hit from the superseded preprint or the changed 2020 protocol.
    c("published image bridge top transcription",P.BRIDGE_TOP,"AAAAAAACCGGCGTCCAAGGATCTAG")
    c("published image bridge bottom 5-prime-to-3-prime transcription",P.BRIDGE_BOTTOM,"GATCCTAGATCCTTGGACGCCGGT")
    c("published image six-base unpaired RNA-ligation tail",P.TOP_TAIL,"AAAAAA")
article=Source(sources/"eLife.27024_v2.xml.txt", "published eLife v2 JATS original")
if have(c,article,label="published sequencing statement"):
    match=re.search(r"single-end (\d+) bp reads",article.path.read_text())
    c("defining single-end acquired length",P.READ_LENGTHS,{"Read 1":int(match.group(1))} if match else {})

graph = P.protocol_graph()
library = graph.sequencing["submitted_library"].library
opened = graph.materials["washed_opened_library"].state
retained_insert = tuple(part for part in opened.strands["top"].segs
                        if not part.is_role_token() and not part.name.startswith("upper "))
c("sequencing reference carries the same bridge-bearing insert as the opened contact",
  tuple(library.segments[2:2 + len(retained_insert)]), retained_insert)
c("the candidate ends remain on the material from PCR1 through submission",
  tuple(graph.materials[key].state for key in ("pcr1", "production_aliquot", "pcr2_product",
                                               "polished_eluate", "submitted_library")),
  (library,) * 5)
c("the two final ends follow the Universal and Indexing orders",
  (library.top().startswith(P.NEB_UNIVERSAL),
   library.top().endswith(P.revcomp(P.NEB_INDEX_FAMILY))), (True, True))
c("vendor primer suffixes follow the candidate opened hairpin arms",
  (P.NEB_UNIVERSAL.endswith(P.il.NEBNEXT_ARM_READ1),
   P.NEB_INDEX_ARM.endswith(P.revcomp("A" + P.il.NEBNEXT_ARM_READ2))),
  (True, True))
repaired = graph.materials["repaired_contacts"].state
tailed = graph.materials["tailed_contacts"].state
c("end repair preserves the retained insert before adapter attachment",
  tuple(repaired.strands["top"].segs), retained_insert[:-1])
c("opposite dA overhangs",
  [(end.strand, end.polarity, tailed.strands[end.strand].segs[-1].top) for end in tailed.overhangs],
  [("top", "3-prime", "A"), ("bottom", "3-prime", "A")])
c("USER-opened forks carry the NEBNext arms on both strands",
  [opened.strands[k].segs[0].top + opened.strands[k].segs[1].top for k in ("top", "bottom")],
  [P.il.NEBNEXT_ARM_READ1] * 2)
c.report()
