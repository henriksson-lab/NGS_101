#!/usr/bin/env python3
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import fs_pcrfree as M
c=Check()
s=Source(sources_root()/H.parent.name/'manuale7430_e7435.pdf.txt','Original printed vendor revision; see ref/MANIFEST.md')
if have(c,s):
 text=''.join(s.path.read_text().split())
 c('printed source identity','Version2.0_6/25' in text,True)
 for term in ['singlestrandregionsoftheadaptors', 'E7395', 'DTT']:c('source reagent/geometry '+term,term in text,True)
for revision, filename in (
    ("February 2021", "neb-e7395-v2-2021-02.pdf.txt"),
    ("June 2026", "manuale7395_e7874_e7876_e7878.pdf.txt"),
):
    source = Source(s.path.parent / filename, f"Original E7395 guide, {revision}")
    if have(c, source):
        row = re.search(r"\bA1\s+(?:S762\s+)?([ACGT]{8})\s+(?:S512\s+)?([ACGT]{8})\s+([ACGT]{8})",
                        source.path.read_text())
        c(f"E7395 {revision} agrees with the A1 index-read example",
          row.groups() if row else None, M.E7395_A1_INDEX_READS)
c("The two i5 example reads are reverse complements",
  M.revcomp(M.E7395_A1_INDEX_READS[1]), M.E7395_A1_INDEX_READS[2])
graph = M.protocol_graph()
library = graph.materials["library"]
c('Second recovery receives the first bead eluate',
  graph.steps['size_select'].inputs[0].material, 'cleanup_retained')
c('The first cleanup receives the ligation mixture, including other ligation products',
  tuple(port.material for port in graph.steps['cleanup'].inputs),
  ('ligated', 'cleanup_selection', 'cleanup_te', 'other_ligation'))
c('Sequencing library retains the forked state through both bead eluates',
  all(graph.materials[key].state is library.state
      for key in ('ligated', 'cleanup_retained', 'size_select_retained')), True)
for name, strand in library.state.strands.items():
    c(f"{name} strand has the regional i5, i7 and UMI windows",
      [(part.name, len(part)) for part in strand.segs if part.name in {"i5", "i7", "UMI"}],
      [("i5", 8), ("i7", 8), ("UMI", 12)])
    c(f"{name} strand retains both reported trim intervals in orientation",
      [part.top for part in strand.segs if "read-through" in part.name],
      [M.revcomp(M.TRIM_SEEN_IN_READ2[1:]), M.TRIM_SEEN_IN_READ1[1:]])
    c(f"{name} strand ends are the inferred standard P5 and P7 arms",
      (strand.segs[0].top, strand.segs[-1].top, strand.segs[0].inferred, strand.segs[-1].inferred),
      (M.P5, M.P7_RC, True, True))
c("Each retained trim interval supports a partial standard TruSeq read contact",
  (M.READ1_COMPATIBLE_WINDOW, M.READ2_COMPATIBLE_WINDOW),
  (M.TRUSEQ_READ1[:-1], M.TRUSEQ_READ2[1:-1]))
c.report()
