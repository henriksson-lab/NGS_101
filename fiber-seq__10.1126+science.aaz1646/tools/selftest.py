#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from chemdraw import Construct
from dumbbell import Dumbbell
from storage import sources_root
from presentation_audit import measure, sequencing_end_problems
from build_page import render
import fiber_seq as M
c=Check()
s=Source(sources_root()/'fiber-seq__10.1126+science.aaz1646'/'aaz1646_stergachis_sm.pdf.txt','Published original; see local ref/MANIFEST.md')
if have(c,s):
 text=''.join(s.path.read_text().split()).lower()
 c('originalSM printedDOI',('10.1126/science.aaz1646').lower() in text,True)
 c('original200Umarking notlivingprotocol',('using200units(2.5μl)ofHia5').lower() in text,True)
 c('sourceAMpurethenmechanicalshearing',('shearedusingaMegaruptor').lower() in text,True)
article = Source(s.path.with_name("2020-single-molecule-regulatory-architectures-captured-by.pdf.txt"),
                 "Published K562 CTCF inset, Fig. 5A")
if have(c, article):
    c("Displayed genomic DNA occurs in the printed K562 inset",
      M.K562_CTCF_WINDOW.top in article.path.read_text(), True)

graph = M.protocol_graph()
sheared = graph.materials["shear_out"].state
library = graph.materials["library"].state
c("The sequencing substrate retains a closed topology", isinstance(library, Dumbbell), True)
c("The insert retains the original sheared strand", library.insert.segments[1] is sheared.strands["strandA"].segs[1], True)
c("The circuit also retains the opposite genomic strand", library.insert.bottom()[::-1],
  Construct(sheared.strands["strandB"].segs).top())
c("Primer annealing and polymerase binding retain the same closed template", library is graph.materials["prepared_library"].state, True)
c("The Sequel II load retains the same bound template",
  library is graph.materials["bound_library"].state, True)
c("Both caps are the inferred standard SMRTbell hairpin", (library.left_adapter, library.right_adapter), (M.pacbio.SMRTBELL_HAIRPIN,) * 2)

page = render()
c("Native workflow precedes sequencing readout",
  0 <= page.find('From marked chromatin to a native sequencing library')
  < page.find('id="sequencing-readout"'), True)
c("Open readout retains the observed bases and kinetic measurement",
  "Bases and polymerase timing from repeated passes over the native DNA insert" in page, True)
readout = page.split('<section id="sequencing-readout"', 1)[1].split('<details>', 1)[0]
c("Archive header evidence is scoped to the checked 1.0 movies",
  ("Sequel II Binding Kit 1.0 and Sequencing Plate 1.0" in readout
   and "A matching archive record for the illustrated 2.0 branch remains open." in readout), True)
c("The SMRT Cell handoff is visible before the readout",
  0 <= page.find("The polymerase-bound library goes to a Sequel II SMRT Cell")
  < page.find('id="sequencing-readout"'), True)
c("Visible workflow outputs carry DNA sequence", measure(page)["visible_placeholder_outputs"], [])
c("The closed readout passes the ends gate with inferred standard hairpins",
  sequencing_end_problems(page), [])
c.report()
