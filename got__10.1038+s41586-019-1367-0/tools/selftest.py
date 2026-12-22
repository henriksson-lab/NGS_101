#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as M
from chemdraw import revcomp
import illumina
import seqprimers as sp
from build_page import render
c=Check()
s=Source(sources_root()/H.parent.name/'s41586-019-1367-0_supp_NIHMS1531200-supplement-sup_tab_5.xlsx.txt','Published original; see local ref/MANIFEST.md')
if have(c,s):
 text=''.join(s.path.read_text().split()).lower()
 c('sourceP5generic',(M.P5).lower() in text,True)
 c('sourceRPIprimer',(__import__('illumina').P7+'XXXXXXXX'+M.RPI).lower() in text,True)
 c('selectedCALRreverse',(M.CALR).lower() in text,True)
 c('named SI-PCR matches the study’s universal PCR3 order', M.SI_PCR.lower() in text, True)
graph = M.protocol_graph()
index_pcr = graph.steps['index_pcr']
precursor = graph.materials[index_pcr.inputs[0].material]
c('Index PCR checks the actual recovered target duplex',
  index_pcr.geometry.template is precursor.state, True)
c("The target-PCR precursor accounts for both index PCR primer contacts",
  index_pcr.geometry.availability, "exact")
target = graph.sequencing["genotype_library"]
c("Target keeps the full RPI-X footprint ahead of the variable index",
  target.library.top().endswith(revcomp(M.RPI) + "N" * 8 + illumina.P7_RC),
  True)
c("Read 2 enters immediately before the CALR primer in the zero-stagger view",
  sp.locate(target.library, M.TARGET_READ2).start,
  target.library.span("copied CALR primer")[1])
c("The target index remains source-declared with an open entry",
  [row.read for row in target.unplaced_reads], [M.INDEX_READ])
expression = graph.sequencing["expression_index_cleanup_retained"]
c("The reference expression daughter carries both exact outer arms",
  (expression.library.segments[0].top, expression.library.segments[-1].top),
  (M.P5, illumina.P7_RC))
c("The expression model keeps all three reference primer sites", sp.verify(
  expression.library, expression.primers, ("Read 1", M.INDEX_READ, "Read 2")), [])
page = render()
c("Both production arms precede sequencing readout",
  page.index("How the transcript variant") < page.index('id="sequencing-readout"'), True)
reference = Source(
    sources_root() / "10x-chromium-single-cell-3-ge-v2" /
    "scg_CG000108_AssayConfiguration_SC3v2.pdf.txt",
    "10x CG000108 Rev A Fig. 4, expression library reference",
)
if have(c, reference):
    source_order_text = "".join(reference.path.read_text().split()).replace("-", "")
    c("Expression SI-PCR order is printed in the v2 reference",
      M.SI_PCR in source_order_text, True)
    c("Expression reverse-primer family is printed in the v2 reference",
      illumina.P7 + "N" * 8 + M.EXPRESSION_RPI in source_order_text, True)
c.report()
