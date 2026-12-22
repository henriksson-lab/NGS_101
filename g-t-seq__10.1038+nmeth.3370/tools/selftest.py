#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check,Source,have
from storage import sources_root
c=Check()
import gt_seq as M
graph = M.protocol_graph()
src=Source(sources_root()/H.parent.name/"zenodo895966_nmeth.3370_article.pdf.txt","2015 accepted manuscript OnlineMethods, Zenodo895966")
if have(c,src):
    text="".join(src.path.read_text().split())
    c("2015 capture source shorthand",M.CAPTURE_HANDLE+"T30VN" in text,True)
    c("2015 TSO modifications and version",M.TSO_WRITTEN in text,True)
    c("2015 universal PCR source",M.ISPCR+"-3'" in text,True)
vendor_path = sources_root() / H.parent.name / "illumina-adapter-sequences_1000000002694-00.pdf.txt"
vendor = Source(vendor_path, "Illumina Adapter Sequences v00 pp. 10–13")
if have(c, vendor):
    text = vendor.path.read_text()
    c("The vendor prints both Nextera XT transferred arms",
      all(arm in text for arm in (M.nx.ADAPTOR_S5, M.nx.ADAPTOR_S7)), True)
    c("The vendor prints both Nextera XT indexing primer families",
      all(order in text for order in (M.il.P5 + "[i5]" + M.nx.S5,
                                      M.il.P7 + "[i7]" + M.nx.S7)), True)
for branch in ("rna", "dna"):
    tagged = graph.materials[branch + "_xt_tagged"].state
    plan = graph.sequencing[branch + "_submitted_pool"]
    retained = graph.materials[branch + "_library"].state
    c(branch + " tag leaves two nine-base gaps",
      (tagged.strands["bottom"].col - tagged.strands["left short adapter"].end(),
       tagged.strands["right short adapter"].col - tagged.strands["top"].end()),
      (9, 9))
    c(branch + " final paired adapter contacts locate in the retained readout",
      [primer.role for primer in plan.primers if M.sp.locate(plan.library, primer)],
      [primer.role for primer in M.XT_PRIMERS])
    c(branch + " readout is carried by the cleaned library",
      tuple(retained.strands["top"].segs), tuple(plan.library.segments))
    c(branch + " compatible contacts do not establish acquired mate/index roles",
      plan.acquisition_unspecified, True)
c.report()
