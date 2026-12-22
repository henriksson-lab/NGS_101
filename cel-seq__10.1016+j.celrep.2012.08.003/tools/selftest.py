#!/usr/bin/env python3
"""Check source-specific transcription against cached original text, not model labels."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from checks import Check,Source,have
from storage import sources_root
import native as P
c=Check();s=Source(sources_root()/"cel-seq__10.1016+j.celrep.2012.08.003/j.celrep.2012.08.003_mmc4.pdf.txt","original2012CEL-seq detailed protocol RT primer1")
if have(c,s,label="2012CEL-seq primer transcription"):
 text=re.sub(r"\s+","",s.path.read_text())
 # #1 is a source-listed concrete member, independently fixing the model's placeholder window.
 ordered="".join("CATCACGC" if p.name=="cell barcode" else p.top for p in P.rt_parts())
 c("original primer1 including spacer/promoter/RA5/barcode/T24V",ordered in text,True)
vendor = Source(sources_root() / H.parent.name / "illumina_TruSeq-SmallRNA.htm.txt",
                "Illumina TruSeq Small RNA oligos, document 1000000002694 v22")
if have(c, vendor, label="vendor RP1 and RPI orders"):
 vendor_text = re.sub(r"\s+", "", vendor.path.read_text())
 c("The candidate RP1 exactly matches the complete vendor order",
   P.PCR_FORWARD.top() in vendor_text, True)
 c("The candidate RPI matches the vendor's six-base reference family",
   P.PCR_REVERSE.top().replace("NNNNNN", "[6bases]") in vendor_text, True)
graph = P.protocol_graph()
ivt = graph.steps["ivt"]
incoming = graph.materials[ivt.inputs[0].material].state
scene = graph.materials[ivt.outputs[0]].state
rna = scene.strands["aRNA"]
coding = scene.strands["original promoter DNA"]
copied = "".join(segment.top for segment in rna.segs if not segment.is_role_token())
coding_interval = coding.text()[rna.col - coding.col:rna.col - coding.col + len(copied)]
c("released IVT RNA is displayed over the copied DNA interval",
  (copied, rna.partner), (coding_interval.replace("T", "U"), None))
rows = [row.plain().strip() for row in scene.rows()]
rna_row = next(i for i, row in enumerate(rows) if row.startswith(rna.label))
dna_row = next(i for i, row in enumerate(rows) if row.startswith(coding.label))
c("the released RNA and retained template duplex have a visible gap",
  rna_row < dna_row and "" in rows[rna_row + 1:dna_row], True)
c("the retained DNA in the IVT product carries the incoming cassette",
  coding.segs, incoming.strands["T7 DNA template"].segs)
c("ERCC template DNA is carried through independently of new ERCC RNA",
  (scene.strands["ERCC template population"].segs, scene.strands["ERCC aRNA"].partner),
  (incoming.strands["ERCC duplexes"].segs, None))
peer_input = graph.materials["peer_wells"].state.strands["peer DNA"]
c("pooled peer-well templates reach IVT and remain separate from their new RNA",
  (incoming.strands["peer DNA"].segs, scene.strands["peer DNA"].segs,
   scene.strands["peer aRNA"].partner),
  (peer_input.segs, peer_input.segs, None))
complement = scene.strands["original promoter DNA complement"]
c("the RNA and coding DNA run in the same direction, opposite the template DNA",
  (rna.rev, coding.rev, complement.rev), (False, False, True))
def anchor(strand, name):
 return next(part.top for part in strand.segs if part.name == name)
c("the copied RNA retains the V ambiguity and the DNA template shows its complement",
  (anchor(rna, "V anchor"), anchor(coding, "V anchor"), anchor(complement, "V anchor'")),
  ("V", "V", "B"))
c("possible primer-derived carryover remains separate from the released RNA",
  (scene.strands["prior primer products"].segs, scene.strands["prior primer products"].partner),
  (incoming.strands["primer remnants"].segs, None))
c("aRNA heat treatment uses only the analytical aliquot",
  (graph.steps["heat_arna_qc"].inputs[0].material,
   graph.steps["dephosphorylate"].inputs[0].material),
  ("arna_qc_sample", "arna_after_qc"))
ligation = graph.steps["ligate_adapter"]
recovered = graph.materials[ligation.inputs[0].material].state.strands["aRNA"]
joined = graph.materials[ligation.outputs[0]].state.strands["tagged RNA"]
c("the copied RNA interval survives recovery and supplies the RA3 product",
  (recovered.segs, joined.segs[:len(recovered.segs)]), (rna.segs, rna.segs))
rt2 = graph.materials[graph.steps["library_reverse_transcription"].outputs[0]].state.strands["second RT cDNA"]
c("second reverse transcription copies the RNA V as DNA B",
  anchor(rt2, "Copied V anchor"), "B")
final = graph.materials[graph.steps["library_pcr"].outputs[0]].state
c("the displayed final duplex keeps V and its B complement",
  (anchor(final.strands["expected PCR daughter"], "source V anchor"),
   anchor(final.strands["expected PCR daughter complement"], "source V anchor'")),
  ("V", "B"))
vendor_contact = P.vendor_rt_contact()
c("the vendor RTP reference has one free 5′ base and pairs across RA3",
  (vendor_contact.strands["vendor RTP"].partner,
   vendor_contact.strands["vendor RTP"].unpaired),
  ("vendor RA3", ("Vendor RTP 5′ G",)))
plan = graph.sequencing["sequencing_submission"]
c("The retained library derives both termini from the candidate PCR oligos",
  (plan.library.segments[0].top, plan.library.segments[-1].top),
  (P.PCR_FORWARD.segments[0].top, P.revcomp(P.PCR_REVERSE.segments[0].top)))
c("The compatible biological reads enter the original cell barcode and transcript tag",
  tuple(P.sp.locate(plan.library, primer).reads_from for primer in plan.primers[:2]),
  ("cell barcode", "transcript insert"))
c("The library index read remains an optional acquisition",
  (plan.acquired_roles, plan.unassigned_roles),
  (("Read 1", "Read 2"), ("Index 1 (i7)",)))
c.report(exit_on_fail=True)
