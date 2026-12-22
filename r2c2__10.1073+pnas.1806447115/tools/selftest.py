#!/usr/bin/env python3
from pathlib import Path
import sys
from xml.etree import ElementTree
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import r2c2 as R
from build_page import render
from checks import Check, Source, have
from presentation_audit import placeholder_outputs, split_graph_flows
from readout_order import early_output_views
from storage import sources_root
c=Check(); c.section("R2C2 source transcription")
c("TSO index is seven bases", len(R.CDNA.get("7-nt TSO index")), 7)
c("PCR index is eight bases", len(R.CDNA.get("8-nt Nextera A index")), 8)
c("page model shows repeated circular template", len(R.rca_construct()), 3 * len(R.CIRCLE_TEMPLATE))
human = R.protocol_graph()
sirv = R.protocol_graph(human=False)
c("B-cell RAP attaches to the FRA-tagged concatemer",
  human.steps["rapid_attach"].inputs[0].material, "rapid_tagged_concatemer")
c("B-cell FRA uses the final eluate from the long debranched fraction",
  (human.steps["elute_long_concatemers"].inputs[0].material, human.steps["rapid_tag"].inputs[0].material),
  ("long_concatemers", "eluted_long_concatemers"))
c("Only the SIRV branch contains the historical ligation step",
  ("attach_ont_adapters" in human.steps, "attach_ont_adapters" in sirv.steps), (False, True))
for name, graph in (("SIRV", sirv), ("B-cell", human)):
    recovery = graph.steps["recover_circles"]
    allocation = graph.steps["allocate_rca"]
    pool = graph.steps["pool_rca"]
    c(f"{name} RCA uses recovered circles and pools products before size selection",
      (allocation.inputs[0].material, graph.steps["select_before_debranch"].inputs[0].material),
      (recovery.outputs[0], pool.outputs[0]))
    c(f"{name} circle recovery supplies the aqueous aliquots for nucleotide-fed RCA",
      (recovery.inputs[-1].material, graph.steps["rolling_circle"].inputs[-1].material),
      ("circle_elution_water", "rca_nucleotides"))
c("Both lambda primer ends match the published splint reference",
  (len(R.LAMBDA_SPLINT), R.LAMBDA_SPLINT.startswith(R.LAMBDA_R_BINDING),
   R.LAMBDA_SPLINT.endswith(R.revcomp(R.LAMBDA_F_BINDING))), (284, True, True))
c("Both 23-base splint overlaps match the reamplified cDNA ends",
  (R.HUMAN_SPLINT.get("ISPCR overlap").top, R.HUMAN_SPLINT.get("Nextera overlap").top),
  (R.HUMAN_CDNA.get("ISPCR end").top, R.HUMAN_CDNA.get("Nextera A end").top[-23:]))
c("Both B-cell indexes are downstream of the insert in the ISPCR-first view",
  [part.name for part in R.HUMAN_CDNA.segments[3:] if part.feature],
  ["7-nt TSO index", "8-nt Nextera A index"])
repeat = R.complement_segments(human.materials["circle"].state.linear.segments, suffix="")
observed = human.materials["rca_sample"].state.strands["primary RCA product"].segs
c("Phi29 repeats the complementary circle strand", [part.top for part in observed],
  [part.top for part in repeat] * 3)
readout = human.sequencing["human_loaded_library"].library
c("Readout view edges are known splint intervals; the physical ends sit in separate placeholder rows",
  (readout.segments[0].is_role_token(), readout.segments[-1].is_role_token(),
   readout.get("copy 1: Lambda last primer interval").top,
   readout.get("copy 2: Lambda first primer interval").top),
  (False, False, R.revcomp(R.LAMBDA_F_BINDING), R.LAMBDA_R_BINDING))
continuations = human.materials["sequencing_library"].state.strands
c("The 5′ continuation carries the inferred FRA tag before the variable cut distance; the 3′ stays a placeholder",
  ([seg.top for seg in continuations["5′ continuation"].segs[:2]], continuations["5′ continuation"].segs[-1].placeholder,
   continuations["3′ continuation"].segs[0].placeholder),
  ([R.ont.RB_LEADER, R.ont.MUA_END], True, True))
archive = Source(sources_root() / H.parent.name / "ncbi_SRX3871254_experiment.xml",
                 "Exact NCBI SRA SRX3871254 endogenous B-cell experiment package")
if have(c, archive):
    package = ElementTree.parse(archive.path)
    run = package.find(f".//RUN[@accession='{R.B_CELL_ARCHIVE_RUN}']")
    files = [item.get("filename") for item in run.findall("./SRAFiles/SRAFile")
             if item.get("supertype") == "Original"]
    c("The matched archive lists four submitted FASTQs and its own stored-record count",
      (files, int(run.get("total_spots"))),
      ([f"1D_combined_Run{number}.fastq" for number in range(1, 5)], R.B_CELL_ARCHIVE_SPOTS))
page = render()
c("RAP attachment, inferred loading medium and acquisition share the same molecular state",
  [human.materials[name].state.strands["molecule"].segs
   for name in ("human_loading_mix", "human_loaded_library")],
  [human.materials["sequencing_library"].state.strands["molecule"].segs] * 2)
c("The open connected route carries sequence into the reported R9.5 loading step",
  (0 < page.find("suspend the RAP-tagged library for loading")
     < page.find("Supply the tagged B-cell library to the reported R9.5 runs"),
   split_graph_flows(page), placeholder_outputs(page)), (True, [], []))
c("The declared sequencing readout follows both molecular workflows",
  early_output_views(page), ())
c.report(exit_on_fail=True)
