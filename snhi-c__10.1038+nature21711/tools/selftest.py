#!/usr/bin/env python3
from pathlib import Path
import sys
from xml.etree import ElementTree

HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import snhic as M
from build_page import render
from checks import Check, Source, have, run_common
from storage import sources_root

c = Check()
c.section("Flyamer protocol choices")
c("enzyme", M.WORKFLOW.enzyme.name, "DpnII")
c("no biotin", M.WORKFLOW.marking, "none")
c("amplification", M.WORKFLOW.amplification, "MDA")
graph = M.protocol_graph()
c("The permeabilization step receives the fixed pronucleus after the complete M2 wash",
  (graph.steps["stop_fixation"].inputs[-1].material, graph.steps["permeabilize"].inputs[0].material),
  ("m2_fixation_wash", "washed_fixed_nucleus"))
c("The digest receives the nucleus after the separate DpnII-buffer wash",
  graph.steps["digest"].inputs[0].material, "dpnii_ready_nucleus")
c("The VBCF library carries the actual chosen fragment interval into sequencing",
  tuple(graph.sequencing["sequenced_lane_library"].library)[2:-4],
  tuple(graph.materials["vbcf_submission"].state.strands["top"].segs))
archive = Source(sources_root() / HERE.parent.name / "sra-SRR3344116-full.xml",
                 "SRA original SRR3344116 experiment and run record")
if have(c, archive):
    root = ElementTree.parse(archive.path).getroot()
    run = root.find(f".//RUN[@accession='{M.PRONUCLEUS_DEPOSIT.accession}']")
    files = [file.attrib["filename"] for file in run.findall("./SRAFiles/SRAFile")
             if file.get("supertype") == "Original"]
    stem = f"34957_{M.ARCHIVE_SAMPLE_INDEX_LABEL}_C89J6ANXX_7_20160105B_20160105.bam"
    c("the two original mate filenames preserve the same likely sample index label",
      files, [f"{stem}.side1.fastq.gz", f"{stem}.side2.fastq.gz"])
peer = Source(sources_root() / HERE.parent.name / "ncbi-SRR3344117-experiment-package.xml",
              "SRA original SRR3344117 same-lane pronucleus record")
if have(c, peer):
    run = ElementTree.parse(peer.path).find(".//RUN[@accession='SRR3344117']")
    files = sorted(file.attrib["filename"] for file in run.findall("./SRAFiles/SRAFile")
                   if file.get("supertype") == "Original")
    peer_stem = f"34955_{M.LANE_PEER_SAMPLE_INDEX_LABEL}_C89J6ANXX_7_20160105B_20160105.bam"
    c("The other pronucleus has the same lane suffix and a distinct label in its original files",
      files, [f"{peer_stem}.side1.fastq.gz", f"{peer_stem}.side2.fastq.gz"])
plan = graph.sequencing["sequenced_lane_library"]
index = next(part for part in plan.library if part.feature is not None)
c("The sample index stays an unassigned placeholder on the inferred TruSeq arm",
  (index.placeholder, index.inferred, index.feature.encoding), (True, True, "unknown"))
c("Index acquisition is not claimed as a deposited read",
  (plan.acquired_roles, plan.unassigned_roles), (("Read 1", "Read 2"), ("Index 1 (i7)",)))
readout = render().split('id="sequencing-readout"', 1)[1].split('<details>', 1)[0]
c("the open readout states the sample index label from filenames",
  f'<code>{M.ARCHIVE_SAMPLE_INDEX_LABEL}</code>' in readout, True)
run_common(c)
c.report()
