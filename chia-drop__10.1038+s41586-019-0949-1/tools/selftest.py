from pathlib import Path
import sys
from xml.etree import ElementTree
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from checks import Check, Source, have
from storage import sources_root
import chem
c = Check()
c("GEM barcode length", len(next(s for s in chem.FINAL_LIBRARY if s.name.startswith("16-nt"))), 16)
c("random-primer UMI length", len(next(s for s in chem.FINAL_LIBRARY if s.name.startswith("8-nt"))), 8)
graph = chem.protocol_graph()
recovered = graph.materials["recovered"].state.strands["fragment"].segs
read1 = chem.FINAL_LIBRARY.get("Read 1 arm")
c("The read-supported arm is carried from the inferred bead primer into the represented fragment",
  (graph.materials["bead_oligo"].state.strands["bead oligo"].segs[0].top,
   recovered[0].top, recovered[0].inferred),
  (read1.top, read1.top, True))
c("Only one duplex or copy represents each fragment population",
  [list(graph.materials[material].state.strands)
   for material in ("digested", "released", "partitioned", "copied", "recovered")],
  [["fragment", "fragment complement"]] * 3 + [["fragment"]] * 2)
c("The same genomic interval goes from the digested fragment into the barcoded copy",
  [graph.materials[material].state.strands["fragment"].segs[-1]
   for material in ("digested", "released", "partitioned", "copied", "recovered")],
  [recovered[-1]] * 5)
workflow = chem.chia_drop_workflow(graph)
c("Every displayed reaction takes the preceding drawing as its input",
  [reaction.before is previous for reaction, previous in
   zip(workflow.reactions, workflow.states[:-1], strict=True)],
  [True] * len(workflow.reactions))
c("Digest settings accompany the reaction without entering its action label",
  (workflow.reactions[0].action, "37 °C overnight" in workflow.reactions[0].note),
  ("Digest chromatin with HindIII", True))
c("The retained route ends at the size-selected library",
  workflow.current.name, graph.materials["selected"].label)
repaired = next(view.state for view in graph.annotations if view.target == "end_repair")
tailed = graph.materials["tailed"].state
ligated = graph.materials["ligated"].state
c("End repair and A-tailing retain the same recovered barcode, UMI and genomic copy",
  (repaired.strands["top"].segs, tailed.strands["top"].segs[:-1]),
  (recovered, recovered))
c("Selected ligation product retains the barcoded insert and original dA ends",
  (ligated.strands["top"].segs[:-1], ligated.strands["bottom"].segs[-1]),
  (tailed.strands["top"].segs, tailed.strands["bottom"].segs[-1]))
c("The opposite dA remains marked as a 3-prime overhang in the one-junction view",
  [(end.strand, end.polarity) for end in ligated.overhangs],
  [("bottom", "3-prime")])
c("Sequencing retains the size-selected amplified state",
  graph.materials["loaded_library"].state is graph.materials["library_library"].state,
  True)
plan = graph.sequencing["loaded_library"]
c("The compatible daughter retains the locally ligated barcode, UMI and genomic copy",
  [(seg.top, seg.feature) for seg in plan.library.segments[1:6]],
  [(seg.top, seg.feature) for seg in ligated.strands["top"].segs[:-1]])
for layout in plan.deposited_reads:
    src = Source(sources_root() / HERE.parent.name / (layout.accession + ".xml"), layout.source_url)
    if have(c, src, label=layout.accession + " deposited read descriptor"):
        spot = ElementTree.parse(src.path).find("./RUN/SPOT_DESCRIPTOR/SPOT_DECODE_SPEC")
        n1, n2 = (length for _, length in layout.reads)
        c(layout.accession + " reports both deposited application spans",
          (spot.findtext("SPOT_LENGTH"),
           [(read.findtext("READ_TYPE"), read.findtext("BASE_COORD")) for read in spot.findall("READ_SPEC")]),
          (str(n1 + n2), [("Forward", "1"), ("Reverse", str(n1 + 1))]))
c.report()
