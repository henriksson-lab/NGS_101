from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from checks import Check
import chem
c = Check()
c("GEM barcode length", len(next(s for s in chem.FINAL_LIBRARY if s.name.startswith("16-nt"))), 16)
c("random-primer UMI length", len(next(s for s in chem.FINAL_LIBRARY if s.name.startswith("8-nt"))), 8)
graph = chem.protocol_graph()
recovered = graph.materials["recovered"].state.strands["fragment 1"].segs
read1 = chem.FINAL_LIBRARY.get("Read 1 arm")
c("The read-supported arm is carried from the inferred bead primer into each copied fragment",
  [(graph.materials["bead_oligo"].state.strands["bead oligo"].segs[0].top,
    graph.materials["recovered"].state.strands[f"fragment {n}"].segs[0].top,
    graph.materials["recovered"].state.strands[f"fragment {n}"].segs[0].inferred)
   for n in range(1, 4)], [(read1.top, read1.top, True)] * 3)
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
c.report()
