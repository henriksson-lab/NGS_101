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
