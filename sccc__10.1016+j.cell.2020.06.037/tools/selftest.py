#!/usr/bin/env python3
"""Construct the protocol-owned declaration and its graph invariants."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from checks import Check, Source, have
from storage import data_root
from chemdraw import revcomp
from seqprimers import locate

c = Check()
graph = chem.protocol_graph()
chem.workflow()
plan = graph.sequencing["junction_library"]
library = plan.library
contacts = {primer.role: locate(library, primer) for primer in plan.primers}
c("Read 2's complete candidate footprint matches across the ligated enrichment arms",
  revcomp(chem.CUSTOM_READ2), revcomp(chem.ENRICH_REVERSE) + chem.ENRICH_FORWARD[:18])
c("the Read 2 primer reads the source GGTTAA motif from the selected template",
  contacts["Read 2"].reads.startswith("GGTTAA"), True)
c("Read 1 enters the cell barcode immediately after the forward arm",
  contacts["Read 1"].end, library.offset(chem.CELL.name))
c("Index 1 enters the index carried by the Table S4 adapter",
  contacts["Index 1 (i7)"].end, library.offset(chem.SAMPLE.name))
c("both terminal sequences derive from the custom oligo orders",
  (library.top().startswith(chem.SCCC_P5), library.top().endswith(chem.SCCC_P7_SUFFIX)),
  (True, True))
c("final PCR and cleanup carry the same insertion-junction endpoint",
  (graph.materials["junction_amplicon_final"].state, graph.materials["junction_library"].state),
  (library, library))
c("the acquired BP14 role is preserved without a speculative footprint",
  tuple(read.read for read in plan.unplaced_reads), ("Index 2 (i5)",))
v2 = Source(data_root() / "sources" / HERE.parent.name / "scg_CG000108_AssayConfiguration_SC3v2.pdf.txt",
            "10x CG000108 Rev A v2 assay configuration; reacquire via tools/get_sources.py")
if have(c, v2, label="10x v2 expression oligos"):
    text = v2.path.read_text()
    c("Adaptor 220026 strands transcribed from CG000108",
      ("5’-" + chem.V2_ADAPTOR_LONG + "-3’" in text, "3’-" + chem.V2_ADAPTOR_SHORT[::-1] + "-5’" in text), (True, True))
    c("SI-PCR Primer 220111 transcribed from CG000108",
      "5’-AATGATACGGCGACCACCGA-GATCTACACTCTTTCCCTACACGACGCTC-3’" in text
      and chem.V2_SI_PCR_PRIMER == "AATGATACGGCGACCACCGA" + "GATCTACACTCTTTCCCTACACGACGCTC", True)
    c("i7 sample-index primer family transcribed from CG000108",
      "5’-" + chem.V2_I7_PREFIX + "-NNNNNNNN-" + chem.V2_I7_ARM + "-3’" in text, True)
c.report()
