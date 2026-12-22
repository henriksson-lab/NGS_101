#!/usr/bin/env python3
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from checks import Check
from seqprimers import locate

check = Check()
chem.workflow()
graph = chem.protocol_graph()
gapped = graph.materials["tagmented"].state
filled = graph.materials["library_extended"].state
adapter = gapped.strands["ME partner"]
recessed = gapped.strands["bead strand"]
check("Tn5 leaves the source-supported nine-base gap", adapter.col - recessed.end(), 9)
check("Gap fill preserves the complete transferred-strand sequence",
      "".join(seg.top for seg in gapped.strands["tagged strand"].segs),
      "".join(seg.top for seg in filled.strands["bottom"].segs))
check("Ad2 binds over the Nextera B arm and six mosaic-end bases",
      chem.AD2_BINDING, chem.nx.S7 + chem.nx.ME[:6])
plan = graph.sequencing["library"]
check("Cleanup retains the indexed PCR product used for sequencing",
      graph.materials["indexed_pcr"].chemical_state is plan.library, True)
check("Both reported mates and the compatible index contact land on the library",
      [primer.role for primer in plan.primers if locate(plan.library, primer)],
      ["Read 1", "Read 2", "Index 1 (i7)"])
check("The reported acquisition leaves index cycling open", plan.unassigned_roles, ("Index 1 (i7)",))
check.report()
