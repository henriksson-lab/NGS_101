#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
SHARED = HERE.parents[1] / "strt-seq__10.1101+gr.110882.110" / "tools"
sys.path.insert(0, str(SHARED))
from selftest_common import run
from checks import Check
from chem import protocol_graph
import strt

if __name__ == "__main__":
    graph = protocol_graph()
    check = Check()
    check("STRT-seq-2i source-owned graph is publishable", graph.publishable, True)
    check("STRT-seq-2i names its own defining source",
          graph.authority, "https://doi.org/10.1038/s41598-017-16546-4")
    check("Unresolved P2/barcode junction stays inferred",
          graph.materials["library"].inferred, True)
    check("First P1 copy uses the heat-eluted strand carried on AMPure beads",
          graph.steps["copy_p1"].inputs[0].material, "bead_bound_template")
    second = graph.steps["second_pcr"].geometry
    check("P2 remains regional at the partial P7 and barcode junction", second.availability, "regional")
    check("Only the printed 21-base P7 stub comes into the second PCR",
          len(second.template.segments[-1]), 21)
    check.report()
    run(strt.TWO_I)

