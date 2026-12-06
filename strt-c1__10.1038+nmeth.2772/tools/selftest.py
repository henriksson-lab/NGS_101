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
    check("STRT-C1 source-owned graph is publishable", graph.publishable, True)
    check("STRT-C1 names its own defining source",
          graph.authority, "https://doi.org/10.1038/nmeth.2772")
    check("STRT-C1 preamplification sites use the reciprocal copy",
          graph.steps["preamp"].geometry.template is
          graph.materials["preamp_cycling_template"].chemical_state, True)
    check("C1 recovery and acquisition preserve the published operation order",
          [step.id for step in graph.steps.values()][-9:],
          ["pooled_capture_step", "remove_internal", "wash_before_pvui", "digest_three_prime",
           "wash_digest", "release_strand", "clear_alkaline_eluate", "neutralize_eluate", "present_187ss_library"])
    check("Neutralized sample carries one modeled DNA strand",
          len(graph.materials["library"].state.strands), 1)
    check.report()
    run(strt.C1)

