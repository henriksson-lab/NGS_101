"""Source/model boundary checks for scNOMe-seq and scCOOL-seq."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from checks import Check
import nomecool as N


def run(protocol: str) -> None:
    check = Check(); check.section("published oligo assembled from canonical components")
    if protocol == N.SCNOME:
        check("forward_p5", N.FORWARD_P5, N.SOURCE_FORWARD_P5)
        graph = N.protocol_graph(protocol)
        marked = graph.materials["lysed_nucleus"].state.strands["top"].segs
        converted = graph.materials["converted_recovered"].state.strands["converted"].segs
        check("the representative protected GpC survives while the unprotected CpG converts",
              ([marked[i].top for i in (1, 3)], [converted[i].top for i in (1, 3)]),
              (["GC", "CG"], ["GC", "UG"]))
        plan = graph.sequencing["sequencing_pool"]
        check("GM_3 archive has two biological mates while index acquisition stays open",
              (plan.deposited_reads[0].reads, plan.unassigned_roles),
              ((("Read 1", 100), ("Read 2", 100)), ("Index 1 (i7)",)))
    elif protocol == N.SCCOOL:
        check("random primer 1", "".join(x.top for x in N.primer1_segments()), N.SOURCE_COOL_P1)
    else: raise ValueError(protocol)
    check.report()

