#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import chem
from checks import Check, Source, have
from storage import sources_root
from chemdraw import revcomp
from seqprimers import locate

graph = chem.protocol_graph()
check = Check()
manual = Source(
    sources_root() / HERE.parent.name / "manuale7300_e7330_e7560_e7580.pdf.txt",
    "NEBNext Small RNA v9.0 reference order table",
)
if have(check, manual):
    text = manual.path.read_text().split("NEBNext Adaptors and Primers for Illumina (#E7330)", 1)[1]
    text = text.split("Kit Components", 1)[0]
    check("Complete NEB 3′ adapter body matches original including both end modifications",
          f"rApp{chem.ADAPTER_3.top}-NH2" in text, True)
    check("Complete NEB RT primer matches original",
          f"5´-{chem.RT_PRIMER.top}-3´" in text, True)
    check("Complete NEB 5′ RNA adapter matches named kit table",
          "".join("r" + base for base in chem.ADAPTER_5.top) in text, True)
    check("Complete SR PCR primer including phosphorothioate matches named kit table",
          chem.SR_PRIMER.top()[:-1] + "*" + chem.SR_PRIMER.top()[-1] in text, True)
    index_one = chem.INDEX_PRIMER.top().replace("NNNNNN", "CGTGAT")
    check("The example kit index primer matches the fixed family flanks",
          index_one[:-1] + "*" + index_one[-1] in text, True)

plan = graph.sequencing["loaded_library"]
check("Production PCR and pool retain both outer arms",
      (plan.library.top().startswith(chem.SR_PRIMER.segments[0].top),
       plan.library.top().endswith(revcomp(chem.INDEX_PRIMER.segments[0].top)),
       graph.materials["library"].state is graph.materials["loaded_library"].state),
      (True, True, True))
hit = locate(plan.library, plan.primers[0])
check("Full Read 1 footprint starts at the N+1 insert boundary", (hit.free5, hit.reads_from),
      (0, chem.CDNA.name))
check("The modelled i7 interval does not change the reported single-end acquisition",
      (len(chem.SAMPLE_INDEX), plan.acquired_roles, plan.read_lengths),
      (6, ("Read 1",), {"Read 1": 50}))
check.report()
