#!/usr/bin/env python3
import runpy
from pathlib import Path
HERE=Path(__file__).resolve().parent
runpy.run_path(str(HERE.parents[1]/"dscatac-seq__10.1038+s41587-019-0147-6"/"tools"/"selftest.py"),run_name="__main__")


from checks import Check, Source, have
from dscatac import CANDIDATE_READ1, final_library, sp
from dsciatac_graph import ME_COMPLEMENT_WRITTEN, protocol_graph
from storage import sources_root

check = Check()
table = Source(sources_root() / HERE.parent.name / "s41587-019-0147-6_41587_2019_147_MOESM8_ESM.xlsx.txt",
               "Published Supplementary Table 6, dsciATAC-seq worksheet")
if have(check, table, label="complete modified ME-complement ordering"):
    check("source prints the full ME-complement ordering with terminal ddC",
          ME_COMPLEMENT_WRITTEN in table.path.read_text(), True)

graph = protocol_graph()
tagged = graph.materials["tagmented_cells"].state
check("The displayed Tn5 index survives the pooling, wash and bead-release handoffs",
      (
          graph.materials["unwashed_cell_pool"].state is tagged,
          graph.materials["pooled_cells"].state is tagged,
          graph.materials["released_droplets"].state.strands["co-present DNA"].segs,
      ), (True, True, list(tagged.segments)))
annealed = graph.materials["annealed_adaptors"].state
for name in ("indexed Read 1", "Read 2"):
    complement = annealed.strands[name + " complement"]
    check(name + " complement has a physical terminal ddC",
          (complement.segs[-1].top, complement.mod3), ("C", "ddC"))
    check(name + " complement covers the distal 15-base ME",
          annealed.strands[name].span("paired distal ME"),
          (complement.span("terminal ddC")[0], complement.span("complementary 14-base DNA tract")[1]))

final = final_library("dsciATAC-seq")
contact = sp.locate(final, CANDIDATE_READ1)
check("Candidate read contact begins calling at BC1 in the indexed library",
      (contact.covers, contact.reads_from), (("Candidate pre-BC1 handle",), "BC1"))
expected = [part.top.upper() for part in final if not part.is_role_token()]
for material in ("droplet_amplicons", "cleaned_amplicons", "amplified_library", "loaded_library"):
    strand = graph.materials[material].state.strands["top"]
    check(f"{material} carries both barcode levels and the candidate N7 arm", [
        part.top.upper() for part in strand.segs if not part.is_role_token()
    ], expected)
    reamplified = material in ("amplified_library", "loaded_library")
    check(f"{material} " + ("starts at the inferred candidate P5 terminus after the second PCR"
                           if reamplified else "keeps the bead-side end open"),
          strand.segs[0].is_role_token(), not reamplified)
check.report()
