#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import dnbseq
from checks import Check, run_common
from chemdraw import complement_segments, revcomp
from presentation_audit import sequencing_end_problems
from build_page import render

c = Check()
run_common(c)
model = dnbseq
graph = model.protocol_graph()
c("MGI barcode order follows the phosphorylated reference orientation",
  [(part.feature.part, part.length_bp) for part in model.LINEAR if part.feature],
  [("Barcode 2", 10), ("Barcode 1", 10)])
c("The software file combines Barcode 1 then 2, separately from the physical representation",
  (model.UDB57_COMBINED_CSV,
   all(part.placeholder for part in model.LINEAR if part.feature)),
  ("GACAATGCTCATACTCACGC", True))
c("The only role token remaining is the insert of unassigned length",
  [part.name for part in model.LINEAR if part.is_role_token()], ["DNA insert"])
c("The product uses both printed ends of the phosphorylated figure strand",
  (model.LINEAR.segments[0].top, model.LINEAR.segments[-1].top),
  ("CTCTCAGTACGTCAGCAGTT", "CTGATAAGGTCGCCATGC"))
c("The complementary barcode-flanking regions retain the PCR product orientation",
  (model.LINEAR.segments[2].top, model.LINEAR.segments[-3].top),
  (revcomp(model.REVERSE_FILTER), model.FORWARD_FILTER))
c("The same nanoball repeat proceeds from RCA to the patterned array",
  graph.materials["dna_nanoball"].state, graph.materials["formed_nanoball"].state)
c("The G400RS example primes the recovered circle before rolling-circle copying",
  (graph.steps["prime_circle"].inputs[0].material, graph.steps["rolling_circle"].inputs[0].material,
   graph.materials["primed_circle"].state is graph.materials["retained_circle"].state),
  ("retained_circle", "primed_circle", True))
c("The same DNB repeat passes through stop buffer and loading mixture",
  graph.steps["load_nanoball"].inputs[0].material, "dnb_loading_mix")
c("The prepared PE100 cartridge and loaded array meet at acquisition",
  (tuple(item.material for item in graph.steps["prepare_pe100_cartridge"].inputs),
   tuple(item.material for item in graph.steps["start_pe100_acquisition"].inputs),
   graph.materials["dna_nanoball"].state is graph.materials["array_loaded_nanoball"].state),
  (("pe100_cartridge", "ad153_barcode_primer_3", "pe100_mda_reagent"),
   ("array_loaded_nanoball", "pe100_dual_barcode_cartridge"), True))
c("The Qubit aliquot and retained loading stock come from the stopped DNB mixture",
  (graph.steps["allocate_dnb_qc"].inputs[0].material,
   graph.steps["measure_dnb_concentration"].inputs[0].material,
   tuple(item.material for item in graph.steps["qualify_dnb_stock"].inputs),
   graph.steps["prepare_nanoball_loading"].inputs[0].material,
   graph.materials["qualified_dnb_stock"].state),
  ("stopped_nanoball", "dnb_test_sample",
   ("retained_dnb_stock", "dnb_concentration", "dnb_load_buffer_i"),
   "qualified_dnb_stock", model.RCA_VIEW))
c("The representative dual-barcode PE100 recipe retains both barcode reads",
  (graph.sequencing["dna_nanoball"].acquisition, graph.sequencing["dna_nanoball"].acquired_roles),
  ("declared", ("Read 1", "Read 2", "Barcode 1", "Barcode 2")))
c("Representative DNB repeat preserves the regional complementary order",
  list(model.RCA_REPEAT), complement_segments(model.CIRCLE.linear.segments, suffix=""))
c("Regional repeat does not appoint an RCA primer sequence",
  (graph.materials["dnb_primer"].state, graph.materials["dna_nanoball"].chemical_state),
  (None, None))
c("The full original primer footprints land adjacent to the insert",
  [(scene.strands["template"].segs[1].top, scene.strands["primer"].segs[0].top)
   for scene in model.candidate_insert_contacts()],
  [(revcomp(seq), seq) for seq in model.INSERT_PRIMERS.values()])
c("The older barcode primer fits reach the adjacent correctly numbered windows",
  [(scene.strands["template"].segs[0].name, scene.strands["template"].segs[1].top,
    scene.strands["primer"].segs[0].top)
   for scene in model.candidate_barcode_contacts()],
  [(barcode, revcomp(sequence), sequence)
   for barcode, sequence in zip(("Barcode 1", "Barcode 2"), model.REFERENCE_BARCODE_PRIMERS.values(), strict=True)])
c("The candidate oligos do not assign a physical read span",
  [scene.strands["template"].repeat_reads for scene in model.candidate_insert_contacts()],
  [[], []])
c("The readout reports the unresolved bounds on the repeat",
  sequencing_end_problems(render()),
  ["Complementary UDB repeat with unresolved sequencing boundaries: "
   "the repeat template needs source-supported read boundaries within the repeat"])
c.report()
