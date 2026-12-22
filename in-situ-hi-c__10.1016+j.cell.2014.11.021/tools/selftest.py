#!/usr/bin/env python3
"""Source-boundary checks for the Rao et al. in situ Hi-C model."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))
import insitu_hic as H
from checks import Check, run_common
check = Check()
check.section("Rao et al. protocol choices")
check("restriction enzyme", H.DEMO.enzyme.name, "MboI")
check("biotinylated fill-in nucleotide", H.FILLED.biotin_base, "A")
check("sheared library range", H.SHEAR_RANGE_BP, (300, 500))
graph = H.protocol_graph()
check("The first AMPure cut uses the transferred Covaris DNA and the gel checks a separate aliquot",
      (graph.steps["transfer_sheared_dna"].inputs[-1].material,
       graph.steps["allocate_shear_check"].inputs[0].material,
       graph.steps["size_select_upper"].inputs[0].material,
       graph.steps["check_shearing"].inputs[0].material),
      ("covaris_vial_rinse", "transferred_sheared_dna", "size_selection_input", "shear_qc_aliquot"))
geometry = graph.steps["adapter_ligation"].geometry
insert, adapter = geometry.scenes
end = adapter.ligation_ends[0]
tail = adapter.strands[end.strand].segs[-1]
check("Indexed donor end is an inferred 3′ dT",
      (end.polarity, tail.top, tail.inferred), ("3-prime", "T", True))
check("Both genomic substrate ends carry the source 3′ dA orientation",
      [(end.owner, end.polarity) for end in insert.ligation_ends],
      [("substrate", "3-prime"), ("substrate", "3-prime")])
check("Native PCR starts with the bead-bound ligated library",
      graph.steps["library_pcr"].inputs[0].material, "washed_ligated")
check("The T1 beads are removed downstream of library PCR",
      (graph.steps["adjust_pcr_volume"].inputs[0].material,
       graph.steps["recover_pcr_supernatant"].inputs[0].material,
       graph.steps["recover_pcr_supernatant"].outputs),
      ("amplified", "pcr_adjusted_volume", ("pcr_supernatant", "spent_t1")))
reads = graph.sequencing["submitted_library"]
index = next(part for part in reads.library if part.feature is not None)
check("The HIC003 sample index stays an unassigned placeholder on the inferred TruSeq arm",
      (index.placeholder, index.inferred, index.feature.encoding), (True, True, "unknown"))
check("Index acquisition is not claimed as a deposited read",
      (reads.acquired_roles, reads.unassigned_roles), (("Read 1", "Read 2"), ("Index 1 (i7)",)))
check("The sequencing readout uses the submitted library",
      reads.library is graph.materials["submitted_library"].state, True)
check("Library reaches the flow cell in the Tris eluate from the second AMPure selection",
      (graph.steps["elute_library"].inputs[0].material, graph.steps["elute_library"].outputs,
       graph.steps["submit_library"].inputs[0].material),
      ("second_pcr_bead_fraction", ("library", "spent_ampure_beads"), "library"))
check("The selected readout keeps the same contact molecule at the HiSeq 2000 flow cell",
      (graph.materials["illumina_platform"].label,
       graph.materials["library"].state is graph.materials["submitted_library"].state),
      ("HiSeq 2000 flow cell for cluster generation", True))
check("HIC003 deposited lengths are separate from instrument cycles",
      (tuple((layout.accession, layout.reads) for layout in reads.deposited_reads), reads.read_lengths),
      ((("SRR1658572", (("Read 1", 101), ("Read 2", 101))),), {}))
run_common(check)
check.report()
