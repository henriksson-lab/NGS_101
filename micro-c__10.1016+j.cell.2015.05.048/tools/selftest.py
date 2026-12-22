#!/usr/bin/env python3
"""Source-boundary checks for the original Micro-C workflow."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))
import micro_c as M
from checks import Check, Source, have, run_common
from storage import sources_root

check=Check(); check.section("Hsieh et al. Micro-C protocol choices")
check("both labelled fill-in bases",M.REPAIR.substituted_bases,frozenset(("A","C")))
check("250–350-bp gel selection",M.SIZE_SELECTION_BP,(250,350))
check("12–15 library PCR cycles",M.PCR_CYCLES,(12,15))
check("heterogeneous fill strand is derived",M.REPAIR.fill_5p,"GCTA")
graph = M.protocol_graph()
check("end-processing reaction carries the PNK and ATP described in §3B",
      {port.material for port in graph.steps["resect_ends"].inputs},
      {"dephosphorylated", "t4_polymerase", "resection_pnk", "resection_atp"})
check("local 5′ end stays phosphorylated through blunt fill-in",
      tuple(graph.materials[key].state.strands["top"].mod5
            for key in ("resected_ends", "labelled_blunt_ends")), ("p", "p"))
root = sources_root() / HERE.parent.name
supplement = Source(root / "j.cell.2015.05.048_1-s2.0-S0092867415006388-mmc1.pdf.txt",
                    "Original Cell Micro-C Supplemental Information")
if have(check, supplement):
    source = " ".join(supplement.path.read_text().split())
    check("published three-base inline adapter", "3bp In-Line barcoded adapter" in source)
    check("published PE-50 recipe", "Deep Sequencing by Illumina PE-50" in source)
    check("published PNK and PE1.0/PE2.0 stocks",
          all(label in source for label in ("T4 PNK", "PE1.0 primer", "PE2.0 primer")))
vendor = Source(root / "illumina_1000000002694_22_ilmn-adapter-sequences.pdf.txt",
                "Original Illumina Adapter Sequences v22 p. 100")
if have(check, vendor):
    source = " ".join(vendor.path.read_text().split())
    check("named PE1.0 vendor order", f"PE PCR Primer 1.0 5′ {M.PE1_SEQUENCE}" in source)
    check("named PE2.0 vendor order", f"PE PCR Primer 2.0 5′ {M.PE2_SEQUENCE}" in source)
    check("PE Adapters vendor orders used for the inferred barcoded adapter",
          f"PE Adapters 5′ P-{M.PE_ADAPTER_B} 5′ {M.PE_ADAPTER_A}" in source)
run_common(check); check.report()
