#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import cage as C
from checks import Check
c=Check(); c.section("source transcription")
c("RT-N15-EcoP", C.RT_ECOP, "AAGGTCTATCAGCAGNNNNNNNNNNNNNNN")
c("PCR forward", C.FWD, "AATGATACGGCGACCACCGACAGGTTCAGAGTTC")
c("PCR reverse", C.REV, "CAAGCAGAAGACGGCATACGA")
c("custom sequencing primer", C.SEQUENCING, "CGGCGACCACCGACAGGTTCAGAGTTCTACAG")
c("5-prime SOL N6 AGA", C.FIVE_UPPER_N6,
  "CCACCGACAGGTTCAGAGTTCTACAGAGACAGCAGNNNNNN")
c("5-prime SOL GN5 AGA", C.FIVE_UPPER_GN5,
  "CCACCGACAGGTTCAGAGTTCTACAGAGACAGCAGGNNNNN")
c("5-prime SOL lower AGA", C.FIVE_LOWER,
  "CTGCTGTCTCTGTAGAACTCTGAACCTGTCGGTGG")
c("3-prime upper linker", C.THREE_UPPER, "NNTCGTATGCCGTCTTCTGCTTG")
c("3-prime lower linker", C.THREE_LOWER, "CAAGCAGAAGACGGCATACGA")
c.section("model construction")
graph = C.protocol_graph()
for group in range(1, 3):
    tubes = range(3 * (group - 1) + 1, 3 * group + 1)
    pool = graph.steps[f"pool_bulk_pcr_{group}"]
    c(f"CAGE bulk pool {group} consumes its own three amplified tubes",
      tuple(port.material for port in pool.inputs),
      tuple(f"bulk_{i}_pcr_product" for i in tubes))
    c(f"CAGE bulk pool {group} traces back to separate same-stock aliquots",
      tuple(graph.steps[f"bulk_{i}_pcr"].inputs[0].material for i in tubes),
      tuple(f"bulk_template_{i}" for i in tubes))
selected_copies = tuple(
    tuple(graph.materials[key].state.strands["cDNA"].segs)
    for key in ("hybrid", "oxidized_kept", "biotinylated", "trimmed_hybrids_kept", "captured")
)
c("The selected first strand survives cap processing and release",
  selected_copies, (tuple(graph.materials["ss_cdna"].state),) * len(selected_copies))
c("Short RNA products enter physical cleanup after RNase I",
  graph.steps["recover_trimmed"].inputs[1].material, "ss_rna_fragments")
c.report(exit_on_fail=True)
