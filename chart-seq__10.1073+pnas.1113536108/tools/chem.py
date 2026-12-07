"""Private CHART roX2 capture and RNase H release model."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SourceItem, StepKind, Terminal)

SOURCE = "Simon et al. 2011, doi:10.1073/pnas.1113536108, Results and Materials and Methods"


def protocol_graph():
    graph = ProtocolGraph("CHART-seq roX2 capture and RNase H elution",
                          authority=SOURCE)
    extract = graph.input("extract", "Reversibly crosslinked Drosophila chromatin extract",
                          MaterialKind.MOLECULAR, primary=True)
    replicate = "GEO GSM833475, roX2 CHART RNase-eluted replicate 1, Treatment protocol"
    preclear_resin = graph.input("preclear_resin", "UltraLink streptavidin resin for preclearing",
                                MaterialKind.SELECTION, source=replicate)
    cleared = graph.product("precleared_extract", "Precleared chromatin extract for hybridization",
                            MaterialKind.MOLECULAR)
    preclear_rejects = graph.product("preclear_rejects", "Separated preclear resin and associated material",
                                     MaterialKind.WASTE)
    graph.react("preclear_extract", "Preclear the extract before adding the capture oligos",
                StepKind.CLEANUP, ((extract, InputRole.TEMPLATE), (preclear_resin, InputRole.SELECTION)),
                (cleared, preclear_rejects), source=replicate)
    graph.discard(preclear_rejects, "Preclear resin lies outside the retained extract.")
    probes = graph.input("probes", "Biotinylated DNA C-oligos R2.1b–R2.3b targeting roX2",
                         MaterialKind.OLIGO, source=replicate)
    hybrid = graph.product("hybrid", "roX2–capture DNA hybrids in chromatin extract",
                           MaterialKind.MOLECULAR)
    graph.react("hybridize", "Hybridize the C-oligos to roX2 without the heated step",
                StepKind.HYBRIDIZATION,
                ((cleared, InputRole.TEMPLATE), (probes, InputRole.STRUCTURAL)),
                (hybrid,), source=replicate)
    graph.declare_reviewed_scope((preclear_resin.id, "preclear_extract", probes.id, "hybridize"),
                                  replicate)

    beads = graph.input("streptavidin", "Streptavidin capture resin", MaterialKind.SELECTION)
    captured = graph.product("captured", "Bead-associated C-oligo hybrids and chromatin",
                             MaterialKind.MOLECULAR)
    unbound = graph.product("wash_fraction", "Separated unbound material and washes",
                            MaterialKind.WASTE)
    graph.react("capture", "Capture biotinylated C-oligos and wash the bound preparation",
                StepKind.AFFINITY_CAPTURE,
                ((hybrid, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, unbound))
    graph.discard(unbound, "Only the retained bead fraction proceeds to enzymatic elution.")

    rinse = graph.input("rnase_h_final_rinse", "RNase H rinse buffer", MaterialKind.CONDITION)
    rinsed = graph.product("rinsed_resin", "Capture resin after the final RNase H buffer rinse",
                           MaterialKind.MOLECULAR)
    rinse_remainder = graph.product("rinse_remainder", "Physically separated final rinse",
                                    MaterialKind.WASTE)
    graph.react("final_rinse", "Rinse the retained resin in RNase H buffer before adding enzyme",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (rinse, InputRole.CONDITION)),
                (rinsed, rinse_remainder), source=SOURCE)
    graph.discard(rinse_remainder, "The final rinse is separated before resuspension for RNase H.")
    reaction_buffer = graph.input("rnase_h_resuspension", "RNase H rinse buffer for resuspension",
                                  MaterialKind.CONDITION)
    enzyme = graph.input("rnase_h", "RNase H added after resuspension", MaterialKind.CATALYST)
    digested = graph.product("digested", "Resin and soluble mixture after RNA cleavage",
                             MaterialKind.MOLECULAR)
    graph.react("digest_hybrid_rna", "Cleave hybridized RNA in the resuspended bead preparation",
                StepKind.DIGESTION,
                ((rinsed, InputRole.TEMPLATE), (reaction_buffer, InputRole.CONDITION),
                 (enzyme, InputRole.CATALYST)), (digested,), source=SOURCE)

    eluate = graph.product("eluate", "Recovered CHART eluate containing associated chromatin DNA",
                           MaterialKind.MOLECULAR)
    resin = graph.product("remaining_resin", "Resin with retained C-oligos and other bound material",
                          MaterialKind.WASTE)
    separation = graph.input("separate_resin", "Resin and eluate separation", MaterialKind.CONDITION)
    graph.react("recover_eluate", "Separate the RNase H eluate from the resin",
                StepKind.EXTRACTION,
                ((digested, InputRole.TEMPLATE), (separation, InputRole.CONDITION)), (eluate, resin),
                changes_molecule=False)
    graph.discard(resin, "The resin is separated from the sequenced preparation.")
    reference = "Simon et al. 2013, Current Protocols, Basic Protocol 4, steps 1–3a"
    xlr = graph.input("reference_xlr", "Reference nucleic acid cross-link reversal buffer with proteinase K",
                      MaterialKind.CONDITION, source=reference, inferred=True)
    released = graph.product("reference_decrosslinked", "Nucleic acids after reference cross-link reversal",
                             MaterialKind.MOLECULAR, inferred=True)
    graph.react("reference_reverse_crosslinks", "INFERRED — heat the eluate in nucleic acid reversal buffer",
                StepKind.THERMAL_TREATMENT,
                ((eluate, InputRole.TEMPLATE), (xlr, InputRole.CONDITION)), (released,), source=reference)
    extraction = graph.input("reference_extraction", "Reference phenol–chloroform–isoamyl alcohol partition",
                             MaterialKind.CONDITION, source=reference, inferred=True)
    recovered = graph.product("reference_aqueous", "Reference aqueous phase containing CHART nucleic acids",
                              MaterialKind.MOLECULAR, inferred=True)
    organic = graph.product("reference_organic", "Organic phase and interphase", MaterialKind.WASTE)
    graph.react("reference_partition", "INFERRED — retain the aqueous nucleic acid phase",
                StepKind.EXTRACTION,
                ((released, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                (recovered, organic), changes_molecule=False, source=reference)
    graph.discard(organic, "The later procedural reference carries forward the aqueous phase.")
    graph.declare_reviewed_scope(("reference_xlr", "reference_reverse_crosslinks", "reference_extraction",
                                  "reference_partition"), reference)
    graph.mark_terminal(Terminal(
        recovered.id, Disposition.UNRESOLVED,
        "The later methods paper provides a conditional workup. The original 2011 roX2 "
        "DNA purification and library geometry remain open pending its Supporting Information."))
    graph.add_source_item(SourceItem(
        "supplement", "Original Supporting Information",
        "PNAS DCSupplemental for doi:10.1073/pnas.1113536108. The Results identify "
        "two RNase H-eluted roX2 replicates for genome-wide sequencing. GEO GSM833475 reports "
        "a modified Illumina PE ChIP-seq preparation and a Genome Analyzer IIx for replicate 1. Their exact DNA "
        "workup, adapter orders and occupied contacts remain unresolved."))
    return graph


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The final rinse acts on the bead-retained preparation",
          graph.steps["final_rinse"].inputs[0].material, "captured")
    check("RNase H acts after the dedicated buffer rinse",
          graph.steps["digest_hybrid_rna"].inputs[0].material, "rinsed_resin")
    check("Enzymatic elution and physical separation remain distinct",
          graph.steps["recover_eluate"].inputs[0].material, "digested")
    check("Source-limited eluate leaves downstream library open",
          graph.terminals["reference_aqueous"].disposition, Disposition.UNRESOLVED)
    check.report()


if __name__ == "__main__":
    selftest()
