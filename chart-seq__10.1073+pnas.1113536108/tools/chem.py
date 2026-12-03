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
    probes = graph.input("probes", "Biotinylated DNA C-oligos targeting accessible roX2 RNA",
                         MaterialKind.OLIGO)
    hybrid = graph.product("hybrid", "roX2–capture DNA hybrids in chromatin extract",
                           MaterialKind.MOLECULAR)
    graph.react("hybridize", "Hybridize the C-oligos to roX2 without the heated step",
                StepKind.HYBRIDIZATION,
                ((extract, InputRole.TEMPLATE), (probes, InputRole.STRUCTURAL)), (hybrid,))

    beads = graph.input("streptavidin", "Streptavidin capture resin", MaterialKind.SELECTION)
    captured = graph.product("captured", "Bead-associated C-oligo hybrids and chromatin",
                             MaterialKind.MOLECULAR)
    unbound = graph.product("wash_fraction", "Separated unbound material and washes",
                            MaterialKind.WASTE)
    graph.react("capture", "Capture biotinylated C-oligos and wash",
                StepKind.AFFINITY_CAPTURE,
                ((hybrid, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, unbound))
    graph.discard(unbound, "Only the retained bead fraction proceeds to enzymatic elution.")

    enzyme = graph.input("rnase_h", "RNase H", MaterialKind.CATALYST)
    digested = graph.product("digested", "Resin and soluble mixture after RNA cleavage",
                             MaterialKind.MOLECULAR)
    graph.react("digest_hybrid_rna", "Cleavage of hybridized RNA releases roX2-associated chromatin",
                StepKind.DIGESTION,
                ((captured, InputRole.TEMPLATE), (enzyme, InputRole.CATALYST)), (digested,))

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
    graph.mark_terminal(Terminal(
        eluate.id, Disposition.UNRESOLVED,
        "The source reports sequencing the associated DNA. Downstream DNA workup and "
        "library geometry remain open pending the original supporting methods."))
    graph.add_source_item(SourceItem(
        "supplement", "Original Supporting Information",
        "Exact capture probe ordering forms, recovered DNA workup and library preparation "
        "are outside the inspected article sections."))
    return graph


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("RNase H acts on bead-retained material",
          graph.steps["digest_hybrid_rna"].inputs[0].material, "captured")
    check("Enzymatic elution and physical separation remain distinct",
          graph.steps["recover_eluate"].inputs[0].material, "digested")
    check("Source-limited eluate leaves downstream library open",
          graph.terminals["eluate"].disposition, Disposition.UNRESOLVED)
    check.report()


if __name__ == "__main__":
    selftest()
