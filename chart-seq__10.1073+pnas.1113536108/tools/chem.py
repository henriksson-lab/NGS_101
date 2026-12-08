"""Private CHART roX2 capture and RNase H release model."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SourceClaim, SourceDiscrepancy, SourceItem,
                            StepKind, Terminal)

SOURCE = "Simon et al. 2011, doi:10.1073/pnas.1113536108, Results and Materials and Methods"


def protocol_graph():
    graph = ProtocolGraph("CHART-seq roX2 capture and RNase H elution",
                          authority=SOURCE)
    extract = graph.input("extract", "Reversibly crosslinked Drosophila chromatin extract",
                          MaterialKind.MOLECULAR, primary=True)
    replicate = "GEO GSM833475, roX2 CHART RNase-eluted replicate 1, Treatment protocol"
    probes = graph.input("probes", "Biotinylated DNA C-oligos R2.1b–R2.3b targeting roX2",
                         MaterialKind.OLIGO, source=replicate)
    hybrid = graph.product("hybrid", "roX2–capture DNA hybrids in chromatin extract",
                           MaterialKind.MOLECULAR)
    hybridization = graph.input("hybridization", "Overnight incubation at room temperature",
                                MaterialKind.CONDITION, source=replicate)
    graph.react("hybridize", "Hybridize the C-oligos to roX2 overnight",
                StepKind.HYBRIDIZATION,
                ((extract, InputRole.TEMPLATE), (probes, InputRole.STRUCTURAL),
                 (hybridization, InputRole.CONDITION)),
                (hybrid,), source=replicate)
    graph.declare_reviewed_scope((probes.id, hybridization.id, "hybridize"), replicate)
    graph.annotate(SourceDiscrepancy(
        "hybridize", "Preclearing in the RNase H-eluted route",
        (SourceClaim("Published Materials and Methods, RNase H elution",
                     "The RNase H preparation omits prebinding to UltraLink streptavidin resin."),
         SourceClaim("GEO GSM833475, Treatment protocol",
                     "The common opening description lists preclearing before describing the two elution variants.")),
        "Follow the published RNase H-specific instruction.",
        "The article gives an explicit exception for this elution route.",
        "The deposited sample does not independently resolve whether a preclear was performed."))


    beads = graph.input("streptavidin", "Invitrogen MyOne C1 streptavidin capture beads",
                        MaterialKind.SELECTION, source=SOURCE)
    captured = graph.product("captured", "Bead-associated C-oligo hybrids and chromatin",
                             MaterialKind.MOLECULAR)
    unbound = graph.product("wash_fraction", "Separated unbound material and washes",
                            MaterialKind.WASTE)
    graph.react("capture", "Capture biotinylated C-oligos and wash the bound preparation",
                StepKind.AFFINITY_CAPTURE,
                ((hybrid, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, unbound), source=SOURCE)
    graph.declare_reviewed_scope((beads.id, "capture"),
                                 "Published CHART Materials and Methods, CHART enrichment and RNase H elution")
    graph.discard(unbound, "Only the retained bead fraction proceeds to enzymatic elution.")

    rinse = graph.input("rnase_h_final_rinse", "Source RNase H rinse and resuspension buffer",
                        MaterialKind.CONDITION, source=SOURCE)
    rinsed = graph.product("rinsed_resin", "Capture resin after the final RNase H buffer rinse",
                           MaterialKind.MOLECULAR)
    rinse_remainder = graph.product("rinse_remainder", "Physically separated final rinse",
                                    MaterialKind.WASTE)
    graph.react("final_rinse", "Rinse the retained resin in RNase H buffer before adding enzyme",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (rinse, InputRole.CONDITION)),
                (rinsed, rinse_remainder), source=SOURCE)
    graph.discard(rinse_remainder, "The final rinse is separated before resuspension for RNase H.")
    enzyme = graph.input("rnase_h", "RNase H added after resuspension", MaterialKind.CATALYST)
    digested = graph.product("digested", "Resin and soluble mixture after RNA cleavage",
                             MaterialKind.MOLECULAR)
    graph.react("digest_hybrid_rna", "Cleave hybridized RNA in the resuspended bead preparation",
                StepKind.DIGESTION,
                ((rinsed, InputRole.TEMPLATE), (rinse, InputRole.CONDITION),
                 (enzyme, InputRole.CATALYST)), (digested,), source=SOURCE,
                reason="The published RNase H variant uses a fresh aliquot of the same "
                       "buffer formulation after removing the final rinse.")
    graph.declare_reviewed_scope((rinse.id, "final_rinse", enzyme.id, "digest_hybrid_rna"),
                                 "Published CHART Materials and Methods, RNase H elution")

    eluate = graph.product("eluate", "Recovered CHART eluate containing associated chromatin DNA",
                           MaterialKind.MOLECULAR)
    resin = graph.product("remaining_resin", "Resin with retained C-oligos and other bound material",
                          MaterialKind.WASTE)
    separation = graph.input("separate_resin", "Resin and eluate separation",
                             MaterialKind.CONDITION, source=SOURCE)
    graph.react("recover_eluate", "Separate the RNase H eluate from the resin",
                StepKind.EXTRACTION,
                ((digested, InputRole.TEMPLATE), (separation, InputRole.CONDITION)), (eluate, resin),
                changes_molecule=False, source=SOURCE)
    graph.discard(resin, "The resin is separated from the sequenced preparation.")
    edta = graph.input("edta_stop", "EDTA for the RNase H stop", MaterialKind.CONDITION,
                       source=SOURCE)
    stopped = graph.product("stopped_eluate", "Recovered eluate after the RNase H stop",
                            MaterialKind.MOLECULAR)
    graph.react("stop_rnase_h", "Stop the RNase H reaction with EDTA after separating the beads",
                StepKind.QUENCHING, ((eluate, InputRole.TEMPLATE), (edta, InputRole.CONDITION)),
                (stopped,), source=SOURCE)
    graph.declare_reviewed_scope((separation.id, "recover_eluate", edta.id, "stop_rnase_h"),
                                 "Published CHART Materials and Methods, RNase H elution")
    reference = "Simon et al. 2013, Current Protocols, Basic Protocol 4, steps 1–3a"
    xlr = graph.input("reference_xlr", "Reference nucleic acid cross-link reversal buffer with proteinase K",
                      MaterialKind.CONDITION, source=reference, inferred=True)
    released = graph.product("reference_decrosslinked", "Nucleic acids after reference cross-link reversal",
                             MaterialKind.MOLECULAR, inferred=True)
    graph.react("reference_reverse_crosslinks", "INFERRED — heat the eluate in nucleic acid reversal buffer",
                StepKind.THERMAL_TREATMENT,
                ((stopped, InputRole.TEMPLATE), (xlr, InputRole.CONDITION)), (released,), source=reference)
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
    sequencing_reference = "US10273529B2, Example 2, Sequence Analysis"
    shear = graph.input("reference_library_shear", "Further shearing of isolated CHART DNA",
                        MaterialKind.CONDITION, source=sequencing_reference, inferred=True)
    sheared = graph.product("reference_library_input", "Further-sheared CHART DNA for library preparation",
                            MaterialKind.MOLECULAR, inferred=True)
    graph.react("reference_shear_dna", "INFERRED — shear the isolated CHART DNA before library construction",
                StepKind.FRAGMENTATION, ((recovered, InputRole.TEMPLATE), (shear, InputRole.CONDITION)),
                (sheared,), source=sequencing_reference,
                reason="The authors report additional shearing on isolated DNA. This follows the "
                       "conditional purification view. Sample-specific settings and the subsequent "
                       "modified Illumina PE ChIP-seq preparation remain unresolved.")
    graph.declare_reviewed_scope((shear.id, "reference_shear_dna"), sequencing_reference)
    graph.mark_terminal(Terminal(
        sheared.id, Disposition.UNRESOLVED,
        "The original 2011 roX2 DNA purification and library geometry remain open pending its "
        "Supporting Information and the complete December 2011 laboratory companion."))
    graph.add_source_item(SourceItem(
        "supplement", "Original Supporting Information",
        "PNAS DCSupplemental for doi:10.1073/pnas.1113536108. The Results identify "
        "two RNase H-eluted roX2 replicates for genome-wide sequencing. GEO GSM833475 reports "
        "a modified Illumina PE ChIP-seq preparation and a Genome Analyzer IIx for replicate 1. Their exact DNA "
        "workup, adapter orders and occupied contacts remain unresolved. The authors’ patent "
        "US20150056615A1 Table 1 prints the R2.1–R2.3 oligos with C18 spacers and desthiobiotin–TEG. "
        "It leaves the replicate-specific R2.1b–R2.3b orders and attachment chemistry open. "
        "The December 2011 Kingston Lab companion has dedicated capture-oligo, DNA recovery "
        "and library sections. Its declared mirror returned HTTP 403 to the source fetcher."))
    return graph


PAGE_FILE = "chart-seq.html"


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import render_annotations

    graph = protocol_graph()
    return "\n".join((
        head("CHART-seq"), '<main class="wrap"><h1>CHART-seq</h1>',
        info("Private preview of the RNase H-eluted roX2 sample, GSM833475. The "
             "conditional recovery and DNA shearing use the later procedural and author references. The "
             "original capture oligo orders and sequencing library assembly remain open."),
        '<h2>Sequencing readout</h2>',
        info('The mates read opposite ends of enriched Drosophila genomic fragments. '
             'The analysis uses uniquely mapped reads to compare enrichment with input. The '
             '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM833475">replicate 1 deposit</a> '
             'identifies a modified Illumina PE ChIP-seq preparation on a Genome Analyzer IIx. '
             'The <a href="https://www.ncbi.nlm.nih.gov/sra/SRR364999">paired archive run SRR364999</a> '
             'reports a mean of 80 bases per spot. The individual mate lengths, adapter orders '
             'and occupied sites remain unassigned.'),
        '<h2>From captured chromatin to recovered DNA</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "reference_library_input")),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</main>',
    ))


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
    check("Conditional shearing consumes recovered DNA and leaves downstream library open",
          (graph.steps["reference_shear_dna"].inputs[0].material,
           graph.terminals["reference_library_input"].disposition),
          ("reference_aqueous", Disposition.UNRESOLVED))
    check.report()


if __name__ == "__main__":
    selftest()
