"""Private CHART roX2 capture and RNase H release model."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (MolecularState, Scene, Segment, Workflow, revcomp, workflow_from_protocol_graph,
                      workflow_panel)
from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SourceClaim, SourceDiscrepancy, SourceItem,
                            StepKind, Terminal)
from protocol_model import role

SOURCE = "Simon et al. 2011, doi:10.1073/pnas.1113536108, Results and Materials and Methods"
REPLICATE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM833475"
ARCHIVE = "https://www.ncbi.nlm.nih.gov/sra/SRR364999"
R21_BODY = "TAACACCAATTTACCCTTTCGATG"
R21_CONTACT = Segment("R2.1b candidate DNA body", R21_BODY, inferred=True)
ROX2_CONTACT = Segment("roX2 RNA paired interval, NR_002105.3 positions 75–98",
                       revcomp(R21_BODY).replace("T", "U"),
                       inferred=True)
CONTACT_SOURCE = ("Published Results, RNase H Elution; US20150056615A1 Table 1 R2.1; "
                  "GEO GSM833475 R2.1b and RefSeq NR_002105.3 nt 75–98. Local targeting interval inferred.")


def selected_chromatin(*, capture_state='unbound', dna_label='Associated genomic DNA interval'):
    """Render a representative roX2 interaction and the separate DNA carried with it."""
    scene = Scene()
    if capture_state == 'unbound':
        scene.strand('rox2', [role('roX2 RNA')], label='Chromatin-associated RNA')
    if capture_state in {'hybrid', 'on beads'}:
        scene.strand('rox2', [ROX2_CONTACT], label='INFERRED roX2 RNA contact')
        scene.anneal('capture', [R21_CONTACT], to='rox2',
                     pair=(R21_CONTACT.name, ROX2_CONTACT.name),
                     label='Bead-associated C-oligo' if capture_state == 'on beads' else 'C-oligo',
                     mod3='biotin; spacer unassigned')
    if capture_state == 'cleaved':
        scene.strand('capture', [R21_CONTACT], mod3='biotin; spacer unassigned',
                     label='C-oligo retained on resin after cleavage of hybridized RNA')
    top = Segment('Unassigned internal genomic sequence', 'N' * 18, placeholder=True)
    bottom = Segment('Complementary genomic strand', 'N' * 18, placeholder=True)
    scene.strand('genomic_top', [top], label=dna_label)
    scene.anneal('genomic_bottom', [bottom], to='genomic_top', pair=(bottom.name, top.name))
    return scene


def protocol_graph():
    graph = ProtocolGraph("CHART-seq roX2 capture and RNase H elution",
                          authority=SOURCE)
    extract = graph.input("extract", "Reversibly crosslinked Drosophila chromatin extract",
                          MaterialKind.MOLECULAR, primary=True, state=selected_chromatin(), source=SOURCE)
    replicate = "GEO GSM833475, roX2 CHART RNase-eluted replicate 1, Treatment protocol"
    probes = graph.input("probes", "Biotinylated DNA C-oligos R2.1b–R2.3b targeting roX2",
                         MaterialKind.OLIGO, source=replicate)
    hybrid = graph.product("hybrid", "roX2–capture DNA hybrids in chromatin extract",
                           MaterialKind.MOLECULAR, state=selected_chromatin(capture_state='hybrid'))
    hybridization = graph.input("hybridization", "Overnight incubation at room temperature",
                                MaterialKind.CONDITION, source=replicate)
    graph.react("hybridize", "Hybridize the C-oligos to roX2 overnight",
                StepKind.HYBRIDIZATION,
                ((extract, InputRole.TEMPLATE), (probes, InputRole.STRUCTURAL),
                 (hybridization, InputRole.CONDITION)),
                (hybrid,), source=replicate)
    graph.declare_reviewed_scope((extract.id,), SOURCE)
    graph.declare_reviewed_scope((probes.id, hybridization.id, "hybridize"),
                                 replicate + "; " + CONTACT_SOURCE)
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
                             MaterialKind.MOLECULAR,
                             state=selected_chromatin(capture_state='on beads'))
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
                           MaterialKind.MOLECULAR, state=captured.state)
    rinse_remainder = graph.product("rinse_remainder", "Physically separated final rinse",
                                    MaterialKind.WASTE)
    graph.react("final_rinse", "Rinse the retained resin in RNase H buffer before adding enzyme",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (rinse, InputRole.CONDITION)),
                (rinsed, rinse_remainder), source=SOURCE)
    graph.discard(rinse_remainder, "The final rinse is separated before resuspension for RNase H.")
    enzyme = graph.input("rnase_h", "RNase H added after resuspension", MaterialKind.CATALYST)
    digested = graph.product("digested", "Resin and soluble mixture after RNA cleavage",
                             MaterialKind.MOLECULAR,
                             state=selected_chromatin(capture_state='cleaved',
                                                       dna_label='Released genomic DNA interval'))
    graph.react("digest_hybrid_rna", "Cleave hybridized RNA in the resuspended bead preparation",
                StepKind.DIGESTION,
                ((rinsed, InputRole.TEMPLATE), (rinse, InputRole.CONDITION),
                 (enzyme, InputRole.CATALYST)), (digested,), source=SOURCE,
                reason="The published RNase H variant uses a fresh aliquot of the same "
                       "buffer formulation after removing the final rinse.")
    graph.declare_reviewed_scope((rinse.id, "final_rinse", enzyme.id, "digest_hybrid_rna"),
                                 "Published CHART Materials and Methods, RNase H elution")

    eluate = graph.product("eluate", "Recovered CHART eluate containing associated chromatin DNA",
                           MaterialKind.MOLECULAR,
                           state=selected_chromatin(capture_state='none',
                                                     dna_label='Genomic DNA retained in the eluate'))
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
                            MaterialKind.MOLECULAR, state=eluate.state)
    graph.react("stop_rnase_h", "Stop the RNase H reaction with EDTA after separating the beads",
                StepKind.QUENCHING, ((eluate, InputRole.TEMPLATE), (edta, InputRole.CONDITION)),
                (stopped,), source=SOURCE)
    graph.declare_reviewed_scope((separation.id, "recover_eluate", edta.id, "stop_rnase_h"),
                                 "Published CHART Materials and Methods, RNase H elution")
    reference = "Simon et al. 2013, Current Protocols, Basic Protocol 4, steps 1–3a"
    xlr = graph.input("reference_xlr", "Reference nucleic acid cross-link reversal buffer with proteinase K",
                      MaterialKind.CONDITION, source=reference, inferred=True)
    released = graph.product("reference_decrosslinked", "Nucleic acids after reference cross-link reversal",
                             MaterialKind.MOLECULAR, inferred=True, state=eluate.state)
    graph.react("reference_reverse_crosslinks", "INFERRED — heat the eluate in nucleic acid reversal buffer",
                StepKind.THERMAL_TREATMENT,
                ((stopped, InputRole.TEMPLATE), (xlr, InputRole.CONDITION)), (released,), source=reference)
    extraction = graph.input("reference_extraction", "Reference phenol–chloroform–isoamyl alcohol partition",
                             MaterialKind.CONDITION, source=reference, inferred=True)
    recovered = graph.product("reference_aqueous", "Reference aqueous phase containing CHART nucleic acids",
                              MaterialKind.MOLECULAR, inferred=True, state=released.state)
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
                            MaterialKind.MOLECULAR, inferred=True,
                            state=selected_chromatin(capture_state='none',
                                                      dna_label='Local interval of a sheared DNA fragment'))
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
    from page import head
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['extract']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, caption in (
        ('hybrid', 'Hybridize the C-oligo to roX2',
         'The capture oligo pairs with roX2 RNA. Associated genomic DNA is a separate molecule. '
         'This inferred local pair uses the reported R2.1 body and the paper’s '
         'affinity-tag substitution. The complete native R2.1b order remains open.'),
        ('captured', 'Retain the hybrid on streptavidin beads',
         'The affinity-tagged C-oligo keeps the hybrid and associated chromatin in the bead fraction.'),
        ('eluate', 'Release and recover the associated chromatin',
         'RNase H cuts the RNA in the RNA–DNA hybrid. The released fraction carries genomic DNA away '
         'from resin bearing C-oligos.'),
        ('reference_library_input', 'Recover and shear the genomic DNA',
         'Cross-link reversal and DNA recovery are inferred for this replicate from later '
         'procedural references. The native sequencing adapter assembly remains open.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return "\n".join((
        head("CHART-seq"), '<main class="wrap"><h1>CHART-seq</h1>',
        '<p>The RNase H-eluted roX2 preparation recovers genomic DNA from chromatin associated '
        'with roX2 RNA in Drosophila.</p><p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 40, 'One end of an enriched genomic DNA fragment', 'include'),
            read_spec('Read 2', 40, 'Opposite end of the same fragment', 'include'),
        ), 'Fixed stored lengths in replicate 1, SRR364999, on Genome Analyzer IIx.'),
        '<p>Uniquely mapped genomic reads identify enrichment relative to input. The '
        f'<a href="{REPLICATE}">replicate record</a> names a modified Illumina paired-end ChIP-seq library. '
        'Adapter orders, occupied primer sites and index acquisition remain open.</p>',
        '<p>The published RNase H method omits the preclear listed in the common opening of '
        'the GEO treatment description. The route below follows the published exception.</p>',
        '<h2>From captured chromatin to recovered DNA</h2>',
        workflow_panel(retained),
        '<details><summary>Capture, RNase H release and inferred DNA recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "reference_library_input")), '</details>',
        '<details><summary>Source scope and matched archive</summary>',
        f'<p><a href="{ARCHIVE}">SRR364999</a> stores the two fixed 40-base mates.</p>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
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
    hybrid = graph.materials["hybrid"].state.strands
    check("The roX2 candidate is paired to the local 24-base DNA window",
          (hybrid["capture"].partner, hybrid["capture"].segs[0].top, hybrid["rox2"].segs[0].top),
          ("rox2", R21_BODY, "CAUCGAAAGGGUAAAUUGGUGUUA"))
    check("Conditional shearing consumes recovered DNA and leaves downstream library open",
          (graph.steps["reference_shear_dna"].inputs[0].material,
           graph.terminals["reference_library_input"].disposition),
          ("reference_aqueous", Disposition.UNRESOLVED))
    check.report()


if __name__ == "__main__":
    selftest()
