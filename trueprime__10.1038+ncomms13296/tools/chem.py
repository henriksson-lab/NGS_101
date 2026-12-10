"""Protocol-owned source, oligos, workflow and reaction graph."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from chemdraw import Scene, Segment, Workflow, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceItem, StepKind, Terminal)
import seqprimers as sp

# Picher 2016: principal primase products and purified-DNA WGA Methods.
TRUEPRIME_PRIMER_LENGTH_NT = (7, 9)
TRUEPRIME_AMPLIFICATION_C = 30
TRUEPRIME_INACTIVATION_C = 65


def workflow() -> Workflow:
    return workflow_from_protocol_graph(purified_qc_graph(), "wga_measured")


TITLE = 'TruePrime — purified-DNA whole-genome amplification'
NOTES = '01_trueprime.html'
SOURCE = '<a href="https://doi.org/10.1038/ncomms13296">Picher et al., <i>Nature Communications</i> (2016)</a>.'
ION_GUIDE = ('https://documents.thermofisher.com/TFS-Assets/LSG/manuals/'
             'MAN0006846_PrepAmpliconLibr_using_IonPlusFragLibraryKit_UB.pdf#page=23')
ION_A_BODY = "CCATCTCATCCCTGCGTGTCTCCGACTCAG"
ION_P1_BODY = "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT"


def ion_adapter_reference(name, sequence):
    """Vendor amplicon adapter from the separate Ion Plus reference."""
    core = Segment("Adapter body", sequence)
    reverse = Segment("Complementary body", revcomp(sequence))
    tail = Segment("Opposed strand terminal dT tract", "TT", note="Two phosphorothioate linkages")
    scene = Scene()
    scene.strand("top", [core], label=name)
    scene.anneal("bottom", [reverse, tail], to="top", pair=(reverse.name, core.name), label="")
    scene.mark("bottom", tail.name, tail.note)
    return panel(scene.rows(), caption=name)


def local_priming_view(neutralized, primer, *, extended=False):
    """Follow a site in one original strand while drawing its companion separately."""
    template = neutralized.strands["genomic strand class a"].segs[0]
    companion = neutralized.strands["genomic strand class b"].segs
    synthesized = [primer]
    shift = len(template) - len(primer)
    if extended:
        synthesized.append(Segment("Extended DNA interval", "N" * shift, placeholder=True))
    view = Scene()
    view.strand("template", [template], label="Representative genomic template")
    view.anneal("daughter", synthesized, to="template", pair=(primer.name, template.name),
                shift=shift, label="INFERRED — extended daughter" if extended else "INFERRED — de novo primer")
    view.strand("companion", companion, label="Independent genomic strand")
    view.blank("companion")
    return view

# Source-owned Picher 2016 amplification and downstream experiment.
def add_amplification(graph, template, *, authority: str, duration: str):
    """Prime exposed DNA de novo, then extend it by strand displacement."""
    primpol = graph.input("tth_primpol", "TthPrimPol (Enzyme 1)", MaterialKind.CATALYST)
    phi29 = graph.input("phi29", "phi29 DNA polymerase (Enzyme 2)", MaterialKind.CATALYST)
    dntps = graph.input("wga_dntps", "dNTPs in the purified-DNA WGA mix", MaterialKind.MOLECULAR)
    water = graph.input("wga_water", "Water in the purified-DNA WGA mix", MaterialKind.CONDITION)
    buffer = graph.input("wga_buffer", "TruePrime reaction buffer", MaterialKind.CONDITION)
    combined = graph.product("wga_reaction_input", "Neutralized purified DNA with the complete WGA mix",
                             MaterialKind.MOLECULAR, state=template.state)
    graph.react("add_wga_mix", "Add the complete WGA mix to the neutralized purified DNA",
                StepKind.GENERIC,
                ((template, InputRole.TEMPLATE), (water, InputRole.CONDITION),
                 (buffer, InputRole.CONDITION), (dntps, InputRole.NUCLEOTIDES),
                 (primpol, InputRole.CATALYST), (phi29, InputRole.CATALYST)),
                (combined,), changes_molecule=False, source=authority)
    primer = Segment("Local de novo primer", "N" * 8, placeholder=True)
    primed_view = local_priming_view(combined.state, primer)
    primed_view.note("daughter", "The width is illustrative. The occupied site and primer length remain open.")
    primed = graph.product(
        "primed", "templates bearing de novo short DNA primers",
        MaterialKind.MOLECULAR, state=primed_view, inferred=True,
    )
    graph.react("prime", "Synthesize short DNA primers directly from dNTPs",
                StepKind.EXTENSION,
                ((combined, InputRole.TEMPLATE), (primpol, InputRole.CATALYST),
                 (dntps, InputRole.NUCLEOTIDES)),
                (primed,), source=authority)
    amplified_view = local_priming_view(combined.state, primer, extended=True)
    amplified = graph.product(
        "amplified", "branched multiple-displacement WGA product",
        MaterialKind.MOLECULAR, state=amplified_view, inferred=True,
    )
    graph.react("amplify", f"Reprime and extend by strand displacement at 30 °C for {duration}",
                StepKind.EXTENSION,
                ((primed, InputRole.TEMPLATE), (primpol, InputRole.CATALYST),
                 (phi29, InputRole.CATALYST), (dntps, InputRole.NUCLEOTIDES)),
                (amplified,), source=authority)
    heat = graph.input("inactivation_condition", "65 °C for 10 min", MaterialKind.CONDITION)
    product = graph.product(
        "inactivated_wga", "TruePrime-amplified genomic DNA after phi29 inactivation",
        MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("inactivate", "Inactivate phi29 at 65 °C for 10 min",
                StepKind.THERMAL_TREATMENT,
                ((amplified, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (product,), source=authority)
    return product


def add_reported_sequencing(graph, amplified, *, authority: str):
    """Supplementary Fig. 2 Ion Torrent check; its library preparation is not described."""
    supp = authority + " Supplementary Fig. 2 legend"
    library = graph.product("sequencing_library", "Genomic interval carried into the Ion Torrent library",
                            MaterialKind.LIBRARY, state=amplified.state, inferred=True, source=supp)
    graph.react("library_prep", "Prepare an Ion Torrent library from 6 h TruePrime products",
                StepKind.MAGIC, ((amplified, InputRole.TEMPLATE),), (library,),
                reason=("Supplementary Fig. 2 states only that 1 ng, 1 pg and 1 fg purified-DNA inputs were "
                        "amplified for 6 h and sequenced on Ion Torrent; fragmentation, library kit and "
                        "adapters are not described."),
                source=supp)
    instrument = graph.input("ion_torrent", "Ion Torrent platform in Supplementary Fig. 2",
                             MaterialKind.CONDITION, source=supp)
    submitted = graph.product("submitted_library", "Prepared library at Ion Torrent acquisition",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Send the prepared library to Ion Torrent acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=supp)
    graph.declare_reviewed_scope(("ion_torrent", "submit_library", "submitted_library"), supp)
    graph.sequence(submitted, SequencingPlan(
        acquisition="unspecified",
        limitation=("Supplementary Figure 2 uses uniquely human-assigned Ion Torrent reads to "
                    "assess the origin of amplified purified DNA. The original does not "
                    "assign its read layout or library construction. The main Methods’ "
                    "Covaris, NEBNext and HiSeq workflow is a separate acquisition description.")))
    graph.add_source_item(SourceItem(
        "study_ion_library_prep", "Applicable original Ion Torrent library method for Supplementary Figure 2",
        "The original supplement identifies the instrument family. The actual fragmentation, adapter "
        "stock, occupied contacts, and run accession remain unresolved."))
    return submitted


def purified_qc_graph() -> ProtocolGraph:
    authority = SOURCE
    graph = ProtocolGraph("TruePrime — primase-driven whole-genome amplification",
                          authority=authority)
    native_duplex = Scene.duplex([Segment("Genomic duplex interval", "N" * 24, placeholder=True)],
                                 label="Representative purified human genomic duplex")
    dna = graph.input("genomic_dna", "2.5 µl purified human genomic DNA (6 pg, or 1 ng to 100 ag)", MaterialKind.BIOLOGICAL,
                      state=native_duplex, primary=True)
    wga_source = authority + " Methods, Whole genome amplification"
    denaturation = graph.input("denaturation_condition", "Alkaline Buffer D", MaterialKind.CONDITION)
    alkaline_strands = []
    for label, strand in zip(("a", "b"), native_duplex.strands.values()):
        view = Scene()
        view.strand("genomic strand", strand.segs, label="Separate genomic strand class")
        alkaline_strands.append(
            graph.product("alkaline_strand_" + label, "Genomic strand class " + label + " in alkaline buffer",
                          MaterialKind.MOLECULAR, state=view)
        )
    graph.react("denature", "Denature genomic DNA with alkaline Buffer D",StepKind.STRAND_SEPARATION,
                ((dna,InputRole.TEMPLATE),(denaturation,InputRole.CONDITION)),alkaline_strands,
                source=wga_source)
    neutralizer = graph.input("neutralization_buffer", "Buffer N", MaterialKind.CONDITION)
    neutralized = Scene()
    for label, material in zip(("a", "b"), alkaline_strands):
        neutralized.strand(f"genomic strand class {label}", material.state.strands["genomic strand"].segs,
                           label="Independent genomic strand after neutralization")
    single = graph.product("single_stranded", "Neutralized single-stranded genomic DNA preparation",
                           MaterialKind.MOLECULAR, state=neutralized)
    graph.react("neutralize","Neutralize the denatured DNA with Buffer N",StepKind.QUENCHING,
                ((alkaline_strands[0],InputRole.TEMPLATE),(alkaline_strands[1],InputRole.TEMPLATE),
                 (neutralizer,InputRole.CONDITION)),(single,),changes_molecule=False,source=wga_source)
    amplified = add_amplification(graph, single, authority=wga_source, duration="3 h")
    aliquot = graph.product("wga_qc_aliquot", "Analytical allocation of the purified-DNA WGA product",
                            MaterialKind.MOLECULAR, state=amplified.state)
    retained = graph.product("wga_qc_remainder", "Remaining purified-DNA WGA stock",
                             MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("allocate_wga_qc", "Allocate amplified DNA for quantification", StepKind.SPLIT,
                ((amplified, InputRole.TEMPLATE),), (aliquot, retained),
                changes_molecule=False, source=wga_source)
    assay = graph.input("wga_picogreen", "Quant-iT PicoGreen dsDNA Assay Kit",
                        MaterialKind.CONDITION, source=wga_source)
    result = graph.product("wga_measured", "Measured dsDNA yield for the purified-DNA experiment",
                           MaterialKind.QC)
    graph.react("quantify_wga", "Quantify the amplified DNA by PicoGreen", StepKind.GENERIC,
                ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)), (result,),
                changes_molecule=False, source=wga_source)
    graph.mark_terminal(Terminal(result.id, Disposition.QC, "Analytical endpoint for this preparation."))
    graph.mark_terminal(Terminal(retained.id, Disposition.UNRESOLVED,
                                 "Remaining physical fate is unassigned for this experiment."))
    graph.declare_reviewed_scope(("allocate_wga_qc", assay.id, "quantify_wga"), wga_source)
    graph.declare_reviewed_scope([
        "genomic_dna", "denaturation_condition", "denature", "neutralization_buffer", "neutralize",
        "tth_primpol", "wga_dntps", "wga_water", "wga_buffer", "add_wga_mix", "prime",
        "phi29", "amplify", "inactivation_condition", "inactivate"], wga_source)
    return graph


def protocol_graph() -> ProtocolGraph:
    authority = SOURCE
    graph = ProtocolGraph("TruePrime — purified-DNA Ion Torrent experiment", authority=authority)
    supp = authority + " Supplementary Fig. 2 legend"
    genomic_span = Segment("Human genomic DNA interval", "N" * 24, placeholder=True)
    ion_input = graph.input(
        "ion_input_dna", "Selected 1 ng purified Promega genomic DNA allocation",
        MaterialKind.BIOLOGICAL, source=supp,
        state=Scene.duplex([genomic_span], label="Representative purified genomic DNA duplex"),
        primary=True)
    ion_mix = graph.input(
        "ion_wga_mix", "Separate TruePrime reaction stock for the 6 h amplification",
        MaterialKind.MOLECULAR, source=supp)
    ion_enzymes = graph.product("ion_wga_enzymes", "Enzymes in the separate TruePrime mix",
                                MaterialKind.CATALYST)
    ion_nucleotides = graph.product("ion_wga_nucleotides", "Nucleotides in that same mix",
                                    MaterialKind.MOLECULAR)
    graph.react("ion_wga_stock", "Identify copied-DNA synthesis components in the TruePrime stock",
                StepKind.GENERIC, ((ion_mix, InputRole.TEMPLATE),),
                (ion_enzymes, ion_nucleotides), changes_molecule=False, source=supp)
    ion_wga = graph.product("ion_wga", "6 h TruePrime purified-DNA product",
                            MaterialKind.MOLECULAR, source=supp,
                            state=Scene.duplex([genomic_span], label="INFERRED — local interval in amplified DNA"),
                            inferred=True)
    graph.react("ion_amplify", "Amplify purified genomic DNA with TruePrime for 6 h",
                StepKind.EXTENSION,
                ((ion_input, InputRole.TEMPLATE), (ion_enzymes, InputRole.CATALYST),
                 (ion_nucleotides, InputRole.NUCLEOTIDES)),
                (ion_wga,), source=supp)
    add_reported_sequencing(graph, ion_wga, authority=authority)
    graph.declare_reviewed_scope([
        "ion_input_dna", "ion_wga_mix", "ion_wga_stock", "ion_amplify",
        "library_prep", "sequencing_library"], supp)
    return graph


def render_page():
    from page import head

    graph = protocol_graph()
    plan = graph.sequencing["submitted_library"]
    return "\n".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        f'<p><a href="{NOTES}">Research notes</a> · {SOURCE}</p>',
        '<p>TruePrime copies purified DNA before sequencing. The selected 1 ng '
        'sample belongs to the six-hour Ion Torrent comparison in Supplementary Figure 2.</p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Sequencing output", None, "Genomic sequence assigned to human DNA", "include"),
        ), plan.limitation),
        '<h2>From the purified DNA aliquot to the sequencing library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "sequencing_library")),
        '<details><summary>Independent three-hour amplification and yield assay</summary>',
        '<p>Local priming and displacement follow the Figure 4 preparation. The inferred '
        'contacts illustrate topology. The 7–9-base values describe the separate pulse–chase assay.</p>',
        workflow_panel(workflow(), reference=True), '</details>',
        '<details><summary>Ion Plus adapter reference</summary>',
        f'<p>The manufacturer’s <a href="{ION_GUIDE}">period non-barcoded amplicon example</a> '
        'identifies two compatible platform adapters. The study-specific library ends '
        'and index remain unassigned.</p>',
        ion_adapter_reference("Ion A adapter", ION_A_BODY),
        ion_adapter_reference("Ion P1 adapter", ION_P1_BODY), '</details>',
        '</main>',
    ))
