"""Protocol-owned source, oligos, workflow and reaction graph."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from chemdraw import Scene, Segment, Workflow, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceCoverage, SourceItem, StepKind, Terminal)
from adapter_ligation import AdapterLigationGeometry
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


ION_KIT = "Ion Plus Fragment Library Kit (Cat. No. 4471252)"
ION_DECISION = ("User decision 2026-12-20: the unpublished Supplementary Figure 2 library is drawn as a "
                "standard non-barcoded Ion fragment library with the platform A and P1 adapters. "
                "Fragmentation method, insert size, barcoding and any library amplification remain open.")


def ion_insert():
    return Segment("Fragmented TruePrime DNA", "N" * 12, placeholder=True)


def ion_adapter_scene(name, body, *, side):
    """Ion adapter duplex with its fragment-facing blunt end and distal 3' TT."""
    core = Segment(name + " top strand", body, inferred=True)
    lower = Segment(name + " lower strand", revcomp(body), inferred=True)
    tail = Segment(name + " lower-strand 3′ TT", "TT", inferred=True,
                   note="Two phosphorothioate linkages")
    sc = Scene()
    sc.strand("adapter " + side, [core], label="INFERRED — Ion " + name + " adapter")
    sc.anneal("adapter " + side + " lower", [lower, tail], to="adapter " + side,
              pair=(lower.name, core.name), label="", unpaired=(tail.name,))
    sc.ligation_end("adapter " + side, core.name, kind="blunt", polarity="3-prime", owner="adapter",
                    text="fragment-facing blunt end; top strand 3′ end ligates")
    return sc


def ion_library_construct(insert):
    return [Segment("Ion A adapter", ION_A_BODY, "p5", inferred=True), insert,
            Segment("Ion P1 adapter (complement)", revcomp(ION_P1_BODY), "p7", inferred=True)]


def ion_nicked_scene(insert):
    """After ligation: each adapter top strand is joined to a fragment 5′-phosphate; the
    unphosphorylated adapter lower strands leave a nick on the other strand at each end."""
    a, ins, p1 = ion_library_construct(insert)
    sc = Scene()
    sc.strand("top", [a, ins], label="INFERRED — A adapter joined to the fragment top strand")
    bottom = [Segment("Ion P1 adapter top strand", ION_P1_BODY, "p7", inferred=True)] + \
        [s for s in Scene.duplex([ins]).strands["bottom"].segs]
    sc.anneal("bottom", bottom, to="top", pair=(ins.name + "'", ins.name),
              label="INFERRED — P1 adapter joined to the fragment bottom strand")
    a_lower = [Segment("Ion A lower strand", revcomp(ION_A_BODY), inferred=True),
               Segment("A lower-strand 3′ TT", "TT", inferred=True)]
    sc.anneal("A lower", a_lower, to="top", pair=(a_lower[0].name, a.name),
              unpaired=(a_lower[1].name,), label="")
    p1_upper = [Segment("Ion P1 lower strand", revcomp(ION_P1_BODY), inferred=True),
                Segment("P1 lower-strand 3′ TT", "TT", inferred=True)]
    sc.anneal("P1 lower", p1_upper, to="bottom", pair=(p1_upper[0].name, bottom[0].name),
              unpaired=(p1_upper[1].name,), label="", above=True)
    sc.same_line("bottom", "A lower", inner_ends=False)
    sc.same_line("top", "P1 lower", inner_ends=False)
    return sc


def add_reported_sequencing(graph, amplified, *, authority: str):
    """Supplementary Fig. 2 Ion Torrent check, drawn as a standard Ion fragment library."""
    supp = authority + " Supplementary Fig. 2 legend"
    ion = (ION_GUIDE + "; MAN0006846 Rev B.0 workflow p. 5, end repair, ligation and nick repair "
           "pp. 13–14, adapter sequences p. 23; " + ION_DECISION)
    insert = ion_insert()
    fragments = Scene.duplex([insert], label="INFERRED — fragment; ends unassigned")
    fragmenter = graph.input("ion_fragmentation", "Unreported fragmentation of the 6 h product",
                             MaterialKind.CONDITION, source=supp)
    fragmented = graph.product("ion_fragments", "Fragmented TruePrime DNA", MaterialKind.MOLECULAR,
                               state=fragments, inferred=True, source=ion)
    graph.react("ion_fragment", "INFERRED — fragment the amplified DNA", StepKind.FRAGMENTATION,
                ((amplified, InputRole.TEMPLATE), (fragmenter, InputRole.CONDITION)), (fragmented,),
                source=ion)
    from endprep import blunt_duplex_scene
    blunt = blunt_duplex_scene([insert], label="INFERRED — blunt 5′-phosphorylated fragment",
                               five_prime_phosphates=(True, True))
    repair_mix = graph.input("ion_end_repair", "Reference Ion Plus End Repair Enzyme and buffer",
                             MaterialKind.CATALYST, source=ion)
    repaired = graph.product("ion_end_repaired", "Blunt end-repaired fragments", MaterialKind.MOLECULAR,
                             state=blunt, inferred=True, source=ion)
    graph.react("ion_repair", "INFERRED — repair fragment ends to blunt, 5′-phosphorylated ends",
                StepKind.END_REPAIR, ((fragmented, InputRole.TEMPLATE), (repair_mix, InputRole.CATALYST)),
                (repaired,), source=ion)
    adapters = graph.input("ion_adapters", "Reference non-barcoded Ion A and P1 adapters",
                           MaterialKind.ADAPTER, source=ion)
    ligase = graph.input("ion_ligase", "Reference Ion Plus DNA Ligase", MaterialKind.CATALYST, source=ion)
    substrate = blunt_duplex_scene([insert], label="INFERRED — blunt 5′-phosphorylated fragment",
                                   five_prime_phosphates=(True, True))
    substrate.ligation_end("top", insert.name, kind="blunt", owner="substrate",
                           text="blunt fragment ends")
    geometry = AdapterLigationGeometry.known(
        "blunt", ion_adapter_scene("A", ION_A_BODY, side="A"),
        ion_adapter_scene("P1", ION_P1_BODY, side="P1"), substrate,
        statement=("MAN0006846 p. 23 prints both non-barcoded adapter duplexes without 5′ phosphates; "
                   "the fragment-facing end is blunt and each lower strand carries a distal "
                   "phosphorothioate 3′ TT. Only the adapter top strand can join a 5′-phosphorylated fragment end."))
    nicked = graph.product("ion_ligated", "A–fragment–P1 molecule with one nick at each adapter",
                           MaterialKind.MOLECULAR, state=ion_nicked_scene(insert), inferred=True, source=ion)
    graph.react("ion_ligate", "INFERRED — ligate the Ion A and P1 adapters to the fragment ends",
                StepKind.LIGATION, ((repaired, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                                    (ligase, InputRole.CATALYST)), (nicked,),
                geometry=geometry, source=ion)
    nick_pol = graph.input("ion_nick_repair", "Reference Nick Repair Polymerase in the ligation tube",
                           MaterialKind.CATALYST, source=ion)
    dntps = graph.input("ion_dntps", "Reference dNTP Mix in the ligation tube", MaterialKind.MOLECULAR,
                        source=ion)
    final = Scene.duplex(ion_library_construct(insert),
                         label="INFERRED — non-barcoded Ion fragment library")
    library = graph.product("sequencing_library", "Ion A–fragment–P1 library", MaterialKind.LIBRARY,
                            state=final, inferred=True, source=ion)
    graph.react("library_prep", "INFERRED — nick-translate from each fragment 3′ end through the adapter",
                StepKind.EXTENSION, ((nicked, InputRole.TEMPLATE), (nick_pol, InputRole.CATALYST),
                                     (dntps, InputRole.NUCLEOTIDES)), (library,), source=ion)
    instrument = graph.input("ion_torrent", "Ion Torrent platform in Supplementary Fig. 2",
                             MaterialKind.CONDITION, source=supp)
    submitted = graph.product("submitted_library", "Prepared library at Ion Torrent acquisition",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Send the prepared library to Ion Torrent acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=supp)
    graph.declare_reviewed_scope(("ion_torrent", "submit_library", "submitted_library"), supp)
    graph.declare_reviewed_scope(("ion_fragmentation", "ion_fragment", "ion_fragments", "ion_end_repair",
                                  "ion_repair", "ion_end_repaired", "ion_adapters", "ion_ligase",
                                  "ion_ligate", "ion_ligated", "ion_nick_repair", "ion_dntps",
                                  "library_prep", "sequencing_library"), ion)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=("Read 1",),
        limitation=("Supplementary Figure 2 uses uniquely human-assigned Ion Torrent reads to "
                    "assess the origin of amplified purified DNA. Ion reads start at the TCAG key "
                    "that ends the A adapter and run into the fragment towards P1. "
                    "The study reports no read length, chip, barcode or accession. "
                    "The main Methods’ Covaris, NEBNext and HiSeq workflow is a separate acquisition.")))
    graph.add_source_item(SourceItem(
        "study_ion_library_prep", "Applicable original Ion Torrent library method for Supplementary Figure 2",
        "The original supplement identifies the instrument family. The actual fragmentation, adapter "
        "stock, occupied contacts, and run accession remain unresolved."))
    graph.cover_source_item(SourceCoverage(
        "study_ion_library_prep", "modelled", "sequencing_library"))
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
        "ion_input_dna", "Selected purified Promega genomic DNA sample",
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
    ion_time = graph.input("ion_wga_condition", "1 ng input; 6 h amplification", MaterialKind.CONDITION,
                           source=supp)
    graph.react("ion_amplify", "Amplify purified genomic DNA with TruePrime",
                StepKind.EXTENSION,
                ((ion_input, InputRole.TEMPLATE), (ion_time, InputRole.CONDITION),
                 (ion_enzymes, InputRole.CATALYST),
                 (ion_nucleotides, InputRole.NUCLEOTIDES)),
                (ion_wga,), source=supp)
    add_reported_sequencing(graph, ion_wga, authority=authority)
    graph.declare_reviewed_scope([
        "ion_input_dna", "ion_wga_mix", "ion_wga_stock", "ion_amplify", "ion_wga_condition",
        ], supp)
    return graph


def render_page():
    from page import head
    from protocol_views import SequencingReadout, SourceRead

    graph = protocol_graph()
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    readout = SequencingReadout(
        "submitted_library",
        caption="INFERRED — standard non-barcoded Ion fragment library",
        note=("The study reports only the Ion Torrent platform. The A and P1 ends follow the "
              "standard Ion Plus fragment library; the fragment size, barcode and read length are open."),
        reads=(SourceRead("Read 1", None,
                          "TCAG key at the end of the A adapter, then amplified DNA towards P1; "
                          "reads assigned uniquely to human DNA",
                          "include"),))
    return "\n".join((
        head(TITLE), f'<main class="wrap"{complete}><h1>{TITLE}</h1>',
        f'<p><a href="{NOTES}">Research notes</a> · {SOURCE}</p>',
        '<p>TruePrime copies purified DNA before sequencing. The selected sample belongs to '
        'the Ion Torrent comparison in Supplementary Figure 2. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p>INFERRED — the study does not describe its Ion Torrent library. Following a user '
        'decision (2026-12-20), the library steps show a standard non-barcoded fragment library '
        'built with the Ion Plus Fragment Library Kit, whose A and P1 adapters are printed in '
        f'the <a href="{ION_GUIDE}">manufacturer bulletin MAN0006846</a>. How the DNA was fragmented, '
        'whether it was barcoded or amplified, and the read length are not reported.</p>',
        '<h2>From the purified DNA aliquot to the sequencing library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "sequencing_library")),
        readout.render(graph),
        '<details><summary>Independent three-hour amplification and yield assay</summary>',
        '<p>Local priming and displacement follow the Figure 4 preparation. The inferred '
        'contacts illustrate topology. The 7–9-base values describe the separate pulse–chase assay.</p>',
        workflow_panel(workflow(), reference=True), '</details>',
        '</main>',
    ))
