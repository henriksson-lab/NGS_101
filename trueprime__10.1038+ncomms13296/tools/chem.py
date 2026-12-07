"""Protocol-owned source, oligos, workflow and reaction graph."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from chemdraw import (Construct, Scene, Segment, Workflow, workflow_from_protocol_graph,
                      workflow_panel)
from protocol_model import molecule, role
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from accuracy_protocols import _workflow

# Picher 2016: principal primase products and purified-DNA WGA Methods.
TRUEPRIME_PRIMER_LENGTH_NT = (7, 9)
TRUEPRIME_AMPLIFICATION_C = 30
TRUEPRIME_INACTIVATION_C = 65


def priming_view():
    template = Segment("Genomic priming interval", "XXXXXX", placeholder=True)
    primer = Segment("New DNA primer", "xxxxxx", placeholder=True)
    view = Scene()
    view.strand("template", [template], label="Representative genomic template interval")
    view.anneal("primer", [primer], to="template", pair=(primer.name, template.name))
    view.note("primer", "Native sequence and length are unassigned.")
    return view


def workflow() -> Workflow:
    template = molecule("denatured genomic DNA", (role("single-stranded genomic template"),))
    primed = priming_view()
    product = molecule("branched multiple-displacement product", (
        role("long genomic copies"), role("displaced single strands"), role("new DNA primers")))
    input_dna = molecule("genomic DNA", (role("genomic DNA"),))
    return _workflow(input_dna, (
        ("Alkaline-denature purified DNA for 3 min and neutralize", template,
         "The source uses Buffer D followed by Buffer N for the purified-DNA WGA experiment."),
        ("TthPrimPol synthesizes short DNA primers directly from dNTPs", primed,
         "The 7–9-nt range describes the separate Figure 3d pulse–chase assay."),
        ("phi29 DNA polymerase extends the primers and displaces downstream strands", product,
         "Displacement exposes new single-stranded template for another priming round."),
        ("Repeat priming and strand-displacement synthesis for 3 h at 30 °C", product,
         "The purified-DNA WGA experiment ends with 10 min at 65 °C."),
    ))


FINAL_LIBRARY = Construct([role("TruePrime-amplified genomic DNA")], name="TruePrime WGA product")
SEQ_PRIMERS = ()
TITLE = 'TruePrime — purified-DNA whole-genome amplification'
NOTES = '01_trueprime.html'
SOURCE = '<a href="https://doi.org/10.1038/ncomms13296">Picher et al., <i>Nature Communications</i> (2016)</a>.'
SUMMARY = 'Purified genomic DNA is alkaline-denatured, then TthPrimPol makes short primers that phi29 DNA polymerase extends by strand-displacement synthesis.'
CAVEAT = ('This page follows the purified-DNA WGA experiment (Methods "Whole genome amplification": 3 h at 30 °C for Fig. 4b,d). '
          'The <a href="../trueprime-single-cell__10.1038+ncomms13296/trueprime-single-cell.html">single-cell L2-lysis workflow</a> has a separate page. '
          'TruePrime ends at amplified DNA. The only purified-DNA products the paper reports sequencing are the 1 ng, 1 pg and 1 fg inputs of '
          'Supplementary Fig. 2, amplified for 6 h and sequenced on Ion Torrent; their library preparation is not described. '
          'The Methods NEBNext/HiSeq 2500 passage and the ENA runs belong to the single-cell and non-amplified samples, so this page does not assign them to purified DNA.')
FINAL_CAPTION = 'The named protocol product is amplified genomic DNA, before sequencing adapters.'
SEQUENCING_INTRO = ''
READ_LENGTHS = None
SEQUENCING_ENDING = 'Supplementary Fig. 2 reports Ion Torrent reads from 6 h purified-DNA TruePrime products (1 ng, 1 pg, 1 fg inputs).'
SEQUENCING_UNAVAILABLE = 'The paper does not describe the Ion Torrent library preparation, adapters or read lengths for these products.'
def oligos():
    return ()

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
                 (buffer, InputRole.CONDITION), (dntps, InputRole.STRUCTURAL),
                 (primpol, InputRole.CATALYST), (phi29, InputRole.CATALYST)),
                (combined,), changes_molecule=False, source=authority)
    primed_view = Scene()
    for name, strand in combined.state.strands.items():
        primed_view.strand(name, strand.segs, label="Retained original genomic template class")
    primed_view.strand("nascent primer", (role("De novo DNA primer with unassigned sequence"),),
                       label="New primer in selected template-bearing fraction")
    primed_view.note("nascent primer", "Exact occupied genomic register and primer length remain open.")
    primed = graph.product(
        "primed", "templates bearing de novo short DNA primers",
        MaterialKind.MOLECULAR, state=primed_view,
    )
    graph.react("prime", "Synthesize short DNA primers directly from dNTPs",
                StepKind.EXTENSION,
                ((combined, InputRole.TEMPLATE), (primpol, InputRole.CATALYST),
                 (dntps, InputRole.STRUCTURAL)),
                (primed,), source=authority)
    amplified_view = Scene()
    for name in combined.state.strands:
        amplified_view.strand(name, primed.state.strands[name].segs,
                              label="Original genomic template class within the reaction")
    amplified_view.strand("new copies", (role("Longer genomic copies and displaced strands"),),
                          label="Selected newly synthesized product class")
    amplified = graph.product(
        "amplified", "branched multiple-displacement WGA product",
        MaterialKind.MOLECULAR, state=amplified_view,
    )
    graph.react("amplify", f"Reprime and extend by strand displacement at 30 °C for {duration}",
                StepKind.EXTENSION,
                ((primed, InputRole.TEMPLATE), (primpol, InputRole.CATALYST),
                 (phi29, InputRole.CATALYST), (dntps, InputRole.STRUCTURAL)),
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
    library = graph.product("sequencing_library", "Ion Torrent library with undescribed preparation",
                            MaterialKind.LIBRARY, inferred=True, source=supp)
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
    ion_input = graph.input(
        "ion_input_dna", "1 ng, 1 pg or 1 fg purified Promega genomic DNA",
        MaterialKind.BIOLOGICAL, source=supp,
        state=molecule("Supplementary Figure 2 input DNA", (role("purified human genomic DNA"),)),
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
                            state=molecule("Amplified DNA in the 6 h experiment",
                                           (role("genomic WGA products"),)))
    graph.react("ion_amplify", "Amplify purified genomic DNA with TruePrime for 6 h",
                StepKind.EXTENSION,
                ((ion_input, InputRole.TEMPLATE), (ion_enzymes, InputRole.CATALYST),
                 (ion_nucleotides, InputRole.STRUCTURAL)),
                (ion_wga,), source=supp)
    add_reported_sequencing(graph, ion_wga, authority=authority)
    graph.declare_reviewed_scope([
        "ion_input_dna", "ion_wga_mix", "ion_wga_stock", "ion_amplify",
        "library_prep", "sequencing_library"], supp)
    return graph.require_publishable()


TOPOLOGY_PANELS = (
    ("Separate 3 h amplification and quantification",
     workflow_panel(workflow_from_protocol_graph(purified_qc_graph(), "wga_measured"))),
)
