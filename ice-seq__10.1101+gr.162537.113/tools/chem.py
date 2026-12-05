"""Private human-brain ICE-seq preview of the two library gel recoveries."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import Construct, Segment, workflow_from_protocol_graph, workflow_panel
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ1
import seqprimers as sp
from page import head, info
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind
from protocol_model import molecule, role
from protocol_views import render_annotations

PAGE_FILE = "ice-seq.html"
SOURCE = "Sakurai et al., doi:10.1101/gr.162537.113, Methods: ICE-seq, Fig. 1B and Supplementary Methods"


def recover_gel(graph, ident, template, label, material_kind=MaterialKind.MOLECULAR):
    gel = graph.input(ident + "_gel", "2% agarose gel selection", MaterialKind.SELECTION)
    selected = graph.product(ident + "_eluate", label, material_kind, state=template.state)
    separated = graph.product(ident + "_remainder", "Other gel fractions", MaterialKind.WASTE)
    graph.react(ident, label, StepKind.SELECTION,
                ((template, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (selected, separated))
    graph.discard(separated, "Outside the recovered gel band.")
    return selected


def pe_reference_contacts():
    """Two successive copies of a selected legacy PE adapter library strand."""
    donor = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"
    template = Construct([
        Segment("Legacy PE adapter arm", TRUSEQ_READ1, inferred=True),
        Segment("Transcript-derived insert", "X" * 24, placeholder=True),
        Segment("Ligation-side dA", "A", inferred=True),
        Segment("Opposite legacy PE adapter arm", donor, inferred=True),
    ], name="Conditional ICE-seq ligation product")
    reverse = Construct([Segment("PE PCR Primer 2.0", PE_PCR_PRIMER_2, inferred=True)])
    as_first = PrimerExtension(template, reverse, 1 + len(donor),
                               "Primer 2.0 pairs to the legacy adapter arm and junction dA.")
    forward = Construct([Segment("PE PCR Primer 1.0", TRUSEQ_P5_FULL, inferred=True)])
    as_second = PrimerExtension(as_first.product(), forward, len(TRUSEQ_READ1),
                                "Primer 1.0 pairs to the newly copied adapter arm.")
    return as_first, as_second


def protocol_graph():
    graph = ProtocolGraph("ICE-seq human-brain library workup", authority=SOURCE,
                          representation="published_instance")
    dna = graph.input(
        "adapted_duplex", "Adapter-ligated duplex DNA from the human-brain CE− control",
        MaterialKind.MOLECULAR,
        state=molecule("Adapter-ligated cDNA", (role("human-brain cDNA with sequencing adaptors"),)),
        primary=True,
    )
    template = recover_gel(graph, "before_pcr", dna, "Recover the 300-bp cDNA fraction for PCR")
    first_copy, second_copy = pe_reference_contacts()
    forward = graph.input("forward", "Illumina paired-end PCR primer 1.0", MaterialKind.OLIGO,
                          state=second_copy.primer)
    reverse = graph.input("reverse", "Illumina paired-end PCR primer 2.0", MaterialKind.OLIGO,
                          state=first_copy.primer)
    catalyst = graph.input("pcr_polymerase", "Phu polymerase from the study Supplementary Methods", MaterialKind.CATALYST)
    reference = second_copy.product("INFERRED — legacy PE reference amplicon")
    amplified = graph.product("pcr_product", "Amplified cDNA library mixture",
                              MaterialKind.MOLECULAR, state=reference, inferred=True)
    geometry = PCRGeometry.unavailable(
        template.state, reason="The study names both legacy PE PCR primers. Their local contacts "
                               "can be checked on the conditional kit reference. The actual "
                               "library precursor and full PCR assembly remain open.")
    graph.react("amplify", "INFERRED — legacy PE reference product after the study’s 20-cycle PCR",
                StepKind.PCR,
                ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (catalyst, InputRole.CATALYST)),
                (amplified,), geometry=geometry)
    for label, contact in zip(("Primer 2.0 first copy", "Primer 1.0 subsequent copy"),
                              pe_reference_contacts()):
        graph.annotate(DetailView(
            "amplify", "INFERRED — legacy PE " + label,
            contact.statement + " This view assumes the published legacy PE adapter order.",
            state=contact,
        ))
    library = recover_gel(graph, "after_pcr", amplified, "Recover the amplified 300-bp library band",
                          MaterialKind.LIBRARY)
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 75, "Read 2": 75},
        limitation="Published Genome Analyzer II paired-end acquisition. The exact study library "
                   "and its instrument primer contacts remain unassigned.",
    ))
    graph.declare_reviewed_scope(
        ("adapted_duplex", "before_pcr_gel", "before_pcr", "forward", "reverse", "pcr_polymerase",
         "amplify", "after_pcr_gel", "after_pcr"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("geometry", "Exact adapter, primer and paired-end read geometry",
                                     "Study Methods, chemistry supplement and Illumina PE Sample Prep v3.6"))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join([
        head("ICE-seq"), '<main class="wrap"><h1>ICE-seq</h1>',
        '<p><a href="01_pending_review.html">Research notes</a></p>', info(SOURCE),
        info("Private preview of the human-brain reference library from adapter-ligated cDNA."),
        info("The study uses 20 amplification cycles. The cited Illumina v3.6 reference describes 15 cycles."),
        info("INFERRED — the displayed legacy PE amplicon is a reference. Both study reads were 75 nt."),
        workflow_panel(workflow_from_protocol_graph(graph, "after_pcr_eluate")),
        sp.diagram(graph.materials["pcr_product"].state, (
            sp.SeqPrimer("Read 1", "Legacy PE Read 1", TRUSEQ_READ1, "Illumina legacy PE oligo table"),
            sp.SeqPrimer("Read 2", "Legacy PE Read 2", PE_READ2_PRIMER, "Illumina legacy PE oligo table"),
        ), caption="INFERRED — legacy PE primers contact opposite ends of the reference insert."),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        "</main>",
    ])


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The first gel supplies the PCR template",
          graph.steps["amplify"].inputs[0].material, "before_pcr_eluate")
    check("The second gel selects PCR product",
          graph.steps["after_pcr"].inputs[0].material, "pcr_product")
    check("The recovered band is physically separate from gel remainder",
          graph.terminals["after_pcr_remainder"].disposition, Disposition.DISCARD)
    check("Private preview lacks a publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
