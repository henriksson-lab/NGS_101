"""Private molecular geometry for the custom oligos in CATCH-IT §3.2."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head, info
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal
import seqprimers as sp

PAGE_FILE = 'catch-it.html'
HISTORICAL_PE = ("https://support-docs.illumina.com/SHARE/AdapterSequences/"
                 "Content/OligoSeqsPairedEndDNA.htm")
READOUT = (
    sp.custom("Read 1", "PE Read 1 Sequencing Primer", TRUSEQ_READ1, HISTORICAL_PE),
    sp.custom("Read 2", "PE Read 2 Sequencing Primer", PE_READ2_PRIMER, HISTORICAL_PE),
)

ADAPTER_1 = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"
ADAPTER_2 = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"

# Section 3.2 prints a penultimate phosphorothioate in each oligo, and
# a 5′ phosphate only on adapter 1. The strings encode base identity.
STEM_LENGTH = max(
    length for length in range(1, len(ADAPTER_1) + 1)
    if revcomp(ADAPTER_1[:length]) == ADAPTER_2[-length - 1:-1]
)


def adapter_scene():
    """Anneal the maximal complementary stem, leaving both forks and 3′ dT."""
    sc = Scene()
    sc.strand("PE adapter 1", [
        Segment("adapter 1 stem", ADAPTER_1[:STEM_LENGTH]),
        Segment("adapter 1 arm", ADAPTER_1[STEM_LENGTH:]),
    ], mod5="P")
    sc.anneal("PE adapter 2", [
        Segment("adapter 2 arm", ADAPTER_2[:-STEM_LENGTH - 1]),
        Segment("adapter 2 stem", ADAPTER_2[-STEM_LENGTH - 1:-1]),
        Segment("3′ dT", ADAPTER_2[-1:]),
    ], to="PE adapter 1", pair=("adapter 2 stem", "adapter 1 stem"),
              unpaired=("adapter 2 arm",))
    return sc


def ligated_scene():
    """Both adapter copies joined to one representative chromatin duplex."""
    def parts():
        return [
            Segment("adapter 2 fork", ADAPTER_2[:-STEM_LENGTH - 1]),
            Segment("adapter 2 stem", ADAPTER_2[-STEM_LENGTH - 1:-1]),
            Segment("adapter 2 dT", ADAPTER_2[-1:]),
            Segment("chromatin insert", "N" * 25, placeholder=True),
            Segment("insert dA", "A"),
            Segment("adapter 1 stem", ADAPTER_1[:STEM_LENGTH]),
            Segment("adapter 1 fork", ADAPTER_1[STEM_LENGTH:]),
        ]

    sc = Scene()
    sc.strand("ligated strand", parts())
    sc.anneal("reciprocal ligated strand", parts(), to="ligated strand",
              pair=("chromatin insert", "chromatin insert"),
              unpaired=("adapter 2 fork", "adapter 1 fork"))
    for strand in sc.strands:
        sc.junction(strand, "adapter 2 dT", "chromatin insert")
        sc.junction(strand, "insert dA", "adapter 1 stem")
    return sc


def primer_extension_sites():
    """Calculate the two ordered priming intervals on the chemical strands."""
    initial_site = "A" + ADAPTER_1
    if not PE_PCR_PRIMER_2.endswith(revcomp(initial_site)):
        raise ValueError("Reverse primer does not pair across the initial adapter junction")
    # Reverse-primer copying creates the complement of the adapter 2 arm.
    copied_site = revcomp(ADAPTER_2)
    if not TRUSEQ_P5_FULL.endswith(revcomp(copied_site)):
        raise ValueError("Forward primer does not pair to the copied adapter 2")
    return initial_site, copied_site



def primer_extensions():
    """Track copying through both ordered 3′ PCR contacts."""
    native = Construct(ligated_scene().strands["ligated strand"].segs,
                       name="Representative adapter-ligated strand")
    initial_site, copied_site = primer_extension_sites()
    reverse = PrimerExtension(
        native, Construct([Segment("PE reverse PCR primer", PE_PCR_PRIMER_2)],
                          name="PE reverse PCR primer"),
        len(initial_site), "Reverse primer on the ligated native strand.")
    forward = PrimerExtension(
        reverse.product("Copy from PE reverse primer"),
        Construct([Segment("PE forward PCR primer", TRUSEQ_P5_FULL)],
                  name="PE forward PCR primer"),
        len(copied_site), "Forward primer on the first PCR copy.")
    return reverse, forward


def final_library():
    return primer_extensions()[1].product("Amplified CATCH-IT PE library")


def protocol_graph():
    graph = ProtocolGraph('CATCH-IT downstream library preparation',
                          authority='Teves et al. 2012, §§3.6–3.7 and Figure 7.4')
    template = graph.input('ligation_eluate', 'Recovered PE adapter-ligated DNA',
                           MaterialKind.MOLECULAR, state=ligated_scene(), primary=True)
    premix = graph.input('pcr_stock', 'Chapter §3.7 Phusion PCR master mix', MaterialKind.MOLECULAR)
    forward = graph.product('forward', 'Chapter §3.2 forward PCR primer', MaterialKind.OLIGO,
                            state=Construct([Segment('Forward primer', TRUSEQ_P5_FULL)]))
    reverse = graph.product('reverse', 'Chapter §3.2 reverse PCR primer', MaterialKind.OLIGO,
                            state=Construct([Segment('Reverse primer', PE_PCR_PRIMER_2)]))
    polymerase = graph.product('phusion_mix', 'Phusion HF polymerase from the PCR master mix',
                                MaterialKind.CATALYST)
    dntps = graph.product('pcr_dntps', 'dNTPs from the PCR master mix', MaterialKind.MOLECULAR)
    buffer = graph.product('pcr_buffer', 'HF buffer and water from the PCR master mix',
                           MaterialKind.CONDITION)
    graph.react('pcr_components', 'Identify the contributions of the master mix',
                StepKind.GENERIC, ((premix, InputRole.TEMPLATE),),
                (forward, reverse, polymerase, dntps, buffer), changes_molecule=False)
    initial_site, copied_site = primer_extension_sites()
    landing = StrandPCRGeometry(
        template.state, (PCRStrandContact('ligated strand', reverse.id, reverse.state, len(initial_site)),),
        'On the represented ligated strand, the reverse primer contacts the adapter junction. '
        'The forward contact arises on a complementary copy after this extension.')
    first_copy, = landing.bindings()
    reciprocal = PrimerExtension(
        first_copy.product("Copy from PE reverse primer"), forward.state, len(copied_site),
        "Forward primer on the first PCR copy.")
    amplified = graph.product('amplified', 'Adapter-bearing DNA after PCR', MaterialKind.MOLECULAR,
                              state=reciprocal.product("Amplified CATCH-IT PE library"), inferred=True)
    graph.react('amplify', 'INFERRED — Amplify the ligation eluate for 12–18 cycles', StepKind.PCR,
                ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (dntps, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION)), (amplified,),
                geometry=landing)
    beads = graph.input('ampure', 'AMPure XP post-PCR cleanup', MaterialKind.SELECTION)
    eluate = graph.product('cleaned_library', 'Recovered amplified DNA', MaterialKind.MOLECULAR,
                           state=amplified.state, inferred=True)
    waste = graph.product('cleanup_waste', 'Separated cleanup fractions', MaterialKind.WASTE)
    graph.react('post_pcr_cleanup', 'Recover amplified library by bead cleanup', StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (eluate, waste))
    graph.discard(waste, 'Outside the retained library eluate.')
    qc_source = 'CATCH-IT chapter, §3.7 steps 3–4.'
    gel_sample = graph.product('gel_sample', 'Analytical library aliquot for agarose gel',
                               MaterialKind.QC, state=eluate.state)
    concentration_sample = graph.product('concentration_sample', 'Analytical library aliquot for quantification',
                                         MaterialKind.QC, state=eluate.state)
    retained = graph.product('library_before_loading', 'Retained CATCH-IT library after analytical sampling',
                             MaterialKind.MOLECULAR, state=eluate.state, inferred=True)
    graph.react('assay_allocation', 'Allocate recovered library to the gel and concentration assays',
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),),
                (retained, gel_sample, concentration_sample), changes_molecule=False, source=qc_source)
    gel = graph.input('agarose_gel', '2% agarose gel with ethidium bromide',
                      MaterialKind.CONDITION, source=qc_source)
    gel_result = graph.product('checked_gel', 'Library detected on the analytical gel', MaterialKind.QC)
    graph.react('check_gel', 'Check the library size distribution on an agarose gel',
                StepKind.GENERIC, ((gel_sample, InputRole.TEMPLATE), (gel, InputRole.CONDITION)),
                (gel_result,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(gel_result.id, Disposition.QC, 'Analytical gel material.'))
    assay = graph.input('concentration_assay', 'Fluorescence assay or Illumina qPCR; selected option unresolved',
                        MaterialKind.CONDITION, source=qc_source)
    used_sample = graph.product('analytical', 'Assayed concentration aliquot', MaterialKind.QC)
    concentration = graph.product('concentration', 'Measured DNA concentration', MaterialKind.CONDITION)
    graph.react('quantify_library', 'Measure library concentration',
                StepKind.GENERIC, ((concentration_sample, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                (used_sample, concentration), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(used_sample.id, Disposition.QC, 'Analytical concentration aliquot.'))
    dilution = graph.input('loading_dilution', 'Loading dilution conditions; exact dilution unresolved',
                           MaterialKind.CONDITION, source=qc_source)
    library = graph.product('library', 'Diluted CATCH-IT library prepared for loading',
                            MaterialKind.LIBRARY, state=retained.state, inferred=retained.inferred)
    graph.react('prepare_loading', 'Dilute the retained library using the measured concentration',
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
                                   (dilution, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=qc_source)
    acquisition_source = 'CATCH-IT chapter, Figure 7.4 and Library analysis §4'
    instrument = graph.input('hiseq_2000', 'Illumina HiSeq 2000, one lane per sample',
                             MaterialKind.CONDITION, source=acquisition_source)
    submitted = graph.product('submitted_library', 'CATCH-IT library submitted for paired acquisition',
                              MaterialKind.LIBRARY, state=library.state, inferred=library.inferred)
    graph.react('submit_library', 'Submit the diluted library to one HiSeq 2000 lane',
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), acquisition_source)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'Map jointly to the Drosophila genome with Novoalign.',
                   'Read 2': 'Map jointly to the Drosophila genome with Novoalign.'},
        limitation='Figure 7.4 reports paired-end HiSeq 2000 acquisition. '
                   'Study-specific sequencing primers and cycle counts remain open.',
    ))
    graph.add_source_item(SourceItem(
        'scope', 'Prepared ligation eluate is an input to this downstream component.',
        'The full upstream library and linked Illumina quantification methods remain open.',
    ))
    return graph


def render_page():
    initial_site, copied_site = primer_extension_sites()
    reverse, forward = primer_extensions()
    return "".join([
        head("CATCH-IT"),
        '<main class="wrap"><h1>CATCH-IT library preparation</h1>',
        '<p><a href="01_catch-it-ngs-preparation.html">Research notes</a></p>',
        info("Private preview of adapter geometry derived from Teves et al. 2012, "
             "sections 3.2–3.7. The chromatin insert is representative."),
        panel(adapter_scene().rows(), caption="Annealed paired-end adapter"),
        panel(ligated_scene().rows(), caption="Adapters ligated to the dA-tailed insert"),
        info("The chapter transfers the bead-purified ligation eluate into Phusion HF PCR "
             "with the two printed primers, dNTPs and HF buffer. It specifies 12–18 "
             "amplification cycles. Both primer orders carry a terminal phosphorothioate bond."),
        workflow_panel(workflow_from_protocol_graph(protocol_graph(), "submitted_library")),
        panel(reverse.rows(), caption=f"PE reverse primer on the ligated strand ({len(initial_site)} bases paired)"),
        panel(forward.rows(), caption=f"PE forward primer on the first copy ({len(copied_site)} bases paired)"),
        sp.section(
            final_library(), READOUT, heading="Compatible historical paired-end primer sites",
            required_roles=(), show_read_content=False,
            intro="INFERRED — the Illumina legacy PE DNA oligo table gives the matching "
                  "sequencing primers. The placements show compatibility on the derived "
                  "amplicon. The sequencing-primer stock and read cycle count for the "
                  "chapter's libraries remain unassigned."),
        "</main>",
    ])


def selftest():
    from checks import Check

    check = Check()
    check("The printed adapters pair over a 13-base stem", STEM_LENGTH, 13)
    check("The two ordered primer footprints derive from the ligated product",
          tuple(map(len, primer_extension_sites())), (33, 33))
    read1, read2 = (sp.locate(final_library(), primer) for primer in READOUT)
    check("Legacy paired-end read primers land in opposite orientations",
          [(hit.strand, hit.free5) for hit in (read1, read2)],
          [("bottom", 0), ("top", 0)])
    check("The local preview renders both adapter states",
          "Adapters ligated to the dA-tailed insert" in render_page(), True)
    check.report()
