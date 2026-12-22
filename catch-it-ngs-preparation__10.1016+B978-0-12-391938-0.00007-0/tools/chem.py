"""Private molecular geometry for the custom oligos in CATCH-IT §3.2."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene
from page import head, info
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind, Terminal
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
INSERT = Segment("chromatin insert", "N" * 25, placeholder=True)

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
    sc.overhang("PE adapter 2", "3′ dT", polarity="3-prime", owner="adapter", text="3′ dT")
    return sc


def ligated_scene():
    """Both adapter copies joined to one representative chromatin duplex."""
    def parts():
        return [
            Segment("adapter 2 fork", ADAPTER_2[:-STEM_LENGTH - 1]),
            Segment("adapter 2 stem", ADAPTER_2[-STEM_LENGTH - 1:-1]),
            Segment("adapter 2 dT", ADAPTER_2[-1:]),
            INSERT,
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
                          authority='Teves et al. 2012, §§3.2–3.7 and Figure 7.4')
    source = 'Teves et al. 2012, §§3.2–3.6, custom paired-end library'
    insert = Construct([INSERT], name='Representative Drosophila chromatin insert')
    er_source = 'Teves et al. 2012, §2.6 DNA isolation, §3.3 end repair and §3.4 phenol extraction and column purification'
    isolated = graph.input('isolated_dna', 'Isolated CATCH-IT or input DNA (§2.6); end structure unassigned',
                           MaterialKind.MOLECULAR, primary=True, source=er_source)
    t4_pol = graph.input('t4_dna_polymerase', 'T4 DNA polymerase', MaterialKind.CATALYST, source=er_source)
    klenow_er = graph.input('klenow_end_repair', 'Klenow fragment', MaterialKind.CATALYST, source=er_source)
    pnk = graph.input('t4_pnk', 'T4 polynucleotide kinase', MaterialKind.CATALYST, source=er_source)
    er_dntps = graph.input('end_repair_dntps', 'dNTPs for end filling and trimming',
                           MaterialKind.MOLECULAR, source=er_source)
    er_buffer = graph.input('end_repair_buffer', 'T4 DNA ligase buffer with ATP',
                            MaterialKind.CONDITION, source=er_source)
    er_conditions = graph.input('end_repair_conditions', '20 °C for 30 min', MaterialKind.CONDITION,
                                source=er_source)
    blunt = graph.product('end_repaired_dna', 'Blunt-ended, 5′-phosphorylated chromatin DNA',
                          MaterialKind.MOLECULAR,
                          state=blunt_duplex_scene(insert, five_prime_phosphates=(True, True)))
    graph.react('end_repair', 'Make both insert ends blunt and 5′-phosphorylated', StepKind.END_REPAIR,
                ((isolated, InputRole.TEMPLATE), (t4_pol, InputRole.CATALYST),
                 (klenow_er, InputRole.CATALYST), (pnk, InputRole.CATALYST),
                 (er_dntps, InputRole.NUCLEOTIDES), (er_buffer, InputRole.CONDITION),
                 (er_conditions, InputRole.CONDITION)), (blunt,), source=er_source)
    er_cleanup = graph.input('end_repair_cleanup', 'Phenol/chloroform extraction and MicroSpin S-300 HR column',
                             MaterialKind.SELECTION, source=er_source)
    repaired = graph.product('repaired_dna', 'Purified, blunt-ended, 5′-phosphorylated chromatin DNA',
                             MaterialKind.MOLECULAR, state=blunt.state)
    er_waste = graph.product('end_repair_waste', 'Organic phase and column-retained material',
                             MaterialKind.WASTE)
    graph.react('recover_repaired_dna', 'Recover the end-repaired DNA after extraction', StepKind.CLEANUP,
                ((blunt, InputRole.TEMPLATE), (er_cleanup, InputRole.SELECTION)),
                (repaired, er_waste), source=er_source)
    graph.discard(er_waste, 'Outside the recovered end-repaired DNA.')
    graph.declare_reviewed_scope(
        (isolated.id, t4_pol.id, klenow_er.id, pnk.id, er_dntps.id, er_buffer.id, er_conditions.id,
         'end_repair', er_cleanup.id, 'recover_repaired_dna'), er_source)
    klenow = graph.input('klenow_exo_minus', 'Exonuclease-deficient Klenow fragment',
                         MaterialKind.CATALYST, source=source)
    datp = graph.input('datp', 'dATP for the two 3′ additions', MaterialKind.MOLECULAR, source=source)
    tailed = graph.product('tailed_dna', 'Representative dA-tailed chromatin DNA',
                           MaterialKind.MOLECULAR,
                           state=dA_tailed_scene(dA_tail_only(
                               insert, top_five_prime_phosphate=True, bottom_five_prime_phosphate=True)))
    graph.react('add_da', 'Add one 3′ dA to each strand at opposite ends', StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                 (datp, InputRole.STRUCTURAL)), (tailed,), source=source)
    extraction = graph.input('a_tail_cleanup', 'Phenol extraction and column purification',
                             MaterialKind.SELECTION, source=source)
    selected = graph.product('recovered_tailed_dna', 'Recovered dA-tailed DNA',
                             MaterialKind.MOLECULAR, state=tailed.state)
    discarded = graph.product('a_tail_waste', 'Separated extraction material', MaterialKind.WASTE)
    graph.react('recover_tailed_dna', 'Recover the dA-tailed DNA after extraction', StepKind.CLEANUP,
                ((tailed, InputRole.TEMPLATE), (extraction, InputRole.SELECTION)),
                (selected, discarded), source=source)
    graph.discard(discarded, 'Outside the recovered tailing preparation.')
    adapter = graph.input('annealed_adapter', 'Chapter §3.2 annealed PE adapter stock',
                          MaterialKind.ADAPTER, state=adapter_scene(), source=source)
    ligase = graph.input('pe_ligase', 'Rapid T4 DNA ligase for both insert ends',
                         MaterialKind.CATALYST, source=source)
    ligated = graph.product('ligated_dna', 'Representative DNA ligated to two PE adapters',
                            MaterialKind.MOLECULAR, state=ligated_scene(), inferred=True)
    graph.react('ligate_adapters', 'Join the PE adapters to the dA-tailed insert', StepKind.LIGATION,
                ((selected, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    'cohesive', selected.state, adapter.state,
                    statement='Each insert 3′ dA meets an adapter 3′ dT. The same prepared '
                              'adapter species supplies both ends of this selected molecule.',
                    contact_pairs=tuple((adapter.state.overhangs[0], end)
                                        for end in selected.state.overhangs)),
                source=source)
    separation = graph.input('ligation_cleanup', 'AMPure XP post-ligation cleanup',
                             MaterialKind.SELECTION, source=source)
    template = graph.product('ligation_eluate', 'Recovered PE adapter-ligated DNA',
                             MaterialKind.MOLECULAR, state=ligated.state, inferred=True)
    waste = graph.product('ligation_waste', 'Separated workup material including excess adapter',
                          MaterialKind.WASTE)
    graph.react('recover_ligated_dna', 'Recover ligated DNA for PCR', StepKind.CLEANUP,
                ((ligated, InputRole.TEMPLATE), (separation, InputRole.SELECTION)),
                (template, waste), source=source)
    graph.discard(waste, 'Outside the recovered ligation eluate.')
    graph.declare_reviewed_scope(
        (repaired.id, klenow.id, datp.id, 'add_da', extraction.id, 'recover_tailed_dna',
         adapter.id, ligase.id, 'ligate_adapters', separation.id, 'recover_ligated_dna'), source)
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
    program = graph.input('pcr_program', '98 °C 30 s; 12–18 cycles of 98 °C 10 s, 65 °C 30 s, '
                          '60 °C 30 s; 60 °C 5 min', MaterialKind.CONDITION,
                          source='Teves et al. 2012, §3.7 step 2')
    graph.react('amplify', 'INFERRED — amplify the adapter-ligated DNA with the PE primers', StepKind.PCR,
                ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (dntps, InputRole.NUCLEOTIDES), (buffer, InputRole.CONDITION),
                 (program, InputRole.CONDITION)), (amplified,),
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
    graph.declare_reviewed_scope(
        (premix.id, 'pcr_components', 'amplify', program.id, beads.id, 'post_pcr_cleanup',
         gel.id, 'assay_allocation', 'check_gel', assay.id, 'quantify_library',
         dilution.id, 'prepare_loading'),
        'CATCH-IT chapter §3.7, Phusion amplification, physical recovery, gel and '
        'concentration checks and reported library dilution. The chosen assay and '
        'exact acquisition remain open.')
    graph.sequence(submitted, SequencingPlan(
        library=submitted.state, primers=READOUT,
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='Figure 7.4 reports paired-end HiSeq 2000 acquisition in one lane per sample; '
                   'both mates map jointly to the Drosophila genome with Novoalign. The Illumina '
                   'PE Read 1 and Read 2 primer sites are inferred from the historical Illumina PE '
                   'oligo table. Cycle counts are not stated.',
    ))
    graph.add_source_item(SourceItem(
        'scope', 'Purified end-repaired chromatin is the input to this downstream component.',
        'Upstream chromatin preparation, exact native occupancy and linked Illumina '
        'quantification and acquisition methods remain open.',
    ))
    graph.cover_source_item(SourceCoverage(
        'scope', 'modelled', 'end_repair',
        'Chapter §2.6 isolated DNA now enters §3.3 end repair and §3.4 cleanup. Quail et al. 2008 '
        'is cited for the standard Illumina PE enzymology and PE oligo design; the chapter prints '
        'every custom oligo. The Illumina qPCR quantification option, HiSeq 2000 acquisition and '
        'PE sequencing primers are standard vendor chemistry (user rule 2026-12-20). '
        'CATCH-IT labelling and capture (§2) precede this library component.'))
    return graph


def render_page():
    graph = protocol_graph()
    submitted = graph.materials['submitted_library']
    plan = graph.sequencing[submitted.id]
    initial_site, copied_site = primer_extension_sites()
    reverse, forward = primer_extensions()
    start = graph.materials['repaired_dna']
    route = Workflow(MolecularState('Purified blunt-ended chromatin DNA', tuple(start.state.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('recovered_tailed_dna', 'Add a 3′ dA to each opposite end',
         'The two overhangs prepare the same chromatin insert for ligation.'),
        ('ligation_eluate', 'Ligate the paired-end adapters',
         'Each adapter 3′ dT pairs with an insert dA. The adapter arms supply the PCR contacts.'),
        ('submitted_library', 'Copy and recover the final duplex',
         'The reverse primer binds across the ligation junction. Its copy supplies '
         'the contact for the forward primer.'),
    ):
        output = graph.materials[key]
        state = output.state
        if isinstance(state, Construct):
            state = Scene.duplex(state.segments, label=state.name)
        route.react(title, state.rows(), name=output.label, note=caption)
    from protocol_views import assemble_page, SequencingReadout
    return assemble_page(graph, [
        head("CATCH-IT"),
        '<main class="wrap" data-protocol-complete="true"><h1>CATCH-IT library preparation</h1>',
        info('DNA recovered from CATCH-IT chromatin capture or its input is end repaired, dA-tailed and '
             'ligated to custom paired-end adapters printed in the chapter, then amplified with PE PCR '
             'primers. Paired reads give both ends of each chromatin fragment, so fragment length is '
             'measured. End repair of the isolated DNA is shown in the full workflow. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        '<h2>From the end-repaired DNA to the paired-end library</h2>',
        workflow_panel(route),
        '<details><summary>Full library preparation and analytical aliquots</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')), '</details>',
        SequencingReadout(
            'submitted_library',
            caption='INFERRED — read directions from the historical Illumina PE primer orders',
            note='Read 1 and Read 2 start at opposite edges of the Drosophila insert. Both mates map '
                 'jointly; their separation gives the fragment length.'),
        '<details><summary>Adapter stem and ordered PCR contacts</summary>',
        panel(adapter_scene().rows(), caption="Annealed paired-end adapter"),
        panel(reverse.rows(), caption=f"PE reverse primer on the ligated strand ({len(initial_site)} bases paired)"),
        panel(forward.rows(), caption=f"PE forward primer on the first copy ({len(copied_site)} bases paired)"),
        "</details>",
        '<p class="research-notes"><a href="01_catch-it-ngs-preparation.html">Research notes</a></p></main>',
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
    graph = protocol_graph()
    check('Both insert dA ends check against the adapter dT',
          graph.steps['ligate_adapters'].geometry.cohesive_end_compatibility(), True)
    check("The local preview renders ligation in the connected route",
          "Ligate the paired-end adapters" in render_page(), True)
    page = render_page()
    check("The read-direction diagram follows the retained molecular route",
          page.index("From the end-repaired DNA") < page.index('id="sequencing-readout"'), True)
    check("Publishable graph", graph.publication_problems(), [])
    check.report()
