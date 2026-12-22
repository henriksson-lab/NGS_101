from types import SimpleNamespace
from chemdraw import Construct, Scene, complement_segments, revcomp
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from chemdraw import Segment, feature, oligo
from base_conversion import BasePath
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from illumina import CANONICAL_ARM_READ2, P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry

PCR_PRIMER_EXCEPTIONS = {
    "measure_index_cycles": (
        "Supplementary Protocol 2 (MOESM6, Library preparation note) says only to use qPCR to "
        "choose the final amplification cycle number. It names no primers or qPCR kit, and the "
        "Swift v2.0 guide does not describe this test."),
}

NEURON_DEPOSITS = tuple(
    DepositedReadLayout(run, (('Read 1', 150),),
                        f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={run}&rettype=full&retmode=xml')
    for run in ('SRR7368848', 'SRR7368849')
)


def _conversion_scene(states, label):
    """Representative base sites, not an asserted genomic sequence or duplex."""
    scene = Scene()
    for origin, state in states:
        scene.strand(origin, [Segment(state, state, placeholder=True, length_bp=1)],
                     label=f"{label}: {origin} → {state}", at=0)
    return scene


def ace_path(base: str) -> BasePath:
    """ACE-seq glucosylation, APOBEC3A deamination and PCR readout."""
    if base == "5hmC":
        return BasePath(("5hmC", "5gmC", "5gmC", "C"))
    if base == "5mC":
        return BasePath(("5mC", "5mC", "U", "T"))
    if base == "C":
        return BasePath(("C", "C", "U", "T"))
    raise ValueError("ACE-seq input must be C, 5mC or 5hmC")

ACE_QC_PRIMERS = (
    ("lambda control forward", "AAAGGCCACTATCAGGCAGCTTTGT"),
    ("lambda control reverse", "GAAGAAATGTTTCCTGTAATGGAAGATG"),
    ("T4 control forward", "AGCTTATTTGAAATTAACTGGGTTG"),
    ("T4 control reverse", "TCTTCTCCAGAATAAATGAATTTACCT"),
)


def _ace_oligos():
    return tuple(oligo(name, (Segment(name, seq),)) for name, seq in ACE_QC_PRIMERS)



DEFINITION = SimpleNamespace(
        title="ACE-seq — APOBEC-coupled epigenetic sequencing",
        doi="10.1038/nbt.4204", source="Schutsky et al., Nature Biotechnology (2018)",
        summary="β-GT protects 5hmC before APOBEC3A deaminates C and 5mC, giving a bisulfite-free readout in which only original 5hmC remains C.",
        sequencing="The defining experiment used single-end NextSeq sequencing of Accel Methyl-NGS libraries.", notes="01_ace_seq.html",
        caveat="INFERRED — Swift guide v2.0 supplies the staged Accel workflow and prints the full-length Set A P5 and P7 adapters, but not the truncated adapter bodies. The model draws each truncated adapter as the insert-proximal arm of the printed full-length adapter on its side (Adapter 1: Read 2 arm; Adapter 2: Read 1 arm), the minimum the indexing primers need; truncation boundaries, the Adapter 2 partner strand and the study kit revision are not printed. The supplement publishes four spike-in QC primers, shown below; these assay conversion controls and do not construct the library. The main Methods specify single-end NextSeq 500 using a 150-cycle kit; the actual acquisition mask is unassigned. Deamination leaves U at original C/5mC positions; T is the PCR readout.")

SWIFT_MANUAL = (
    "Swift Accel-NGS Methyl-Seq DNA Library Kit v2.0, pp. 2, 11–12 and 18–20; "
    "catalogues 30024 and 36024; study revision unassigned"
)

# Swift v2.0 Appendix D prints the full-length adapters (p. 18).  The P7 adapter
# begins 5'-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-[index]; the P5 adapter ends
# ...ACACTCTTTCCCTACACGACGCTCTTCCGATCT.  The guide does not print the truncated
# Adapter 1 and Adapter 2 bodies.  INFERRED (scope: this model): each truncated
# adapter carries the insert-proximal arm of the full-length adapter on its side,
# because the indexing primers must find those arms in the first PCR cycles.
# The 5'/3' truncation boundaries beyond these arms are not printed.
SWIFT_ADAPTER1_ARM = CANONICAL_ARM_READ2
SWIFT_ADAPTER2_ARM = revcomp(TRUSEQ_READ1)
SWIFT_P7_SHARED = revcomp(P7_RC[2:])
INDEX_PLACEHOLDER = feature("ace_sample_index", "sample_index", "unknown")

FINAL_LIBRARY = Construct([
    Segment("Set A P5 arm", TRUSEQ_P5_FULL, inferred=True),
    role("PCR copy of ACE-treated insert", inferred=True),
    role("Adaptase tail copy", inferred=True),
    Segment("Set A shared Read 2 arm sequence", revcomp(TRUSEQ_READ2)[1:], inferred=True),
    role("Unassigned study index", inferred=True,
         molecular_feature=INDEX_PLACEHOLDER),
    role("Variant-specific bases next to the index", inferred=True),
    Segment("Shared Set A P7 arm sequence", P7_RC[2:], inferred=True),
], name="ACE-seq Set A library (representative model)")
SEQ_PRIMERS = ()
SPEC = SimpleNamespace(
    TITLE=DEFINITION.title, NOTES=DEFINITION.notes,
    SOURCE=f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.source}</a>. Publisher Supplementary Protocol 2 (MOESM6).',
    SUMMARY=DEFINITION.summary, CAVEAT=DEFINITION.caveat,
    FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=SEQ_PRIMERS,
    FINAL_CAPTION="INFERRED — representative Set A library with shared P5 and P7 regions; native adapter assignments and insert length remain open.",
    SEQUENCING_INTRO=DEFINITION.sequencing, READ_LENGTHS=None,
    SEQUENCING_ENDING=DEFINITION.sequencing,
    SEQUENCING_UNAVAILABLE="Exact study kit revision, index member, occupied primer footprints and acquisition mask remain open.",
    oligos=_ace_oligos,
)

def _conversion_graph(definition, final: Construct, primers: tuple) -> ProtocolGraph:
    """ACE-seq declarations; delegated kit steps do not imply known end geometry."""
    source = f'{definition.source}; doi:{definition.doi}; Supplementary Protocol 2'
    graph = ProtocolGraph(definition.title, authority=source)
    initial_state = _conversion_scene(tuple((b, b) for b in ('C', '5mC', '5hmC')), 'genomic sites')
    dna = graph.input('genomic_dna', 'genomic DNA', MaterialKind.BIOLOGICAL, state=initial_state, primary=True)
    controls = graph.input('conversion_controls', 'methylated lambda and T4-hmC controls', MaterialKind.MOLECULAR)
    graph.annotate(SourceDiscrepancy(
        'conversion_controls', 'Spike-in quantity differs between sources',
        (SourceClaim('Main Methods, PMC6453757 JATS line118', '0.5% total by mass'),
         SourceClaim('Publisher MOESM6 Supplementary Protocol2 Materials, line1307', '0.5% (w/w) of each control')),
        model_choice='The graph records the presence of methylated lambda and T4-hmC controls without selecting a quantity.',
        evidence='The defining article and its publisher supplement state different total versus per-control quantities.',
        uncertainty='The amount used for each experiment remains unresolved.'))
    shear = graph.input('shearing_condition', 'Covaris shearing to approximately 300 bp', MaterialKind.CONDITION)
    fragmented = graph.product('fragmented_dna', 'sheared sample and controls', MaterialKind.MOLECULAR, state=initial_state)
    graph.react('fragment', 'Shear genomic DNA and spike-in controls', StepKind.FRAGMENTATION,
                ((dna, InputRole.TEMPLATE), (controls, InputRole.SPIKE_IN), (shear, InputRole.CONDITION)), (fragmented,))
    beta_gt = graph.input('beta_gt', 'T4 beta-glucosyltransferase', MaterialKind.CATALYST)
    udp_glucose = graph.input('udp_glucose', 'UDP-glucose', MaterialKind.CONDITION)
    protected_state = _conversion_scene(tuple((b, ace_path(b).states[1]) for b in ('C', '5mC', '5hmC')), 'after beta-GT')
    protected = graph.product('glucosylated_dna', '5hmC-glucosylated DNA', MaterialKind.MOLECULAR, state=protected_state)
    graph.react('glucosylate_5hmc', 'Glucosylate 5hmC', StepKind.CHEMICAL_CONVERSION,
                ((fragmented, InputRole.TEMPLATE), (beta_gt, InputRole.CATALYST), (udp_glucose, InputRole.CONDITION)), (protected,))
    denaturing = graph.input('denaturing_condition', 'DMSO, heat denaturation and snap freezing', MaterialKind.CONDITION)
    denatured = graph.product('denatured_dna', 'denatured protected DNA (representative base sites)', MaterialKind.MOLECULAR, state=protected_state)
    graph.react('denature', 'Denature and snap freeze before A3A addition', StepKind.THERMAL_TREATMENT,
                ((protected, InputRole.TEMPLATE), (denaturing, InputRole.CONDITION)), (denatured,))
    apobec = graph.input('apobec3a', 'APOBEC3A', MaterialKind.CATALYST)
    ramp = graph.input('a3a_conditions', 'MES/Tween buffer and 4–50 °C temperature ramp', MaterialKind.CONDITION)
    treated_state = _conversion_scene(tuple((b, ace_path(b).states[-2]) for b in ('C', '5mC', '5hmC')), 'deamination before library construction')
    treated = graph.product('ace_treated_dna', 'C/5mC-deaminated protected DNA', MaterialKind.MOLECULAR, state=treated_state)
    graph.react('apobec_deamination', 'Deaminate C and 5mC to U', StepKind.CHEMICAL_CONVERSION,
                ((denatured, InputRole.TEMPLATE), (apobec, InputRole.CATALYST), (ramp, InputRole.CONDITION)), (treated,))
    cleanup = graph.input('conversion_cleanup_kit', 'Zymo Oligo Clean and Concentrator', MaterialKind.SELECTION)
    recovered = graph.product('recovered_converted_dna', 'purified converted DNA', MaterialKind.MOLECULAR, state=treated_state)
    graph.react('conversion_cleanup', 'Purify converted DNA before library construction (recovery boundary)', StepKind.GENERIC,
                ((treated, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)), (recovered,), changes_molecule=False)
    adaptase = graph.input('adaptase', 'Adaptase reagent and truncated adapter 1',
                           MaterialKind.CONDITION, source=SWIFT_MANUAL)
    inserts = [
        Segment("Unknown 5′ genomic flank", "X" * 5, placeholder=True),
        Segment("Selected deaminated C position", "U", bottom="A", inferred=True,
                note="Physical DNA uracil before PCR"),
        Segment("Unknown 3′ genomic flank", "X" * 5, placeholder=True),
    ]
    adaptase_tail = Segment("Adaptase low-complexity tail (about 8 nt on average; composition not printed)",
                            "X" * 8, placeholder=True)
    adapter_one = Segment("INFERRED truncated Adapter 1 Read 2 arm (Swift P7 adapter arm)",
                          SWIFT_ADAPTER1_ARM, inferred=True)
    adapted_view = Scene()
    adapted_view.strand("original ACE-treated strand", (*inserts, adaptase_tail, adapter_one),
                        label="INFERRED — Swift v2.0 Adaptase product")
    adapted_view.junction("original ACE-treated strand", adaptase_tail.name, adapter_one.name,
                          "Reported tail-to-adapter attachment")
    adapted = graph.product('adapted', 'Guide-reference DNA carrying a tail and truncated Adapter 1',
                            MaterialKind.MOLECULAR, state=adapted_view, inferred=True)
    graph.react('adaptase_attach', 'INFERRED selected uracil class — attach a 3′ tail and truncated Adapter 1',
                StepKind.CHEMICAL_CONVERSION,
                ((recovered, InputRole.TEMPLATE), (adaptase, InputRole.CONDITION)),
                (adapted,), source=SWIFT_MANUAL)
    extension_primer = graph.input('extension_primer', 'Truncated adapter 1 extension primer',
                                  MaterialKind.OLIGO, source=SWIFT_MANUAL,
                                  inferred=True,
                                  state=Construct(complement_segments([adapter_one])))
    extension_enzyme = graph.input('extension_enzyme', 'Swift extension enzyme',
                                  MaterialKind.CATALYST, source=SWIFT_MANUAL)
    copied_insert = complement_segments(inserts)
    primer_region, = extension_primer.state.segments
    tail_copy, = complement_segments([adaptase_tail])
    def extension_duplex():
        view = Scene()
        view.strand('original ACE-treated strand', (*inserts, adaptase_tail, adapter_one))
        view.junction('original ACE-treated strand', adaptase_tail.name, adapter_one.name,
                      'Retained tail-to-adapter attachment')
        view.anneal('new Adapter 1 extension strand', (primer_region, tail_copy, *copied_insert),
                    to='original ACE-treated strand', pair=(copied_insert[1].name, inserts[1].name))
        return view

    copied_view = extension_duplex()
    extended = graph.product('extended_dna', 'Adapter 1 primer extension product',
                             MaterialKind.MOLECULAR, state=copied_view)
    graph.react('adapter_extension', 'INFERRED — copy the selected uracil-containing DNA from Adapter 1',
                StepKind.EXTENSION,
                ((adapted, InputRole.TEMPLATE), (extension_primer, InputRole.STRUCTURAL),
                 (extension_enzyme, InputRole.CATALYST)), (extended,), source=SWIFT_MANUAL)
    extension_beads = graph.input('post_extension_beads', 'Swift post-extension bead recovery',
                                  MaterialKind.SELECTION, source=SWIFT_MANUAL)
    recovered_extension = graph.product('post_extension_eluate', 'Recovered post-extension DNA eluate',
                                        MaterialKind.MOLECULAR, state=extended.state)
    extension_reject = graph.product('post_extension_reject', 'Removed post-extension fractions',
                                      MaterialKind.WASTE)
    graph.react('recover_extension_eluate', 'Recover the guide-reference DNA eluate before ligation',
                StepKind.CLEANUP,
                ((extended, InputRole.TEMPLATE), (extension_beads, InputRole.SELECTION)),
                (recovered_extension, extension_reject), changes_molecule=False, source=SWIFT_MANUAL)
    graph.discard(extension_reject, 'Removed during bead recovery. Class-specific carryover is unassigned.')
    graph.declare_reviewed_scope((extension_beads.id, 'recover_extension_eluate'), SWIFT_MANUAL)
    adapter_view = Scene()
    adapter_two_region = Segment('INFERRED truncated Adapter 2 Read 1 arm (complement of the Swift P5 adapter end)',
                                 SWIFT_ADAPTER2_ARM, inferred=True)
    adapter_view.strand('adapter 2 ligating strand', [adapter_two_region],
                        label='INFERRED ligating strand; any partner strand and native ends are not printed')
    ligation_source = 'Swift Accel-NGS Methyl-Seq v2.0, workflow and steps 14–16'
    ligation_mix = graph.input('ligation_mix', 'Guide premix of Buffer B1, Reagent B2 and Enzyme B3',
                               MaterialKind.MOLECULAR, source=ligation_source)
    adapter2 = graph.product('adapter2', 'Truncated Adapter 2 contribution of the ligation mix',
                             MaterialKind.ADAPTER, state=adapter_view, source=ligation_source)
    ligase = graph.product('ligation_enzyme', 'Enzyme B3 contribution of the ligation mix',
                           MaterialKind.CATALYST, source=ligation_source)
    ligation_buffer = graph.product('ligation_buffer', 'Buffer B1 contribution of the ligation mix',
                                    MaterialKind.CONDITION, source=ligation_source)
    graph.react('ligation_mix_components', 'Identify the co-present functions of the guide premix',
                StepKind.GENERIC, ((ligation_mix, InputRole.TEMPLATE),),
                (adapter2, ligase, ligation_buffer), changes_molecule=False,
                source=ligation_source)
    ligation_program = graph.input('ligation_program', '25 °C for 15 minutes, then hold at 4 °C',
                                   MaterialKind.CONDITION, source=ligation_source)
    graph.declare_reviewed_scope(
        (ligation_mix.id, 'ligation_mix_components', ligation_program.id), ligation_source)
    original = recovered_extension.state.strands['original ACE-treated strand']
    copy = recovered_extension.state.strands['new Adapter 1 extension strand']
    precursor = Scene()
    precursor.strand('original ACE-treated strand', original.segs,
                     label='Retained original with truncated Adapter 1')
    precursor.junction('original ACE-treated strand', original.segs[-2].name,
                       original.segs[-1].name, 'Retained tail-to-adapter attachment')
    precursor.anneal('new Adapter 1 extension strand', (*copy.segs, adapter_two_region),
                      to='original ACE-treated strand',
                      pair=(copied_insert[1].name, inserts[1].name),
                      unpaired=(copy.segs[0].name, adapter_two_region.name),
                      label='INFERRED — retained complementary copy with Adapter 2')
    precursor.note('new Adapter 1 extension strand',
                   'Swift v2.0 places Adapter 2 on this copied strand. Its arm is inferred from the '
                   'printed P5 adapter; the guide does not print the adapter partner or seal.')
    ligated = graph.product('ligated_dna', 'Copied strand with truncated adapter 2',
                            MaterialKind.MOLECULAR, state=precursor)
    graph.react('bottom_strand_ligation', 'Guide reference — add ligation mix to the recovered extension eluate',
                StepKind.LIGATION,
                ((recovered_extension, InputRole.TEMPLATE), (adapter2, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (ligation_buffer, InputRole.CONDITION),
                 (ligation_program, InputRole.CONDITION)), (ligated,),
                geometry=AdapterLigationGeometry.unavailable(
                    'The Swift guide gives the strand and stage but does not establish a native '
                    'ligating register for these study molecules.', recovered_extension.state, adapter2.state),
                source=SWIFT_MANUAL)
    workup_source = 'Swift v2.0, Appendix C, Post-Ligation Clean-Up for genomic DNA'
    ligation_beads = graph.input('post_ligation_beads', 'Guide 1.0× bead recovery for genomic DNA',
                                 MaterialKind.SELECTION, source=workup_source)
    ligation_eluant = graph.input('post_ligation_eluant', 'Guide 20 µL Low EDTA TE',
                                  MaterialKind.CONDITION, source=workup_source)
    cleaned_ligation = graph.product('cleaned_ligation', 'Recovered ligated precursor for indexing PCR',
                                     MaterialKind.MOLECULAR, state=ligated.state)
    post_ligation_waste = graph.product('post_ligation_waste', 'Removed bead-workup fractions',
                                        MaterialKind.WASTE)
    graph.react('clean_ligation', 'Guide reference — elute the genomic DNA ligation product from beads',
                StepKind.CLEANUP,
                ((ligated, InputRole.TEMPLATE), (ligation_beads, InputRole.SELECTION),
                 (ligation_eluant, InputRole.CONDITION)),
                (cleaned_ligation, post_ligation_waste), changes_molecule=False, source=workup_source)
    graph.discard(post_ligation_waste, 'Separated bead-cleanup fractions; carryover unassigned.')
    qc_source = 'Published ACE-seq Supplementary Protocol 2, Library preparation, lines 1462–1465'
    qc_aliquot = graph.product('index_cycle_sample', 'Analytical sample from the cleaned ligation',
                               MaterialKind.QC, state=cleaned_ligation.state)
    production = graph.product('retained_indexing_precursor', 'Retained ligated DNA for indexing',
                               MaterialKind.MOLECULAR, state=cleaned_ligation.state)
    graph.react('allocate_cycle_test', 'Reserve a qPCR sample before final amplification',
                StepKind.SPLIT, ((cleaned_ligation, InputRole.TEMPLATE),),
                (production, qc_aliquot), changes_molecule=False, source=qc_source)
    cycle_selection = graph.product('selected_index_cycles', 'qPCR-selected number of final amplification cycles',
                                    MaterialKind.CONDITION)
    assayed = graph.product('index_cycle_qpcr_product', 'Assayed qPCR aliquot', MaterialKind.QC)
    qf = graph.input('index_cycle_qpcr_forward', 'Analytical qPCR forward primer; order open', MaterialKind.OLIGO)
    qr = graph.input('index_cycle_qpcr_reverse', 'Analytical qPCR reverse primer; order open', MaterialKind.OLIGO)
    qp = graph.input('index_cycle_qpcr_polymerase', 'Analytical qPCR enzyme; identity open', MaterialKind.CATALYST)
    graph.react('measure_index_cycles', 'Use qPCR to choose the production amplification cycle count',
                StepKind.PCR, ((qc_aliquot, InputRole.TEMPLATE), (qf, InputRole.STRUCTURAL),
                               (qr, InputRole.STRUCTURAL), (qp, InputRole.CATALYST)),
                (assayed, cycle_selection), source=qc_source,
                geometry=PCRGeometry.unavailable(qc_aliquot.state,
                    reason='Supplementary Protocol 2 specifies an empirical cycle test; its primer orders and binding sites remain open.'))
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Assayed separately from production DNA.'))
    graph.declare_reviewed_scope(('allocate_cycle_test', qf.id, qr.id, qp.id, 'measure_index_cycles'), qc_source)
    p5_state = Construct([Segment("Swift P5 TruSeq LT primer", TRUSEQ_P5_FULL, inferred=True)],
                         name="Swift P5 primer")
    p7_state = Construct([
        Segment("Shared Set A P7 region", SWIFT_P7_SHARED, inferred=True),
        role("Variant-specific bases next to the index", inferred=True),
        role("Unassigned study index", inferred=True, molecular_feature=INDEX_PLACEHOLDER),
        Segment("Set A Read 2 arm primer region", revcomp(SWIFT_ADAPTER1_ARM), inferred=True),
    ], name="Swift Set A P7 primer")
    p5 = graph.product('p5_primer', 'Reference Set A P5 primer (Swift Appendix D)',
                       MaterialKind.OLIGO, inferred=True, state=p5_state)
    p7 = graph.input('p7_primer', 'Indexed Set A P7 primer (Swift Appendix D)', MaterialKind.OLIGO,
                     source=SWIFT_MANUAL, inferred=True, state=p7_state)
    pcr_reference = "Swift v2.0 standard protocol, p. 13, steps 18–21"
    mix = graph.input('indexing_reference_mix', 'Reference prepared Swift Indexing PCR Reaction Mix',
                      MaterialKind.MOLECULAR, inferred=True, source=pcr_reference)
    pcr_enzyme = graph.product('pcr_enzyme', 'Enzyme R3 in the reference reaction mix',
                               MaterialKind.CATALYST, inferred=True)
    remaining = graph.product('indexing_mix_components',
                              'Low EDTA TE, Buffer R1 and Reagent R2 in the same reference mix',
                              MaterialKind.MOLECULAR, inferred=True)
    graph.react('indexing_mix_inventory', 'INFERRED — identify the prepared reagent mix contributions',
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (p5, pcr_enzyme, remaining),
                changes_molecule=False, source=pcr_reference)
    graph.declare_reviewed_scope((mix.id, 'indexing_mix_inventory'), pcr_reference)
    amplified = graph.product('amplified_library', 'Indexed ACE-seq PCR mixture',
                              MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react('index_pcr', 'INFERRED — representative Set A indexed PCR product',
                StepKind.PCR,
                ((production, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (pcr_enzyme, InputRole.CATALYST),
                 (remaining, InputRole.STRUCTURAL), (cycle_selection, InputRole.CONDITION)), (amplified,),
                geometry=StrandPCRGeometry(
                    production.state,
                    (PCRStrandContact('new Adapter 1 extension strand', 'p5_primer', p5_state,
                                      len(SWIFT_ADAPTER2_ARM)),
                     PCRStrandContact('original ACE-treated strand', 'p7_primer', p7_state,
                                      len(SWIFT_ADAPTER1_ARM))),
                    'INFERRED — the Swift Appendix D primers end in the arms inferred for the '
                    'truncated adapters; the index member and variant bases remain unassigned.'),
                source=SWIFT_MANUAL)
    beads = graph.input('library_cleanup', 'Post-PCR bead purification', MaterialKind.SELECTION,
                        source=SWIFT_MANUAL)
    library = graph.product('sequencing_library', 'Purified ACE-seq sequencing library',
                            MaterialKind.LIBRARY, state=amplified.state, inferred=amplified.inferred)
    excluded = graph.product('library_cleanup_residue', 'Post-PCR cleanup residue', MaterialKind.WASTE)
    graph.react('purify_library', 'Purify indexed library', StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (library, excluded), source=SWIFT_MANUAL, changes_molecule=False)
    graph.discard(excluded, 'Physical cleanup fraction outside the recovered library.')
    run_source = "Schutsky et al., published ACE-seq Methods, PMC6453757 line 118"
    platform = graph.input('nextseq_platform', 'Illumina NextSeq 500, single-end mode',
                           MaterialKind.CONDITION, source=run_source)
    submitted = graph.product('submitted_ace_library', 'Purified library submitted for sequencing',
                              MaterialKind.LIBRARY, state=library.state, inferred=library.inferred)
    graph.react('submit_ace_library', 'Submit the recovered library for NextSeq sequencing',
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, 'submit_ace_library', submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(acquired_roles=('Read 1',),
        deposited_reads=NEURON_DEPOSITS,
        limitation=SPEC.SEQUENCING_UNAVAILABLE +
        ' The source reports single-end NextSeq 500 with a 150-cycle kit. Acquired cycle mask remains open.'))
    graph.declare_reviewed_scope((
        'genomic_dna', 'conversion_controls', 'shearing_condition', 'fragment',
        'beta_gt', 'udp_glucose', 'glucosylate_5hmc', 'denaturing_condition',
        'denature', 'apobec3a', 'a3a_conditions', 'apobec_deamination',
        'conversion_cleanup_kit', 'conversion_cleanup',
    ), source)
    graph.declare_reviewed_scope((
        'adaptase', 'adaptase_attach', 'extension_primer', 'extension_enzyme',
        'adapter_extension', 'adapter2', 'ligation_enzyme', 'ligation_buffer', 'bottom_strand_ligation',
        'post_ligation_beads', 'post_ligation_eluant', 'clean_ligation', 'p5_primer', 'p7_primer', 'pcr_enzyme', 'index_pcr', 'library_cleanup',
        'purify_library', 'sequencing_library',
    ), SWIFT_MANUAL)
    return graph.require_publishable()


def protocol_graph():
    d = DEFINITION
    final = SPEC.FINAL_LIBRARY
    primers = SPEC.SEQ_PRIMERS
    return _conversion_graph(d, final, primers)
SPEC.protocol_graph = protocol_graph
