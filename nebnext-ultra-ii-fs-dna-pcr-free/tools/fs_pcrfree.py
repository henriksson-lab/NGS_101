"""Vendor-revision-owned native molecular declaration."""
from dataclasses import replace
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex,blunt_duplex_scene,dA_tailed_scene
from illumina import P5, P7_RC, STEM_COMPLEMENT, TRIM_SEEN_IN_READ1, TRIM_SEEN_IN_READ2, TRUSEQ_READ1, TRUSEQ_READ2
PCR_PRIMER_EXCEPTIONS = {
    "quantify_library_pcr": (
        "NEB E7630S/L Quant Kit v8.0 June 2023, Introduction and §§1.2–1.5, "
        "identifies one premixed P5/P7 primer stock without printing its orders. "
        "The amplification applies only to the independently allocated quantification sample."
    ),
}
SEQ_PRIMERS=()
ACQUIRED_ROLES=()
SEQUENCING_INTRO=''
SEQUENCING_UNAVAILABLE='NEB does not print the complete UDI–UMI adapter strands; the model draws the standard TruSeq-style arms, inferred. The kit manual specifies no sequencing run.'
SEQUENCING_ENDING='Illumina-compatible source kit endpoint; the kit manual specifies no sequencing run.'
CAVEAT='INFERRED — NEB does not print the complete UDI–UMI adapter strands. The model draws the standard Illumina TruSeq-style full-length adapter arms (P5–i5–Read 1 and Read 2–i7–UMI–P7), which contain NEB’s published trim strings. The i5/i7 windows stay placeholders because no adapter well is selected; the UMI is random. Recommendations are distinguished from an acquired run.'
SHOW_READ_CONTENT=False
I5=feature('sample_i5','sample_index','unknown')
I7=feature('sample_i7','sample_index','unknown')
def ss(label,parts):return molecule(label,tuple(parts))
def endpoint(label,payload,left,right):return Construct((left,*payload,right),name=label)
def recover(graph, key, template, title, action, step_kind, source, elution_buffer, *, companions=()):
    beads = graph.input(key + '_selection', 'Sample Purification Beads or SPRIselect', M.SELECTION)
    retained = graph.product(key + '_retained', title, M.MOLECULAR, state=template.state)
    waste = graph.product(key + '_waste', 'Excluded supernatant and washes', M.WASTE)
    graph.react(key, action, step_kind, ((template, I.TEMPLATE), (beads, I.SELECTION),
                (elution_buffer, I.CONDITION), *((material, I.TEMPLATE) for material in companions)),
                (retained, waste), changes_molecule=False, source=source)
    graph.discard(waste, 'The protocol discards the bulk liquid. The extent of depletion of other species remains open.')
    return retained

def sequence(g,current,endpoint):
 lib=g.product('library','source-qualified sequencing library',M.LIBRARY,state=endpoint)
 g.react('retain_library','Retain recovered library for sequencing',K.GENERIC,((current,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib,SequencingPlan(library=endpoint,limitation=SEQUENCING_UNAVAILABLE))
 return lib

TITLE='NEBNext Ultra II FS DNA PCR-free'
NOTES='01_nebnext-ultra-ii-fs-pcr-free.html'
SOURCE='<a href="https://www.neb.com/en/-/media/nebus/files/manuals/manuale7430_e7435.pdf">NEB E7430/E7435 original v2.0_6/25</a>, selected high-input350bp route; <a href="https://www.neb.com/en/-/media/nebus/files/manuals/manuale7395_e7874_e7876_e7878.pdf">UDI-UMI original v4.0_6/26</a> is a later dated reference.'
SUMMARY='Selected100–500ng/350bp route: coupled FS fragmentation/endprep, native full-length indexed-UMI adapter ligation and two source bead recoveries. No preparation PCR closes the forked ends.'
CAVEAT+=' The 2025 source reports retained single-stranded adapter regions. INFERRED — the named adapter family’s single-base TA ligation defines a local contact; the forked stem is drawn as the standard 12-base TruSeq stem (GATCGGAAGAGC paired with GCTCTTCCGATC) because NEB does not print its stem length.'
FINAL_LIBRARY=None
FINAL_CAPTION='INFERRED — PCR-free forked library with standard P5/P7 adapter arms; NEB does not print the full stems.'
SOURCE_LIMITATION = (
    "The E7430/E7435 manual defines a PCR-free library compatible with Illumina sequencing. "
    "It does not specify a run. The September 2025 and June 2026 UDI–UMI adapter guides give reference settings "
    "of 8 i7 cycles without UMI or 20 with UMI, and 8 i5 cycles in either mode. "
    "Template read lengths are user-defined. The kit schematic leaves "
    "the selected run cycles and exact primer sites open. The 12-base model represents the later "
    "documented adapter family. The February 2021 Set 1 guide instead reports 11 bases and 19 i7 cycles with UMI."
)
EARLY_E7395_GUIDE = (
    "https://www.neb.com/-/media/nebus/files/manuals/manuale7395.pdf"
    "?hash=B328BE928B97FEEC309B4587B73AFE99&rev=6a15de3371b844ba88f1147b9e340b32"
)
E7395_A1_INDEX_READS = ("TTACCGAC", "CGAATACG", "CGTATTCG")
NEB_PCR_FREE_2022 = (
    "https://www.neb.com/en-ca/-/media/nebca/files/cohesiveends_issue_ii_2022.pdf"
    "?rev=cbb9fb21af07499fbe3e4143f7955301&sc_lang=en-ca#page=13"
)
NEB_PCR_FREE_BENCHMARK = 'https://www.neb.com/en/products/e7430-nebnext-ultra-ii-fs-dna-pcr-free-library-prep-kit-for-illumina'
NEB_STANDARD_SEQUENCING = (
    'https://www.neb.com/faqs/do-i-need-to-spike-in-custom-sequencing-primersith-nebnext-'
    'multiplex-oligos-for-illumina-when-sequencing-libraries-made-wunique-dual-index-umi-adaptors-'
    'dna-set-1-on-the-illumina-platforms'
)
ILLUMINA_TRUSEQ_CD = "https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm"
# The defining NEB trim strings omit one or more positions of the standard
# primer windows when the leading dA candidate is left at its unresolved seam.
READ1_COMPATIBLE_WINDOW = revcomp(TRIM_SEEN_IN_READ2[1:])
READ2_COMPATIBLE_WINDOW = revcomp(TRIM_SEEN_IN_READ1[1:])
SEQUENCING_UNAVAILABLE=''
SEQUENCING_ENDING=SOURCE_LIMITATION
UMI=feature('fs_pcrfree_umi','umi','random',note='NEB documents a 12-base UMI 3′ of i7 for this adapter family.')
FS_PROGRAMS={350:(10,37,30,65),450:(8,37,30,65)}
SIZE_SELECT_BEADS_UL={350:65,450:58}

def forked_state(substrate, adapter):
    core, top_a = substrate.strands['top'].segs
    _, bottom_a = substrate.strands['bottom'].segs
    donor_dt = adapter.strands['adapter'].segs[-1]
    left_t = replace(donor_dt, name='left adapter ligating dT')
    right_t = replace(donor_dt, name='right adapter ligating dT')
    scene = Scene()

    def arms(ligating_t, insert_a, *, label_identifiers):
        # The source provides trim windows and relative positions, with offsets,
        # exact ordered stems and terminal sequences unassigned.
        # Standard Illumina TruSeq-style UDI full-length adapter arms, drawn inferred under
        # the 2026-12-20 standard-chemistry rule; NEB does not print the complete strands.
        five = [
            Segment("P5 (standard full-length adapter)", P5, "p5", inferred=True),
            Segment("i5", "N" * 8, "cbc", placeholder=True,
                    feature=I5 if label_identifiers else None),
            Segment("Read 2 read-through tract; Read 1 matches on the complementary copy",
                    READ1_COMPATIBLE_WINDOW, inferred=True),
            ligating_t,
        ]
        three = [
            insert_a,
            Segment("Read 1 read-through tract; partial Read 2 complement",
                    revcomp(READ2_COMPATIBLE_WINDOW), inferred=True),
            Segment("Read 2 arm end (standard adapter)", "C", inferred=True),
            Segment("i7", "N" * 8, "cbc", placeholder=True,
                    feature=I7 if label_identifiers else None),
            Segment("UMI", "N" * 12, "cbc", placeholder=True,
                    feature=UMI if label_identifiers else None),
            Segment("P7 (rc, standard full-length adapter)", P7_RC, "p7", inferred=True),
        ]
        return five, three

    left, right = arms(left_t, top_a, label_identifiers=True)
    opposite_left, opposite_right = arms(right_t, bottom_a, label_identifiers=False)
    partner, = complement_segments((core,))
    scene.strand("top", [*left, core, *right],
                 label="INFERRED — sealed PCR-free strand with regional read-through tracts")
    # Keep both ends forked. Only the genomic fragment and local T:A contacts
    # are positioned as a paired region.
    unpaired = (*opposite_left[:-1], *opposite_right[1:])
    scene.anneal("bottom", [*opposite_left, partner, *opposite_right], "top",
                 pair=(partner.name, core.name), unpaired=tuple(seg.name for seg in unpaired),
                 label="INFERRED — opposite sealed strand")
    for strand, five, insert, three in (
        ("top", left, core, right),
        ("bottom", opposite_left, partner, opposite_right),
    ):
        scene.junction(strand, five[-1].name, insert.name, "Local adapter–insert junction")
        scene.junction(strand, three[0].name, three[1].name, "Local insert–adapter junction")
    scene.note("top", "The later documented adapter design has an 8-base i5 window and an "
               "8-base i7 window followed by a 12-base UMI in the 5′→3′ strand view. "
               "The P5 and P7 arms are the standard TruSeq-style full-length adapter, inferred; "
               "NEB does not print its fork, so the stem is the standard 12-base TruSeq stem.")
    return scene

def adaptor_end():
 sc=Scene()
 # Standard TruSeq-style Y-adapter stem (Read 1 arm 3′ end), inferred under the
 # 2026-12-20 standard-chemistry rule: NEB does not print the UDI–UMI strands.
 stem=Segment('TruSeq-style adapter stem',STEM_COMPLEMENT,inferred=True)
 dt=Segment('ligating dT','T',inferred=True)
 sc.strand('adapter',[stem,dt],label='INFERRED — standard TruSeq stem and 3′ dT end; distal arms omitted')
 partner,=complement_segments((stem,))
 sc.anneal('opposing adapter strand',[partner],to='adapter',pair=(partner.name,stem.name))
 sc.ligation_end('adapter',dt.name,kind='cohesive',polarity='3-prime')
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 dna=g.input('dna','intact genomic DNA; selected 350 bp route',M.BIOLOGICAL,state=Scene.duplex((Segment('source DNA','X'*36,placeholder=True),)),primary=True)
 fs_source = 'NEB E7430/E7435 manual v2.0_6/25, §§1.1.3–1.1.5'
 enzyme = g.input('fs', 'NEBNext Ultra II FS Enzyme Mix', M.CATALYST, source=fs_source)
 buffer = g.input('fs_buffer', 'NEBNext Ultra II FS Reaction Buffer', M.CONDITION, source=fs_source)
 dtt = g.input('fs_dtt', 'DTT for the FS reaction', M.CONDITION, source=fs_source)
 insert = Construct((Segment('fragment', 'X' * 36, placeholder=True),))
 polished = blunt_duplex_scene(insert, label='INFERRED — blunt end-polished fragment class')
 polished.note('top', 'Schematic insert width; exact insert length and 5′ chemistry unassigned.')
 prep = EndPreparedDuplex(insert, five_prime_phosphate=None, overhang_inferred=True)
 ready = dA_tailed_scene(prep, label='INFERRED — opposed 3′ dA tails')
 ready.note('top', 'Schematic insert width; exact length and 5′ chemistry remain unassigned.')
 tailed = g.product('tailed', 'INFERRED — opposed 3′ dA substrate',
                    M.MOLECULAR, state=ready, inferred=True)
 g.react('fragment', 'INFERRED — fragment, repair and A-tail DNA in one FS reaction',
         K.FRAGMENTATION, ((dna, I.TEMPLATE), (enzyme, I.CATALYST),
                           (buffer, I.CONDITION), (dtt, I.CONDITION)),
         (tailed,), source=fs_source)
 g.annotate(DetailView('fragment', 'INFERRED — blunt duplex before dA addition',
                      'The intermediate is represented within the combined FS reaction.',
                      state=polished))
 adapter = g.input('adapter', 'Full-length UDI–UMI adapter (TruSeq-style arms inferred; no well selected)',
                   M.ADAPTER, state=adaptor_end())
 ligase=g.input('ligase','UltraII LigationMasterMix/enhancer;20C15min',M.CATALYST)
 ligated=g.product('ligated','sealed forked DNA with the later documented UDI–UMI architecture',
                  M.MOLECULAR,state=forked_state(tailed.state, adapter.state),inferred=True)
 other=g.product('other_ligation','other/nonlibrary ligation products',M.MOLECULAR)
 g.react('ligate','INFERRED local contact — ligate full-length UDI–UMI adapters',K.LIGATION,((tailed,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST)),(ligated,other),geometry=AdapterLigationGeometry.known(
     'cohesive', tailed.state, adapter.state, statement=
     'The 2025 preparation manual names the coupled End Prep and delegates to the '
     'UDI–UMI adapter sets. Their Rev. 3.0 and 4.0 workflow sections document single-base TA '
     'ligation, supporting the inferred opposing 3′ dA and 3′ dT local contact. NEB does not '
     'print the complete adapter strands; the arms and stem are drawn as the standard TruSeq-style '
     'full-length adapter (inferred). The i5/i7 bases depend on the adapter well, and the UMI is random.'))
 elution = g.input('cleanup_te', '0.1× TE for bead recovery', M.CONDITION)
 first = recover(g, 'cleanup', ligated, '100 µL transferred from the first bead eluate',
                 'Clean the ligation products and retain the first bead eluate', K.CLEANUP,
                 'NEB E7430/E7435 manual v2.0_6/25, §§1.3.1–13', elution, companions=(other,))
 final = recover(g, 'size_select', first, '20 µL transferred from the second bead eluate',
                 'Recover the targeted 350 bp insert class in a second bead eluate', K.SELECTION,
                 'NEB E7430/E7435 manual v2.0_6/25, §§1.3.14–24', elution)
 library=g.product('library','recovered forked PCR-free library',M.LIBRARY,state=final.state)
 qc_source = 'NEB E7430/E7435 manual v2.0_6/25, §1.3.25–26'
 quant = g.product('qpcr_sample', 'Recovered library sample for E7630 qPCR quantification',
                   M.QC, state=final.state)
 sizing = g.product('sizing_sample', '1 µL recovered library for fragment sizing',
                    M.QC, state=final.state)
 g.react('retain_library', 'Allocate independent quantification and sizing samples', K.SPLIT,
         ((final,I.TEMPLATE),),(library,quant,sizing),changes_molecule=False, source=qc_source)
 quant_source = 'NEB E7630S/L Quant Kit v8.0_06/23, Introduction and §§1.2–1.5'
 diluent = g.input('quant_diluent', 'NEBNext Library Quant Dilution Buffer', M.CONDITION,
                   source=quant_source)
 diluted = g.product('diluted_qpcr_sample', 'Independently diluted library sample for analytical PCR',
                     M.QC, state=quant.state)
 g.react('dilute_qpcr_sample', 'Dilute the withdrawn library sample for the quantification range',
         K.GENERIC, ((quant, I.TEMPLATE), (diluent, I.CONDITION)), (diluted,),
         changes_molecule=False, source=quant_source)
 premix = g.input('quant_primer_mix', 'Supplied E7630 Library Quant Primer Mix', M.MOLECULAR)
 mix = g.input('quant_master_mix', 'Supplied E7630 Library Quant Master Mix', M.MOLECULAR)
 prepared = g.product('prepared_quant_mix', 'Quantification master mix with primers',
                      M.MOLECULAR)
 g.react('prepare_quant_mix', 'Combine supplied primer mix and quantification master mix',
         K.GENERIC, ((mix,I.TEMPLATE),(premix,I.STRUCTURAL)), (prepared,),
         changes_molecule=False)
 sample_mix = g.product('sample_quant_mix', 'Prepared mix for the library-sample well',
                        M.MOLECULAR)
 standard_mix = g.product('standard_quant_mix', 'Prepared mix for the separate standard wells',
                          M.MOLECULAR)
 reserve = g.product('quant_mix_reserve', 'Remaining prepared quantification mix',
                     M.MOLECULAR)
 g.react('allocate_quant_mix', 'Allocate the same prepared mix to distinct wells',
         K.SPLIT, ((prepared,I.TEMPLATE),), (sample_mix,standard_mix,reserve),
         changes_molecule=False)
 g.mark_terminal(Terminal(reserve.id, Disposition.STORED, 'Remaining prepared master mix.'))
 forward = g.product('quant_p5_primer', 'P5-targeting primer in the sample aliquot', M.OLIGO)
 reverse = g.product('quant_p7_primer', 'P7-targeting primer in the sample aliquot', M.OLIGO)
 polymerase = g.product('sample_quant_polymerase', 'Polymerase in the same sample aliquot',
                        M.CATALYST)
 g.react('quant_primer_components', 'Identify co-present roles in the sample aliquot',
         K.GENERIC, ((sample_mix, I.TEMPLATE),), (forward, reverse, polymerase),
         changes_molecule=False, source=quant_source)
 counted_template = g.product('amplified_qpcr_sample', 'Amplified analytical library aliquot', M.QC)
 g.react('quantify_library_pcr', 'Amplify the separate library sample for quantification', K.PCR,
         ((diluted, I.TEMPLATE), (forward, I.STRUCTURAL), (reverse, I.STRUCTURAL), (polymerase, I.CATALYST)),
         (counted_template,), source=quant_source,
         geometry=PCRGeometry.unavailable(diluted.state,
             reason='E7630 identifies P5 and P7 as quantification-primer targets. The retained aliquot '
                    'comes from the PCR-free indexed library. NEB does not print the E7630 primer '
                    'orders, so their contacts on the P5/P7 arms are not drawn.'))
 standards = g.input('quant_standards', 'E7630 DNA standards in independent wells', M.MOLECULAR,
                     source=quant_source)
 standard_result = g.product('quant_standard_curve', 'Independent DNA standard curve', M.CONDITION)
 g.react('measure_quant_standards', 'Measure DNA standards in separate reference wells',
         K.GENERIC, ((standards, I.TEMPLATE), (standard_mix, I.STRUCTURAL)),
         (standard_result,), changes_molecule=False, source=quant_source)
 observed = g.product('library_qpcr_result', 'Analytical library quantification result', M.QC)
 g.react('read_library_quantification', 'Compare sample signal with the separate standard curve',
         K.GENERIC, ((counted_template, I.TEMPLATE), (standard_result, I.CONDITION)),
         (observed,), changes_molecule=False, source=quant_source)
 g.mark_terminal(Terminal(observed.id, Disposition.QC, 'Independent analytical material. The production library remains PCR-free.'))
 g.declare_reviewed_scope((diluent.id, 'dilute_qpcr_sample', premix.id, 'quant_primer_components', mix.id, 'prepare_quant_mix', 'allocate_quant_mix',
                           'quantify_library_pcr', standards.id, 'measure_quant_standards',
                           'read_library_quantification'), quant_source)
 sizing_source = 'NEB E7430/E7435 manual v2.0_6/25, §1.3.26'
 sizing_assay = g.input('fragment_sizing_assay', 'High Sensitivity Bioanalyzer chip or TapeStation D5000 ScreenTape',
                        M.CONDITION, source=sizing_source)
 sizing_result = g.product('fragment_size_profile', 'Measured size distribution', M.QC)
 g.react('measure_fragment_size', 'Measure fragment size using the separate sizing aliquot',
         K.GENERIC, ((sizing, I.TEMPLATE), (sizing_assay, I.CONDITION)), (sizing_result,),
         changes_molecule=False, source=sizing_source)
 g.mark_terminal(Terminal(sizing_result.id, Disposition.QC, 'Independent analytical material.'))
 g.declare_reviewed_scope((sizing_assay.id, 'measure_fragment_size'), sizing_source)
 g.sequence(library, SequencingPlan(library=library.state, acquisition="unspecified",
                                   limitation=SOURCE_LIMITATION))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('dna','fs','fs_buffer','fs_dtt','fragment','adapter','ligase','ligate','cleanup_te','cleanup_selection','cleanup','size_select_selection','size_select','retain_library','library')
