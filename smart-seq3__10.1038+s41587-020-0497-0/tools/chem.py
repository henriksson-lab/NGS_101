"""Protocol-owned molecular declarations; source scope is deliberately bounded."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp
import nextera as nx
TITLE = 'SMART-seq3 — author protocol V.3'
NOTES = '01_smart-seq3.html'
SOURCE = 'Hagemann-Jensen et al. 2020 doi:10.1038/s41587-020-0497-0, published Supplementary Table 1; author protocol V.3 doi:10.17504/protocols.io.bcq4ivyw.'
SUMMARY = 'Biotinylated asymmetric RT oligos install the eight-base UMI; native tagmented populations enter custom-index PCR.'
CAVEAT = "Native unassigned oligos and adapter geometry remain role tokens; a later protocol's sequence does not establish the original reagent."
SEQ_PRIMERS = ()
ACQUIRED_ROLES = ()
SEQUENCING_UNAVAILABLE = (
    "Author protocol step 16 allows single-end or paired-end acquisition. "
    "The selected run mask, sequencing primer sites and study index assignments remain unverified."
)
SEQUENCING_INTRO = ""
SEQUENCING_ENDING = "Illumina-compatible native cDNA library. Exact native sequencing geometry remains unassigned."
READ_SPECS = (
    sp.read_spec("Read 1", None, "Transcript sequence; the 5′ class also carries the TSO tag and 8-base UMI",
                 "include"),
    sp.read_spec("Read 2", None, "Opposite-end transcript sequence in paired-end runs", "include"),
)
READ_SPECS_NOTE = ("The internal and TSO-retaining classes share one physical library stock and run. "
                   "Author protocol V.3 §16 allows single-end or paired-end acquisition. Its demultiplexing "
                   "section gives a dual-index 2 × 150 bp example with two 8-cycle index reads. "
                   "Exact cycles, index settings and primer sites for a selected study run remain unassigned.")
FINAL_CAPTION = "Source-qualified endpoint; unknown ends do not imply canonical Nextera index architecture."
DT_HANDLE='ACGAGCATCAGCAGCATACGA'
DT_SEQUENCE=DT_HANDLE+'T'*30+'VN'
TSO_HANDLE='AGAGACAGATTGCGCAATG'
FWD=nx.S5+nx.ME+'ATTGCGCAATG'
REV=DT_HANDLE
UMI=feature('transcript_umi','umi','random')
DT=(Segment('biotinylated dT handle',DT_HANDLE,note='5-prime /5BiosG/'),Segment('dT30','T'*30),Segment('VN','VN',placeholder=True,bottom='BN'))
TSO=(Segment('biotinylated TSO handle',TSO_HANDLE,note='5-prime /5Biosg/'),Segment('UMI','N'*8,placeholder=True,feature=UMI),Segment('rGrGrG','GGG',note='three riboguanosines'))
# complement_segments returns reversed segment order with reverse-complemented bases
# (5-prime CCC, copied UMI, copied TSO handle), preserving molecular features.
COPIED_TSO=tuple(complement_segments(TSO))
FORWARD_PRIMER = Construct((Segment('Fwd PCR', FWD, note='Two terminal phosphorothioate bonds'),),
                           'Forward PCR primer')
REVERSE_PRIMER = Construct((Segment('Rev PCR', REV, note='Two terminal phosphorothioate bonds'),),
                           'Reverse PCR primer')
SWITCHED = Construct((*DT, role('reverse-transcribed RNA'), *COPIED_TSO),
                     'Template-switched single-strand cDNA')
FIRST_COPY = PrimerExtension(
    SWITCHED, FORWARD_PRIMER, len(TSO_HANDLE),
    'The printed forward primer pairs across the entire copied TSO handle. Its remaining 5′ bases form a tail.')
FORWARD_COPY = FIRST_COPY.product('Forward copy with the new reverse-primer site')
SECOND_COPY = PrimerExtension(
    FORWARD_COPY, REVERSE_PRIMER, len(REV),
    'The printed reverse primer pairs to the newly copied dT-primer handle.')
REVERSE_COPY = SECOND_COPY.product('Reverse copy with the full forward-primer site')
PREAMP_GEOMETRY = PCRGeometry.exact(
    REVERSE_COPY, PCRPrimer(REVERSE_PRIMER.name, REV, len(REV)),
    PCRPrimer(FORWARD_PRIMER.name, FWD, len(FWD)),
    statement='The derived duplex carries both complete inward primer sites and the copied transcript UMI.')
I5_FEATURE = feature('sample_i5', 'sample_index', 'unknown')
I7_FEATURE = feature('sample_i7', 'sample_index', 'unknown')
I5 = role('native custom indexed left end', molecular_feature=I5_FEATURE)
I7 = role('native opposite custom indexed end', molecular_feature=I7_FEATURE)
FINAL_LIBRARY = Construct((
    I5, Segment('TSO tag', FWD[len(nx.S5 + nx.ME):]),
    *FORWARD_COPY.segments[1:3], role('cDNA fragment'), I7,
), name='SMART-seq3 retained-TSO class')

def oligos(): return ('Smartseq3_OligodT30VN — 5′-/5BiosG/'+DT_SEQUENCE+'-3′','Smartseq3_N8_TSO — 5′-/5Biosg/'+TSO_HANDLE+'NNNNNNNNrGrGrG-3′','Fwd_PCR_primer — 5′-'+FWD[:-3]+FWD[-3]+'*'+FWD[-2]+'*'+FWD[-1]+'-3′','Rev_PCR_primer — 5′-'+REV[:-3]+REV[-3]+'*'+REV[-2]+'*'+REV[-1]+'-3′')

def single(label, parts):
    return molecule(label, tuple(parts))
def preamp_duplex():
    scene = Scene()
    scene.strand('forward', list(FORWARD_COPY), label=FORWARD_COPY.name)
    scene.anneal('reverse', list(REVERSE_COPY), to='forward',
                 pair=(REVERSE_COPY.segments[-1].name, FORWARD_COPY.segments[0].name),
                 label=REVERSE_COPY.name,
                 unpaired=tuple(part.name for part in REVERSE_COPY if part.placeholder))
    return scene
def cleanup(g, current, ident, label):
    out=g.product(ident+'_recovered',label,M.MOLECULAR,state=current.state)
    waste=g.product(ident+'_waste','removed supernatant and washes',M.WASTE)
    reagent=g.input(ident+'_selection',label,M.SELECTION)
    g.react(ident,label,K.CLEANUP,((current,I.TEMPLATE),(reagent,I.SELECTION)),(out,waste),changes_molecule=False)
    g.discard(waste,'Physically removed during the stated purification')
    return out

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells = g.input('cells', 'Sorted mammalian cells in the prepared lysis wells',
                    M.BIOLOGICAL, primary=True)
    lysis_source = "Author Smart-seq3 protocol V.3, cell lysis and RT setup, steps 4–5"
    lysis_heat = g.input('lysis_heat', '72 °C for 10 minutes followed by the 4 °C hold',
                         M.CONDITION, source=lysis_source)
    rna = g.product('rna', 'Poly(A) RNA in the cell lysate', M.MOLECULAR,
                    state=single('RNA', (role('RNA transcript'), role('native poly(A) tract'))))
    g.react('lyse_cells', 'Heat the prepared lysis wells before adding the RT master mix',
            K.THERMAL_TREATMENT, ((cells, I.TEMPLATE), (lysis_heat, I.CONDITION)),
            (rna,), source=lysis_source)
    g.declare_reviewed_scope((cells.id, lysis_heat.id, 'lyse_cells'), lysis_source)
    dt_state=Scene();dt_state.strand('dT primer',DT,mod5='/5Biosg/')
    dt=g.input('dt','5-prime biotinylated Smartseq3_OligodT30VN',M.OLIGO,state=dt_state)
    rt_source = "Author Smart-seq3 protocol V.3, reverse transcription, step 5"
    rt_mix = g.input('rt_mix', 'One dispensed RT master mix containing TSO and Maxima H Minus RT',
                     M.MOLECULAR, source=rt_source)
    rt = g.product('rt', 'Maxima H Minus RT from the dispensed RT mix', M.CATALYST)
    tso_state = Scene()
    tso_state.strand('TSO', TSO, mod5='/5Biosg/')
    tso = g.product('tso', '5-prime biotinylated Smartseq3_N8_TSO from the same RT mix',
                    M.OLIGO, state=tso_state, source=rt_source)
    g.react('rt_mix_components', 'Identify the enzyme and template-switch oligo in the RT mix',
            K.GENERIC, ((rt_mix, I.TEMPLATE),), (rt, tso), changes_molecule=False,
            source=rt_source)
    first = g.product('first', 'first-strand cDNA', M.MOLECULAR,
                      state=single('first cDNA',
                                   (*dt.state.strands['dT primer'].segs,
                                    role('reverse-transcribed RNA'),
                                    role('native untemplated cDNA 3-prime boundary'))))
    first.state.strands['molecule'].mod5 = dt.state.strands['dT primer'].mod5
    first.state.strand('retained_RNA', (role('independent source RNA template'),),
                       label='RNA retained after RT; extent and hybrid geometry unassigned')
    carried_tso = g.product('tso_in_rt', 'Co-present template-switch oligo from the existing RT mix',
                            M.OLIGO, state=tso.state)
    carried_rt = g.product('enzyme_in_rt', 'Co-present Maxima H Minus RT', M.CATALYST)
    g.react('reverse_transcription',
            'Reverse-transcribe with the TSO present '
            '(42 °C for 90 min and ten cycles of 50 °C for 2 min and 42 °C for 2 min)',
            K.REVERSE_TRANSCRIPTION,
            ((rna, I.TEMPLATE), (dt, I.STRUCTURAL), (tso, I.STRUCTURAL), (rt, I.CATALYST)),
            (first, carried_tso, carried_rt), source=rt_source)
    g.declare_reviewed_scope((rt_mix.id, 'rt_mix_components', carried_tso.id, carried_rt.id),
                             rt_source)
    switched_state = single(SWITCHED.name, tuple(SWITCHED))
    switched_state.strands['molecule'].mod5 = '/5Biosg/'
    switched = g.product('switched', SWITCHED.name, M.MOLECULAR, state=switched_state,
                         chemical_state=SWITCHED)
    retained_rna = g.product('retained_rna', 'RNA class co-carried into the PCR mix', M.MOLECULAR,
                             state=single('Retained source RNA', (role('independent source RNA template'),)))
    g.react('template_switch', 'Copy the native template-switch oligo in the same RT',
            K.TEMPLATE_SWITCHING, ((first, I.TEMPLATE), (carried_tso, I.STRUCTURAL), (carried_rt, I.CATALYST)),
            (switched, retained_rna))
    heat_source = "Author Smart-seq3 protocol V.3, reverse transcription and preamplification, steps 5–7"
    heat = g.input('rt_heat', '85 °C for 5 minutes at the end of RT', M.CONDITION, source=heat_source)
    heated_cdna = g.product('heated_cdna', 'Switched cDNA in the heat-treated RT mixture', M.MOLECULAR,
                            state=switched.state, chemical_state=switched.chemical_state)
    heated_rna = g.product('heated_rna', 'Co-carried RNA-derived material after RT heat treatment',
                           M.MOLECULAR,
                           state=single('RNA-derived population', (role('RNA integrity and occupancy unassigned'),)))
    g.react('rt_heat_treatment', 'Heat-treat the completed RT mixture before adding PCR mix',
            K.THERMAL_TREATMENT, ((switched, I.TEMPLATE), (retained_rna, I.TEMPLATE), (heat, I.CONDITION)),
            (heated_cdna, heated_rna), source=heat_source)
    g.declare_reviewed_scope((heat.id, 'rt_heat_treatment'), heat_source)
    preamp_source = "Author Smart-seq3 protocol V.3, preamplification, steps 6–7"
    preamp_mix = g.input('preamp_mix', 'One dispensed KAPA HiFi PCR mixture',
                         M.MOLECULAR, source=preamp_source)
    primers = g.product('preamp_primers', 'Fwd PCR primer in the same dispensed mix',
                        M.OLIGO, state=FORWARD_PRIMER)
    reverse_primer = g.product('preamp_reverse', 'Rev PCR primer in the same dispensed mix',
                              M.OLIGO, state=REVERSE_PRIMER)
    pol = g.product('preamp_polymerase', 'KAPA HiFi polymerase in the same dispensed mix',
                    M.CATALYST)
    g.react('preamp_mix_components', 'Identify the co-present preamplification components',
            K.GENERIC, ((preamp_mix,I.TEMPLATE),), (primers,reverse_primer,pol),
            changes_molecule=False,source=preamp_source)
    g.declare_reviewed_scope((preamp_mix.id, 'preamp_mix_components'), preamp_source)
    first_pair = Scene()
    first_pair.strand('forward copy', list(FORWARD_COPY), label=FORWARD_COPY.name)
    first_pair.anneal('retained switched cDNA', list(SWITCHED), to='forward copy',
                      pair=(SWITCHED.segments[0].name, FORWARD_COPY.segments[-1].name),
                      mod5='/5Biosg/',
                      unpaired=tuple(part.name for part in SWITCHED if part.placeholder))
    copied = g.product('preamp_forward_copy', FORWARD_COPY.name, M.MOLECULAR,
                       state=first_pair.rows(),
                       chemical_state=FORWARD_COPY)
    g.react('preamp_copy_tso', 'Extend Fwd PCR from the copied TSO handle',
            K.EXTENSION, ((heated_cdna, I.TEMPLATE), (primers, I.STRUCTURAL), (pol, I.CATALYST)),
            (copied,), geometry=FIRST_COPY, source=SOURCE)
    paired = g.product('preamp_duplex', 'Representative double-stranded cDNA with both primer sites',
                       M.MOLECULAR, state=preamp_duplex(), chemical_state=REVERSE_COPY)
    g.react('preamp_copy_dt', 'Extend Rev PCR from the newly copied dT handle in the same mix',
            K.EXTENSION, ((copied, I.TEMPLATE), (reverse_primer, I.STRUCTURAL), (pol, I.CATALYST)),
            (paired,), geometry=SECOND_COPY, source=SOURCE)
    g.annotate(DetailView(paired.id, 'Both preamplification primer sites',
                          PREAMP_GEOMETRY.statement, state=PREAMP_GEOMETRY.rows()))
    amp = g.product('amplified', 'Amplified full-length double-stranded cDNA', M.MOLECULAR,
                    state=paired.state)
    residual_rna=g.product('residual_rna','RNA-template-derived material after PCR thermal cycling',M.MOLECULAR,state=single('RNA-derived population',(role('native RNA and thermal breakdown products; proportions unassigned'),)))
    g.react('preamp', 'Amplify the duplex class in the same PCR program (0.5 µM Fwd, 0.1 µM Rev; input-dependent cycle count)',
            K.PCR, ((paired, I.TEMPLATE), (heated_rna, I.TEMPLATE), (primers, I.STRUCTURAL),
                    (reverse_primer, I.STRUCTURAL), (pol, I.CATALYST)),
            (amp, residual_rna), geometry=PREAMP_GEOMETRY, source=SOURCE)
    g.mark_terminal(Terminal(residual_rna.id,Disposition.UNRESOLVED,'RNA is not converted into cDNA or physically discarded by PCR. Native thermal fate and carryover through subsequent bead cleanups remain unassigned.'))
    clean=cleanup(g,amp,'cdna_cleanup','Selected optional cDNA cleanup: 0.6:1 PEG/Sera-Mag beads')
    assay_source = "Author Smart-seq3 protocol, steps 9–10, DNA concentration measurement and normalization"
    assay_sample = g.product('normalization_assay_aliquot', '1 µL cDNA for the fluorometric assay', M.QC)
    remaining_stock = g.product('cdna_after_assay_sampling', 'Cleaned cDNA stock after withdrawing the assay aliquot',
                                M.MOLECULAR, state=clean.state)
    g.react('allocate_normalization_assay', 'Take a separate 1 µL sample for QuantiFluor',
            K.SPLIT, ((clean, I.TEMPLATE),), (assay_sample, remaining_stock), source=assay_source)
    dye = g.input('quantifluor_dye', 'QuantiFluor dsDNA dye diluted in TE', M.CONDITION)
    standards = g.input('quantifluor_standards', 'dsDNA calibration standards in a separate plate', M.MOLECULAR)
    spent = g.product('normalization_assay_spent', 'Analyzed QuantiFluor sample and standards', M.QC)
    estimate = g.product('cdna_concentration_estimate', 'cDNA concentration estimated from calibrated fluorescence',
                         M.CONDITION)
    g.react('measure_cdna_concentration', 'Read fluorescence and estimate the cDNA concentration',
            K.GENERIC, ((assay_sample, I.TEMPLATE), (dye, I.CONDITION), (standards, I.STRUCTURAL)),
            (spent, estimate), source=assay_source, changes_molecule=False)
    g.mark_terminal(Terminal(spent.id, Disposition.QC, 'The analytical plate stays outside the library workflow.'))
    g.declare_reviewed_scope(('allocate_normalization_assay', 'quantifluor_dye', 'quantifluor_standards',
                              'measure_cdna_concentration'), assay_source)
    normalization_input = g.product('normalization_aliquot', '1 µL of cleaned cDNA for normalization',
                                    M.MOLECULAR, state=clean.state)
    reserve = g.product('cleaned_cdna_reserve', 'Cleaned cDNA outside the normalization aliquot',
                        M.MOLECULAR, state=clean.state)
    g.react('allocate_normalization', 'Transfer 1 µL of cDNA to the normalization plate',
            K.SPLIT, ((remaining_stock, I.TEMPLATE),), (normalization_input, reserve))
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             'Remainder includes material outside the represented normalization path.'))
    water = g.input('normalization_water', 'Water volume calculated from the measured cDNA concentration',
                    M.CONDITION)
    normalized = g.product('normalized_cdna', 'cDNA normalized to 100 pg/µL',
                           M.MOLECULAR, state=clean.state)
    g.react('normalize_cdna', 'Dilute the cDNA to 100 pg/µL',
            K.GENERIC, ((normalization_input, I.TEMPLATE), (water, I.CONDITION), (estimate, I.CONDITION)),
            (normalized,), changes_molecule=False)
    aliquot = g.product('tagmentation_aliquot', '1 µL normalized cDNA for tagmentation',
                        M.MOLECULAR, state=clean.state)
    remaining = g.product('normalized_cdna_reserve', 'Any remaining normalized cDNA',
                           M.MOLECULAR, state=clean.state)
    g.react('allocate_tagmentation', 'Transfer 100 pg of normalized cDNA into tagmentation',
            K.SPLIT, ((normalized, I.TEMPLATE),), (aliquot, remaining))
    g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED,
                             'Amount and later use are unassigned.'))
    atm = g.input('atm_stock', 'Nextera XT Amplicon Tagment Mix', M.MOLECULAR)
    tn = g.product('transposome', 'Native adapter contribution of ATM; exact geometry unvalidated', M.ADAPTER)
    tn_enzyme = g.product('tn_enzyme', 'Tn5 activity of the same ATM stock', M.CATALYST)
    g.react('atm_roles', 'Identify the adapter and catalyst roles of ATM', K.GENERIC,
            ((atm, I.TEMPLATE),), (tn, tn_enzyme), changes_molecule=False)
    buffer = g.input('tagment_buffer', 'Tagmentation buffer and water in the tagmentation mix', M.CONDITION)
    selected_forward = aliquot.state.strands['forward'].segs
    handle, umi, boundary = selected_forward[:3]
    tag_prefix = nx.S5 + nx.ME
    if not handle.top.startswith(tag_prefix) or umi.feature != UMI:
        raise ValueError('The selected preamplified strand must retain the s5/ME tag and transcript UMI')
    tagged_state = Scene()
    tagged_state.strand('retained_TSO', (
        Segment('PCR-derived s5', handle.top[:len(nx.S5)]),
        Segment('PCR-derived ME', handle.top[len(nx.S5):len(tag_prefix)]),
        Segment('TSO tag', handle.top[len(tag_prefix):]), umi, boundary,
        role('cDNA fragment'), role('native Tn5-transferred opposite boundary'),
    ))
    tagged_state.strand('internal', (
        role('native Tn5-transferred left boundary'),
        role('internal cDNA fragment without original UMI'),
        role('native Tn5-transferred right boundary'),
    ))
    tagged=g.product('tagged','native tagmented cDNA populations',M.MOLECULAR,state=tagged_state)
    other=g.product('other_tagged','other native end combinations and retained terminal fragments',M.MOLECULAR,state=single('other tagged populations',(role('other native tagmented molecules'),)))
    g.react('tagment','Tagment 100 pg normalized cDNA at 55 C for 10 min',K.TAGMENTATION,((aliquot,I.TEMPLATE),(tn,I.STRUCTURAL),(tn_enzyme,I.CATALYST),(buffer,I.CONDITION)),(tagged,other))
    sds=g.input('sds','0.2% SDS addition, 5 min',M.CONDITION)
    released=g.product('released','Tn5-released fragments and other products in the same well',M.MOLECULAR,state=tagged_state)
    g.react('strip','Strip Tn5 with SDS',K.DEPROTEINIZATION,((tagged,I.TEMPLATE),(other,I.TEMPLATE),(sds,I.CONDITION)),(released,),changes_molecule=False)
    ip = g.input('index_primers', 'Custom S50X index primer; selected index unassigned', M.OLIGO,
                 state=single('Custom S50X primer', (
                     role('native S50X primer including i5', molecular_feature=I5_FEATURE),)))
    ip_reverse = g.input('index_reverse', 'Custom N70X index primer; selected index unassigned', M.OLIGO,
                         state=single('Custom N70X primer', (
                             role('native N70X primer including i7', molecular_feature=I7_FEATURE),)))
    stock_source = SOURCE + ' Author protocol, tagmentation steps 8–10 (protocols.io bcq4ivyw, pp. 16–18).'
    premix = g.input('tagmentation_pcr_mix', 'One 3 µL Phusion HF tagmentation PCR mix',
                     M.MOLECULAR, source=stock_source)
    ipol = g.product('index_polymerase', 'Phusion HF polymerase in the same PCR mix', M.CATALYST)
    dntps = g.product('index_nts', 'dNTPs in the same PCR mix', M.MOLECULAR)
    buffer = g.product('index_buffer', 'Phusion HF buffer and water in the same PCR mix', M.CONDITION)
    g.react('index_mix_components', 'Represent co-present components of the single PCR mix',
            K.GENERIC, ((premix,I.TEMPLATE),), (ipol,dntps,buffer),
            changes_molecule=False, source=stock_source)
    g.declare_reviewed_scope((premix.id, 'index_mix_components'), stock_source)
    filled_state=Scene()
    filled_state.strand('retained_TSO',(*tagged_state.strands['retained_TSO'].segs,role('native extended opposite adapter end')))
    filled_state.strand('internal',(*tagged_state.strands['internal'].segs,role('native extended adapter boundaries')))
    s5, me = filled_state.strands['retained_TSO'].segs[:2]
    me_complement, s5_complement = complement_segments((s5, me))
    filled_state.anneal('retained reciprocal s5', (me_complement, s5_complement), to='retained_TSO',
                        pair=(s5_complement.name, s5.name),
                        label='INFERRED — reciprocal window of the retained preamp-derived end')
    filled=g.product('filled','native extension products before index amplification',M.MOLECULAR,state=filled_state)
    index_inputs = ((ip, I.STRUCTURAL), (ip_reverse, I.STRUCTURAL), (ipol, I.CATALYST),
                    (dntps, I.STRUCTURAL), (buffer, I.CONDITION))
    carried_index_inputs = tuple(
        (g.product('carried_' + material.id, 'Same mix after gap fill: ' + material.label,
                   material.kind, state=material.state, chemical_state=material.chemical_state), role_)
        for material, role_ in index_inputs
    )
    g.react('gap_fill', 'First 72 °C extension in the assembled indexing PCR mixture',
            K.EXTENSION, ((released, I.TEMPLATE), *index_inputs),
            (filled, *(material for material, _ in carried_index_inputs)), source=stock_source)
    tso_region = Construct(filled.state.strands['retained_TSO'].segs).slice('TSO tag', 'cDNA fragment')
    internal_region = filled.state.strands['internal'].segs[1]
    tso_library = Construct((I5, *tso_region, I7), name=FINAL_LIBRARY.name)
    internal_library = Construct((I5, internal_region, I7), name='SMART-seq3 internal class without original UMI')
    lib=g.product('indexed','indexed cDNA library',M.LIBRARY,state=tso_library)
    internal=g.product('indexed_internal','indexed internal cDNA without original transcript UMI',M.LIBRARY,state=internal_library)
    g.react('index_pcr','Twelve index PCR cycles in the same mixture after the initial extension',K.PCR,((filled,I.TEMPLATE),*carried_index_inputs),(lib,internal),geometry=PCRGeometry.unavailable(filled.state,reason='Two retained tagmented classes enter the same indexing mixture after the initial extension. The tag-retaining and internal copies have distinct endpoint roles. Exact occupied native adapter ends and both index-primer contacts remain open.'))
    reference = PrimerExtension(
        Construct(filled.state.strands['retained reciprocal s5'].segs,
                  name='Retained complementary s5 window'),
        Construct((Segment('Reference Nextera s5 priming suffix', nx.S5, inferred=True),),
                  name='S50X-compatible suffix'),
        len(nx.S5), 'A canonical S50X suffix can pair to the retained preamp-derived s5 window. '
        'The exact custom primer order and the opposite contact remain open.',
    )
    g.annotate(DetailView('index_pcr', 'INFERRED — conditional primer contact at the retained s5 end',
                          reference.statement, state=reference.rows()))
    pool_state = Scene()
    pool_state.strand('retained_tso', lib.state.segments, label=lib.state.name)
    pool_state.strand('internal', internal.state.segments, label=internal.state.name)
    other_wells = g.input('other_indexed_wells', 'Indexed libraries prepared in other wells',
                          M.MOLECULAR, primary=True)
    pooled = g.product('pooled_indexed_library', 'Indexed products pooled from all sample wells',
                       M.MOLECULAR, state=pool_state)
    g.react('pool_indexed_wells', 'Pool indexed material from all wells before cleanup', K.POOL,
            ((lib,I.TEMPLATE), (internal,I.TEMPLATE), (other_wells,I.TEMPLATE)),
            (pooled,), changes_molecule=False)
    final = g.product('library_cleanup_recovered', 'One purified eluate containing both fragment classes',
                      M.LIBRARY, state=pooled.state)
    beads=g.input('library_cleanup_selection','0.6:1 PEG/Sera-Mag beads',M.SELECTION)
    waste=g.product('library_cleanup_waste','removed supernatant and washes',M.WASTE)
    g.react('library_cleanup', 'Purify the common pool with 0.6:1 PEG/Sera-Mag beads and elute in water',
            K.CLEANUP, ((pooled, I.TEMPLATE), (beads, I.SELECTION)),
            (final, waste), changes_molecule=False)
    g.discard(waste,'Physically removed bead supernatant and ethanol washes')
    qc_source = SOURCE + ' Author protocol step 15, after bead cleanup on the route without the optional gel cut.'
    sizing = g.product('final_library_sizing', 'Bioanalyzer library sizing aliquot', M.QC, state=final.state)
    quant = g.product('final_library_quantification', 'Qubit or equivalent quantification aliquot', M.QC, state=final.state)
    measured_pool = g.product('sequencing_stock', 'Common SMART-seq3 library stock retained for loading',
                              M.LIBRARY, state=final.state)
    g.react('allocate_library_qc','Reserve sizing and concentration samples from the common pool',K.SPLIT,
            ((final,I.TEMPLATE),),
            (sizing,quant,measured_pool),changes_molecule=False,source=qc_source)
    for key, aliquot, assay_label, measurement in (
        ('sizing', sizing, 'Agilent Bioanalyzer High Sensitivity DNA', 'Library fragment distribution'),
        ('quantification', quant, 'Qubit fluorometer or equivalent', 'Library concentration'),
    ):
        assay = g.input('final_' + key + '_assay', assay_label, M.CONDITION, source=qc_source)
        result = g.product('final_' + key + '_result', measurement, M.QC)
        g.react('measure_final_' + key, 'Measure ' + measurement.lower(), K.GENERIC,
                ((aliquot, I.TEMPLATE), (assay, I.CONDITION)), (result,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Independent analytical material.'))
        g.declare_reviewed_scope((assay.id, 'measure_final_' + key), qc_source)
    retained_tso = g.product('sequencing_tso_class', 'TSO-retaining component of the sequencing stock',
                             M.LIBRARY,state=lib.state)
    retained_internal = g.product('sequencing_internal_class', 'Internal component of the same sequencing stock',
                                  M.LIBRARY,state=internal.state)
    g.react('represent_sequencing_classes', 'Identify the two co-present classes in the same stock',
            K.GENERIC, ((measured_pool, I.TEMPLATE),), (retained_tso, retained_internal),
            changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope((measured_pool.id, 'represent_sequencing_classes'), qc_source)
    g.declare_reviewed_scope(('allocate_library_qc', retained_tso.id, retained_internal.id), qc_source)
    g.sequence(retained_internal,SequencingPlan(library=retained_internal.state, acquisition="unspecified", limitation=SEQUENCING_UNAVAILABLE))
    g.sequence(retained_tso,SequencingPlan(library=retained_tso.state, acquisition="unspecified", limitation=SEQUENCING_UNAVAILABLE))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    return g.require_publishable()

REVIEWED=('rna', 'dt', 'rt', 'first', 'reverse_transcription', 'tso', 'switched', 'retained_rna', 'template_switch', 'preamp_copy_tso', 'preamp_forward_copy', 'preamp_copy_dt', 'preamp_duplex', 'preamp_primers', 'preamp_reverse', 'preamp_polymerase', 'amplified', 'residual_rna', 'preamp', 'atm_stock', 'atm_roles', 'tagment_buffer', 'transposome', 'tn_enzyme', 'tagged', 'other_tagged', 'tagment', 'index_primers', 'index_reverse', 'index_polymerase', 'indexed', 'index_pcr', 'cdna_cleanup', 'cdna_cleanup_recovered', 'cdna_cleanup_waste', 'cdna_cleanup_selection', 'allocate_normalization', 'normalization_water',
          'normalize_cdna', 'allocate_tagmentation', 'sds', 'released', 'strip', 'filled', 'gap_fill', 'other_indexed_wells', 'pool_indexed_wells', 'library_cleanup', 'library_cleanup_recovered', 'library_cleanup_waste', 'library_cleanup_selection', 'indexed_internal')
