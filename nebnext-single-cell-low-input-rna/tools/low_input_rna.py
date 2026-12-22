"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from dumbbell import Dumbbell, OpenedDumbbell
import illumina as il
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal
from pcr import PrimerExtension, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import reported_adapter_end
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
import seqprimers as sp


def ss(label,parts):return molecule(label,tuple(parts))
def recover(g,key,template,label,state=None,kind=M.MOLECULAR):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,kind,state=template.state if state is None else state)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,state,label,forward,reverse,polymerase,*,geometry):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,state=state)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=geometry)
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product

def sequence(g,current,endpoint):
 lib=g.product('library','E7335 single-index example library',M.LIBRARY,state=current.state)
 g.react('retain_library','Retain recovered library for sequencing',K.GENERIC,((current,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib, SequencingPlan(
     library=endpoint, primers=SEQ_PRIMERS, acquisition='unspecified',
     read_lengths={'Read 1': 75, 'Read 2': 75}, read_length_basis='recommended',
     read_uses={'Read 1': 'include', 'Read 2': 'include', 'Index 1 (i7)': 'demultiplex'},
     limitation='E6420 recommends paired 75-base reads as a typical setting. '
                'The E7335 example has one six-base i7 index and compatible Illumina primer contacts. '
                'The guides do not describe an executed run.',
 ))
 return lib

TITLE='NEBNext Single Cell / Low Input RNA'
NOTES='01_nebnext-single-cell-low-input-rna.html'
MANUAL = 'https://www.neb.com/en/-/media/nebus/files/manuals/manuale6420.pdf'
OLIGO_GUIDE = 'https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5'
OLIGO_SOURCE = 'NEB E7335 Set 1 manual v8.0_6/24, pp. 3–6'
SOURCE = (f'<a href="{MANUAL}">NEB E6420 manual v6.0_01/24</a>, Section 1 for cells. '
          f'<a href="{OLIGO_GUIDE}#page=3">NEB E7335 Set 1 manual v8.0_6/24</a>, '
          'compatible USER-dependent adapter and separately supplied indexing primers.')
SEQ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])
RT_PRIMER='AAGCAGTGGTATCAACGCAGAGTAC'+'T'*30+'V'
TSO='GCTAATCATTGCAAGCAGTGGTATCAACGCAGAGTACATrGrGrG'
TSO_DNA=TSO[:-6]
CDNA_PCR_PRIMER='AAGCAGTGGTATCAACGCAGAGT'
RT_HANDLE=RT_PRIMER[:25]
DT=(Segment('source RT25nt handle',RT_HANDLE),Segment('source dT30','T'*30),
    Segment('source V anchor','V',placeholder=True,bottom='B'))
TSO_PARTS=(Segment('source TSO DNA',TSO_DNA),Segment('terminalrGrGrG','GGG',note='three RNA guanosines'))
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
OPENING = HAIRPIN.user_open_at(il.NEBNEXT_HAIRPIN_DU_POS)
HAIRPIN_OLIGO = Construct((
    Segment('5′ arm', OPENING.left_arm, 'r2'),
    Segment('USER cleavage site', 'U'),
    Segment('3′ arm and terminal dT', OPENING.right_arm, 'r1'),
), name='E7335 hairpin adapter')
INDEX1 = 'CGTGAT'
UNIVERSAL = Construct((
    Segment('P5 outside the Read 1 footprint', il.NEBNEXT_UNIVERSAL_PRIMER[:-len(il.TRUSEQ_READ1)], 'p5'),
    Segment('Read 1 arm', il.TRUSEQ_READ1, 'r1'),
), name='E7335 Universal PCR Primer')
INDEXED = Construct((
    Segment('P7', il.P7, 'p7'),
    Segment('i7 Index 1', INDEX1, 'cbc',
            feature=feature('e6420.e7335.i7', 'sample_index', 'fixed')),
    Segment('Read 2 arm', il.TRUSEQ_READ2, 'r2'),
), name='E7335 Index 1 PCR Primer')
RNA_COPY = role('Transcript-derived cDNA')


def wta_product(switched, primer):
    template = Construct(switched.strands['molecule'].segs, name='Switched first-strand cDNA')
    primary = PrimerExtension(template, primer, len(primer),
                              'The cDNA PCR primer binds the copied TSO handle.')
    reciprocal = PrimerExtension(primary.product(), primer, len(primer),
                                 'The same primer binds the copied RT handle.')
    product = Construct((
        Segment('TSO-side cDNA PCR primer', CDNA_PCR_PRIMER),
        Segment('TSO and terminal transfer interval', 'ACATGGG', inferred=True),
        RNA_COPY,
        Segment('Anchor complement', 'B', placeholder=True, bottom='V'),
        Segment('Poly(A) copy', 'A' * 30),
        Segment('RT handle extension', revcomp(RT_HANDLE[len(CDNA_PCR_PRIMER):]), inferred=True),
        Segment('RT-side cDNA PCR primer copy', revcomp(CDNA_PCR_PRIMER), inferred=True),
    ), name='Inferred doubly primed cDNA amplicon')
    if not PrimerExtension.matches_reference(
        Construct(complement_segments(reciprocal.product().segments)), product
    ):
        raise ValueError('Both cDNA PCR termini must derive from the source primer')
    return product, primary, reciprocal


def exposed_strands(opened):
    sc = Scene()
    for name, insert in (
        ('First opened strand', opened.closed.insert.segments),
        ('Opposite opened strand', complement_segments(opened.closed.insert.segments)),
    ):
        sc.strand(name, (
            Segment('USER-opened 5′ arm', opened.left.right_arm, 'r1'),
            *insert,
            Segment('Fragment 3′ dA junction', opened.closed.insert_overhang),
            Segment('USER-opened 3′ arm', opened.right.left_arm, 'r2'),
        ), label=name, mod5='P', mod3='P')
    return sc


def index_product(strands, insert):
    original = Construct(strands.strands['First opened strand'].segs)
    right_contact = len(OPENING.left_arm) + 1
    index_copy = PrimerExtension(original, INDEXED, right_contact,
                                'Index 1 binds the opened 3′ arm and its adjacent dA.')
    universal_copy = PrimerExtension(index_copy.product(), UNIVERSAL, len(OPENING.right_arm),
                                    'The universal primer binds the copied 5′ arm.')
    final = Construct((
        *UNIVERSAL.segments, *insert,
        Segment('Fragment 3′ dA junction', 'A'),
        Segment('Completed Read 2 and index priming arm', il.INDEX1_PRIMER, 'r2'),
        *complement_segments(INDEXED.segments[:2], suffix=' copy'),
    ), name='E6420 cellular cDNA library with E7335 Index 1')
    if not PrimerExtension.matches_reference(universal_copy.product(), final):
        raise ValueError('The selected indexing PCR must account for both sequencing boundaries')
    return final, index_copy, universal_copy


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 rna=g.input('rna','selected single-cell/low-cell input',M.BIOLOGICAL,state=ss('cell RNA',(role('polyadenylated source RNA'),)),primary=True)
 lysis=g.input('lysis','sourceCellLysisBuffer/RNaseInhibitor and cell RNA preparation §1.1–1.3',M.CONDITION)
 rna.state.strand('gDNA',(role('independent source cellular genomicDNA; downstream fate unassigned'),),label='cellular DNA is not a covalent RNA segment')
 prepared_rna=g.product('prepared_rna','source prepared RNA',M.MOLECULAR,state=rna.state)
 g.react('prepare_rna','Lyse/prepare cell RNA',K.GENERIC,((rna,I.TEMPLATE),(lysis,I.CONDITION)),(prepared_rna,),changes_molecule=False)
 primer=g.input('rt_primer','source NEBNextRT primer with T30V',M.OLIGO,state=Construct(DT))
 rt=g.input('rt','NEBNextSingleCellRT enzyme mix',M.CATALYST)
 terminal_dcs = Segment('Representative nontemplated dC tract', 'CCC', inferred=True)
 first_state=ss('first-strand cDNA',(*DT,RNA_COPY,terminal_dcs))
 first_state.strand('RNA',(role('independent native RNA template'),),label='source RNA retained; no covalent RNA-cDNA join')
 first_state.strand('gDNA',(role('independent cellular genomicDNA'),),label='DNA carryover unassigned')
 first=g.product('first','actual first-strand RNA/cDNA mixture',M.MOLECULAR,state=first_state)
 g.react('rt_copy','Synthesize first-strand cDNA',K.REVERSE_TRANSCRIPTION,((prepared_rna,I.TEMPLATE),(primer,I.STRUCTURAL),(rt,I.CATALYST)),(first,))
 tso=g.input('tso','source TSO with three terminalrG residues',M.OLIGO,state=Construct(TSO_PARTS))
 copied_tso = Segment('Copied TSO DNA block', revcomp(TSO_DNA), inferred=True)
 switched_state=ss('actual switched ss-cDNA',(*DT,RNA_COPY,terminal_dcs,copied_tso))
 switched_state.strand('RNA',(role('independent source RNA; thermal fate unassigned'),),label='RNA beside cDNA')
 switched_state.strand('gDNA',(role('independent cellular genomicDNA'),),label='DNA carryover unassigned')
 switched=g.product('switched','source-qualified template-switched ss-cDNA',M.MOLECULAR,state=switched_state,inferred=True)
 g.react('switch','INFERRED copied-end geometry — template-switch using the source TSO',K.TEMPLATE_SWITCHING,((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rt,I.CATALYST)),(switched,))
 wprimer=g.input('wta_primer','One printed 23-base cDNA PCR primer',M.OLIGO,state=Construct((Segment('cDNA PCR',CDNA_PCR_PRIMER),)))
 wpol=g.input('wta_polymerase','SingleCellcDNA PCR MasterMix; source11–21cycles',M.CATALYST)
 geometry = StrandPCRGeometry(
     switched.state,
     (PCRStrandContact("molecule", wprimer.id, wprimer.state, len(CDNA_PCR_PRIMER)),),
     "The single printed cDNA primer matches the copied TSO on the retained representative "
     "first strand. The RT-primer-derived side becomes accessible to the same primer "
     "on its complementary daughter.",
     symmetric_species=True,
 )
 wta_reference, first_copy, reciprocal_copy = wta_product(switched.state, wprimer.state)
 wta_duplex = Scene.duplex(wta_reference.segments, label=wta_reference.name,
                           unpaired=(RNA_COPY.name + "'",))
 amp=pcr(g,'wta',switched,wta_duplex,'Amplify switched cDNA with one primer species',
         wprimer,None,wpol,geometry=geometry)
 for label, copied_strand in (
     ('Initial cDNA PCR contact on the TSO-side copy', first_copy),
     ('Reciprocal copy at the RT-primer handle', reciprocal_copy),
 ):
     g.annotate(DetailView('wta', label, copied_strand.statement, state=copied_strand))
 first_beads=g.input('cdna_first_selection','SPRI beads supplied for the first cDNA cleanup',M.SELECTION)
 first_mix=g.product('cdna_first_retained','First cDNA eluate with the original beads still in the vessel',
                     M.MOLECULAR,state=amp.state)
 first_waste=g.product('cdna_first_waste','First cleanup supernatant and ethanol washes',M.WASTE)
 g.react('cdna_first','Elute the amplified cDNA in the same vessel as the first beads',K.CLEANUP,
         ((amp,I.TEMPLATE),(first_beads,I.SELECTION)),(first_mix,first_waste),changes_molecule=False)
 g.discard(first_waste,'Removed during the first cleanup.')
 rebinding_buffer=g.input('cdna_rebind_selection','NEBNext Bead Reconstitution Buffer',M.CONDITION)
 clean2=g.product('cdna_rebind_retained','Final cDNA eluate physically separated from the beads',
                  M.MOLECULAR,state=first_mix.state)
 rebind_waste=g.product('cdna_rebind_waste','Second cleanup supernatant, washes and spent beads',M.WASTE)
 g.react('cdna_rebind','Rebind cDNA to the existing beads, wash and recover the final eluate',K.CLEANUP,
         ((first_mix,I.TEMPLATE),(rebinding_buffer,I.CONDITION)),(clean2,rebind_waste),changes_molecule=False)
 g.discard(rebind_waste,'Removed during the second cleanup or left in the original vessel.')
 cdna_qc_source = 'NEB E6420 manual v6.0_01/24, §1.7 and the cDNA yield table'
 cdna_sample = g.product('cdna_sample', '1 µL cDNA for Bioanalyzer size and yield',
                         M.QC, state=clean2.state)
 cdna_ready = g.product('cdna_for_fs', 'Amplified cDNA retained for fragmentation',
                        M.MOLECULAR, state=clean2.state)
 g.react('sample_cdna', 'Take a separate cDNA Bioanalyzer sample', K.SPLIT,
         ((clean2,I.TEMPLATE),),(cdna_sample,cdna_ready),
         changes_molecule=False, source=cdna_qc_source)
 g.mark_terminal(Terminal(cdna_sample.id, Disposition.QC,
                         'The measured yield can inform normalization and PCR cycle choice.'))
 g.declare_reviewed_scope(('sample_cdna',), cdna_qc_source)
 fs_source = 'NEB E6420 manual v6.0_01/24, §1.8'
 fs = g.input('fs', 'NEBNext Ultra II FS Enzyme Mix', M.CATALYST, source=fs_source)
 fs_buffer = g.input('fs_buffer', 'NEBNext Ultra II FS Reaction Buffer',
                     M.CONDITION, source=fs_source)
 insert = Construct((Segment('native cDNA interval', 'X' * 24, placeholder=True),))
 polished = blunt_duplex_scene(insert, label='INFERRED — blunt FS cDNA class')
 polished.note('top', 'Schematic insert width; exact length and 5′ chemistry unassigned.')
 prep = repair_and_dA_tail(insert, inferred=True)
 tailed = g.product('tailed', 'INFERRED — opposed 3′ dA cDNA ends', M.MOLECULAR,
                    state=dA_tailed_scene(prep, label='Ligation-ready cDNA fragment with 3′ dA at both ends'),
                    inferred=True)
 g.react('fragment', 'INFERRED — fragment, repair and A-tail cDNA in one FS reaction',
         K.FRAGMENTATION, ((cdna_ready, I.TEMPLATE), (fs, I.CATALYST), (fs_buffer, I.CONDITION)),
         (tailed,), source=fs_source)
 g.annotate(DetailView('fragment', 'INFERRED — blunt duplex before dA addition',
                      'The intermediate is represented within the combined FS reaction.',
                      state=polished))
 adapter=g.input('adapter','E7335 USER-dependent hairpin adapter',M.ADAPTER,
                 state=HAIRPIN_OLIGO, source=OLIGO_SOURCE)
 ligase=g.input('ligase','Ultra II Ligation Master Mix',M.CATALYST)
 enhancer=g.input('ligation_enhancer','Ultra II Ligation Enhancer',M.CONDITION)
 closed = Dumbbell(
     prep.insert, adapter.state.top(), adapter.state.top(),
     name='cDNA with a sealed E7335 hairpin at each end',
     insert_overhang=prep.three_prime_overhang, adapter_overhang=HAIRPIN.overhang_3,
     left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len,
 )
 ligated = g.product(
     'ligated', 'E7335 hairpin-ligated cDNA before USER', M.MOLECULAR,
     state=closed, inferred=True)
 geometry = reported_adapter_end(
     'E7335 nonindexed USER-sensitive hairpin', kind='cohesive', polarity='3-prime',
     terminal_sequence=HAIRPIN.overhang_3, body_sequence=adapter.state.top()[:-1],
     substrate_scenes=(tailed.state,),
     statement=('E6420 §§1.8–1.9 names FS End Prep followed by the selected USER-dependent '
                'adapter route. The E7335 manual pp. 3–4 specifies the compatible 5′-phosphorylated '
                'hairpin and 3′ dT. Pairing to the fragment’s dA determines the two seals at each end.'))
 g.react('ligate', 'Seal one E7335 hairpin at each end of the cDNA fragment', K.LIGATION,
         ((tailed, I.TEMPLATE), (adapter, I.STRUCTURAL), (ligase, I.CATALYST),
          (enhancer, I.CONDITION)),
         (ligated,), geometry=geometry, source=OLIGO_SOURCE)
 user=g.input('user','3µl USER:37C15min §1.9.6–7',M.CATALYST)
 opened = OpenedDumbbell(ligated.state, OPENING, OPENING)
 mixture = (*opened.rows(), *ss('Other cleavage products and reaction companions',
                               (role('Co-present material before cleanup'),)).rows())
 treated = g.product('user_treated', 'USER-processed cDNA and co-present cleavage products',
                     M.MOLECULAR, state=mixture, chemical_state=opened)
 g.react('user_treat', 'Open both hairpin loops with USER', K.DIGESTION,
         ((ligated, I.TEMPLATE), (user, I.CATALYST)), (treated,), source=OLIGO_SOURCE)
 bound = recover(g, 'ligation_cleanup', treated,
                 '§1.10: retain adapter-ligated DNA on 0.8× beads', state=opened)
 elution_source = 'NEB E6420 manual v6.0_01/24, §§1.10.9–1.10.12 and §1.11.1'
 te = g.input('ligation_eluent', '17 µL 0.1× TE', M.CONDITION, source=elution_source)
 cleared = g.product('ligation_cleared_eluate', 'Cleared adapter-ligated DNA eluate',
                     M.MOLECULAR, state=bound.state)
 g.react('elute_ligation', 'Recover adapter-ligated DNA in 0.1× TE',
         K.EXTRACTION, ((bound,I.TEMPLATE),(te,I.CONDITION)), (cleared,),
         changes_molecule=False,source=elution_source)
 clean3 = g.product('ligation_pcr_aliquot', '15 µL cleared eluate transferred to the index PCR tube',
                    M.MOLECULAR,state=cleared.state)
 rest = g.product('ligation_elution_remainder', 'Any untransferred eluate', M.MOLECULAR,state=cleared.state)
 g.react('transfer_ligation_eluate', 'Transfer the cleared eluate for index PCR', K.SPLIT,
         ((cleared,I.TEMPLATE),),(clean3,rest),changes_molecule=False,source=elution_source)
 g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Downstream use is unassigned.'))
 g.declare_reviewed_scope((te.id,'elute_ligation','transfer_ligation_eluate'),elution_source)
 denature_source = 'NEB E6420 v6.0_01/24, §§1.11.1A and 1.11.3'
 f = g.input('forward','E7335 Universal PCR Primer',M.OLIGO,state=UNIVERSAL,source=OLIGO_SOURCE)
 r = g.input('reverse','E7335 Index 1 PCR Primer',M.OLIGO,state=INDEXED,source=OLIGO_SOURCE)
 pol = g.input('index_polymerase','NEBNext Ultra II Q5 Master Mix',M.CATALYST)
 heat = g.input('index_denaturation','Initial denaturation of the index PCR mixture',
                M.CONDITION, source=denature_source)
 separated = g.product('opened_single_strands','Single cDNA strands after PCR denaturation',
                       M.MOLECULAR,state=exposed_strands(clean3.state), inferred=True)
 carried = tuple(g.product(material.id + '_carried', material.label, material.kind,
                           state=material.state) for material in (f, r, pol))
 g.react('index_denaturation_step', 'Separate the opened strands in the index PCR mixture',
         K.THERMAL_TREATMENT, ((clean3,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),
                              (pol,I.CATALYST),(heat,I.CONDITION)),
         (separated,*carried),changes_molecule=False,source=denature_source)
 f_ready, r_ready, pol_ready = carried
 g.declare_reviewed_scope((heat.id, 'index_denaturation_step'),denature_source)
 endpoint, index_copy, universal_copy = index_product(separated.state, clean3.state.closed.insert)
 index_geometry = StrandPCRGeometry(
     separated.state,
     (PCRStrandContact('First opened strand', r_ready.id, r_ready.state, index_copy.anneal_nt),),
     'The indexing primer pairs with an opened arm across the fragment dA junction. '
     'Its daughter provides the second PCR primer contact.',
 )
 duplex = Scene.duplex(endpoint.segments, label=endpoint.name)
 indexed=pcr(g,'index_pcr',separated,duplex,'Amplify the opened library and add P5, i7 and P7',
             f_ready,r_ready,pol_ready,
             geometry=index_geometry)
 for label, extension in (
     ('Index 1 primer contact on the opened strand', index_copy),
     ('Universal primer contact on the indexed PCR daughter', universal_copy),
 ):
     g.annotate(DetailView('index_pcr',label,extension.statement,state=extension))
 clean4=recover(g,'pcr_cleanup',indexed,'§1.12 0.9X beads; physically discard supernatant/washes')
 library_qc_source = 'NEB E6420 manual v6.0_01/24, §1.13'
 qc = g.product('library_bioanalyzer_sample', 'Finished-library sample for Bioanalyzer',
                M.QC, state=clean4.state)
 retained = g.product('library_after_qc', 'Finished library retained for sequencing',
                      M.MOLECULAR, state=clean4.state)
 g.react('sample_final_library', 'Take a separate final-library Bioanalyzer sample', K.SPLIT,
         ((clean4,I.TEMPLATE),),(qc,retained),changes_molecule=False, source=library_qc_source)
 assay = g.input('library_bioanalyzer_chip', 'High Sensitivity DNA chip',
                 M.CONDITION, source=library_qc_source)
 trace = g.product('library_bioanalyzer_trace', 'Analytical size and quality profile', M.QC)
 g.react('measure_library_bioanalyzer', 'Measure the prepared library aliquot',
         K.GENERIC, ((qc, I.TEMPLATE), (assay, I.CONDITION)), (trace,),
         changes_molecule=False, source=library_qc_source)
 g.mark_terminal(Terminal(trace.id, Disposition.QC,
                         'The guide specifies a 1 µL analytical input and permits omission of dilution at low input.'))
 g.declare_reviewed_scope(('sample_final_library', assay.id, 'measure_library_bioanalyzer'),
                          library_qc_source)
 sequence(g,retained,endpoint)
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('rna','lysis','prepare_rna','rt_primer','rt','rt_copy','tso','switch','wta_primer','wta_polymerase','wta','cdna_first_selection','cdna_first','cdna_rebind_selection','cdna_rebind','fs','fs_buffer','fragment','adapter','ligase','ligation_enhancer','ligate','user','user_treat','ligation_cleanup_selection','ligation_cleanup','forward','reverse','index_polymerase','index_pcr','pcr_cleanup_selection','pcr_cleanup','retain_library','library')
