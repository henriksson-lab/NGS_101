"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex,blunt_duplex_scene,dA_tailed_scene
import seqprimers as sp
SEQ_PRIMERS=()
ACQUIRED_ROLES=()
SEQUENCING_INTRO=''
SEQUENCING_UNAVAILABLE='Native complete primer/adapter strands and selected run are unassigned in this bounded source pass.'
SEQUENCING_ENDING='Illumina-compatible source kit endpoint; complete native primer geometry is unassigned.'
CAVEAT='Unassigned native adapter/primer regions are role tokens. Trim motifs constrain read-through sequence; they do not determine complete kit strands, ends or index placement. Recommendations are distinguished from an acquired run.'
SHOW_READ_CONTENT=False
I5=feature('sample_i5','sample_index','unknown')
I7=feature('sample_i7','sample_index','unknown')
def ss(label,parts):return molecule(label,tuple(parts))
def endpoint(label,payload,left,right):return Construct((left,*payload,right),name=label)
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
 lib=g.product('library','source-qualified sequencing library',M.LIBRARY,state=endpoint)
 g.react('retain_library','Retain recovered library for sequencing',K.GENERIC,((current,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib,SequencingPlan(library=endpoint,limitation=SEQUENCING_UNAVAILABLE))
 return lib

TITLE='NEBNext Single Cell / Low Input RNA'
NOTES='01_nebnext-single-cell-low-input-rna.html'
SOURCE='<a href="https://www.neb.com/en/-/media/nebus/files/manuals/manuale6420.pdf">NEB E6420 manual v6.0_01/24</a>, selectedSection1 cells/NEBNextUSER-dependent adapter route.'
OLIGO_GUIDE = "https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf#page=3"
SOURCE += f' <a href="{OLIGO_GUIDE}">NEB nonindexed oligo guide v8.0_6/24, pp. 3–4</a>, for the USER-dependent hairpin architecture.'
CAVEAT += (" The 3′ dT end and sealed junctions are inferred from the source dA tail "
           "and the nonindexed NEBNext hairpin architecture. Exact oligo-kit and "
           "USER-generated termini remain unassigned.")
CAVEAT+=' The source specifies the RT primer and TSO sequences. The first PCR contact is shown on an inferred copied TSO span. Full copying and amplicon extent remain unverified.'
SUMMARY = ("The view starts with template-switched cDNA. Earlier reverse transcription "
           "and template switching supplied the handles used for cDNA amplification. After "
           "cleanup, fragmentation and NEBNext adapter ligation prepare the cDNA for USER "
           "treatment and index PCR.")
RT_PRIMER='AAGCAGTGGTATCAACGCAGAGTAC'+'T'*30+'V'
TSO='GCTAATCATTGCAAGCAGTGGTATCAACGCAGAGTACATrGrGrG'
TSO_DNA=TSO[:-6]
CDNA_PCR_PRIMER='AAGCAGTGGTATCAACGCAGAGT'
RT_HANDLE=RT_PRIMER[:25]
DT=(Segment('source RT25nt handle',RT_HANDLE),Segment('source dT30','T'*30),Segment('source V anchor','V',placeholder=True))
TSO_PARTS=(Segment('source TSO DNA',TSO_DNA),Segment('terminalrGrGrG','GGG',note='three RNA guanosines'))
WTA=Construct((Segment('PCR-derived23nt end',CDNA_PCR_PRIMER),Segment('TSO ACAT','ACAT'),Segment('copiedTSO GGG','GGG',inferred=True),role('RNA-derived full-length cDNA'),Segment('anchor complement','B',placeholder=True),Segment('polyA','A'*30),Segment('RT handle complement',revcomp(RT_HANDLE))),name='source-qualified amplified cDNA')
SAMPLE=feature('library_index','sample_index','unknown',note='Separately chosen NEBNext oligo kit; single/dual layout, native widths/members unassigned')
def indexed_library(insert):
 return Construct((
     role('native separately selected oligo-kit end A'),
     *insert,
     role('native indexed end B; single/dual architecture unassigned',molecular_feature=SAMPLE),
 ),name='native E6420 sequencing endpoint')


FINAL_LIBRARY=indexed_library((role('fragmented full-length cDNA insert'),))
FINAL_CAPTION='Unassigned separately purchased adapter/index kit. USER-dependent route selected; no canonical dual-eight-base shell substituted.'
READ_SPECS = (sp.read_spec("Sequencing output", "75 per mate (recommended)",
                          "Paired transcript-derived cDNA reads", "include"),)
READ_SPECS_NOTE = ("The manual gives a typical paired-end recommendation that can vary with insert "
                   "length. No executed run or index cycle recipe is assigned.")

def native_adapter_junction(insert, *, opened=False):
    """Retained local seal before and after USER opens the distal hairpin."""
    sc = Scene()
    sc.strand("top", [
        *insert.segments,
        Segment("insert 3′ dA", "A"),
        Segment("hairpin arm from 5′ end", "X" * 6, placeholder=True, inferred=True),
    ], label="cDNA linked to the USER-processed adapter" if opened else
             "cDNA linked to the USER-sensitive adapter")
    sc.anneal("bottom", [
        Segment("hairpin arm to 3′ end", "X" * 6, placeholder=True, inferred=True),
        Segment("inferred adapter 3′ dT", "T", inferred=True),
        *complement_segments(insert.segments),
    ], to="top", pair=("inferred adapter 3′ dT", "insert 3′ dA"),
        label="opposite cDNA strand linked to the same adapter")
    sc.junction("top", "insert 3′ dA", "hairpin arm from 5′ end", "inferred seal")
    sc.junction("bottom", "inferred adapter 3′ dT", insert.segments[0].name + "'", "inferred seal")
    if opened:
        sc.note("top", "USER opens the distal hairpin. The insert-to-adapter seals are retained; "
                "exact cleavage termini remain unresolved.")
    else:
        sc.note("top", "The two arms connect through a U-containing loop beyond the displayed stem.")
    return sc


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 rna=g.input('rna','selected single-cell/low-cell input',M.BIOLOGICAL,state=ss('cell RNA',(role('polyadenylated source RNA'),)),primary=True)
 lysis=g.input('lysis','sourceCellLysisBuffer/RNaseInhibitor and cell RNA preparation §1.1–1.3',M.CONDITION)
 rna.state.strand('gDNA',(role('independent source cellular genomicDNA; downstream fate unassigned'),),label='cellular DNA is not a covalent RNA segment')
 prepared_rna=g.product('prepared_rna','source prepared RNA',M.MOLECULAR,state=rna.state)
 g.react('prepare_rna','Lyse/prepare cell RNA',K.GENERIC,((rna,I.TEMPLATE),(lysis,I.CONDITION)),(prepared_rna,),changes_molecule=False)
 primer=g.input('rt_primer','source NEBNextRT primer with T30V',M.OLIGO,state=Construct(DT))
 rt=g.input('rt','NEBNextSingleCellRT enzyme mix',M.CATALYST)
 first_state=ss('first-strand cDNA',(*DT,role('antisense copy of source RNA'),role('native terminal untemplated boundary')))
 first_state.strand('RNA',(role('independent native RNA template'),),label='source RNA retained; no covalent RNA-cDNA join')
 first_state.strand('gDNA',(role('independent cellular genomicDNA'),),label='DNA carryover unassigned')
 first=g.product('first','actual first-strand RNA/cDNA mixture',M.MOLECULAR,state=first_state)
 g.react('rt_copy','Synthesize first-strand cDNA',K.REVERSE_TRANSCRIPTION,((prepared_rna,I.TEMPLATE),(primer,I.STRUCTURAL),(rt,I.CATALYST)),(first,))
 tso=g.input('tso','source TSO with three terminalrG residues',M.OLIGO,state=Construct(TSO_PARTS))
 copied=tuple(Segment(p.name,p.top,p.tag,p.placeholder,True,feature=p.feature,length_bp=p.length_bp) for p in complement_segments(TSO_PARTS))
 switched_state=ss('actual switched ss-cDNA',(*DT,role('antisense copied RNA'),*copied))
 switched_state.strand('RNA',(role('independent source RNA; thermal fate unassigned'),),label='RNA beside cDNA')
 switched_state.strand('gDNA',(role('independent cellular genomicDNA'),),label='DNA carryover unassigned')
 switched=g.product('switched','source-qualified template-switched ss-cDNA',M.MOLECULAR,state=switched_state,inferred=True)
 g.react('switch','INFERRED copied-end geometry — template-switch using the source TSO',K.TEMPLATE_SWITCHING,((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rt,I.CATALYST)),(switched,))
 wprimer=g.input('wta_primer','one printed23nt cDNA PCR primer',M.OLIGO,state=Construct((Segment('cDNA PCR',CDNA_PCR_PRIMER),)))
 wpol=g.input('wta_polymerase','SingleCellcDNA PCR MasterMix; source11–21cycles',M.CATALYST)
 geometry = StrandPCRGeometry(
     switched.state,
     (PCRStrandContact("molecule", wprimer.id, wprimer.state, len(CDNA_PCR_PRIMER)),),
     "The single printed cDNA primer matches the copied TSO on the retained representative "
     "first strand. The RT-primer-derived side becomes accessible to the same primer only "
     "on a complementary copy. Full amplicon geometry remains open.",
     symmetric_species=True,
 )
 amp=pcr(g,'wta',switched,WTA,'INFERRED copied-end reference — one-primer full-length cDNA amplification',
         wprimer,None,wpol,geometry=geometry)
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
 prep = EndPreparedDuplex(insert, five_prime_phosphate=None, overhang_inferred=True)
 tailed = g.product('tailed', 'INFERRED — opposed 3′ dA cDNA ends', M.MOLECULAR,
                    state=dA_tailed_scene(prep, label='INFERRED — 3′ dA; 5′ groups and insert length unassigned'),
                    inferred=True)
 g.react('fragment', 'INFERRED — fragment, repair and A-tail cDNA in one FS reaction',
         K.FRAGMENTATION, ((cdna_ready, I.TEMPLATE), (fs, I.CATALYST), (fs_buffer, I.CONDITION)),
         (tailed,), source=fs_source)
 g.annotate(DetailView('fragment', 'INFERRED — blunt duplex before dA addition',
                      'The intermediate is represented within the combined FS reaction.',
                      state=polished))
 adapter=g.input('adapter','selected native NEBNext USER-dependent adapter; separately chosen kit/body unassigned',M.ADAPTER)
 ligase=g.input('ligase','UltraII ligation mix/enhancer:20C15min',M.CATALYST)
 ligated = g.product(
     'ligated', 'native adapter-ligated cDNA before USER', M.MOLECULAR,
     state=native_adapter_junction(prep.insert), inferred=True)
 geometry = reported_adapter_end(
     'NEBNext nonindexed USER-sensitive hairpin', kind='cohesive', polarity='3-prime',
     terminal_sequence='T', inferred=True, substrate_scenes=(tailed.state,),
     statement=('E6420 §§1.8–1.9 names FS End Prep followed by the selected USER-dependent '
                'adapter route. The NEB nonindexed oligo guide v8.0 pp. 3–4 describes the '
                'U-containing hairpin and prints a terminal T for its named adapter, supporting the inferred substrate and complementary '
                '3′ dT and sealed junctions are inferred; exact kit and strands are open.'))
 g.react('ligate', 'INFERRED — Seal the selected NEBNext cohesive hairpin §1.9', K.LIGATION,
         ((tailed, I.TEMPLATE), (adapter, I.STRUCTURAL), (ligase, I.CATALYST)),
         (ligated,), geometry=geometry)
 user=g.input('user','3µl USER:37C15min §1.9.6–7',M.CATALYST)
 retained_insert = Construct(ligated.state.strands['top'].segs).slice(
     'native cDNA interval', 'native cDNA interval')
 opened = native_adapter_junction(retained_insert, opened=True)
 mixture = native_adapter_junction(retained_insert, opened=True)
 mixture.strand('cleavage companions', [role('USER-cleaved adapter pieces and reaction companions')],
                label='Co-present material before bead cleanup')
 treated = g.product('user_treated', 'USER-processed cDNA and co-present cleavage products',
                     M.MOLECULAR, state=mixture)
 g.react('user_treat', 'Process the selected NEBNext adapter with USER', K.DIGESTION,
         ((ligated, I.TEMPLATE), (user, I.CATALYST)), (treated,))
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
 f=g.input('forward','native separately selected oligo-kit forward/universal primer',M.OLIGO)
 r=g.input('reverse','native separately selected indexed opposite primer; single/dual layout unassigned',M.OLIGO)
 pol=g.input('index_polymerase','UltraIIQ5; input-dependent PCR, typical8cycles',M.CATALYST)
 index_geometry = PCRGeometry.unavailable(
     clean3.state,
     reason='Section 1.11 consumes the recovered USER-processed adapter ligation. '
            'The separately purchased oligos may supply one combined pair or separate primers. '
            'The selected kit and founding contacts remain unassigned.',
 )
 endpoint=indexed_library(Construct(clean3.state.strands['top'].segs).slice(
     'native cDNA interval', 'native cDNA interval'))
 indexed=pcr(g,'index_pcr',clean3,endpoint,'Amplify actual USER-processed native fragments §1.11',f,r,pol,
             geometry=index_geometry)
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
 sequence(g,retained,retained.state)
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('rna','lysis','prepare_rna','rt_primer','rt','rt_copy','tso','switch','wta_primer','wta_polymerase','wta','cdna_first_selection','cdna_first','cdna_rebind_selection','cdna_rebind','fs','fs_buffer','fragment','adapter','ligase','ligate','user','user_treat','ligation_cleanup_selection','ligation_cleanup','forward','reverse','index_polymerase','index_pcr','pcr_cleanup_selection','pcr_cleanup','retain_library','library')
