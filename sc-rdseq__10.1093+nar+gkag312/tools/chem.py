"""Private sc-rDSeq preparation with a source-scoped inDrops handoff."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,INDEX2_PRIMER_RC
from protocol_graph import (AnnotationSlot, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, DetailView, Terminal, Disposition, DepositedReadLayout,
                            SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem)
from protocol_model import role
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
AUTHORITY='PublishedPMC13076218main70–76/98–142; SIactualFigS1p2/TableS1p20; nestedrDS_220.xlsxfirstsheetrows1–6. Closed3originals.'
INDROPS_HANDOFF = (
    "Zilionis et al. 2017, https://doi.org/10.1038/nprot.2016.154, steps 129 and 131–142. "
    "Inherited between sc-rDSeq post-RT pooling (Methods line 116) and the study-specific post-IVT cleanup."
)
ANCHOR='CGATGACGTAATACGACTCACTATAGGGATACCACCATGGCTCTTTCCCTACACGACGCTCTTC'
SP1='AGCAATCACTC'
SP2='TAGTAGACGAC'
RDS1='TGCGCA'
RUN_LENGTHS={'Read 1':50,'Read 2':70,'Index 1 (i7)':8,'Index 2 (i5)':8}
SOURCE_OLIGO_EXCEPTIONS={
    'round2_primer':'PublishedSIactualTableS1p20 prints whole NNNTAGTAGACGACNNN[8bp_Barcode2]AGCAATCACTC. Generic scraper mis-expands this named barcode macro; local source fixture checks the whole printed ordering and model retains exactly8 unknown cell-barcode positions. No source/chemistry waiver.'}
def scene(parts,**mods):
    sc=Scene();sc.strand('oligo',parts,**mods);return sc
def anchor_scene():return scene([Segment('source anchor',ANCHOR)],mod5='acrydite/iSpPC attachment/photocleavable spacer')
def umi(part):return Segment('UMI '+part,'NNN',placeholder=True,feature=feature('scrdseq.umi.'+part,'umi','random',group='scrdseq.umi',part=part,note='Complete combined identity/overlap/read spans unassembled'))
def bc1_scene():return scene([Segment('Spacer1 star',SP1),Segment('BC1','[8–10nt BC1]',placeholder=True,feature=feature('scrdseq.bc1','cell_barcode','combinatorial',group='scrdseq.cell',part='round1')),Segment('PE1 star',INDEX2_PRIMER_RC[:30])])
def bc2_scene():return scene([umi('round2_left'),Segment('Spacer2 star',SP2),umi('round2_right'),Segment('BC2','NNNNNNNN',placeholder=True,feature=feature('scrdseq.bc2','cell_barcode','combinatorial',group='scrdseq.cell',part='round2')),Segment('Spacer1 star',SP1)])
def capture_scene(which='rds',member=None):
    if which=='rds':
        if member is not None and(len(member)!=6 or set(member)-set('ACGT')):raise ValueError('rDS member must have six DNA bases')
        parts=[Segment('rDS star',member or '[6nt rDS member]',placeholder=member is None)]
    elif which=='polyt':parts=[Segment('captureN8','NNNNNNNN'),Segment('C5','CCCCC'),Segment('A12','A'*12)]
    else:raise ValueError('Unknown source capture branch')
    return scene(parts+[umi('round3'),Segment('Spacer2 star',SP2)])
def random_rt_scene():return scene([Segment('PE2 arm',TRUSEQ_READ2[-21:]),Segment('random RT hexamer','NNNNNN',note='Priming, not UMI')])
def index_scene(which):
    if which not in ('pe1','pe2'):raise ValueError('Select PE1/PE2')
    return scene([Segment('flowcell arm',P5 if which=='pe1'else P7),Segment('sample index','NNNNNNNN',placeholder=True,feature=feature('scrdseq.sample.'+which,'sample_index','unknown')),Segment('read arm',TRUSEQ_READ1 if which=='pe1'else TRUSEQ_READ2)])
def retained_pe1_arm():
    # Supplementary Figure S1 and Table S1. Round 1 completes the arm in a successful product.
    arm = revcomp(bc1_scene().strands['oligo'].segs[-1].top)
    inherited = arm[:-6]
    if not ANCHOR.endswith(inherited) or not TRUSEQ_READ1.endswith(arm):
        raise ValueError('The completed PE1 contact must follow the printed anchor and round-1 donor')
    return arm


def second_rt_cdna():
    primer = random_rt_scene().strands['oligo'].segs
    copied_arm = Segment('Copied PE1 interval on a fragment retaining it',
                         revcomp(retained_pe1_arm()), inferred=True)
    view = scene([*primer, Segment('Unassigned RNA-derived and barcode intervals', 'X' * 24,
                                  placeholder=True), copied_arm],
                 label='INFERRED — selected cDNA copied across the PE1 region')
    view.note('oligo', 'The represented cDNA came from an aRNA fragment retaining the PE1 arm. '
              'Read-through length, native barcode geometry and competing products remain open.')
    return view


def seq(sc):return ''.join(s.top for st in sc.strands.values()for s in st.segs)

def protocol_graph():
    g=ProtocolGraph('sc-rDSeq three-round factory/selectedsinglecellRNA library',authority=AUTHORITY,representation='published_instance')
    cells=g.input('cells','Source PC9 control cells for the single-cell analytical library',K.BIOLOGICAL,primary=True)
    x=g.input('beads','Sourcepolymerizedacrydite-primerhydrogels; exactanchorcomponent only, wholehydrogel/inheritedpolymerizationopaque',K.MOLECULAR,state=anchor_scene(),chemical_state={'modifications':('5acrydite','iSpPC non-nucleotide spacer')})
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return g.input(k,label,kind,**kw),role
    def op(k,label,kind=S.MAGIC,ports=(),product='Sourceheterogeneousmixture; fullsubstrates/products/off-products/occupancyunassembled',state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; fullmolecularproducts/endclasses/recoveryunassembled, no sourceabsenceclaim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ports),(y,),**kw);x=y
    def clean(k,label,*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Actual retainedfraction; imperfectrecovery/carryoverunassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Actual removedworkupfractions',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_conditions',label)),(y,w));g.discard(w,'Physicalworkup');x=y
    def allocate(k,label,qc=False):
        nonlocal x
        y=g.product(k+'_selected',label,K.QC if qc else K.MOLECULAR,state=x.state)
        r=g.product(k+'_remainder','Actualretained/untransferredstock; fateunassigned',
                    K.MOLECULAR,state=x.state)
        g.react(k,label,S.SPLIT,((x,R.TEMPLATE),),(y,r))
        g.mark_terminal(Terminal(y.id if qc else r.id,Disposition.QC if qc else Disposition.UNRESOLVED,label if qc else 'Untransferredstocknotautomaticallydiscarded'));x=r if qc else y
    def prepared(k,label,spec):
        st=g.input(k,label,K.MOLECULAR);out=[];ports=[]
        for suffix,kind,role,text in spec:
            m=g.product(k+'_'+suffix,text,kind);out.append(m);ports.append((m,role))
        g.react(k+'_components','Representcopresentcomponentsofsourcepreparedmix, noadditionalfreshsupplies',S.GENERIC,((st,R.TEMPLATE),),tuple(out),changes_molecule=False);return tuple(ports)
    for i in (1,2,3):
        k='round'+str(i)
        if i<3:
            ports=[inp(k+'_primer','Source9ul50uMBCprimer; actualwellbarcodeunassigned',K.OLIGO,R.STRUCTURAL,state=bc1_scene()if i==1 else bc2_scene())]
        else:
            ports=[inp('rds_pool','Source220memberrDSprimertemplatepool; fullmembersunassembled',K.OLIGO,R.STRUCTURAL,state=capture_scene()),inp('polyt_template','SourcepolyT5C8Nstar template',K.OLIGO,R.STRUCTURAL,state=capture_scene('polyt'))]
        op(k+'_load','Anneal the supplied round-specific template to the retained bead primers',S.HYBRIDIZATION,ports=tuple(ports)+(inp(k+'_loading_nts','Nucleotide component co-present in the 6 µL bead preparation',K.MOLECULAR,R.NUCLEOTIDES),inp(k+'_conditions','Sourcepriming/beadmixtureconditions; exactrouting/stockpackagingunassembled'),))
        ext=prepared(k+'_mix','Actual5ulextensionmix1.8Upolymerase/.3mMdNTP/1xbuffer',[
            ('enzyme',K.CATALYST,R.CATALYST,'SourceNEBM0537component'),('nts',K.MOLECULAR,R.NUCLEOTIDES,'Nucleotide component of the same extension mix'),('buffer',K.CONDITION,R.CONDITION,'Buffercopresentinsame5ulmix')])
        op(k+'_extension','Extend the retained bead primer using the round template',S.EXTENSION,ports=ext,
           product='Bead-associated extension products and reaction companions; precise products open')
        op(k+'_stop','Source20ulstop100mMKCl/10mMTris8/50mMEDTA/.1percentTween/RT10min',S.QUENCHING,(inp(k+'_stop_buffer','Actualsource20ulstopbuffer'),))
        allocate(k+'_qc','Source.5ulbeadsin9.5ulwaterbeforewashing; laterUV10min/2percentagaroseQC',qc=True)
        clean(k+'_wash','Sourcebeadcollection/single-strandwash/split-poolrouting; inheritedwashdetailsunassembled')
    op('exoi','Treat the final bead preparation with Exonuclease I',S.DIGESTION,ports=(inp('exoi_enzyme','SourceExoI',K.CATALYST,R.CATALYST),inp('exoi_conditions','Source1xbuffer/temperature; failedprimerremovalnotperfectspecificityclaim')))
    op('stop_exoi','Quench the final Exonuclease I treatment',S.QUENCHING,(inp('exoi_stop','Actualsourcestopbuffer'),))
    clean('factory_final','Sourcewash/two70umstrainers; completeandfailedprimerclassesunquantified')
    bead_source = 'Published PMC13076218 Methods lines 102–108, Production of sc-rDSeq barcoded hydrogel beads, and Supplementary Table S1.'
    for number in (1, 2, 3):
        prefix = f'round{number}'
        g.declare_reviewed_scope(
            tuple(f'{prefix}_{part}' for part in ('loading_nts', 'conditions', 'load', 'mix',
                                                'mix_components', 'extension', 'stop_buffer', 'stop',
                                                'qc', 'wash_conditions', 'wash')), bead_source,
        )
    g.declare_reviewed_scope(
        ('beads', 'round1_primer', 'round2_primer', 'rds_pool', 'polyt_template',
         'exoi_enzyme', 'exoi_conditions', 'exoi', 'exoi_stop', 'stop_exoi',
         'factory_final_conditions', 'factory_final'), bead_source,
    )
    allocate('bead_feed','Actual100–150ulbeadstockinletallocation;1500rcf2min')
    clean('bead_pellet','Sourceaspirateresidualbufferfrompackedbeads')
    feed=g.input('rt_feed_stock','Actual150ulfirstRTlysisstock:30buffer/15enzyme/10inhibitor/15Tris/10DTT/9IGEPAL/6dNTP/55water',K.MOLECULAR)
    feed_used=g.product('rt_feed_used','ActualRTlysisfeedallocation, volumeunassigned',K.MOLECULAR);feed_rest=g.product('rt_feed_rest','Untransferred150ulRTlysisstockremainder; amountunassigned',K.MOLECULAR)
    g.react('rt_feed_split','Allocateactualinletstock, not150uldropletvolume',S.SPLIT,((feed,R.TEMPLATE),),(feed_used,feed_rest));g.mark_terminal(Terminal(feed_rest.id,Disposition.UNRESOLVED,'Untransferredfeedstock'))
    fe=g.product('first_rt_enzyme','EnzymecomponentofallocatedRTlysisstock',K.CATALYST);fn=g.product('first_rt_nts','NucleotidecomponentofallocatedRTlysisstock',K.MOLECULAR);fb=g.product('first_rt_buffer','Buffer/Tris/DTT/inhibitor/IGEPAL/watercomponents',K.CONDITION)
    g.react('rt_feed_components','Copresentcomponentsoftheactualpreparedfeedallocation, notnewadditions',S.GENERIC,((feed_used,R.TEMPLATE),),(fe,fn,fb),changes_molecule=False)
    op('droplets','Sourcecells/beads/RTlysis/oil→1–3nldroplets;selectedsc-rDwell50uloil+20ulmineralaftercollection',ports=((cells,R.TEMPLATE),(fe,R.CATALYST),(fn,R.STRUCTURAL),(fb,R.CONDITION),inp('oil','Source3mlHFE7500/2percentsurfactantstock; exactallocation/remainderunassigned',K.MOLECULAR,R.STRUCTURAL)))
    op('uv','Source365nm6.5Jcm-2/ice10minprimerrelease',ports=(inp('uv_conditions','Sourcephotocleavageconditions; remainingbead/linkerfatesunassembled'),))
    first_rt_source = 'Published sc-rDSeq Methods, droplet reverse transcription and full-length cDNA recovery'
    droplet_input = x
    droplet_template = g.product('first_rt_rna', 'Native RNA in the prepared droplets', K.MOLECULAR,
                                 source=first_rt_source)
    carried_enzyme = g.product('first_rt_carried_enzyme', 'Reverse transcriptase already supplied in the droplets',
                               K.CATALYST, source=first_rt_source)
    carried_primer = g.product('first_rt_primer', 'Released barcoded primer in the same droplets',
                               K.OLIGO, source=first_rt_source)
    g.react('first_rt_inventory', 'Identify the already-present source RT components', S.GENERIC,
            ((droplet_input,R.TEMPLATE),),(droplet_template,carried_enzyme,carried_primer),
            changes_molecule=False,source=first_rt_source)
    x = droplet_template
    first_copy_view = Scene()
    first_copy_view.strand('cDNA', [role('Primer-derived barcode regions with unassigned member identity'),
                                   role('Source RNA-derived DNA interval')],
                           label='Representative first-strand cDNA')
    first_copy_view.strand('native RNA', [role('Possible co-present original RNA')],
                           label='Native RNA template; exact pairing and partition open')
    op('first_rt','Copy the native RNA with the primer and enzyme carried inside the droplets',
       S.REVERSE_TRANSCRIPTION, ((carried_enzyme,R.CATALYST),(carried_primer,R.STRUCTURAL),
                                 inp('first_rt_conditions','Reported ramped first-strand RT program')),
       product='First-strand cDNA in the same droplets',state=first_copy_view,source=first_rt_source)
    g.declare_reviewed_scope(('first_rt_inventory',droplet_template.id,carried_enzyme.id,
                              carried_primer.id,'first_rt'),first_rt_source)
    firstwell=g.product('first_well','One actual selected collected well; identity/volume unassigned',K.MOLECULAR,state=x.state)
    otherwells=g.product('other_wells','Other actual1–2 selected collected wells; exact count/identities/volumes unassigned',K.MOLECULAR,state=x.state)
    unselected=g.product('unselected_wells','Unallocated well-array material, if any; existence/amount/fate unassigned',K.MOLECULAR)
    g.react('well_allocation','Allocate actual2–3 collected-well contributions from firstRT well array; no fixed3-well or volume assignment',S.SPLIT,((x,R.TEMPLATE),),(firstwell,otherwells,unselected))
    g.mark_terminal(Terminal(unselected.id,Disposition.UNRESOLVED,'Any unselected array material is not implicitly pooled; no positive remainder quantity asserted'))
    pooled=g.product('well_pool_product','Actual pooled2–3well sample/1000–3000cells; identities/individual volumes unassigned',K.MOLECULAR,state=firstwell.state)
    g.react('well_pool','Physically combine one selected well plus actual remaining1–2 selected wells',S.POOL,((firstwell,R.TEMPLATE),(otherwells,R.TEMPLATE)),(pooled,));x=pooled
    clean('post_rt_oil', 'Remove excess mineral and carrier oil before breaking the pooled emulsion', state=x.state)
    op('break_droplets', 'Release the post-RT aqueous preparation by breaking the emulsion',
       S.GENERIC, (inp('demulsifier', 'Inherited PFO and HFE-7500 addition', K.MOLECULAR, R.STRUCTURAL),),
       product='Aqueous post-RT material, oil, beads and debris before separation', state=x.state,
       source=INDROPS_HANDOFF)
    clean('aqueous_recovery', 'Recover aqueous cDNA material and filter out beads and debris', state=x.state)
    exoi = inp('primer_exoi', 'Inherited Exonuclease I for unused primers', K.CATALYST, R.CATALYST)
    hinfi = inp('primer_hinfi', 'Inherited HinfI for primer-derived substrates', K.CATALYST, R.CATALYST)
    op('primer_digestion', 'Digest unused primer and primer-dimer material', S.DIGESTION,
       (exoi, hinfi), product='cDNA:RNA hybrid preparation with digestion products and possible carryover',
       source=INDROPS_HANDOFF)
    clean('hybrid_cleanup', 'Recover first-strand cDNA:RNA hybrids after inherited primer digestion')
    sss = inp('second_strand_mix', 'Inherited NEBNext mRNA Second Strand Synthesis module',
              K.CATALYST, R.CATALYST)
    op('second_strand', 'Synthesize the second DNA strand before IVT', S.EXTENSION,
       (sss,), product='Double-stranded cDNA carrying the T7 promoter in eligible products',
       source=INDROPS_HANDOFF)
    t7 = inp('ivt_t7', 'T7 RNA polymerase from the inherited HiScribe T7 kit', K.CATALYST, R.CATALYST)
    ntps = inp('ivt_ntps', 'Inherited IVT ribonucleotide pool', K.MOLECULAR, R.STRUCTURAL)
    op('through_ivt', 'Transcribe eligible double-stranded cDNA to amplified RNA', S.TRANSCRIPTION,
       (t7, ntps), product='Amplified RNA with DNA templates and possible reaction carryover',
       source=INDROPS_HANDOFF)
    clean('arna_clean','Source1.3xAMPureafterIVT/elute20ul10mMTris')
    saved=g.product('arna_backup','Actual9ulaRNAbackup-80C',K.MOLECULAR);used=g.product('arna_used','Actual9ulaRNAproduction',K.MOLECULAR);rest=g.product('arna_rest','Nominal2ulaRNAunallocated',K.MOLECULAR)
    g.react('arna_split','Actual20uleluate→9backup/9production/nominal2unassigned',S.SPLIT,((x,R.TEMPLATE),),(saved,used,rest));g.mark_terminal(Terminal(saved.id,Disposition.STORED,'SourceaRNAbackup'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'UnallocatedaRNA'));x=used
    fragment_view = scene([
        Segment('Inferred RNA copy of the completed PE1 arm', retained_pe1_arm().replace('T', 'U'),
                inferred=True),
        Segment('RNA-derived and barcode intervals', 'X' * 24, placeholder=True),
    ], label='INFERRED — fragment spanning the PE1 region')
    op('fragment_arna','Fragment the production aRNA with the named fragmentation reagent',
       S.FRAGMENTATION,(inp('fragment_reagent','Invitrogen AM8740 fragmentation reagent',
                            K.CONDITION,R.CONDITION),),
       product='Fragmented aRNA before reaction stop', state=fragment_view)
    op('stop_arna_fragmentation','Cool and add the fragmentation stop mix',S.QUENCHING,
       (inp('fragment_conditions','Fragmentation stop solution diluted in Tris'),),
       product='Quenched fragmented aRNA before bead cleanup', state=x.state)
    clean('fragment_clean','Source1.3xAMPure/elute10ulTris', state=x.state)
    op('second_rt_input','Carry the fragmented RNA to second RT; source volume differs',
       reason='The source does not reconcile the fragment eluate and RT input volumes.',
       product='Source-specified second RT RNA input with the selected fragment class', state=x.state)
    op('second_rt','Reverse-transcribe the fragmented aRNA with PE2-N6-v2',S.REVERSE_TRANSCRIPTION,ports=(inp('pe2_random','Source2ul100uMPE2-N6-v2',K.OLIGO,R.STRUCTURAL,state=random_rt_scene()),inp('rt2_enzyme','Source1ulStellarScript200Uul',K.CATALYST,R.CATALYST),inp('rt2_nts','Actual1ul10mMdNTP',K.MOLECULAR,R.NUCLEOTIDES),inp('rt2_conditions','Second RT buffer, DTT and inhibitor; 25 °C for 10 min followed by 50 °C for 60 min')),
       state=second_rt_cdna())
    op('second_rt_stop','Heat-terminate the post-fragmentation reverse transcription at 80 °C for 10 minutes',
       S.THERMAL_TREATMENT,(inp('second_rt_stop_heat','80 °C for 10 minutes'),),
       product='Heat-terminated cDNA reaction before water dilution',state=x.state,
       source='Published sc-rDSeq post-IVT library preparation, PMC13076218 JATS line 118')
    op('dilute','Source+20ulwaterto40ul',S.GENERIC,(inp('dilution_water','Actual20ulwater'),),
       state=x.state)
    keep=g.product('cdna_production','Actual20ulproductionhalf',K.MOLECULAR,state=x.state)
    save=g.product('cdna_backup','Actual20ulbackup-80C',K.MOLECULAR,state=x.state)
    g.react('cdna_split','Actual40ul→20backup/20production',S.SPLIT,((x,R.TEMPLATE),),(keep,save));g.mark_terminal(Terminal(save.id,Disposition.STORED,'SourcecDNAbackup'));x=keep
    clean('cdna_clean','Source1.2xAMPure/elute11.5ulTris',state=x.state)
    primers=g.input('index_primer_mix','ActualONE1ul25uM PE1/PE2 index-primer mix',K.MOLECULAR)
    pe1 = Construct(index_scene('pe1').strands['oligo'].segs, name='Table S1 PE1 index primer')
    pe2 = Construct(index_scene('pe2').strands['oligo'].segs, name='Table S1 PE2 index primer')
    f = g.product('pe1_index', 'PE1 oligo in the index-primer mix', K.OLIGO, state=pe1)
    r = g.product('pe2_index', 'PE2 oligo in the same index-primer mix', K.OLIGO, state=pe2)
    g.react('index_primer_components','Expose two copresent oligos of ONE source1ul mix; no fresh second addition',S.GENERIC,((primers,R.TEMPLATE),),(f,r),changes_molecule=False)
    pm=prepared('kapa_mix','Actual12.5ul2xKAPAHiFiHotStartReadyMix',[('enzyme',K.CATALYST,R.CATALYST,'SameReadyMixpolymerase'),('nts',K.MOLECULAR,R.STRUCTURAL,'SameReadyMixnucleotides'),('buffer',K.CONDITION,R.CONDITION,'SameReadyMixconditions')])
    first_template = Construct(x.state.strands['oligo'].segs, name='Selected second-RT cDNA')
    pe1_contact = PrimerExtension(first_template, pe1, len(retained_pe1_arm()),
                                  'PE1 binds a regional contact retained on the selected cDNA. '
                                  'Its outer tail is free.')
    pe2_contact = PrimerExtension(pe1_contact.product(), pe2,
                                  len(random_rt_scene().strands['oligo'].segs[0].top),
                                  'The PE1-founded copy supplies an oppositely oriented PE2 binding '
                                  'site. The full second-RT template occupancy remains open.')
    amplified = Scene.duplex(list(pe2_contact.product()),
                             label='INFERRED — regional duplex from sequential PE1 and PE2 copying')
    g.annotate(DetailView(x.id, 'INFERRED — PE2 contact after an initial PE1 copy',
                          pe2_contact.statement, state=pe2_contact))
    op('pcr', 'Amplify the recovered cDNA with both index primers', S.PCR,
       ((f, R.STRUCTURAL), (r, R.STRUCTURAL)) + pm, state=amplified,
       geometry=StrandPCRGeometry(
           x.state, (PCRStrandContact('oligo', f.id, pe1, len(retained_pe1_arm())),),
           pe1_contact.statement + ' The PE2 site belongs to the conditional first DNA copy.'),
       source='Published sc-rDSeq post-IVT library preparation, PMC13076218 JATS line 118')
    g.add_source_item(SourceItem(
        'pcr_reaction_vs_cost', 'Published Methods and Supplementary File 1, In house cost calculation',
        'The methods specify 12.5 µL ReadyMix per indexing PCR. The workbook budgets 25 µL '
        'per 3,000-cell sample and does not specify the per-reaction aliquot.'))
    g.cover_source_item(SourceCoverage(
        'pcr_reaction_vs_cost', 'excluded',
        reason='The Supplementary File 1 header itemizes procurement by 3,000-cell sample. '
               'The per-reaction Methods value supplies the molecular preparation.',
    ))
    clean('library_clean','Source.7xAMPure/elute20ulwater', state=x.state)
    g.declare_reviewed_scope(('index_primer_mix', 'index_primer_components', 'kapa_mix',
                              'kapa_mix_components', 'pcr', 'library_clean_conditions', 'library_clean'),
                             'Published PMC13076218, Library preparation line 118 and Supplementary Table S1. '
                             'Primer orders, shared mix allocations, PCR program and post-PCR cleanup are reported. '
                             'The local precursor and contacts are inferred for a selected product.')
    library_source = 'Published PMC13076218 library preparation and Sequencing Methods, lines 118 and 136'
    qc_aliquot = g.product('library_qc_selected', 'TapeStation analytical aliquot',
                           K.QC, state=x.state)
    production = g.product('library_qc_remainder', 'Library retained for sequencing',
                           K.LIBRARY, state=x.state)
    g.react('library_qc', 'Allocate a separate TapeStation aliquot', S.SPLIT,
            ((x, R.TEMPLATE),), (qc_aliquot, production), source=library_source)
    tape = g.input('d1000_screentape', 'Agilent 2200 TapeStation with High Sensitivity D1000 dsDNA kit', K.CONDITION)
    measured = g.product('library_qc_measured', 'Library size profile measured', K.QC)
    assayed = g.product('library_qc_assayed', 'TapeStation-assayed DNA aliquot',
                        K.QC, state=qc_aliquot.state)
    g.react('library_qc_measure', 'Measure the fragment size profile by TapeStation', S.GENERIC,
            ((qc_aliquot, R.TEMPLATE), (tape, R.CONDITION)), (measured, assayed),
            changes_molecule=False, source=library_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical size profile.'))
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Separate analytical material.'))

    archive_source = 'GSE282074 GSM8635331 and original SRX26741467/SRR31367870 XML'
    instrument = g.input('selected_instrument', 'Illumina NextSeq 2000 (selected PC9 archive)',
                         K.CONDITION, source=archive_source)
    lib = g.product('library', 'Retained sc-rDSeq library at acquisition', K.LIBRARY,
                    state=production.state, source=library_source)
    g.react('submit_library', 'Submit the selected PC9 sc-rDSeq library',
            S.GENERIC, ((production, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=library_source)
    g.declare_reviewed_scope(('library_qc', 'd1000_screentape', 'library_qc_measure',
                              instrument.id, 'submit_library', lib.id),
                             library_source + '; ' + archive_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=tuple(RUN_LENGTHS), read_lengths=RUN_LENGTHS,
        deposited_reads=(DepositedReadLayout(
            'SRR31367870', (('Read 1', 50), ('Read 2', 70)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR31367870',
        ),),
        limitation='The published Methods report 50/70/8/8 on NovaSeq 6000 for sc-rDSeq. '
                   'The matched PC9 archive GSM8635331 / SRR31367870 lists NextSeq 2000 '
                   'and fixed stored biological reads of 50 and 70 bases. It does not show '
                   'stored index reads. Exact in-molecule read boundaries remain open.',
    ))
    g.declare_reviewed_scope(('fragment_reagent','fragment_arna','fragment_conditions',
                              'stop_arna_fragmentation','pe2_random','rt2_enzyme','rt2_nts',
                              'rt2_conditions','second_rt'),AUTHORITY + ' library preparation Methods')
    g.add_source_item(SourceItem('volume_trace','MainfragmentaRNAeluate10ul; nextsecondRTcalls12ulRNAin20ulreaction.','Retainbothsourcevalues; stockorigin/dilution/allocationunassembled, no2ultopuporpublicationerrorclaim.150ulfirstRTinletstockisdifferentstage.'))
    # Reviewed 2026-12-20 (PMC13076218 JATS line 118): the internal volume mismatch is shown as a
    # published discrepancy; the molecular route does not depend on it.
    g.annotate(SourceDiscrepancy('second_rt_input', 'Fragment eluate and second-RT input volumes differ',
        (SourceClaim('Published Methods, Library preparation (PMC13076218 JATS line 118)',
                     'fragmented RNA was purified and eluted in 10 µl of 10 mM Tris–HCl'),
         SourceClaim('Same paragraph, next sentence (PMC13076218 JATS line 118)',
                     '12 µl RNA was mixed with the second-RT reagents in a 20 µl reaction')),
        'Carry the fragmented RNA into the second RT without assigning a transferred volume.',
        'Both values are printed in the same published paragraph; the listed second-RT components sum to 20 µl only with 12 µl of RNA.',
        'Whether the eluate was larger than stated, water was added, or the RNA volume is misprinted is not resolved. The molecular route shown does not depend on it.'))
    g.annotate(SourceDiscrepancy('submit_library', 'Sequencing instrument in the Methods and the archive differ',
        (SourceClaim('Published Methods, Sequencing (PMC13076218 JATS line 136)',
                     'sc-rDSeq libraries were sequenced on a NovaSeq 6000 with 50/70/8/8 cycles'),
         SourceClaim('GEO GSM8635331 and SRA SRX26741467/SRR31367870 records',
                     'the selected PC9 sc-rDSeq run lists an Illumina NextSeq 2000')),
        'Use the published 50/70/8/8 cycle plan and name the archived instrument for the selected run.',
        'The published Methods and the original archive XML were both inspected.',
        'Whether this run differs from the general Methods or the archive metadata is wrong is not resolved.'))
    g.cover_source_item(SourceCoverage('volume_trace', 'modelled', 'second_rt_input'))
    g.declare_reviewed_scope((
        'post_rt_oil_conditions', 'post_rt_oil', 'demulsifier', 'break_droplets',
        'aqueous_recovery_conditions', 'aqueous_recovery', 'primer_exoi', 'primer_hinfi',
        'primer_digestion', 'hybrid_cleanup_conditions', 'hybrid_cleanup',
        'second_strand_mix', 'second_strand', 'ivt_t7', 'ivt_ntps', 'through_ivt'),
        INDROPS_HANDOFF)
    g.declare_reviewed_scope(
        ('cells', 'bead_feed', 'bead_pellet_conditions', 'bead_pellet', 'rt_feed_stock',
         'rt_feed_split', 'rt_feed_components', 'oil', 'droplets', 'uv_conditions', 'uv',
         'first_rt_conditions', 'well_allocation', 'well_pool'),
        'Published sc-rDSeq, PMC13076218 Methods lines 112–116, microfluidic inlet preparation, '
        'primer release, retained droplet RT and pooled recovery. The source does not assign '
        'individual chamber contents or exact transferred amounts.',
    )
    g.declare_reviewed_scope(
        ('arna_clean_conditions', 'arna_clean', 'arna_split', 'fragment_clean_conditions',
         'fragment_clean', 'second_rt_input', 'second_rt_stop_heat', 'second_rt_stop', 'dilution_water', 'dilute',
         'cdna_split', 'cdna_clean_conditions', 'cdna_clean'),
        'Published sc-rDSeq, PMC13076218 Methods line 118, post-IVT library preparation. '
        'Both storage allocations and the physical fresh-water dilution are explicit. '
        'The discrepancy between fragmented aRNA eluate and second RT input is unresolved.',
    )
    g.add_source_item(SourceItem('inheritance','Exact inherited hydrogel factory and occupied molecular products',
                                 'Zilionis2017 10.1038/nprot.2016.154; study-specific rDS and polyT assembly still unresolved.'))
    return g



PAGE_FILE = 'sc-rdseq.html'


def render_page():
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    states = graph.materials
    route = Workflow(MolecularState('Fragmented amplified RNA retaining the candidate PE1 region',
                                    tuple(states['fragment_clean_kept'].state.rows())), track_graph=False)
    route.react('Copy the selected fragment with the PE2-linked random hexamer',
                states['cdna_clean_kept'].state.rows(), name='Conditional second-RT cDNA',
                note='The Methods list 10 µL of fragmented RNA eluate and 12 µL entering second RT. '
                     'The exact transfer remains open.')
    route.react('Copy with the PE1 index primer first, then with the PE2 index primer',
                states['library'].state.rows(), name='Conditional indexed duplex for sequencing',
                note='The shown contact order applies to the selected product class. Bead cleanup '
                     'and a separate TapeStation QC aliquot precede acquisition.')
    return "\n".join((
        head('sc-rDSeq'), '<main class="wrap"><h1>sc-rDSeq</h1>',
        '<p><a href="01_sc-rdseq.html">Research notes</a></p>',
        '<p>Private preview of the PC9 control single-cell RNA library.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', plan.read_lengths['Read 1'], 'Cell barcode and molecular barcode intervals', 'extract'),
            read_spec('Read 2', plan.read_lengths['Read 2'], 'Transcript-derived sequence used for alignment', 'include'),
            read_spec('Index 1 (i7)', plan.read_lengths['Index 1 (i7)'], 'P7-side sample index', 'extract'),
            read_spec('Index 2 (i5)', plan.read_lengths['Index 2 (i5)'], 'P5-side sample index', 'extract'),
        ), plan.limitation),
        panel(states['library'].state.rows(), caption='INFERRED — recovered duplex with two sample-index windows'),
        '<h2>From fragmented amplified RNA to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Full droplet preparation and single-cell library workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        "</main>",
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();p=sources_root()/HERE.parent.name/'nar_gkag312_supp_gkag312_supplemental_files_supplementary_data.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1093/nar/gkag312')):
        t=''.join(p.read_text().split()).upper()
        for name,value in [('modifiedanchor','/5ACryd/iSpPC/'+ANCHOR),('BC2template','NNN'+SP2+'NNN[8bp_Barcode2]'+SP1),('randomRT',seq(random_rt_scene())),('PE1index',P5+'[8bp_Index1]'+TRUSEQ_READ1),('PE2index',P7+'[8bp_Index2]'+TRUSEQ_READ2)]:c('Wholepublishedordering '+name,value.upper()in t,True)
    z=sources_root()/HERE.parent.name/'nar_gkag312_supp_gkag312_supplemental_files.zip'
    if have(c,Source(z,'https://doi.org/10.1093/nar/gkag312')):
        import zipfile,io,xml.etree.ElementTree as E
        with zipfile.ZipFile(z)as outer:data=outer.read('Supplementary File 2.sc-rDSeq Barcode primers.zip')
        with zipfile.ZipFile(io.BytesIO(data))as inner:data=inner.read('rDS_220.xlsx')
        with zipfile.ZipFile(io.BytesIO(data))as book:
            ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
            strings=[''.join(n.itertext())for n in E.fromstring(book.read('xl/sharedStrings.xml')).findall('s:si',ns)]
            row=E.fromstring(book.read('xl/worksheets/sheet1.xml')).findall('s:sheetData/s:row',ns)[1]
            cells=[]
            for cell in row:
                v=cell.find('s:v',ns);cells.append(strings[int(v.text)]if cell.attrib.get('t')=='s'else v.text)
            c('PublishednestedworkbookrDS1wholeordering',''.join(cells[1].split()),RDS1+'NNN')
    c('AcryditePCaddsnoDNAbase',seq(anchor_scene()),ANCHOR)
    c('BC1lengthunassigned',bc1_scene().strands['oligo'].segs[1].length_bp,None)
    c('Cellbarcodestructured',bc2_scene().strands['oligo'].segs[3].feature.role,'cell_barcode')
    c('UMIstructured',bc2_scene().strands['oligo'].segs[0].feature.role,'umi')
    c('SecondRTN6notUMI',random_rt_scene().strands['oligo'].segs[1].feature,None)
    try:capture_scene('rds','AAA');bad=False
    except ValueError:bad=True
    c('RejectmalformedrDSmember',bad,True)
    c('FactoryQCnotproduction',g.terminals['round1_qc_selected'].disposition,Disposition.QC)
    c('aRNAbackupstored',g.terminals['arna_backup'].disposition,Disposition.STORED)
    c('aRNArestnotwaste',g.terminals['arna_rest'].disposition,Disposition.UNRESOLVED)
    c('First RT inventory comes from the UV-treated droplets',
      g.steps['first_rt_inventory'].inputs[0].material,'uv_product')
    c('First RT uses the co-present template and supplies from that inventory',
      tuple(port.material for port in g.steps['first_rt'].inputs[:3]),
      ('first_rt_rna','first_rt_carried_enzyme','first_rt_primer'))
    c('SecondRTsourceallocationtrace',g.steps['second_rt'].inputs[0].material,'second_rt_input_product')
    c('cDNAbackupstored',g.terminals['cdna_backup'].disposition,Disposition.STORED)
    c('Cleanupusesproductionhalf',g.steps['cdna_clean'].inputs[0].material,'cdna_production')
    c('Oneactualindexmix',g.steps['index_primer_components'].inputs[0].material,'index_primer_mix')
    c('PCRusescopresentindexcomponents',set(p.material for p in g.steps['pcr'].inputs if p.material in ('pe1_index','pe2_index')),{'pe1_index','pe2_index'})
    c('Physicalwellpool',g.steps['well_pool'].kind,S.POOL)
    c('Pooledwellcontributions',set(p.material for p in g.steps['well_pool'].inputs),{'first_well','other_wells'})
    c('PE1 contact uses the completed round-1 arm on the selected second-RT material',
      g.steps['pcr'].geometry.contacts[0].anneal_nt, 30)
    c('The recovered duplex carries the two printed index positions',
      {p.feature.id for p in g.materials['library'].state.strands['top'].segs if p.feature},
      {'scrdseq.sample.pe1', 'scrdseq.sample.pe2'})
    c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
