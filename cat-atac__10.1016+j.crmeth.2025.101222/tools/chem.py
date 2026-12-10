"""Private CAT-ATAC: source-owned modified primer/splint and ordered capture routes."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, revcomp, feature
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('source products unassembled','[unassembled]',placeholder=True)]);return s

from nextera import ADAPTOR_S5
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
AUTHORITY='PublishedPMC12859477main122/379–425/486 andDocumentS1MethodS1originalp16–20; actualp16/p19 tables read. Two originals only.'
CS1='TTGCTAGGACCGGCCTTAAAGC'
RT_ORDERING='/5Phos/'+ADAPTOR_S5+'N'*12+CS1
SPLINT_BASES='TGACGCTGCCGACGACAGACGCG'
SPLINT_ORDERING='TGACGCTGCC+G+A+C+G+ACAGACGCG/3Phos/'
R2_TSO=TRUSEQ_READ2+'AAGCAGTGGTATCAACGCAGAG'
PARTIAL_P5=P5[:21]
INDEXES={'6a':'TTCGCAGT','6b':'CGAGACTA','6c':'ACAGCTCA','6d':'AAGTGTCG','6e':'AGTAAACC','6f':'CCGTTTAG'}
SAMPLE_SHEET_I7={k:revcomp(v)for k,v in INDEXES.items()}
def index_primer(which):return P7+INDEXES[which]+TRUSEQ_READ2

def rt_parts():
    return [Segment('RT first5',ADAPTOR_S5[:5]),Segment('RT next10',ADAPTOR_S5[5:15]),Segment('rest NexteraR1',ADAPTOR_S5[15:]),Segment('source UMI','N'*12,placeholder=True,feature=feature('cat_atac.umi','umi','random')),Segment('source CS1 complement',CS1)]
def splint_parts():
    return [Segment('DNA pair10',SPLINT_BASES[:10]),Segment('LNA pair5',SPLINT_BASES[10:15],note='Five sourceLNA residues; unmodifiedDNA thermodynamics not asserted'),Segment('bead-complementary arm',SPLINT_BASES[15:],note='Source sequence retained; whole occupied bead arm not assembled')]
def rt_scene():
    s=Scene();s.strand('rt',rt_parts(),mod5='P');return s

def splint_scene():
    s=Scene();s.strand('splint',splint_parts(),mod3='P');return s

def duplex():
    # Exact source local15bp interface; full bead/gRNA binding and copiedproduct omitted.
    s=Scene();s.strand('rt',rt_parts(),mod5='P',label='Source original RT-primer component; copiedgRNA extension unassembled')
    s.anneal('splint',splint_parts(),to='rt',pair=('DNA pair10','RT next10'),unpaired=('bead-complementary arm',),mod3='P')
    s.ligation_end('rt','RT first5',kind='splinted',polarity='5-prime',owner='adapter',text='SourceRT5P localcapturecomponent; completebead3end/occupiedgRNAcDNAjunctionunassembled')
    return s

def primer(seq,index_family=False):
    s=Scene()
    if index_family:segs=[Segment('P7',P7),Segment('selected source i7','N'*8,placeholder=True,feature=feature('cat_atac.i7','sample_index','unknown',note='One of six printed index choices; actual per-sample choice unassigned')),Segment('R2 tail',TRUSEQ_READ2)]
    else:segs=[Segment('source whole primer',seq)]
    s.strand('primer',segs);return s

def protocol_graph():
    b=B('CAT-ATAC published three-modality capture preparation',AUTHORITY,'Source preparedperturbedcells; constructdelivery/editingtreatments outside graph');g=b.g
    def qc(key,label,amount=None):
        a=g.product(key+'_analytical',label,K.QC);r=g.product(key+'_kept','Actual retained productionstock afterQC; recoveryunassigned',K.MOLECULAR)
        g.react(key,label,S.SPLIT,((b.x,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(a.id,Disposition.QC,'Actualanalyticalaliquot notreturnedtoproduction.'));b.x=r
    def pcr(key,label,reverse,index_family=False):
        bulk=g.input(key+'_stock','Actual source100ulPCRstock:50ulKapaHiFiHotStartReadyMix+4ul10uMforward+4ul10uMreverse+37ulwater; template5ulseparate',K.MOLECULAR)
        f=g.product(key+'_f','Sourceoligo8partialP5 component ofsamepreparedstock',K.OLIGO,state=primer(PARTIAL_P5))
        r=g.product(key+'_r','Sourceoligo'+('6a-fselectedindexfamily'if index_family else'5R2TSO')+'component ofsamepreparedstock',K.OLIGO,state=primer(reverse,index_family),chemical_state={'source_choices':{k:index_primer(k)for k in INDEXES}}if index_family else{'source_ordering':reverse})
        e=g.product(key+'_enzyme','SamepreparedKAPAHiFi enzymecomponent',K.CATALYST);nt=g.product(key+'_nt','SamepreparedReadyMix nucleotidecomponent',K.MOLECULAR);buf=g.product(key+'_buffer','SamepreparedPCRbuffer/waterconditions',K.CONDITION)
        g.react(key+'_components','OnepreparedPCRstockcomponents, not freshduplicateadditions',S.GENERIC,((bulk,R.TEMPLATE),),(f,r,e,nt,buf),changes_molecule=False)
        b.op(key,label,S.PCR,((f,R.STRUCTURAL),(r,R.STRUCTURAL),(e,R.CATALYST),(nt,R.STRUCTURAL),(buf,R.CONDITION)),geometry=PCRGeometry.unavailable(unknown_scene(),reason='Wholebead/gRNA/TSO/PCRproduct and actualsampleindexchoice/primerlandingunassembled. Whole sourceprimers/choice inventory retained.'))
    b.op('extract_nuclei', 'Extract nuclei using the linked 10x cell-line protocol',
         S.EXTRACTION, (b.cond('nuclear_preparation', 'Historical 10x extraction preparation'),),
         product='Recovered nuclei for tagmentation; exact extraction fractions are unassigned')
    b.op('tagment','Sourcetagmentnuclei accordingto historical10xMultiomeprotocol',S.MAGIC,(b.stock('tagment_preparation','ActualhistoricalTn5/loadedoligo/molecularpreparationstock, wholecompositionunassembled',K.MOLECULAR,R.STRUCTURAL),))
    nuclei=b.x
    rt=g.input('rt_primer','Sourceoligo1'+RT_ORDERING,K.OLIGO,state=rt_scene(),chemical_state={'source_ordering':RT_ORDERING,'five_prime':'P','UMI_length':12})
    sp=g.input('splint','Sourceoligo2'+SPLINT_ORDERING,K.OLIGO,state=splint_scene(),chemical_state={'source_ordering':SPLINT_ORDERING,'LNA_one_based_positions':(11,12,13,14,15),'three_prime':'P'})
    paired=g.product('rt_splint','SourcepreannealedRT/splintduplex, exactlocal15bpinterface only',K.MOLECULAR,state=duplex(),chemical_state={'source_orderings':(RT_ORDERING,SPLINT_ORDERING),'fullbindingcontexts':'unassembled'})
    g.react('anneal','Sourcepreannealoligos1/2 perlinkedIDTmethod; exactthermalprogrammeunreviewed',S.HYBRIDIZATION,((rt,R.TEMPLATE),(sp,R.STRUCTURAL),b.cond('anneal_conditions','SourceIDTannealinginstructions ordinaryunread')),(paired,))
    b.x=nuclei
    b.op('gem', 'Form GEMs with the prepared barcoding mix', S.GENERIC,
       ((paired,R.STRUCTURAL),b.stock('barcoding_mix','Source49.5ulbarcodingreagentmix, molecularNTs/componentsunassembled',K.MOLECULAR,R.STRUCTURAL),b.stock('gem_tso','Source1.1ultemplateswitcholigo, wholeorderingunassembled; not automaticallyPCRoligo5',K.OLIGO,R.STRUCTURAL),b.stock('barcoding_enzymes','Source7.5ulbarcodingenzymemix',K.CATALYST,R.CATALYST),b.stock('hi_t4','Source3ulHiT4ligaseNEBM2622S, sameadditionthroughthermalprogramme',K.CATALYST,R.CATALYST),b.stock('bead_arms','ActualMultiomegelbeads/capturearms; wholeoligos/physicalallocationunassembled',K.MOLECULAR,R.STRUCTURAL,chemical_state={'cell_barcode_feature':feature('cat_atac.cell','cell_barcode','unknown'),'source_diagram_BC_length':16}),b.cond('gem_conditions','Source1.9ulreducingagent;1ulRTsplintdescribed0.5uM; total64ul; stock/finalconventionunassigned')),
       product='GEM preparation containing the source nuclei, beads and barcoding reagents before incubation; occupancy unassigned')
    b.op('atac_preligation','Source25C30min ATACcaptureligation precedes highertemperatureRT',S.MAGIC,(b.cond('first25','Source25C30min'),),reason='Source operationorder is explicit. Full ATACend/beadligation substrates/products and competingRTfill-inclasses unassembled, not assumed frompaperhypothesis.')
    b.op('rt53','Source53C45min gRNART/templateswitching andRNAcapture',S.MAGIC,(b.cond('rt_conditions','Source53C45min; catalysts/primers/NTs retainedfromsameGEMmix, nofreshaddition'),),reason='KnownsourceRT/TSO positive; whole gRNA/RNA/bead substrates/products andquantitativeconversion unassembled.')
    b.op('post25','Source25C30min afterRT, then4Chold; HiT4availablefromsameGEMstock',S.MAGIC,(b.cond('post25_conditions','SourcepostRT25C30min then4C'),),reason='SourcepostRTcaptureligation retained; knownRT5P/LNAsplintlocalinterface represented inGEMmaterial, fullbead/occupiedcopiedgRNAjunctions and sealed products unassembled.')
    b.op('gem_recover','SourcefollowhistoricalMultiomepostGEMworkflowuntilcleanup',S.MAGIC,(b.stock('gem_recovery_preparation','ActualhistoricalGEMrecovery/workupmolecularstocks, allocationsunassembled',K.MOLECULAR,R.STRUCTURAL),))
    b.clean('modified_cleanup','Source3.2xSPRI160ul+1.8xisopropanol90ul replacing1.8xbeads; intendedssgRNAcDNAretention, recoveryunassigned')
    b.op('preamp','SourcehistoricalMultiomepreamp stage; exactstocks/cyclesandwholeprimersunassembled',S.MAGIC,(b.stock('preamp_preparation','Actualsourcehistoricalpreampstock withmolecularnucleotides/primers/catalysts, wholeformulationunassembled',K.MOLECULAR,R.STRUCTURAL),))
    atac=g.product('atac_preparation','Actual sourceATAClibrarypreparationinputfromsameGEMpopulation, exactallocationunassembled',K.MOLECULAR)
    gex=g.product('gex_preparation','Actual sourceGEXlibrarypreparationinputfromsameGEMpopulation, exactallocationunassembled',K.MOLECULAR)
    cap=g.product('crispr_preamp','Actual sourceCRISPRpreampstock, exactrelation/amountallocatedfromstandardworkflowunassembled',K.MOLECULAR)
    rem=g.product('preamp_remainder','Untransferredstandardworkflowstock/fractions, fateunassembled',K.MOLECULAR)
    g.react('library_allocations','SourceATAC/GEXstandardroutes andCRISPRpreampaliquots; wholephysicalallocationsequenceunassembled',S.MAGIC,((b.x,R.TEMPLATE),),(atac,gex,cap,rem),reason='Sourcepositive3libraryroutes; exact historicalfractionation/aliquot/retention scheduleunassembled. RemovedlargeCRISPRfractionnotinventedasGEXinput.');g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Otheractualworkflowstockfatesunassembled.'))
    b.x = gex
    gex_reference = '10x CG000338 Rev. B, GEX library construction, steps 7.1–7.6'
    fragment = Construct([Segment("Unassigned GEX fragment", "XXXXXXXX", placeholder=True)])
    ready = dA_tailed_scene(EndPreparedDuplex(
        fragment, five_prime_phosphates=(None, None), overhang_inferred=True),
        label="INFERRED — guide-qualified GEX duplex with opposed 3′ dA ends")
    b.op('gex_library_prep', 'INFERRED — fragment, repair and A-tail the GEX cDNA',
         S.FRAGMENTATION, (b.stock('gex_fragment_mix', 'Multiome fragmentation and end-prep enzyme mix',
                                  source=gex_reference),), state=ready)
    b.clean('gex_preligation_cleanup', 'GEX double-sided cleanup before adapter ligation')
    adapter = b.stock('gex_adapter_stock', 'Multiome GEX adapter stock; native order unassigned',
                      K.ADAPTER, R.STRUCTURAL, source=gex_reference)
    ligase = b.stock('gex_ligase', 'Multiome GEX ligation mix', source=gex_reference)
    ligated = Scene.duplex(
        [Segment('Unassigned adapter-bearing end', 'X' * 8, placeholder=True, inferred=True),
         *fragment.segments,
         Segment('Unassigned opposite end', 'X' * 8, placeholder=True, inferred=True)],
        label='INFERRED — guide-qualified adapter-ligated host GEX interval',
    )
    ligated.note('top', 'The selected cDNA fragment persists in the ligated material. '
                        'Adapter widths and junctions are open.')
    b.op('gex_adapter_ligation', 'INFERRED — ligate adapters to prepared GEX fragments',
         S.LIGATION, (adapter, ligase), state=ligated,
         geometry=AdapterLigationGeometry.unavailable(
             'The guide shows repair and A-tailing before cleanup and ligation. '
             'Native adapter order and occupied seals remain open.', b.x.state))
    b.clean('gex_postligation_cleanup', 'GEX adapter-ligation cleanup')
    index_well = g.input('gex_index_well', 'One Rev. B Dual Index TT Set A well',
                         K.MOLECULAR, inferred=True, source=gex_reference)
    forward = g.product('gex_pcr_forward', 'First primer class from that index well',
                        K.OLIGO, inferred=True, source=gex_reference)
    reverse = g.product('gex_pcr_reverse', 'Second primer class from that index well',
                        K.OLIGO, inferred=True, source=gex_reference)
    g.react('gex_index_well_components', 'INFERRED — identify primer roles in the same index well',
            S.GENERIC, ((index_well, R.TEMPLATE),), (forward, reverse), changes_molecule=False,
            source=gex_reference)
    polymerase = b.stock('gex_pcr_mix', 'Multiome GEX sample-index PCR mix', source=gex_reference)
    indexed = Scene.duplex(
        (Segment('P5-side interval', 'XXXXXXXX', placeholder=True),
         Segment('i5 sample index', 'N' * 10, placeholder=True,
                 feature=feature('cat_atac.gex.i5', 'sample_index', 'unknown')),
         Segment('Read 1 arm', TRUSEQ_READ1, inferred=True),
         Segment('Host cell barcode', 'N' * 16, placeholder=True,
                 feature=feature('cat_atac.cell', 'cell_barcode', 'unknown')),
         Segment('Host transcript UMI', 'N' * 12, placeholder=True,
                 feature=feature('cat_atac.gex.umi', 'umi', 'random')),
         Segment('Poly(dT) tract', 'T' * 30, inferred=True),
         Segment('Degenerate poly(dT) anchor', 'VN', placeholder=True),
         *fragment.segments,
         Segment('Read 2 arm complement', revcomp(TRUSEQ_READ2), inferred=True),
         Segment('i7 sample index', 'N' * 10, placeholder=True,
                 feature=feature('cat_atac.gex.i7', 'sample_index', 'unknown')),
         Segment('P7-side interval', 'XXXXXXXX', placeholder=True)),
        label='INFERRED — conventional host GEX library reference',
    )
    indexed.note('top', 'The internal arms and identifiers follow the Rev. B appendix. '
                        'The historical adapter orders and actual sample index bases remain open.')
    b.op('gex_index_pcr', 'INFERRED — amplify and index the GEX library', S.PCR,
         ((forward, R.STRUCTURAL), (reverse, R.STRUCTURAL), polymerase),
         geometry=PCRGeometry.unavailable(
             b.x.state, reason='The retained adapter-bearing GEX eluate is the template. '
                               'Exact historical primer orders and occupied contacts remain open.'),
         state=indexed)
    b.clean('gex_post_pcr_cleanup', 'GEX double-sided cleanup after sample-index PCR')
    g.declare_reviewed_scope(
        ('gex_fragment_mix', 'gex_library_prep', 'gex_preligation_cleanup_condition',
         'gex_preligation_cleanup', 'gex_adapter_stock', 'gex_ligase', 'gex_adapter_ligation',
         'gex_postligation_cleanup_condition', 'gex_postligation_cleanup', index_well.id,
         'gex_index_well_components', 'gex_pcr_mix', 'gex_index_pcr', 'gex_post_pcr_cleanup_condition',
         'gex_post_pcr_cleanup'),
        'CAT-ATAC Document S1, Method S1 step 7 delegates GEX workup; '
        + gex_reference + ' and Appendix p. 80 support the internal GEX reference.',
    )
    gex_run_source = 'Published CAT-ATAC Methods, sequencing, PMC12859477 line 486'
    gex_device = g.input('gex_sequencer', 'Illumina NovaSeq X', K.CONDITION,
                         source=gex_run_source)
    glib = g.product('gex_library', 'Source CAT-ATAC GEX library', K.LIBRARY, state=b.x.state)
    g.react('gex_load', 'Submit the GEX preparation separately to the NovaSeq X', S.GENERIC,
            ((b.x, R.TEMPLATE), (gex_device, R.CONDITION)), (glib,),
            changes_molecule=False, source=gex_run_source)
    g.declare_reviewed_scope((gex_device.id, 'gex_load'), gex_run_source)
    g.sequence(glib, SequencingPlan(
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Index 2 (i5)', 'Read 2'),
        read_lengths={'Read 1': 28, 'Index 1 (i7)': 10, 'Index 2 (i5)': 10, 'Read 2': 90},
        deposited_reads=(DepositedReadLayout(
            'SRR32265752', (('Stored field 1', 101), ('Stored field 2', 101)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR32265752',
        ),),
        limitation='The published Methods specify the separate NovaSeq X GEX run and its '
                   'cycle counts. The Rev. B gene-expression appendix supplies the reported '
                   'library-family interpretation. GEO GSM8780566 and ENA SRR32265752 identify '
                   'a paired vehicle-treated K562 host GEX deposit. The exact SRA record stores '
                   'two fixed 101-base fields without assigning individual field roles. The '
                   'study guide revision, native primer '
                   'contacts and sample indexes remain open.'))
    b.x = atac
    atac_reference = '10x CG000338 Rev. B, ATAC library construction, steps 5.1–5.2'
    atac_primer_b = b.stock('atac_primer_b', 'Multiome ATAC SI-PCR Primer B',
                            K.OLIGO, R.STRUCTURAL, source=atac_reference)
    atac_sample_index = b.stock('atac_index_n', 'Multiome ATAC Sample Index N, Set A',
                                K.OLIGO, R.STRUCTURAL, source=atac_reference)
    atac_amplification_mix = b.stock('atac_amplification_mix', 'Multiome ATAC Amp Mix',
                                     source=atac_reference)
    b.op('atac_index_pcr', 'INFERRED — amplify and index the host chromatin library',
         S.PCR, (atac_primer_b, atac_sample_index, atac_amplification_mix),
         geometry=PCRGeometry.unavailable(
             unknown_scene(), reason='The vendor reference gives the primer roles. The selected '
             'study revision and actual target contacts remain open.'))
    b.clean('atac_first_size_selection', 'ATAC double-sided selection, retain the first supernatant')
    b.clean('atac_second_size_selection',
            'ATAC double-sided selection, recover DNA from the second bead fraction')
    g.declare_reviewed_scope(
        ('atac_index_pcr', 'atac_first_size_selection', 'atac_second_size_selection'),
        atac_reference)
    atac_finished = b.x
    b.x=cap;b.split('capture_input','Source40ulpreampselectedforCRISPRbranch','Actual40ulpreampaliquot','UntransferredCRISPRpreampstock, amount/fateunassigned')
    b.op('dilute_capture','Sourceadd60ulEBto40ulpreamp, total100ul',S.GENERIC,(b.cond('eb60','Source60ulEB'),))
    sn=g.product('capture_first_sn','ActualfirstSPRI supernatant retainedforsecondaddition',K.MOLECULAR);large=g.product('capture_large','Actualfirst60ulSPRIlargecDNAboundfractionremovedfromCRISPRroute',K.MOLECULAR)
    g.react('capture_first_sp','Sourcefirst60ulSPRI on100ulstock(.6x), exclude largecDNAfraction',S.SPLIT,((b.x,R.TEMPLATE),b.cond('first60','Actualfirst60ulSPRI')),(sn,large));g.mark_terminal(Terminal(large.id,Disposition.UNRESOLVED,'ExcludedlargefractionnotautomaticallyGEXproduction; exactfateunassigned.'));b.x=sn
    b.clean('capture_second_sp','Sourceactualsecond40ulSPRIaddition(total1.0xoriginalbasis), retainedselectedmaterial/elute30ul')
    b.split('feature_input','Source5ulselectedfor100ulFeaturePCR','Actual5ulFeaturePCRtemplate','OtherelutedCRISPRcapturestock, fateunassigned')
    pcr('feature_pcr','Source10cycles98C20s/58C5s/72C5s, initial98C45s/final72C1min',R2_TSO)
    qc('feature_qc','Actual2ulTapeStationD1000HSaliquot',2)
    b.clean('feature_cleanup','Source.8x–.9xSPRIcleanup/elute30ul; exactstepallocationunassembled')
    qc('feature_post_qc','ActualpostcleanupTapeStationconfirmationaliquot, amountunassigned')
    b.split('index_input','Source5ulselectedfor100ulIndexPCR','Actual5ulIndexPCRtemplate','UntransferredpostFeaturePCRstock, fateunassigned')
    pcr('index_pcr','Source9cycles98C20s/60C30s/72C20s, initial98C45s/final72C1min',None,index_family=True)
    qc('index_qc','Actual1ulprecleanupTapeStationaliquot',1)
    index_selection_source = 'Supplemental Methods S1, step 8, Sample Index PCR workup'
    index_supernatant = g.product('index_first_supernatant',
                                  'Supernatant retained from the first bead cut', K.MOLECULAR)
    index_large = g.product('index_first_beads', 'Excluded first bead fraction', K.WASTE)
    g.react('index_first_sp', 'First cut of the 0.7×–0.8× double-sided size selection',
            S.CLEANUP, ((b.x, R.TEMPLATE), b.cond('index_first_sp_condition', 'First bead cut')),
            (index_supernatant, index_large), source=index_selection_source)
    g.discard(index_large, 'The first bead fraction is excluded from the indexed library.')
    b.x = index_supernatant
    b.clean('index_cleanup', 'Recover the second bead fraction and elute in 30 µl')
    qc('index_post_qc','Actual1ulpostcleanupTapeStationaliquot',1)
    crispr_chosen=b.split('crispr_pool_input','ActualCRISPRlibraryaliquotforATACCRISPRpool; amountunassigned','SelectedCRISPRpoolaliquot','OtherCRISPRlibrarystock, fateunassigned')
    b.x=atac_finished;atac_chosen=b.split('atac_pool_input','ActualATAClibraryaliquotforATACCRISPRpool; amountunassigned','SelectedATACpoolaliquot','OtherATAClibrarystock, fateunassigned')
    pool_source = "Published CAT-ATAC method details, PMC12859477 line 486"
    pool = g.product('atac_crispr_library', 'Reported 5:1 ATAC and guide-readout library pool',
                     K.LIBRARY, source=pool_source)
    g.react('pool_atac_crispr', 'Pool the selected ATAC and guide-readout libraries at 5:1',
            S.POOL, ((atac_chosen,R.TEMPLATE),(crispr_chosen,R.TEMPLATE)),
            (pool,), source=pool_source)
    run_cycles = {'Read 1': 151, 'Index 1 (i7)': 8, 'Index 2 (i5)': 24, 'Read 2': 151}
    g.sequence(pool, SequencingPlan(acquired_roles=tuple(run_cycles), read_lengths=run_cycles,
        limitation='The published NovaSeq X run used 151/8/24/151 cycles. The source does not '
                   'specify the basis of the reported mixing ratio. Supplemental Methods S1 '
                   'recommends 100/8/24/100. The depicted 16-base cell barcode does not specify '
                   'all 24 Index 2 cycles. Sample-index identities and primer contacts remain open.'))
    g.declare_reviewed_scope(('pool_atac_crispr', 'atac_crispr_library'), pool_source)
    g.add_source_item(SourceItem('local_partial','Exactsource5P/N12UMI/LNA5/3P/partial15bpinterface preserved; wholecapturebead/gRNA/template-switch/PCRproducts andLNATm unassembled.','Published main and SI establish the local feature-library route. The separate 10x CG000338 Rev. B ATAC/GEX references supply modality-specific context. Actual study kit revision, feature-library contacts and IDT scope remain open.'));return g

PAGE_FILE = 'cat-atac.html'


def render_page():
    from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'CAT-ATAC — host gene-expression library'
    states = graph.materials
    plan = graph.sequencing['gex_library']
    start = states['gex_preligation_cleanup_kept']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())),
                        track_graph=False)
    for material, title_text in (
        ('gex_adapter_ligation_product', 'Ligate adapters to the prepared cDNA'),
        ('gex_index_pcr_product', 'Amplify the indexed cDNA library'),
    ):
        state = states[material]
        retained.react(title_text, state.state.rows(), name=state.label)
    roles = (('Read 1', 'Cell barcode and transcript UMI', 'extract'),
             ('Index 1 (i7)', 'Sample index', 'demultiplex'),
             ('Index 2 (i5)', 'Sample index', 'demultiplex'),
             ('Read 2', 'Host cDNA', 'include'))
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_cat-atac.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 carries the cell barcode and transcript UMI. Read 2 carries '
        'host cDNA. Two index reads identify the sample in the conventional '
        'gene-expression library.</p>',
        '<p>The paper reports 28/10/10/90 cycles on NovaSeq X. The vehicle-treated '
        'K562 replicate 1 GEX run SRR32265752 stores two fixed 101-base fields. '
        'The archive does not assign individual field roles or retained index reads.</p>',
        panel(states['gex_library'].state.rows(),
              caption='INFERRED — internal host GEX library regions from the 10x Rev. B appendix'),
        info('The guide-based diagram follows the retained host cDNA. The study guide '
             'edition, outer adapter orders and occupied contacts remain open.'),
        '<h2>From the prepared cDNA to the sequenced host library</h2>',
        workflow_panel(retained),
        '<details><summary>Host gene-expression read assignments</summary>',
        read_spec_table((read_spec(role, plan.read_lengths[role], content, use)
                         for role, content, use in roles), plan.limitation),
        '</details>',
        '<details><summary>Full host gene-expression library finishing</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'gex_library',
                                                     stop_steps={'library_allocations'})),
        '</details>',
        '<details><summary>Independent host chromatin archive</summary>',
        '<p>The matched vehicle-treated K562 replicate 1 chromatin library '
        '(GSM8780558, SRR32265760) reports NovaSeq X with fixed stored '
        'fields of 100, 24 and 100 bases. The archive leaves the physical field roles open. '
        'The paper separately reports the combined ATAC run at 151/8/24/151 cycles. '
        'The host chromatin fragments support accessibility analysis.</p>',
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Exactlocal15bpinterface',revcomp(SPLINT_BASES[:15]),ADAPTOR_S5[:15])
    c('WholemodifiedsplintnotordinaryDNA',len(g.materials['splint'].chemical_state['LNA_one_based_positions']),5)
    c('ATACcapture precedeshigherRT',list(g.steps).index('atac_preligation')<list(g.steps).index('rt53'),True)
    c('PostRTcaptureusesactualRToutput',g.steps['post25'].inputs[0].material,'rt53_product')
    c('HiT4notfreshlyaddedperthermalstage',sum(any(x.material=='hi_t4'for x in s.inputs)for s in g.steps.values()),1)
    c('Secondsizefractionusesactualfirstsupernatant',g.steps['capture_second_sp'].inputs[0].material,'capture_first_sn')
    c('FeaturePCRusesactual5ulaliquot',g.steps['feature_pcr'].inputs[0].material,'feature_input_selected')
    c('IndexPCRusesactual5ulpostQCalc',g.steps['index_pcr'].inputs[0].material,'index_input_selected')
    c('Feature2ulQCprecedescleanup',g.steps['feature_cleanup'].inputs[0].material,'feature_qc_kept')
    c('SourceGEXreadoutnotmergedwithATACCRISPR',set(g.sequencing),{'gex_library','atac_crispr_library'})
    c('PhysicalATACCRISPRpooltwoactualfractions',len(g.steps['pool_atac_crispr'].inputs),2)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.crmeth.2025.101222_supp_mmc1.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.crmeth.2025.101222')):
        t=''.join(p.read_text().split()).upper()
        for name,seq in [('RT',RT_ORDERING),('LNAsplint',SPLINT_ORDERING),('R2TSO',R2_TSO),('partialP5',PARTIAL_P5)]+[(k,index_primer(k))for k in INDEXES]:c('Sourcewholeordering '+name,seq.upper()in t,True)
        for k,seq in SAMPLE_SHEET_I7.items():c('SourceprintedRCsamplesheet '+k,seq in t,True)
    c('Privatepartialremainsunready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
