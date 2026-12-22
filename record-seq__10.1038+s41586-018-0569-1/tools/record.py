"""Published Record-seq/SENECA: array classes and source-local library operations."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import Scene,Segment,Construct,feature,revcomp,complement_segments,workflow_from_protocol_graph,workflow_panel
from protocol_model import role
from protocol_graph import SourceCoverage,SourceClaim,SourceDiscrepancy,AnnotationSlot,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SequencingPlan,SourceItem,Terminal,Disposition
from pcr import PCRGeometry,PCRPrimer
from adapter_ligation import AdapterLigationGeometry
import seqprimers as sp
from illumina import P5,P7,P7_RC,TRUSEQ_READ1,TRUSEQ_READ2,INDEX1_PRIMER
from page import head
from seqprimers import read_spec, read_spec_table

PAGE_FILE='record.html'
SOURCE='Schmidt et al.2018,10.1038/s41586-018-0569-1; published university-mirrored article Methods1385–1458/ExtendedDataFig2, published SI Notes9–12/PrimerDesignNotes1–2/Tables4–7.'
LIMIT='Private incomplete model. RNA-derived acquisition is supported but DNA-derived spacers are not excluded. Exact RT/integration mechanism, selected array/template ends and full primer-product/read geometry remain unassembled. This population recorder is not a single-cell lineage barcode, a UMI or an assured chronological transcript history.'
DISCREPANCIES='Published main specifies a10µl SENECA ligation but10.38µl input to one firstPCR. It also cites PrimerDesignNote3, while the published supplement lists only Notes1–2. Note1 prints the same P5-arm string under its reverse/P7 schematic. The model retains those ambiguities; it uses actual FS_0911/0963/0964 table entries and Note2 for secondPCR, without substituting a later author-protocol revision.'
I5=feature('record.sample.p5','sample_index','whitelist',whitelist='Published SI Table4 BC1')
I7=feature('record.sample.p7','sample_index','whitelist',whitelist='Published SI Table4 BC2')
CORE=INDEX1_PRIMER
FS0964=Construct([Segment('source4ntoverhang','AAAG'),Segment('pairedcore',CORE)],name='FS_0964')
FS0963=Construct([Segment('universal',TRUSEQ_READ2[:-1])],name='FS_0963')
FS0911=Construct([Segment('source reverse binding arm',TRUSEQ_READ2[:18])],name='FS_0911')
SECOND_F=Construct([Segment('P5',P5),Segment('BC1','N'*8,placeholder=True,feature=I5),Segment('read1arm',TRUSEQ_READ1)],name='Source secondPCR forward index family')
SECOND_R=Construct([Segment('P7',P7),Segment('BC2','N'*8,placeholder=True,feature=I7),Segment('source short read2arm',TRUSEQ_READ2[:-1])],name='Source secondPCR reverse index family')
DR_ARM='CCTAAAAGGAATTGAAAC'
# Fusicatenibacter saccharivorans array 2 repeat, read from the SI genomic array listing (three copies agree);
# its 3' 18 nt are the Table 6 primer-binding arm.
DR='GTCGTACTTTA'+DR_ARM
CUT_AT=15   # FS_0964 supplies the 4-nt overhang AAAG, which occurs once in the repeat, after CCTA.
OVERHANG=DR[CUT_AT:CUT_AT+4]
assert OVERHANG=='AAAG' and FS0964.top().startswith(OVERHANG) and DR.endswith(DR_ARM)
UP=role('leader and upstream plasmid',inferred=True)
DOWN=role('downstream plasmid carrying the FaqI site',inferred=True)
SPACER=role('acquired spacer (20–66 nt)',inferred=True)
INTACT_5=Segment('intact repeat 5′ part',DR[:len(DR)-len(DR_ARM)],inferred=True)
INTACT_ARM=Segment('intact repeat primer site',DR_ARM)
LAST_5=Segment('last repeat, retained 5′ part',DR[:CUT_AT],inferred=True)
LAST_OVH=Segment('overhang window AAAG',OVERHANG,inferred=True)
LAST_3=Segment('last repeat, 3′ part',DR[CUT_AT+4:],inferred=True)
ARRAY_LEFT=[UP,INTACT_5,INTACT_ARM,SPACER,LAST_5]
STAGGER=Segment('sequence-diversity stagger (2–8 N)','NN',placeholder=True)
FIRST_FORWARD=TRUSEQ_READ1+'NN'+DR_ARM


SP=Segment('acquired spacer','X'*30,placeholder=True,inferred=True,note='spacer length varies (20–66 nt); 30 is a drawing width')
LAST_REM=Segment('last repeat remnant with AAAG',DR[:CUT_AT+4],inferred=True)
CORE_SEG=Segment('adapter core (FS_0964 3′ part)',CORE,'r2')
FIRST_TEMPLATE=Construct([INTACT_5,INTACT_ARM,SP,LAST_REM,CORE_SEG],name='Adapter-ligated expanded array')
FIRST_AMPLICON=Construct([Segment('Read 1 site',TRUSEQ_READ1,'r1'),STAGGER,INTACT_ARM,SP,LAST_REM,CORE_SEG],name='First-PCR amplicon')
FIRST_FWD_PRIMER=PCRPrimer('FS_0968–0974 forward (2-N stagger shown)',FIRST_FORWARD)
FIRST_REV_PRIMER=PCRPrimer('FS_0911',FS0911.top())
SECOND_FWD_PRIMER=PCRPrimer('second-round forward',P5+'N'*8+TRUSEQ_READ1)
SECOND_REV_PRIMER=PCRPrimer('second-round reverse',P7+'N'*8+TRUSEQ_READ2[:-1])


def final_library():
    return Construct([Segment('P5',P5,'p5'),Segment('BC1 sample index','N'*8,'cbc',placeholder=True,feature=I5),
                      Segment('Read 1 site',TRUSEQ_READ1,'r1'),STAGGER,INTACT_ARM,SP,LAST_REM,CORE_SEG,
                      Segment('BC2 sample index','N'*8,'cbc',placeholder=True,feature=I7),Segment('P7',P7_RC,'p7')],
                     name='SENECA library')


def _roles_below(top):
    return tuple(x.name for x in complement_segments(top) if x.is_role_token())


def array_scene(label):
    top=[*ARRAY_LEFT,LAST_OVH,LAST_3,DOWN]
    sc=Scene.duplex(top,on=INTACT_5.name,label=label,unpaired=_roles_below(top))
    sc.strand('other classes',[role('parental arrays without an acquired spacer and other plasmid classes')],label='Other plasmid classes')
    return sc


def _cut_strands(sc,label,mod5='phosphate'):
    bottom=complement_segments([*ARRAY_LEFT,LAST_OVH])
    sc.strand('plasmid top',ARRAY_LEFT,label=label,mod3='OH')
    sc.anneal('plasmid bottom',bottom,to='plasmid top',pair=(INTACT_5.name+"'",INTACT_5.name),
              unpaired=(*_roles_below(ARRAY_LEFT),LAST_OVH.name+"'"),mod5=mod5,label='plasmid bottom strand with 5′ overhang')
    return bottom


def cut_scene():
    sc=Scene();_cut_strands(sc,'INFERRED — array end after FaqI cut; the other end of the linearized plasmid is not shown')
    sc.strand('other classes',[role('parental arrays without an acquired spacer and other plasmid classes')],label='Other plasmid classes')
    return sc


def ligation_ready_scene():
    sc=Scene();_cut_strands(sc,'INFERRED — cut array end meeting the annealed adapter')
    ovh=Segment('adapter overhang AAAG',OVERHANG);core=Segment('adapter paired core',CORE);bot=Segment('FS_0963 paired strand',FS0963.top())
    sc.anneal('FS_0964',[ovh,core],to='plasmid bottom',pair=(ovh.name,LAST_OVH.name+"'"),above=True,label='FS_0964')
    sc.same_line('plasmid top','FS_0964',inner_ends=False)
    sc.anneal('FS_0963',[bot],to='FS_0964',pair=(bot.name,core.name),label='FS_0963')
    sc.same_line('plasmid bottom','FS_0963',inner_ends=False)
    sc.ligation_end('plasmid bottom',LAST_OVH.name+"'",kind='cohesive',polarity='5-prime',owner='substrate')
    sc.ligation_end('FS_0964',ovh.name,kind='cohesive',polarity='5-prime')
    return sc


def ligated_scene():
    sc=Scene()
    bot=Segment('FS_0963 paired strand',FS0963.top(),inferred=True)
    bottom=[bot,*complement_segments([*ARRAY_LEFT,LAST_OVH])]
    sc.strand('plasmid top',ARRAY_LEFT,label='INFERRED — adapter ligated to the array end; top strand nick',mod3='OH')
    sc.anneal('bottom',bottom,to='plasmid top',pair=(INTACT_5.name+"'",INTACT_5.name),
              unpaired=(*_roles_below(ARRAY_LEFT),))
    ovh=Segment('adapter overhang AAAG',OVERHANG,inferred=True);core=Segment('adapter paired core',CORE,inferred=True)
    sc.anneal('FS_0964',[ovh,core],to='bottom',pair=(core.name,bot.name),above=True,label='FS_0964 (printed without a 5′ phosphate)')
    sc.same_line('plasmid top','FS_0964',inner_ends=False)
    sc.junction('bottom',bot.name,LAST_OVH.name+"'",'FS_0963 3′ end sealed to the plasmid bottom strand')
    return sc


def first_forward_scene():
    sc=Scene();sc.strand('FS_0968–0974',[Segment('Read 1 tail',TRUSEQ_READ1,'r1'),STAGGER,INTACT_ARM],
                         label='Forward primer, one stagger length shown')
    return sc


def unknown(label):
    sc=Scene();sc.strand('region',[role(label)]);return sc


def adapter_scene():
    sc=Scene();sc.strand('fs0964',FS0964.segments,label='FS_0964, physical5prime to3prime')
    sc.anneal('fs0963',FS0963.segments,to='fs0964',pair=('universal','pairedcore'),label='FS_0963, antiparallel paired core')
    return sc


@dataclass(frozen=True)
class ArrayClass:
    """Conditional topology of the source figure, not a digest prediction.

    The depicted array cut context and intact copied repeats are assumed for this
    reference comparison. Extra acquired restriction sites, damaged repeats,
    exact templates and empirical amplification are outside the relation.
    """
    spacers:int
    adapter:bool=False
    def __post_init__(self):
        if type(self.spacers)is not int or self.spacers<0:raise ValueError('Explicit nonnegative acquired spacer count required')
    @property
    def full_repeat_sites_after_faqi(self):return self.spacers
    @property
    def eligible_primer_sides(self):return (self.spacers>0,self.adapter)
    def ligate_source_adapter(self):return ArrayClass(self.spacers,True)


@dataclass(frozen=True)
class ArrayPopulation:
    stage:str='recorded'
    def __post_init__(self):
        if self.stage not in {'recorded','ligated'}:raise ValueError('Explicit recorded or ligated array stage required')
    def rows(self):
        sc=Scene()
        for name,count in (('parental',0),('expanded',1)):
            state=ArrayClass(count,self.stage!='recorded')
            parts=[]
            if count:parts.extend([role('intact full direct repeat; bases unassembled'),role('newly acquired spacer; RNA or DNA origin unresolved per molecule')])
            parts.append(role('source last direct repeat' if self.stage=='recorded' else 'source FaqI-truncated last repeat'))
            if state.adapter:parts.append(role('ligated source P7-arm adapter; exact template junction unassembled'))
            sc.strand(name,parts,label=name+' regional DNA strand view; cohort amount unassigned')
            if self.stage!='recorded':sc.note(name,'Source-figure reference primer eligibility: '+('both primer sides present' if all(state.eligible_primer_sides) else 'only adapter/reverse side present')+'; not a yield or perfect selection prediction.')
        sc.strand('other',[role('higher acquisition multiplicities, original DNA/RNA/protein/oligo and reaction remnants; recovery unassigned')],label='Other source material not declared physically absent')
        return sc.rows()


def first_primer_inventory(stagger_length=2):
    if type(stagger_length)is not int or not 2<=stagger_length<=8:raise ValueError('Source stagger family is2–8, not a UMI')
    sc=Scene()
    sc.strand('tail',[Segment('source5prime tail',TRUSEQ_READ1)],label='Components of ONE source forward primer; complete joined model unassembled')
    sc.strand('stagger',[Segment('sequence-diversity stagger','N'*stagger_length,placeholder=True)],label='Diversity, not molecular identity')
    sc.strand('binding',[Segment('source FsArray2 DR binding arm',DR_ARM)],label='Same primer binding component; no separate free reagent')
    return sc


def protocol_graph():
    g=ProtocolGraph('Record-seq — source SENECA population readout',authority=SOURCE,representation='published_instance')
    def inp(key,label,kind=K.CATALYST,state=None,primary=False):return g.input(key,label,kind,state=state,primary=primary)
    def op(key,x,label,kind,reagents=(),state=None,geometry=None,reason=None):
        out=g.product(key+'_out',label+' preparation',K.MOLECULAR,state=state or x.state or unknown(label+'; exact molecular geometry unassembled'))
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(reagents),(out,),geometry=geometry,**({'reason':reason} if reason else {}),**({'changes_molecule':False} if kind==S.GENERIC else {}));return out
    def clean(key,x,label,cond=None):
        stock=inp(key+'_reagents',cond or label,K.SELECTION)
        kept=g.product(key+'_kept',label+' retained fraction',K.MOLECULAR,state=x.state)
        waste=g.product(key+'_removed','Actually nonretained source fractions; purity/recovery unquantified',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.SELECTION)),(kept,waste));g.discard(waste,'Source physical fraction transfer,not computational rejection.');return kept
    def select(key,x,label):
        take=g.product(key+'_selected',label,K.MOLECULAR,state=x.state);rest=g.product(key+'_remainder','Untransferred actual source stock; later fate unassigned',K.MOLECULAR)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(take,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred source stock.'));return take
    def qc(key,x,label):
        assay=g.product(key+'_assay','Actual analytical source allocation; quantity unassigned',K.QC);rest=g.product(key+'_retained','Source stock after separate analytical allocation',K.MOLECULAR,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,rest));g.mark_terminal(Terminal(assay.id,Disposition.QC,label));return rest
    def master(key,label):
        stock=inp(key+'_stock',label,K.MOLECULAR)
        enzyme=g.product(key+'_enzyme','Copresent actual source master-mix polymerase component',K.CATALYST);nt=g.product(key+'_nt','Copresent actual source master-mix nucleotide component',K.MOLECULAR);other=g.product(key+'_other','Other actual source master-mix components',K.MOLECULAR)
        g.react(key+'_components','Same actual stock components, no extra fresh doses',S.GENERIC,((stock,R.TEMPLATE),),(enzyme,nt,other),changes_molecule=False);return((enzyme,R.CATALYST),(nt,R.STRUCTURAL),(other,R.STRUCTURAL))
    def source_pool(key,x,label):
        selected=select(key+'_allocate',x,'Actual selected own contribution to '+label+'; amount unassigned')
        other=inp(key+'_other','Actual other source contributions to '+label+'; source stocks/membership/amounts unassembled, not duplicates of selected product',K.MOLECULAR)
        out=g.product(key+'_out','Actual combined source library pool; individual contributions unassembled',K.MOLECULAR,state=x.state)
        g.react(key,label,S.POOL,((selected,R.TEMPLATE),(other,R.TEMPLATE)),(out,));return out
    cell=inp('cells','Source BL21(DE3)Gold carrying pFS_0235 minimalFsArray2 recorder;construction outside selected graph',K.BIOLOGICAL,primary=True)
    expression=inp('expression','Source FsRT-Cas1/Cas2 expression;TB3ml/100µMIPTG/37°C300rpm until saturation12–14h',K.CONDITION)
    x=op('record',cell,'Induce FsRT-Cas1/Cas2 so the array acquires spacers',S.MAGIC,((expression,R.CONDITION),),ArrayPopulation(),reason='Source RNA-only junction/virus evidence supports RNA acquisition but does not exclude DNA-derived spacers. Exact RT/integration order and per-molecule substrate/product not assembled. No assured temporal/single-cell history.')
    x=select('culture_allocation',x,'Harvest the saturated culture for plasmid extraction')
    x=clean('miniprep',x,'Extract the plasmids by miniprep')
    x=qc('picogreen',x,'Set aside plasmid for PicoGreen quantification')
    x=select('plasmid_allocation',x,'Take 40 fmol of plasmid for the SENECA reaction')
    a=inp('fs0963','Source universal reverse adapter FS_0963',K.OLIGO,FS0963)
    b=inp('fs0964','Source FsArray2 forward adapter FS_0964',K.OLIGO,FS0964)
    anneal=inp('anneal_conditions','95°C5min then20°C at0.12°C/s;sourceNEBuffer2,then1:100TEdilution',K.CONDITION)
    adapter=g.product('adapter','Annealed source adapter with computed donor overhang',K.ADAPTER,state=adapter_scene())
    g.react('anneal_adapter','Anneal source adapter oligos',S.HYBRIDIZATION,((a,R.TEMPLATE),(b,R.STRUCTURAL),(anneal,R.CONDITION)),(adapter,))
    adapter=op('adapter_dilution',adapter,'Dilute the annealed adapter 1:100 in TE',S.GENERIC,((inp('adapter_te','Actual source TE dilution buffer',K.CONDITION),R.CONDITION),))
    adapter=select('adapter_allocation',adapter,'Take 1 µL of the diluted adapter')
    faq=inp('faq','FastDigest FaqI restriction enzyme')
    ligase=inp('t7_ligase','T7 DNA ligase')
    mix=inp('golden_mix','ATP, DTT and SAM for the coupled digestion and ligation',K.MOLECULAR)
    golden_conditions=inp('golden_conditions','10 µL total; 99 cycles of 37 °C 3 min and 20 °C 3 min, then 55 °C 15 min',K.CONDITION)
    cut=g.product('faqi_out','Array end cut inside the last direct repeat',K.MOLECULAR,state=cut_scene(),inferred=True)
    g.react('faqi','FaqI cuts the plasmid inside the last direct repeat',S.DIGESTION,((x,R.TEMPLATE),(faq,R.CATALYST),(mix,R.STRUCTURAL),(golden_conditions,R.CONDITION)),(cut,),
            source='Published Methods, SENECA; Extended Data Fig. 2a (cut within the direct repeat; position inferred from the FS_0964 overhang)')
    ligated=g.product('seneca_out','Plasmid carrying the P7-arm adapter on the cut array end',K.MOLECULAR,state=ligated_scene(),inferred=True)
    g.react('seneca','Ligate the annealed adapter to the cut array end',S.LIGATION,((cut,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),
            geometry=AdapterLigationGeometry.known('cohesive',ligation_ready_scene(),
                statement='Supplementary Table 5 states that the annealed FS_0964/FS_0963 pair has a 4-nt overhang compatible with the FaqI-cut plasmid. '
                          'AAAG occurs once in the repeat and the cut position drawn follows from it. FS_0964 is printed without a 5′ phosphate.'),
            source='Published Methods, SENECA; Supplementary Table 5')
    x=ligated
    f=inp('first_forward','FS_0968–0974 forward primers: Read 1 tail, 2–8 N stagger, repeat-binding arm (Table 6, Note 1)',K.OLIGO,first_forward_scene())
    r=inp('first_reverse','FS_0911 universal reverse primer',K.OLIGO,FS0911)
    first_mix=master('first_mix','NEBNext High-Fidelity 2x PCR Master Mix')
    amplicon=Scene.duplex(list(FIRST_AMPLICON),on=INTACT_ARM.name,label='First-PCR amplicon, 2-N stagger shown')
    first_program=inp('first_program','98 °C 30 s; 22 cycles of 98 °C 10 s, 57 °C 30 s, 72 °C 20 s; 72 °C 5 min',K.CONDITION)
    x=op('first_pcr',x,'First PCR from the repeat-binding forward primer and FS_0911',S.PCR,((f,R.STRUCTURAL),(r,R.STRUCTURAL),(first_program,R.CONDITION))+first_mix,state=amplicon,
         geometry=PCRGeometry.exact(FIRST_TEMPLATE,FIRST_FWD_PRIMER,FIRST_REV_PRIMER,
             statement='The forward primer 3′ arm matches the intact repeat of an expanded array; FS_0911 pairs with the adapter core. The truncated last repeat lacks the arm, so the parental array is linearly amplified only.'))
    x=source_pool('first_pool',x,'Pool the first-round PCR reactions')
    x=clean('first_cleanup',x,'Clean up the first PCR with magnetic beads','Beads at a PCR-to-bead ratio of 1:1.6 (v/v); recover in 25 µL TE')
    i5=inp('second_forward','Second-round forward primer: P5, BC1 index, Read 1 site (Note 2, Table 4)',K.OLIGO,SECOND_F)
    i7=inp('second_reverse','Second-round reverse primer: P7, BC2 index, short Read 2 arm (Note 2, Table 4)',K.OLIGO,SECOND_R)
    x=select('second_pcr_allocation',x,'Take part of the first-PCR product for the second PCR')
    second_supplies=inp('second_supplies','Actual additional20ulindexPCRpreparation supplies; enzymeidentity/freshversuscarriedcatalyst/nucleotideamounts/stockpackagingunassembled, no inventedNEBmixinheritance',K.MOLECULAR)
    lib_scene=Scene.duplex(list(final_library()),on=INTACT_ARM.name,label='SENECA library')
    second_program=inp('second_program','98 °C 30 s; 8 cycles of 98 °C 10 s, 65 °C 30 s, 72 °C 30 s; 72 °C 5 min',K.CONDITION)
    x=op('index_pcr',x,'Second PCR adds P5/BC1 and P7/BC2',S.PCR,((i5,R.STRUCTURAL),(i7,R.STRUCTURAL),(second_supplies,R.STRUCTURAL),(second_program,R.CONDITION)),state=lib_scene,
         geometry=PCRGeometry.exact(FIRST_AMPLICON,SECOND_FWD_PRIMER,SECOND_REV_PRIMER,
             statement='The forward primer 3′ end matches the Read 1 site and the reverse primer 3′ end pairs with the adapter core. Index members are not assigned.'))
    x=source_pool('pool_indexed',x,'Pool the indexed samples')
    x=clean('desalt',x,'Desalt the pool on a QIAquick column')
    x=select('gel_allocation',x,'Load the pooled library on the gel lanes')
    x=clean('gel',x,'Size-select on a 2% E-Gel EX and extract the DNA','2% E-Gel EX; QIAquick gel extraction (the 211–300 bp and 280–350 bp windows belong to the classical readout)')
    x=qc('qpcr',x,'Set aside library for KAPA qPCR quantification')
    x=select('loading',x,'Take library for loading at 1.4–1.6 pM')
    phix=inp('phix','Actual sourcePhiX DNA-library spike5–10percent; percentbasis/stockvolumeunassigned',K.MOLECULAR)
    x=op('spike_phix',x,'Add PhiX to the sequencing mixture',S.GENERIC,((phix,R.SPIKE_IN),))
    library=g.product('library','SENECA library; the sequencing mixture also contains PhiX',K.LIBRARY,state=x.state)
    g.react('handoff','Source qPCR quantification and library loading handoff',S.GENERIC,((x,R.TEMPLATE),),(library,),changes_molecule=False)
    g.sequence(library,SequencingPlan(library=final_library(),primers=(sp.TRUSEQ['R1'],),acquired_roles=('Read 1',),
        read_uses={'Read 1':'include'},
        limitation='Sequenced on a MiSeq (v3, 150 cycles) or NextSeq 500/550 (v2, 150 cycles). The analysis treats each read as single-end '
                   '(trimmomatic s.e.) and finds the spacer between two 10-nt repeat segments. Cycle numbers per read, a second read and index reads are not reported. '
                   'The 3′ end of the TruSeq Read 2 primer would meet the G of the AAAG junction, so no Read 2 is drawn.'))
    vor='Schmidt et al. 2018 Nature 562:380, '
    g.declare_reviewed_scope(('cells','expression','record','culture_allocation','miniprep_reagents','miniprep','picogreen','plasmid_allocation','fs0963','fs0964','anneal_conditions','anneal_adapter','adapter_te','adapter_dilution','adapter_allocation'),
        vor+'Methods, Spacer acquisition and SENECA (annealing, 1:100 dilution), Supplementary Tables 5 and 7; the RT/integration mechanism is the paper\'s own open question')
    g.declare_reviewed_scope(('faq','t7_ligase','golden_mix','golden_conditions','faqi','seneca'),vor+'Methods, SENECA; Extended Data Fig. 2a')
    g.declare_reviewed_scope(('first_forward','first_reverse','first_mix_stock','first_mix_components','first_pcr','first_program','first_pool_allocate','first_pool_other','first_pool','first_cleanup_reagents','first_cleanup'),
        vor+'Methods, SENECA first-round PCR; Supplementary Note 1, Table 6, Table 7 (FS_0911)')
    g.declare_reviewed_scope(('second_forward','second_reverse','second_pcr_allocation','second_supplies','second_program','index_pcr','pool_indexed_allocate','pool_indexed_other','pool_indexed','desalt_reagents','desalt'),
        vor+'Methods, SENECA second-round PCR; Supplementary Note 2, Table 4')
    g.declare_reviewed_scope(('gel_allocation','gel_reagents','gel','qpcr','loading','phix','spike_phix','handoff','library'),
        vor+'Methods, SENECA size selection, KAPA quantification, MiSeq/NextSeq loading and PhiX; Deep sequencing; Data analysis pipeline')
    main_loc='Schmidt et al. 2018 Methods, SENECA paragraph'
    g.annotate(SourceDiscrepancy('first_pcr','Ligation volume and PCR input volume do not match',
        (SourceClaim(main_loc,'The adapter ligation is a 10 µL Golden Gate reaction.'),
         SourceClaim(main_loc,'One 30 µL first-round PCR contains 10.38 µL of adapter-ligated plasmid DNA.')),
        'The model draws the ligation and the PCR as printed and adds no extra volume.',
        'Both figures are in the same paragraph of the published Methods.',
        'Whether the whole ligation or a dilution was used as PCR input is not stated.',slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy('first_pcr','Primer Design Note 3 is cited but not supplied',
        (SourceClaim(main_loc,'First-round primer design is given in "Supplementary Information (Primer Design Note 3)".'),
         SourceClaim('Supplementary Information contents, pp. 13-14','Only Primer Design Notes 1 and 2 are listed.')),
        'The forward primer is built from Note 1 (Read 1 tail, 2-8 N stagger, binding site) and the Table 6 binding arm; FS_0968-0974 are not printed.',
        'Note 1 states the stagger scheme and Table 6 gives the repeat-binding arm of the Fusicatenibacter saccharivorans array 2.',
        'Which stagger length each of FS_0968 to FS_0974 carries is not stated.',slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy('first_pcr','Note 1 prints the Read 1 tail under both the forward and the reverse scheme',
        (SourceClaim('Supplementary Note 1, forward scheme','ACACTCTTTCCCTACACGACGCTCTTCCGATCT, stagger NN, binding site, labelled Illumina P5 3′ adapter.'),
         SourceClaim('Supplementary Note 1, reverse scheme','The same ACACTCTTTCCCTACACGACGCTCTTCCGATCT string, labelled Illumina P7 3′ adapter.')),
        'SENECA uses the printed Table 7 reverse primer FS_0911 (GTGACTGGAGTTCAGACG) instead of a stagger reverse primer.',
        'FS_0911 pairs with the adapter core of FS_0964, which carries the Read 2 side.',
        'Whether the reverse scheme was meant to carry the Read 2 tail is not stated; SENECA does not use it.',slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy('faqi','The recording array repeat is named Array 2 but FS_904 carries the Array 1 repeat',
        (SourceClaim(main_loc,'FsCRISPRArray2 was amplified from pFS_160 with FS_871/FS_904 to make pFS_0235.'),
         SourceClaim('Supplementary Table 7, FS_904','Contains GTTTCAATTCCTCATAGGTAAGGTACAAC, the reverse complement of the Array 1 repeat GTTGTACCTTACCTATGAGGAATTGAAAC.'),
         SourceClaim('Supplementary Tables 5 and 6','FS_0964 (AAAG overhang) and the arm CCTAAAAGGAATTGAAAC are listed for Array 2.')),
        'The model draws the Array 2 repeat GTCGTACTTTACCTAAAAGGAATTGAAAC, which agrees with the Methods name, FS_0964 and the primer arm.',
        'The Array 2 repeat is read from the three repeats of the supplementary genomic array listing; AAAG occurs once in it.',
        'The sequence of pFS_0235 itself is not printed, so the repeat and the FaqI cut position are inferred.',slot=AnnotationSlot.AFTER_WORKFLOW))
    g.annotate(SourceDiscrepancy('qpcr','Library quantification is called qRT-PCR',
        (SourceClaim(main_loc,'Libraries were quantified by quantitative PCR with reverse transcription (qRT-PCR) using the KAPA Library Quantification Kit.'),
         SourceClaim('Same sentence','The kit measures DNA libraries; the library contains no RNA.')),
        'The step is drawn as a DNA quantification with no reverse transcription.',
        'No RNA is present after plasmid extraction and PCR.',
        'None for the library chemistry.',slot=AnnotationSlot.AFTER_WORKFLOW))
    return g


def render_page():
    import html
    from page import info
    from protocol_views import SequencingReadout, render_annotations
    g=protocol_graph()
    complete=' data-protocol-complete="true"' if g.publishable else ''
    return "\n".join((
        head('Record-seq'),'<main class="wrap"'+complete+'><h1>Record-seq</h1>',
        '<p><a href="01_record.html">Research notes</a> · <a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info(html.escape('E. coli carrying a minimal CRISPR array recorder express FsRT-Cas1/Cas2, which adds spacers to the array. '
             'The plasmid is cut inside the last repeat and an adapter is ligated to the cut end. A first PCR primes from the intact repeat '
             'of an expanded array and the adapter, and a second PCR adds P5/P7 and sample indices. The sequenced spacers are counted as a population record.')),
        info(html.escape(LIMIT)),
        '<h2>Retained molecular route</h2>',
        workflow_panel(workflow_from_protocol_graph(g,'library'),cls='long'),
        render_annotations(g,AnnotationSlot.AFTER_WORKFLOW),
        SequencingReadout('library',caption='INFERRED — SENECA library; the repeat remnant and cut position are inferred').render(g),
        render_annotations(g,AnnotationSlot.SEQUENCING),
        '<p>Population spacer counts summarize recovered records. RNA origin requires independent evidence for the specific spacer.</p>',
        '<p><a href="https://www.ncbi.nlm.nih.gov/bioproject/PRJNA484149">Study BioProject</a></p>',
        '</main>'))


def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();parent=ArrayClass(0).ligate_source_adapter();expanded=ArrayClass(1).ligate_source_adapter()
    c('Adapter ligation does not invent an acquired spacer',parent.spacers,0)
    c('Source parental class lacks the intact DR primer side',parent.eligible_primer_sides,(False,True))
    c('Expanded source class retains both primer sides',expanded.eligible_primer_sides,(True,True))
    c('Multiple acquisitions retain multiple intact-repeat sites',ArrayClass(2,True).full_repeat_sites_after_faqi,2)
    try:first_primer_inventory(1);bad=False
    except ValueError:bad=True
    c('Stagger construction rejects outside-source lengths',bad,True)
    g=protocol_graph();c('FirstPCR uses both parental/expanded mixture',g.steps['first_pcr'].inputs[0].material,'seneca_out')
    c('IndexPCR consumes selected5ulallocation',g.steps['index_pcr'].inputs[0].material,'second_pcr_allocation_selected')
    c('Actualsourcefirstmix supplies nucleotidecomponent',g.steps['first_pcr'].inputs[5].material,'first_mix_nt')
    c('PCRpool includes another actual sourcecontribution',len(g.steps['pool_indexed'].inputs),2)
    c('PhiX is physical molecularspike',g.steps['spike_phix'].inputs[1].role,R.SPIKE_IN)
    c('No added library reverse-transcription step',any(s.kind==S.REVERSE_TRANSCRIPTION for s in g.steps.values()),False)
    source=sources_root()/HERE.parent.name/'s41586-018-0569-1_41586_2018_569_MOESM1_ESM.pdf.txt'
    if source.exists():
        text=source.read_text()
        for construct in (FS0963,FS0964,FS0911):c('PublishedTable7 exact '+construct.name,construct.top() in text.replace('\n',''),True)
        c('PublishedTable6 DR binding arm',DR_ARM in text,True)
    else:c.skip('Published oligo originals absent','External sources unavailable')
    c('Graph is publishable',g.publishable,True)
    c('Page carries the finished marker','data-protocol-complete="true"' in render_page(),True)
    c('Adapter overhang sits once in the repeat',DR.count(OVERHANG),1)
    c('Forward primer 3′ arm equals the Table 6 binding site',FIRST_FORWARD[-18:],DR_ARM)
    c('FS_0911 pairs with the end of the adapter core',FS0911.top()==revcomp(CORE)[:18],True)
    c.report()

if __name__=='__main__':selftest()
