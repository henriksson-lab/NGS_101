"""Private partial Paired-Damage-seq: qualified AM recipe, published Table1 orderings.

One explicit R01 tube plus source-qualified parallel remainder; both final modalities.
"""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,complement_segments,feature,revcomp
from nextera import ME,ME_RC,S5
from illumina import TRUSEQ_READ1,P5,P7
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition,
                            InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
                            SourceItem, StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PCRStrandContact,PrimerExtension,StrandPCRGeometry
from protocol_model import role
TITLE='Paired-Damage-seq source-qualified joint preparation'
AUTHORITY='AssociatedAM PMC12182908 main59/125–185/223/227; finalNatureHTMLsubscriptionpreview/maps; publishedMOESM3 originalXLSX SupplementaryTable1 sheets1–6 selectedorderings. Threeoriginals; AMnotclaimedfullyequivalenttofinalMethods.'
PREFIX='AGGCCAGAGCATTCG'
R01_CODES=('CATC','ATGA','AGCT','ACAG','GAAT','TACG','TTAC','GTTG','CCGT','CGAA','TCTA','GGGC')
NOTI='GCGGCCGC';SBFI='CCTGCAGG'
DNA1=PREFIX+'A'+R01_CODES[0]+NOTI+ME
RT_T=PREFIX+'T'+R01_CODES[0]+SBFI+'T'*16+'VN'
RT_N=PREFIX+'T'+R01_CODES[0]+SBFI+'N'*6
TSO='AAGCAGTGGTATCAACGCAGAGTGAATrGrG+G'
LINK2='CGAATGCTCTGGCCTCTCAAGCACGTGGAT'
BLOCK2=revcomp(LINK2)
LINK3='GGTCTGAGTTCGCACCGAAACATCGGCCAC'
QUENCH3=revcomp(LINK3)
PA_F='CAGACGTGTGCTCTTCCGATCT';PA_R='AAGCAGTGGTATCAACGCAGAGT'
ANCHOR=PA_R+'GAAGGATGT'+'G'*9+'*H'
R02='/5Phos/GTGCGAACTCAGACCAAACAAACATCCACGTGCTTGAG'
R03=PA_F+'N'*10+'AAACAAACGTGGCCGATGTTTCG'
P5_TOP=TRUSEQ_READ1;P5_BOTTOM='NNDC'+revcomp(TRUSEQ_READ1[1:])
P5H_TOP=TRUSEQ_READ1+'H';P5H_BOTTOM='NNDCD'+revcomp(TRUSEQ_READ1[1:])
P5_INDEX=P5+'NNNNNNNN'+TRUSEQ_READ1[:-1]+'*'+TRUSEQ_READ1[-1]
N5_INDEX=P5+'NNNNNNNN'+S5
P7_INDEX=P7+'NNNNNN'+'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'
HELA_DEPOSITS = {
    'dna': (('SRR29214116', 100), ('SRR31361633', 150)),
    'rna': (('SRR29214100', 100), ('SRR31361617', 150)),
}


def p5_stock_scene():
    scene = Scene()
    for label, top_suffix, bottom_prefix in (('P5', '', 'NNDC'), ('P5H', 'H', 'NNDCD')):
        region = Segment('Verified shared body', TRUSEQ_READ1[1:])
        sense = [Segment('Source terminal A', TRUSEQ_READ1[:1]), region]
        if top_suffix:
            sense.append(Segment('Degenerate terminal H', top_suffix, placeholder=True))
        guide = Segment('Verified reverse body', revcomp(region.top))
        variable = Segment('Degenerate 5′ tail', bottom_prefix, placeholder=True)
        scene.strand(label, sense, label=f'{label} adapter class from published Table 1')
        scene.anneal(label + ' reverse', (variable, guide), to=label,
                     pair=(guide.name, region.name), unpaired=(variable.name,),
                     mod5='P', label='Source phosphorylated opposite strand')
    return scene
def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('unassembled','[sourcewholegeometryunassembled]',placeholder=True)]);return s
def oligo_scene(seq,*,index=None,mod5='',mod3=''):
    s=Scene()
    if index:
        prefix,n,tail,role=index;parts=[Segment('fixedprefix',prefix),Segment('identifier','N'*n,placeholder=True,feature=feature('pd_'+('i5'if prefix==P5 else'i7'),role,'unknown')),Segment('fixedtail',tail)]
    else:parts=[Segment('source oligo',seq,placeholder=bool(set(seq)-set('ACGTU')))]
    s.strand('oligo',parts,mod5=mod5,mod3=mod3);return s
def dna_scene():
    s=Scene();s.strand('adapter',[Segment('R01fixedprefix',PREFIX+'A'),Segment('R01cellbarcode','N'*4,placeholder=True,feature=feature('pd_r01','cell_barcode','unknown')),Segment('NotI',NOTI),Segment('ME',ME)],mod5='P');return s
def pments_scene():
    s=Scene();s.strand('oligo',[Segment('sourceMEcomplement',ME_RC),Segment('additionalterminalddC','C',note='Source appended ddC is an additional nucleotide, not a replacement/modification of the preceding T')],mod5='P',mod3='ddC');return s
def tn5_duplex():
    s=dna_scene()
    s.anneal('pments',[Segment('sourceMEcomplement',ME_RC),Segment('additionalterminalddC','C',note='Source twentieth nucleotide; kept outside assertedME pairing, no dropped/mismatch-repaired base')],to='adapter',pair=('sourceMEcomplement','ME'),unpaired=('additionalterminalddC',),mod5='P',mod3='ddC');return s

def anchor_descendants():
    """Regional classes that carry a copied R03 end and an anchor-derived PA-R handle."""
    sc = Scene()
    if not ANCHOR.startswith(PA_R) or not R03.startswith(PA_F):
        raise ValueError('Printed outer primer sites must match the donor oligos')
    for modality in ('DNA', 'cDNA'):
        sc.strand(modality, [
            Segment('anchor PA-R handle', PA_R, inferred=True),
            Segment('copied insert and intervening handles', '[variable copy]', placeholder=True),
            Segment('copied R03 PA-F handle', revcomp(PA_F), inferred=True),
        ], label=f'INFERRED anchor-extended {modality} class')
    return sc


def selected_barcode_classes(tagged_dna, rounds):
    scene = Scene()
    for arm, parts in (
        ('Damage-derived DNA', tagged_dna),
        ('Transcript-derived cDNA', (
            Segment('Source RNA-primer prefix and modality base', PREFIX + 'T', inferred=True),
            Segment('R01 cell barcode interval', 'NNNN', placeholder=True),
            role('RNA primer and transcript copy'),
        )),
    ):
        scene.strand(arm, [*(role(f'R0{number} barcode-bearing interval') for number in rounds),
                           *parts], label='INFERRED — ' + arm)
    return scene

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('nuclei','Source3.6million permeabilizedHeLa nuclei containingDNA/nativeRNA; celltreatmenttimepointunassigned',K.BIOLOGICAL,primary=True)
    def stock(key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(key,label,kind,**kw),role)
    def cond(key,label):return stock(key,label,K.CONDITION,R.CONDITION)
    def op(key,label,kind,ins=(),product='Source copresentDNA/RNA/reagentmixture; residualsubstrates retained until physicalworkup',geometry=None,state=None):
        nonlocal x
        kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Source-specific parallel/plate composition or complete reaction geometry remainsunassembled, not assertedabsent.'
        if geometry is not None:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);x=y
    def clean(key,label,*,state=None):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);a=g.product(key+'_kept','Source physically retainedpreparation; recovery/carryoverunassigned',K.MOLECULAR,state=x.state if state is None else state);w=g.product(key+'_waste','Source separatedworkupfractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'Source physicalworkup, no perfect molecular specificity.');x=a
    def pcr(key,label,primers):
        nonlocal x
        ins=[stock(key+'_enzyme','SourcefreshKAPAHiFiHS'if key!='dna_index'and key!='rna_index'else'SourcefreshNEBQ5'),stock(key+'_nts','Sourcefresh'+('1ul10mMdNTPs'if key in{'dna_index','rna_index'}else'0.5ul10mMdNTPs')+'; per-base/total conventionunassigned',K.MOLECULAR,R.STRUCTURAL)]
        for j,name in enumerate(primers):
            kw={}
            if key == 'preamp':
                order = (PA_F, PA_R)[j]
                primer = Construct([Segment(('PA-F', 'PA-R')[j], order)])
                kw = {'state': oligo_scene(order), 'chemical_state': primer}
            elif key in {'dna_second_pcr', 'rna_second_pcr'}:
                # The published DNA PA-R and PCR TSO-primer orders coincide. The
                # dedicated RT template-switch oligo has a different 3′ end.
                order = (PA_F, PA_R)[j]
                kw = {'state': oligo_scene(order),
                      'chemical_state': Construct([Segment(name, order)])}
            elif name.startswith('SourceP5XX '):kw={'state':oligo_scene(P5_INDEX.replace('*',''),index=(P5,8,TRUSEQ_READ1,'sample_index')),'chemical_state':{'source_ordering':P5_INDEX,'phosphorothioate_after':(len(P5_INDEX)-3,)}}
            elif name.startswith('SourceN5XX '):kw={'state':oligo_scene(N5_INDEX,index=(P5,8,S5,'sample_index')),'chemical_state':{'source_ordering':N5_INDEX}}
            elif name.startswith('SourceP7XX '):kw={'state':oligo_scene(P7_INDEX,index=(P7,6,'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC','sample_index')),'chemical_state':{'source_ordering':P7_INDEX}}
            ins.append(stock(key+'_primer'+str(j),name,K.OLIGO,R.STRUCTURAL,**kw))
        if key in {'dna_index', 'rna_index'}:
            source = 'Associated PMC12182908 Methods line 185, Indexing PCR and sequencing'
            buffer = stock(key+'_q5_buffer', 'Source 10 µL of 5× Q5 reaction buffer', K.CONDITION,
                           R.CONDITION, source=source)
            water = stock(key+'_water', 'Source 5 µL water contribution to the indexing mixture',
                          K.CONDITION, R.CONDITION, source=source)
            ins.extend((buffer, water))
            op(key+'_initial_hold', 'Hold the assembled indexing reaction at 72 °C for 5 min before cycling',
               S.THERMAL_TREATMENT, ins,
               product='Tagged template and all indexing reaction components after the initial hold',
               state=x.state)
            carried = []
            for item, port in ins:
                retained = g.product(item.id+'_retained', 'Co-present component after the initial indexing hold',
                                     item.kind, state=item.state, chemical_state=item.chemical_state)
                carried.append((retained, port))
            cycling_input = g.product(key+'_cycling_input', 'Whole indexing mixture passed into PCR',
                                      K.MOLECULAR, state=x.state)
            g.react(key+'_carry_components', 'Track the original components in the same heated mixture',
                    S.GENERIC, ((x,R.TEMPLATE),), (cycling_input, *(item for item,_ in carried)),
                    changes_molecule=False, source=source)
            x = cycling_input
            ins = carried
        if key == 'preamp':
            pa_f_input = next(item for item, _ in ins if item.id == 'preamp_primer0')
            pa_f = pa_f_input.chemical_state
            geometry = StrandPCRGeometry(
                x.state,
                tuple(PCRStrandContact(name, pa_f_input.id, pa_f, len(PA_F))
                      for name in ('DNA', 'cDNA')),
                'PA-F pairs to the copied R03 end on each represented anchor-extended class. '
                'PA-R requires a first copied strand. Whole recovered populations remain open.',
            )
        else:
            geometry = PCRGeometry.unavailable(
                x.state if x.state is not None else unknown_scene(),
                reason='Complete post-selection template and primer geometry remain open.',
            )
        product = None
        if key in {'dna_index', 'rna_index'}:
            modality = 'DNA' if key == 'dna_index' else 'RNA-derived cDNA'
            forward, reverse = [item.state.strands['oligo'].segs for item, port in ins
                                if port is R.STRUCTURAL and item.kind is K.OLIGO]
            product = Scene.duplex([
                *(replace(part, inferred=True) for part in forward),
                Segment('Unassigned internal amplicon sequence and length', 'XXXX', placeholder=True),
                *(replace(part, inferred=True) for part in complement_segments(reverse)),
            ], label=f'INFERRED — successful {modality} amplicon with primer-written arms')
            product.note('top', 'Both printed index-primer arms are carried in this conditional '
                                 'product. Native precursor contacts and index members remain open.')
        op(key,label,S.PCR,ins,geometry=geometry,state=product)
        if key == 'preamp':
            first_dna_copy = geometry.bindings()[0].product('Conditional full-length PA-F daughter')
            pa_r = next(item for item, _ in ins if item.id == 'preamp_primer1').chemical_state
            later = PrimerExtension(
                first_dna_copy, pa_r, len(PA_R),
                'A full PA-F copy creates the complementary PA-R site. The same relation can apply '
                'to either represented anchor-extended class if copying reaches the anchor arm.',
            )
            g.annotate(DetailView(key, 'INFERRED — PA-R contact on the first daughter',
                                  later.statement, state=later.rows()))
    # Independent source stock assembly, chosen1ul and explicitremainder.
    da=g.input('dna_adapter','SourcebarcodedDNAadapterfamily, selectedtubeidentityunassigned; Table1 DNA#01 wholeordering '+DNA1,K.OLIGO,state=dna_scene(),chemical_state={'source_representative':'/5Phos/'+DNA1,'source_role':'R01cellbarcode, exactsample/tubeunassigned','source_codes':R01_CODES})
    pm=g.input('pments','Source5Phos/'+ME_RC+'ddC',K.OLIGO,state=pments_scene(),chemical_state={'five_prime':'P','three_prime':'ddC','additional_terminal_modified_base':(len(ME_RC),'ddC'),'source_ordering':'5Phos/'+ME_RC+'ddC'})
    ac=g.input('anneal_condition','Source50uMeach,95C5min/cool20C-0.1Csec',K.CONDITION);duplex=g.product('annealed_adapter','Source1ul selectedannealedDNAadapter/pMENTs aliquot; wholepreparedstockvolume/remainderunassigned',K.MOLECULAR,state=tn5_duplex())
    g.react('anneal','SourceindependentDNAadapterannealing',S.HYBRIDIZATION,((da,R.TEMPLATE),(pm,R.STRUCTURAL),(ac,R.CONDITION)),(duplex,))
    enzyme=g.input('unloaded_patn5','Source6ulunloadedproteinA-Tn50.5mgml',K.MOLECULAR);lc=g.input('load_condition','Source1ulannealedadapter+6ulproteinA-Tn5,RT30min4C10min; labelled0.5mgmlcomplexstock/dilutionbridgeunassigned',K.CONDITION);loaded=g.product('loaded_stock','Source7ulpreparedbarcodedproteinA-Tn5stock',K.MOLECULAR)
    g.react('load_tn5','Source actual independenttransposomeloading',S.BINDING,((enzyme,R.TEMPLATE),(duplex,R.STRUCTURAL),(lc,R.CONDITION)),(loaded,))
    aliquot=g.product('loaded_aliquot','Source1ulpreparedcomplexselectedforthisR01tube',K.MOLECULAR);rem=g.product('loaded_remainder','Untransferredpreparedtransposomestock,nominal6ul;laterfateunassigned',K.MOLECULAR);g.react('loaded_split','Source1ulof7ulstockaliquot',S.SPLIT,((loaded,R.TEMPLATE),),(aliquot,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Untransferredstockisnotaddedtothesample.'))
    ab=g.input('biotin_ab','Source10ulanti-biotin0.2mgml',K.SELECTION);bc=g.input('ab_load_condition','Source20ulMedBuffer1RT60minrotation',K.CONDITION);abcomplex=g.product('ab_complex','Preparedsourceanti-biotin/proteinA-Tn5/adaptercomplex',K.SELECTION)
    g.react('ab_load','Source antibodyprecomplexwiththeONEselectedloadedstockaliquot',S.BINDING,((aliquot,R.TEMPLATE),(ab,R.SELECTION),(bc,R.CONDITION)),(abcomplex,))
    op('fix','Source2.5mlNIB-HEPES+123ul37percentformaldehyde,RT10min',S.CROSS_LINKING,(cond('fix_condition','Sourceformaldehyde'),))
    clean('fix_wash','Source600g4C8min,washcoldNIB-Tris,pellet10min')
    op('nucleosome_deplete','Source800ulr2.1/0.3percentSDS42C30min300rpm',S.PERMEABILIZATION,(cond('deplete_condition','SourceSDSnucleosomedepletion'),),product='SourcefixeddepletednucleiwithDNA/RNAandreleasedmaterialbeforewashing')
    clean('deplete_wash','Source600g10min,2x200ulNIB-Trisand1x200ulr2.1/0.1percentTritonwash')
    op('incise','Source84ulbuffer+8ulFpg+8ulEndoIV37C16h',S.DIGESTION,(stock('fpg','SourceFpg'),stock('endoiv','SourceEndoIV')),product='SourceDNAwithprocessedlesions/AP/SSBendsandresiduallesions,nativeRNAretained; noideal lesion-removalguarantee')
    clean('incise_spin','Source600g10minretainnuclei,resuspend79ulNEBuffer3labelingmixture')
    nts=stock('biotin_nts','Source4ulmixture5uMeachdATP/dCTP/dGTP/biotin-dUTP; dTTPpre-repaircontrolnotselected',K.MOLECULAR,R.STRUCTURAL,chemical_state={'nucleotides':('dATP','dCTP','dGTP','biotin-dUTP')})
    op('repair_label','Sourceadd5ulBstfull-length+10ulTaqDNAligase+2ulNAD+4ulnucleotides,37C6h',S.EXTENSION,(stock('bst','SourceBstfull-length'),stock('taq_ligase','SourceTaqDNAligase'),nts,cond('repair_condition','SourceNAD/labelingbuffer')),product='Sourcebiotin-dUrepair-incorporatedDNAandresidualnicked/unprocessedDNA; freebiotinnucleotides/nativeRNAcopresentuntilwash')
    clean('pretarget_wash','Source600g4C10min,twice200ulMedBuffer1wash')
    chosen=g.product('r01_nuclei','Sourceoneoftwelve300k-nucleialiquots,50ulMedBuffer1',K.MOLECULAR);others=g.product('other_r01_nuclei','Other11sourcealiquotsfromsame3.6millionnucleipreparation',K.MOLECULAR);g.react('r01_split','Source12tubes;oneexplicitrouteplusparallelremainder',S.PARTITION,((x,R.TEMPLATE),),(chosen,others));x=chosen
    op('target_bind','Sourceaddpreparedantibody-transposomecomplex,4Covernightrotation',S.BINDING,((abcomplex,R.SELECTION),))
    clean('target_wash','Source600g4C10min,twice50ulMedBuffer2withoutEDTA')
    template=g.product('tag_template','Same-tubeDNA/RNAnuclearcomponentafterbinding/wash',K.MOLECULAR);cat=g.product('retained_tn5','Same-tube retainedproteinA-Tn5fromloaded_aliquot,notnewstock',K.CATALYST);ad=g.product('retained_adapter','Same-tubeloadedadaptercomponentfromloaded_aliquot',K.ADAPTER,state=tn5_duplex())
    g.react('retained_components','Representcopresentcomponentsofretainedloadedstock;no physicalfractionationornewaddition',S.GENERIC,((x,R.TEMPLATE),),(template,cat,ad),changes_molecule=False);x=template
    tagged_dna = (
        *(replace(part, inferred=True) for part in ad.state.strands['adapter'].segs),
        role('Unassigned tagmentation junction'), role('Genomic damage-library fragment'),
    )
    tagged = Scene()
    tagged.strand('Selected DNA strand', tagged_dna, label='INFERRED — DNA carrying an R01 adapter')
    tagged.strand('Native RNA', (role('Native RNA remains in the nuclei'),))
    op('tag','Source2ul250mMMgCl237C60min550rpm',S.TAGMENTATION,((cat,R.CATALYST),(ad,R.STRUCTURAL),cond('tag_condition','SourceMedBuffer2/Mg')),product='SourcetargetedtagmentedDNA/R01adapterproductsandresidualDNA/nativeRNA; exactloadedadapter/genomicendpaths unassembled',state=tagged)
    op('tag_stop','Source16.5ul40.5mMEDTA',S.QUENCHING,(cond('edta','SourceEDTA'),));clean('tag_spin','Source1000g4C10min;retainnucleiforRT')
    rtprimers=[stock('rt_t','PublishedTable1 RNA#01_RE representative '+RT_T,K.OLIGO,R.STRUCTURAL,chemical_state={'source_ordering':'/5Phos/'+RT_T,'priming':'sourceT16VN;AMlabelT15retainedasversionqualified','R01_role':'cellbarcode'}),stock('rt_n','PublishedTable1 RNA#01_NRE representative '+RT_N,K.OLIGO,R.STRUCTURAL,chemical_state={'source_ordering':'/5Phos/'+RT_N,'priming':'randomN6,notUMI','R01_role':'cellbarcode'}),stock('tso','SourceTSO '+TSO,K.OLIGO,R.STRUCTURAL,chemical_state={'source_ordering':TSO,'three_prime':'rG/rG/LNAG'}),stock('maxima','SourceMaximaReverseHMinus1Uul'),stock('rt_nts','SourceRT0.5mMdNTPs;per-base/total conventionunassigned',K.MOLECULAR,R.STRUCTURAL)]
    reverse_transcribed = selected_barcode_classes(tagged_dna, ())
    reverse_transcribed.strand('Original RNA', (role('Original RNA and possible reaction companions'),))
    op('rt','Source20ulRTmix,T15label/N6each2.5uM,TSO2uM;42C90min thenpublishedAMstagedtemperatureprogramme169; sourcecompletecDNA/template-switchgeometryunassembled',S.REVERSE_TRANSCRIPTION,rtprimers,product='SourcecDNA/R01primers,originalRNA,tagmentedDNAandretainedRTreagents; noRNAdegradationinvented',state=reverse_transcribed)
    other_ready=g.product('other_r01_ready','Sourceother11tubesafterparallelR01tagging/RT;completeotherstockassembly/geometryunassembled',K.MOLECULAR);g.react('other_r01','Actualparallelother11R01routes,notnewbiologicalmaterial',S.MAGIC,((others,R.TEMPLATE),),(other_ready,),reason='Sourceother11tube-specifictransposome/RTpreparationsknownbutnotfullyassembledinthisselectedpartialgraph.')
    pooled=g.product('r01_pool','Sourceall12R01tubespooled,cooled2min/Triton4.8ul5percent',K.MOLECULAR);g.react('pool_r01','SourcephysicalR01poolbeforecombinatorialligation',S.POOL,((x,R.TEMPLATE),(other_ready,R.TEMPLATE)),(pooled,));x=pooled
    clean('r01_pool_spin','Source1000g4C10minretainnuclei',state=reverse_transcribed)
    for n,raw,link in [(2,R02,LINK2),(3,R03,LINK3)]:
        donor = Scene()
        donor.strand(f'R0{n} adapter', [
            Segment('Plate oligo region', '[individual barcoded oligo not selected]', placeholder=True),
        ])
        donor.strand(f'R0{n} linker', [Segment('Source linker', link)])
        tagged_nuclei = selected_barcode_classes(tagged_dna, range(n, 1, -1))
        plate=stock(f'r0{n}_plate',f'SourcepreparedR0{n}barcodedadapterplates,5ulworkingstockperwell;whole50ulstock/remainingnineworkingplatesnotassembled',K.ADAPTER,R.STRUCTURAL,state=donor,chemical_state={'source_representative':raw,'linker':link,'preparation':'6ul100uMbarcodedoligo+44ul12.5uMlinker,95C5min/cool20C-0.1Csec;ten5ulworkingplates','cell_barcode':'combinatorialR0'+str(n),'R03_random_N10':'UMIassociationunassembled; sourceanalysisusesUMI, noautomaticassignmenttoeveryN'})
        op(f'ligate_r0{n}',f'Sourcesplitintotwo96wellR0{n}plates,20ulreactionperwell/5ulpreparedadapter;freshT4ligase37C30min;exactpercellplateallocation/wholejunctionsunassembled',S.LIGATION,(plate,stock(f'ligase_r0{n}','SourcefreshT4DNAligase'),
            cond(f'ligation_buffer_r0{n}', 'Source T4 DNA ligase buffer, NEBuffer r3.1 and water'),
            stock(f'ligation_bsa_r0{n}', 'Source BSA additive', K.MOLECULAR, R.STRUCTURAL)),geometry=AdapterLigationGeometry.unavailable(
                f'The retained nuclei receive the R0{n} barcoded adapter contribution. '
                'Individual member assignments, occupied splint contacts and seals remain open.',
                x.state, plate[0].state), state=tagged_nuclei)
        op(f'block_r0{n}','SourceR02blocking30min'if n==2 else'SourceR03terminationwithoutfurtherincubation',S.QUENCHING,(stock(f'blocker_r0{n}',BLOCK2 if n==2 else QUENCH3,K.OLIGO,R.STRUCTURAL),cond(f'block_condition{n}','SourceR02ligasebuffer vsR03EDTAtermination')),state=x.state)
        clean(f'pool_r0{n}',f'SourcephysicalR0{n}pool/pellet;retainnuclei,notcomputationalsorting')
    selected=g.product('selected_sublibrary','Source5000–10000nucleisublibraryin35ulPBS',K.MOLECULAR);other_sub=g.product('other_sublibraries','Otherpooledbarcodednuclei/sublibraries;amount/fateunassigned',K.MOLECULAR);g.react('sublibrary','Sourceactualsublibraryaliquoting',S.SPLIT,((x,R.TEMPLATE),),(selected,other_sub));g.mark_terminal(Terminal(other_sub.id,Disposition.UNRESOLVED,'Unselectednucleiarephysicalremainder,notdiscardedreads.'));x=selected
    op('pk','Source5uleach4MNaCl/10percentSDS/10mgmlProteinaseK55C2h850rpm',S.DEPROTEINIZATION,(stock('pk_enzyme','SourceProteinaseK'),))
    clean('lysate_clean','Source1xSPRI/elute12.5ul;DNA/cDNAretained')
    op('tail','Source12.5ulDNA/cDNA+1.5ul10xTdTbuffer+0.5ul1mMdCTP,95C5min/ice5min;add1ulTdT37C30min75C20min',S.TAILING,(stock('tdt','SourceTdT'),stock('dctp','SourcedCTP',K.MOLECULAR,R.STRUCTURAL)),product='SourceC-tailedDNA/cDNAplusuntail/incompleteclasses,freepolymerase/nucleotidesretained')
    op('anchor','SourcefreshAnchorMix6ul5xKAPAbuffer/0.6uldNTP/0.6ul10uManchor/0.6ulKAPAHS;16cyclesAMprogramme177',S.EXTENSION,(stock('anchor_primer','Source'+ANCHOR,K.OLIGO,R.STRUCTURAL,chemical_state={'source_ordering':ANCHOR,'three_prime':'degenerateH=A/C/T;terminalPS'}),stock('anchor_kapa','SourcefreshKAPAHiFiHS'),stock('anchor_nts','Sourcefresh0.6ul10mMdNTPs;per-base/total conventionunassigned',K.MOLECULAR,R.STRUCTURAL)),state=anchor_descendants())
    pcr('preamp','Sourcefresh4ul5xbuffer/0.5uldNTP/2ul10uMPA-F/PA-R/0.5ulKAPA;5cycles98C20s65C20s72C2.5min',('SourcePA-F '+PA_F,'SourcePA-R '+PA_R))
    clean('preamp_clean','SourceSPRI0.2x10ul+0.65x32.5uldouble-size-selection/elute35ul; sourceinternalfractionrecipeunassembled, no defaultkitfatesclaimed')
    common=x;dna=g.product('dna_tube','Source17ulmixedDNA/cDNAintoDNAconstructiontube',K.MOLECULAR);rna=g.product('rna_tube','Source17ulmixedDNA/cDNAintoRNAconstructiontube',K.MOLECULAR);unused=g.product('split_remainder','Sourceuntransferrednominal1ulmixedeluate',K.MOLECULAR);g.react('modal_split','Physical35ul→17ulDNA+17ulRNA+nominal1ulremainder,NOTmolecularspeciespurification',S.SPLIT,((common,R.TEMPLATE),),(dna,rna,unused));g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Untransferredeluate.'))
    for modality,start in [('dna',dna),('rna',rna)]:
        x=start;enzyme='SbfI-HF'if modality=='dna'else'NotI-HF'
        op(modality+'_digest1','Source'+enzyme+'37C60min/rCutSmart',S.DIGESTION,(stock(modality+'_digest1_enzyme','Source'+enzyme),),product='Sourcecleaved/noncleavedDNA/cDNAclassesstillcopresent; digestdoesnotphysicallyremovetheothermodality')
        clean(modality+'_clean1','Source1.8xSPRI/elute11ul')
        pcr(modality+'_second_pcr','SourcefreshKAPA/PA-F+'+('PA-R,5cycles'if modality=='dna'else'TSOprimer,7cycles')+'98C20s65C20s72C2.5min',('SourcePA-F '+PA_F,'Source'+('PA-R '+PA_R if modality=='dna'else'TSOprimer '+PA_R)))
        clean(modality+'_clean2','Source1.8xSPRI/elute'+('20ul'if modality=='dna'else'17ul'))
        op(modality+'_digest2','Source'+('SbfI-HF+FokI'if modality=='dna'else'NotI-HF')+'37C60min/rCutSmart',S.DIGESTION,tuple(stock(modality+'_cut_'+str(j),'Source'+e)for j,e in enumerate(('SbfI-HF','FokI')if modality=='dna'else('NotI-HF',))))
        digested_dna = None
        if modality=='dna':
            digested_dna = Scene.duplex([
                Segment('Unassigned amplicon interval', 'N' * 24, placeholder=True),
            ], label='Recovered DNA-tube interval after SbfI-HF and FokI digestion')
        clean(modality+'_clean3','Source1.25xSPRI/elute10ul',state=digested_dna)
        if modality=='dna':
            p5_stock = p5_stock_scene()
            interval = x.state.strands['top'].segs[0]
            adapted_dna = Scene()
            adapted_dna.strand('selected P5-tagged strand', (
                Segment('Shared P5 and P5H adapter body', P5_TOP, inferred=True), interval,
            ), label='INFERRED — P5-family adapter beside the retained genomic interval')
            partner = complement_segments((interval,))[0]
            adapted_dna.anneal('retained genomic partner', (partner,), to='selected P5-tagged strand',
                               pair=(partner.name, interval.name), label='Paired insert region only')
            mix=stock('p5_adapter_mix','Source2ulTOTALreadyP5/P5Hcomplexmix1:3;NNDC/D/HsourcebaseclassesnotUMIs',K.ADAPTER,R.STRUCTURAL,state=p5_stock,chemical_state={'top':P5_TOP,'bottom':'5Phos/'+P5_BOTTOM,'h_top':P5H_TOP,'h_bottom':'5Phos/'+P5H_BOTTOM,'source_preparation':'anneal50uMeach95C5min/cool20C-0.1Csec,mix1:3;selectedstockandremainingstockquantityunassembled'})
            op('dna_adapter2','Source2ulP5mix+2ul10xligasebuffer+4ulwater+2ulT4ligase;4C10min10C15min16C15min25C45min',S.LIGATION,(mix,stock('dna_ligase','SourcefreshT4DNAligase'),
                cond('dna_ligation_buffer', 'Source T4 DNA ligase buffer and water')),geometry=AdapterLigationGeometry.unavailable(
                    'The recovered digested amplicon preparation receives the same P5/P5H stock. '
                    'Occupied FokI-derived termini, adapter register and seals remain open.',
                    x.state, mix[0].state), state=adapted_dna)
            clean('dna_adapter_clean','Source1.25xSPRI/elute30ul')
        else:
            transposome = g.input('rna_tn5_loaded', 'Single prepared Tn5–N5 transposome stock', K.MOLECULAR)
            adapter = g.product('rna_tn5_adapter', 'Loaded N5 adapter component', K.ADAPTER)
            enzyme = g.product('rna_tn5_catalyst', 'Transposase component of the same stock', K.CATALYST)
            g.react('rna_tn5_inventory', 'Identify the co-present transposome components', S.GENERIC,
                    ((transposome, R.TEMPLATE),), (adapter, enzyme), changes_molecule=False)
            tagged = Scene()
            tagged.strand('N5-tagged cDNA', [role('N5 arm and occupied junction open'),
                                            role('Copied host RNA interval')],
                          label='Selected N5-tagged host cDNA in the reported preparation')
            op('rna_tagment','Tagment the recovered cDNA with the prepared N5 stock',S.TAGMENTATION,
               ((adapter, R.STRUCTURAL), (enzyme, R.CATALYST)),
               product='Source N5-tagged cDNA and co-present residual DNA classes; exact ends unresolved',
               state=tagged)
            clean('rna_tag_clean','SourceQIAquickPCRpurification/elute30ul0.1xelutionbuffer')
        pcr(modality+'_index','Cycle the preheated indexing mixture: 98 °C for 30 s; 8–10 cycles of 98 °C 10 s, 63 °C 30 s and 72 °C 1 min; final 72 °C 1 min',('Source'+('P5XX '+P5_INDEX if modality=='dna'else'N5XX '+N5_INDEX),'SourceP7XX '+P7_INDEX))
        clean(modality+'_final_clean','Source0.85x42.5ulSPRIcleanup')
        if modality == 'rna':
            g.declare_reviewed_scope(
                ('rna_tn5_loaded', 'rna_tn5_inventory', 'rna_tagment', 'rna_tag_clean_condition',
                 'rna_tag_clean', 'rna_index_enzyme', 'rna_index_nts', 'rna_index_primer0',
                 'rna_index_primer1', 'rna_index_q5_buffer', 'rna_index_water',
                 'rna_index_initial_hold', 'rna_index_carry_components', 'rna_index',
                 'rna_final_clean_condition', 'rna_final_clean'),
                'Associated manuscript PMC12182908 Methods lines 181 and 183–185; VOR applicability open',
            )
        run_source = 'Study GSE268567 records and NCBI run metadata for the paired HeLa ' + modality.upper() + ' libraries'
        instrument = g.input(modality + '_novaseq6000', 'Illumina NovaSeq 6000',
                             K.CONDITION, source=run_source)
        lib = g.product(modality + '_library', 'HeLa ' + modality.upper() + ' library at sequencing submission',
                        K.LIBRARY, state=x.state)
        load = modality + '_load'
        g.react(load, 'Submit the HeLa library for sequencing',
                S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, load, lib.id), run_source)
        g.sequence(lib, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            deposited_reads=tuple(DepositedReadLayout(
                run, (('Read 1', bases), ('Read 2', bases)), f'https://www.ncbi.nlm.nih.gov/sra/{run}'
            ) for run, bases in HELA_DEPOSITS[modality]),
            read_uses={
                'Read 1': 'Map the ' + ('genomic damage-library fragment' if modality == 'dna'
                                        else 'transcript-derived fragment') + ' after trimming.',
                'Read 2': 'Identify the three cellular barcodes by matching their linker sequences.',
            },
            limitation='Matched HeLa NovaSeq 6000 samples have 100 bases per mate in the first '
                       'batch and 150 in the available second-batch statistics. The associated '
                       'Methods describe a separate 100 + 8 + 8 + 100 NovaSeq X schedule. '
                       'The HeLa run cycle mask, acquired index orientation and UMI positions remain open.',
        ))
    # The manuscript supports these operational classes on the selected HeLa route.
    # This coverage does not resolve equivalence to the publisher's final Methods.
    g.declare_reviewed_scope(
        ('nuclei',), 'Associated PMC12182908 Methods, HeLa sample preparation and '
                     'Cell fixation and nucleosome depletion.')
    g.declare_reviewed_scope(
        ('dna_adapter', 'pments', 'anneal_condition', 'anneal', 'unloaded_patn5',
         'load_condition', 'load_tn5', 'loaded_split'),
        'Associated PMC12182908 Methods line 129, Assembly of transposomes, and '
        'published Supplementary Table 1, conditional adapter ordering and stock classes.')
    g.declare_reviewed_scope(
        ('rt_t', 'rt_n', 'tso', 'maxima', 'rt_nts', 'rt', 'other_r01',
         'pool_r01', 'r01_pool_spin', 'r01_pool_spin_condition'),
        'Associated PMC12182908 Methods lines 169 and 173, reverse transcription and '
        'pooling. The graph preserves the selected R01 branch and a parallel remainder.')
    g.declare_reviewed_scope(
        ('r02_plate', 'r03_plate',
         'ligate_r02', 'ligase_r02', 'ligation_buffer_r02', 'ligation_bsa_r02',
         'blocker_r02', 'block_condition2', 'block_r02', 'pool_r02_condition', 'pool_r02',
         'ligate_r03', 'ligase_r03', 'ligation_buffer_r03', 'ligation_bsa_r03',
         'blocker_r03', 'block_condition3', 'block_r03', 'pool_r03_condition', 'pool_r03',
         'sublibrary', 'pk_enzyme', 'pk', 'lysate_clean', 'lysate_clean_condition'),
        'Associated PMC12182908 Methods lines 125 and 173, R02 and R03 barcoding '
        'and blocking, sublibrary allocation and lysate recovery. Full native plate '
        'membership, the complete seals and final Methods equivalence remain open.')
    g.declare_reviewed_scope(
        ('fix', 'fix_condition', 'fix_wash', 'fix_wash_condition', 'nucleosome_deplete',
         'deplete_condition', 'deplete_wash', 'deplete_wash_condition'),
        'Associated PMC12182908 Methods line 157, Cell fixation and nucleosome depletion')
    g.declare_reviewed_scope(
        ('fpg', 'endoiv', 'incise', 'incise_spin', 'incise_spin_condition', 'biotin_nts',
         'bst', 'taq_ligase', 'repair_condition', 'repair_label'),
        'Associated PMC12182908 Methods line 161, DNA damage enzymatic labeling')
    g.declare_reviewed_scope(
        ('biotin_ab', 'ab_load_condition', 'ab_load', 'pretarget_wash',
         'pretarget_wash_condition', 'r01_split', 'target_bind', 'target_wash',
         'target_wash_condition', 'retained_components', 'tag', 'tag_condition',
         'tag_stop', 'edta', 'tag_spin', 'tag_spin_condition'),
        'Associated PMC12182908 Methods line 165, Antibody staining and targeted tagmentation')
    g.declare_reviewed_scope(
        ('tdt', 'dctp', 'tail', 'anchor_primer', 'anchor_nts', 'anchor_kapa', 'anchor',
         'preamp_enzyme', 'preamp_nts', 'preamp_primer0', 'preamp_primer1',
         'preamp', 'preamp_clean_condition', 'preamp_clean'),
        'Associated PMC12182908 Methods line 177, Preamplification of barcoded DNA/cDNA')
    g.declare_reviewed_scope(
        ('modal_split', 'p5_adapter_mix', 'dna_ligase', 'dna_ligation_buffer',
         'dna_adapter2', 'dna_adapter_clean', 'dna_adapter_clean_condition',
         *(name + '_' + step for name in ('dna', 'rna') for step in (
             'digest1', 'digest1_enzyme', 'clean1', 'clean1_condition',
             'second_pcr', 'second_pcr_enzyme', 'second_pcr_nts', 'second_pcr_primer0',
             'second_pcr_primer1', 'clean2', 'clean2_condition', 'digest2',
             'cut_0', 'clean3', 'clean3_condition')), 'dna_cut_1'),
        'Associated PMC12182908 Methods line 181, Endonuclease digestion and second adaptor tagging')
    g.declare_reviewed_scope(
        ('dna_index_enzyme', 'dna_index_nts', 'dna_index_primer0', 'dna_index_primer1',
         'dna_index_q5_buffer', 'dna_index_water', 'dna_index_initial_hold',
         'dna_index_carry_components', 'dna_index', 'dna_final_clean_condition',
         'dna_final_clean'),
        'Associated PMC12182908 Methods line 185, indexing and cleanup only')
    g.add_source_item(SourceItem('pending','FinalmainMethods subscriptionaccessbarrier;AMrecipeapplicabilitytoentirefinalversionunverified. Fullparallelplate/stocks/end/readgeometry andsourceUMIwindowmappingunassembled.','Source-positive source-qualified private scopeonly,noconfirmedabsence.'));return g

PAGE_FILE = 'paired-damage-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import deposited_read_layouts, render_annotations, sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'Paired-Damage-seq — private source preview'
    parts = ['<!doctype html><html lang="en">', head(title),
             '<main class="wrap">', f'<h1>{title}</h1>', info('The two analytical library branches use the published Supplementary Table 1 orders where assigned. The defining final Methods comparison and exact native read contacts remain open.')]
    parts.extend(('<h2 id="sequencing-readout">Sequencing readout</h2>',
                  read_spec_table((
                      read_spec('Read 1', '100 or 150 stored', 'Genomic damage-library insert or transcript-derived insert', 'include'),
                      read_spec('Read 2', '100 or 150 stored', 'R01, R02 and R03 cell barcode regions in both libraries', 'extract'),
                  ), 'The matched HeLa NovaSeq 6000 records store 100-base mates in batch one '
                       'and 150-base mates in batch-two records that report lengths. '
                       'The HeLa index cycle mask remains open.'),
                  '<p>Read 1 maps the genomic or transcript-derived fragment. '
                  'The linkers in Read 2 locate the three barcodes that associate the '
                  'independent library reads with the same nucleus.</p>'))
    first = graph.materials['tag_product']
    retained = Workflow(MolecularState(first.label, tuple(first.state.rows())), track_graph=False)
    for key, title, note in (
        ('rt_product', 'Copy nuclear RNA with a first-round barcode',
         'The damage-derived DNA already carries a first-round adapter from targeted tagmentation.'),
        ('ligate_r02_product', 'Add the second-round cellular barcode',
         'The represented DNA and cDNA classes remain physically separate.'),
        ('ligate_r03_product', 'Add the third-round cellular barcode',
         'The two later barcode regions remain distinct from the initial barcode.'),
        ('anchor_product', 'Add copying handles and extend the barcoded templates',
         'The two copied classes carry common primer handles before library-tube allocation.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    parts.extend(('<h2>Give DNA and RNA from the same nucleus a shared cell identity</h2>',
                  workflow_panel(retained)))
    for modality in ('dna', 'rna'):
        endpoint = modality + '_library'
        label = 'Damage-derived DNA' if modality == 'dna' else 'Transcript-derived DNA'
        tag_key = 'dna_adapter2_product' if modality == 'dna' else 'rna_tagment_product'
        tagged = graph.materials[tag_key]
        library = graph.materials[endpoint]
        indexed = Workflow(MolecularState(tagged.label, tuple(tagged.state.rows())), track_graph=False)
        indexed.react('Amplify the selected indexed library', library.state.rows(), name=library.label)
        parts.extend((f'<h2>{label} library</h2>',
                      workflow_panel(indexed),
                      f'<details><summary>Full {label.lower()} preparation</summary>',
                      workflow_panel(workflow_from_protocol_graph(graph, endpoint)),
                      '</details>'))
    parts.extend(('<details><summary>Barcode positions, matched runs and index limits</summary>',
                  info('The associated Methods place the first bases of BC1, BC2 and BC3 near '
                       'Read 2 cycles 84–87, 47–50 and 10–13 respectively. '
                       'The read analysis identifies exact barcode starts by matching linkers.'),
                  sequencing_limitation(graph.sequencing['dna_library']),
                  deposited_read_layouts(graph.sequencing['dna_library'], 'HeLa DNA'),
                  deposited_read_layouts(graph.sequencing['rna_library'], 'HeLa RNA'),
                  '</details>'))
    parts.extend(('<details><summary>Conditional adapter and PCR contacts</summary>',
                  render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>'))
    parts.append('</main></html>')
    return '\n'.join(parts)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    from zipfile import ZipFile
    from xml.etree import ElementTree as E
    c=Check();g=protocol_graph()
    c('pMENTswholemodeledpolymerretainsadditionalddC',''.join(s.top for s in g.materials['pments'].state.strands['oligo'].segs),ME_RC+'C')
    c('LoadedMEinventoryretainsadditionalddC',''.join(s.top for s in tn5_duplex().strands['pments'].segs),ME_RC+'C')
    c('SourcepMENTsterminalmodifiedbaseposition',g.materials['pments'].chemical_state['additional_terminal_modified_base'],(len(ME_RC),'ddC'))
    c('Bothlabelingcatalystscoadded',[p.material for p in g.steps['incise'].inputs if p.role==R.CATALYST],['fpg','endoiv'])
    c('Selectedrepairpoolretainsbiotin-dU',g.materials['biotin_nts'].chemical_state['nucleotides'],('dATP','dCTP','dGTP','biotin-dUTP'))
    c('Loadedstockexplicitselectedaliquot',g.steps['loaded_split'].inputs[0].material,'loaded_stock')
    c('Unusedloadedstocknotconsumed',g.terminals['loaded_remainder'].disposition,Disposition.UNRESOLVED)
    c('Tagmentusesproducedsame-stockcomponents',[p.material for p in g.steps['tag'].inputs if p.role in{R.CATALYST,R.STRUCTURAL}],['retained_tn5','retained_adapter'])
    c('NoexternaladapterreadditionatTAG',all(g.producer_of(p.material) is not None for p in g.steps['tag'].inputs if p.role==R.STRUCTURAL),True)
    c('RTconsumessourcemolecularnucleotides',[(i.material,i.role)for i in g.steps['rt'].inputs if i.material=='rt_nts'],[('rt_nts',R.STRUCTURAL)])
    c('Anchorextensionhasitsfreshsourcenucleotides',[(i.material,i.role)for i in g.steps['anchor'].inputs if i.material=='anchor_nts'],[('anchor_nts',R.STRUCTURAL)])
    c('RTaftertagmentpelleting',g.steps['rt'].inputs[0].material,'tag_spin_kept')
    c('Other11tubesretainprimaryprovenance',g.steps['other_r01'].inputs[0].material,'other_r01_nuclei')
    c('ActualR01poolusesproducedparallelpreparation',[p.material for p in g.steps['pool_r01'].inputs],['rt_product','other_r01_ready'])
    c('Modalbranchisphysicalaliquotnotpurification',g.steps['modal_split'].kind,S.SPLIT)
    c('Untransferred1ulexplicit',g.terminals['split_remainder'].disposition,Disposition.UNRESOLVED)
    c('DNAbranchSbfIbeforeFokI',g.steps['dna_digest1'].inputs[1].material,'dna_digest1_enzyme')
    c('RNAroutetagmentssourcetaggedcDNA',g.steps['rna_tagment'].inputs[0].material,'rna_clean3_kept')
    stock = g.materials['p5_adapter_mix'].state
    c('Each P5-family opposite strand keeps the exact partial-length Table 1 body',
      tuple(''.join(part.top for part in stock.strands[key].segs)
            for key in ('P5 reverse', 'P5H reverse')),
      ('NNDCAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTG',
       'NNDCDAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTG'))
    rounds = g.materials['ligate_r03_product'].state
    c('Both selected molecular classes retain R02 and R03 regions independently',
      tuple([part.name for part in strand.segs[:2]] for strand in rounds.strands.values()),
      (['R03 barcode-bearing interval', 'R02 barcode-bearing interval'],) * 2)
    path=sources_root()/Path(__file__).resolve().parents[1].name/'s41592-025-02632-3_41592_2025_2632_MOESM3_ESM.xlsx'
    if have(c,Source(path,'https://doi.org/10.1038/s41592-025-02632-3')):
        with ZipFile(path)as z:
            shared=[''.join(e.itertext())for e in E.fromstring(z.read('xl/sharedStrings.xml'))]
            for name,seq in [('pMENTs','5Phos/'+ME_RC+'ddC'),('DNA1','/5Phos/'+DNA1),('RTT','/5Phos/'+RT_T),('RTN','/5Phos/'+RT_N),('TSO',TSO),('Anchor',ANCHOR),('R02',R02),('R03',R03),('P5',P5_INDEX),('N5',N5_INDEX),('P7',P7_INDEX)]:c('Wholepublishedsourceordering '+name,seq in shared,True)
    c('Privateincompletewholepreparation',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
