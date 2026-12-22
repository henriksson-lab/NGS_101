"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      complement_segments, revcomp, feature)
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import role
from protocol_graph import SourceCoverage,SourceDiscrepancy,SourceClaim,AnnotationSlot,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,DepositedReadLayout,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
PAGE_FILE = "sccomplete-seq.html"
_DEPLETION_PRIMERS = ('The Bio-Rad SEQuoia RiboDepletion guide (10000132295 Ver B) names the post-depletion PCR primers '
                      'as kit reagents and prints no sequence for them in the review record; the study does not print '
                      'them in Supplementary Table S2 or its Methods.')
PCR_PRIMER_EXCEPTIONS = {step: _DEPLETION_PRIMERS for step in (
    'small_deplete_pcr', 'small_deplete_parallel2_pcr', 'large_deplete_pcr', 'large_deplete_parallel2_pcr')}
SEQUOIA_IFU = "https://www.bio-rad.com/sites/default/files/webroot/web/pdf/lsr/literature/10000132295.pdf"
UDG_SOURCE = "https://www.neb.com/en-us/products/m0280-uracil-dna-glycosylase-udg"


class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.QC if qc else K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y
    def pcr(self, key, label, forward, reverse, **kw):
        chemicals = kw.pop('primer_chemicals', {})
        reverse_contact = kw.pop('reverse_contact', False)
        source = ('Published scComplete-seq Library preparation; Roche KR0368 v13.19 '
                  'distinguishes KAPA HiFi PCR kit components from ReadyMix options')
        reagents = self.g.input(key+'_stock', 'KAPA HiFi PCR reagent; exact configuration unresolved',
                                K.MOLECULAR, source=source)
        f = self.g.input(key+'_f', 'Separately supplied library forward primer', K.OLIGO,
                         state=forward, chemical_state=chemicals.get('f'))
        r = self.g.input(key+'_r', 'Separately supplied indexed reverse primer', K.OLIGO,
                         state=reverse, chemical_state=reverse if reverse_contact else chemicals.get('r'))
        enzyme = self.g.product(key+'_enzyme', 'KAPA HiFi polymerase contribution', K.CATALYST)
        nt = self.g.product(key+'_nt', 'PCR nucleotide contribution; source packaging unresolved', K.MOLECULAR)
        buffer = self.g.product(key+'_buffer', 'PCR buffer contribution; source formulation unresolved', K.CONDITION)
        self.g.react(key+'_components', 'Identify the reported PCR reagent roles', S.GENERIC,
                     ((reagents, R.TEMPLATE),), (enzyme, nt, buffer), changes_molecule=False, source=source)
        inputs = ((f, R.STRUCTURAL), (r, R.STRUCTURAL), (enzyme, R.CATALYST),
                  (nt, R.STRUCTURAL), (buffer, R.CONDITION))
        geometry = PCRGeometry.unavailable(
            self.x.state or unknown_scene(), reason='The source names separately supplied '
            'forward and reverse primers. Occupied sites on the selected input remain open.')
        if reverse_contact:
            geometry = StrandPCRGeometry(
                self.x.state, (PCRStrandContact('small preamp copy', r.id, reverse, len(SHORT_R_TAIL)),),
                'Table S2 fixes the reverse primer 3′ arm. The selected RNA-derived preamp '
                'class carries a complement of the preamp reverse oligo when it was copied. '
                'The other site and the actual index member remain open.',
            )
        return self.op(key, label, S.PCR, inputs, source=source, geometry=geometry, **kw)

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('whole source preparation unassembled','[unassembled]',placeholder=True)]);return s

def oligo(seq,name='whole source oligo',mod5=None,mod3=None):
    import re
    parts=[Segment(name+' '+str(i),part,placeholder=bool(re.search('[NRYKMSWBDHV]',part))) for i,part in enumerate(re.split('([NRYKMSWBDHV]+)',seq)) if part]
    s=Scene();s.strand('oligo',parts,mod5=mod5,mod3=mod3);return s

LNA_PREFIX='UGACUGGAGUUCCUUGGCACCCGAGAAUUCCA'
LNA_ORDER='/5Biosg/'+LNA_PREFIX+'rGrG+G'
PRE_F='C'+TRUSEQ_READ1[-21:]
PRE_R='GTGACTGGAGTTCCTTGGCA'
HTO_ADD=TRUSEQ_READ2
LIB_F=P5+TRUSEQ_READ1[4:24]
SHORT_R_TAIL='GTGACTGGAGTTCCT'
LONG_R_TAIL=TRUSEQ_READ2[:21]
# 10x Chromium Next GEM 3' v3.1 gel-bead oligo, CG000204 Rev D appendix (partial Read 1, 16 bp barcode,
# 12 bp UMI, 30 nt poly(dT)VN). The partial Read 1 equals the study's printed preamp forward primer.
BEAD_R1 = PRE_F
assert LIB_F[-13:] == BEAD_R1[:13]
CELL_BC = feature('sccomplete.cell_barcode', 'cell_barcode', 'whitelist',
                  whitelist='10x Chromium v3.1 gel-bead barcodes (16 bp, CG000204 Rev D)')
UMI_FEATURE = feature('sccomplete.umi', 'umi', 'random')
ADAPTOR_STEM = 'GATCGGAAGAGC'
ADAPTOR_ARM = 'ACACGTCTGAACTCCAGTCAC'
assert ADAPTOR_ARM == revcomp(LONG_R_TAIL)


def bead_arm():
    return [Segment('Gel bead partial Read 1', BEAD_R1, 'r1', inferred=True),
            Segment('16-base cell barcode', 'N' * 16, 'cbc', placeholder=True, inferred=True, feature=CELL_BC),
            Segment('12-base UMI', 'N' * 12, 'umi', placeholder=True, inferred=True, feature=UMI_FEATURE),
            Segment('poly(dT) tract', 'T' * 30, 'insert', inferred=True),
            Segment('VN anchor', 'VN', placeholder=True, inferred=True)]
SOURCE_ORDERINGS={'LNA':LNA_ORDER,'preF':PRE_F,'preR':PRE_R,'HTOadd':HTO_ADD[:-2]+'*'+HTO_ADD[-2]+'*'+HTO_ADD[-1],'libF':LIB_F[:-2]+'*'+LIB_F[-2]+'*'+LIB_F[-1],'shortR':P7+'[8bpi7index]'+SHORT_R_TAIL,'HTOr':P7+'[8bpi7index]'+HTO_ADD[:-2]+'*'+HTO_ADD[-2]+'*'+HTO_ADD[-1],'longR':P7+'[8bpi7index]'+LONG_R_TAIL}
AUTHORITY='Published PMC12276002Methods62–89 plus actualSI TableS2p2/FigS1p4. PreparedPBMCbranch withRNA/ADT/HTO, source four physical25ulaliquots. Bio-Rad 17006487 document 10000132295 Ver B, pp. 1–4, for ribodepletion fraction order.'
def tso_scene():
    s=Scene();s.strand('tso',[Segment('literalsourceU-bearingbody',LNA_PREFIX),Segment('source terminalrG2','GG',note='Two explicitlyprintedrG residues'),Segment('source terminalLNA','G',note='Source +G LNA, not ordinaryDNA residue')],mod5='biotin');return s

def copied_tso_precursor():
    scene = Scene()
    scene.strand('copied TSO', [
        *bead_arm(),
        Segment('RNA-derived cDNA before the switch', 'X' * 12, placeholder=True),
        Segment('copied TSO body', revcomp(LNA_PREFIX.replace('U', 'T')), inferred=True),
    ], label='INFERRED local cDNA window from RNA-derived class')
    scene.strand('companions',[Segment('recovered mixture','[other RNA cDNA, ADT and HTO classes]',
                                       placeholder=True)],
                 label='Co-carried preparations')
    return scene



def indexed_scene(tail):
    s=Scene();s.strand('reverse',[Segment('sourceP7',P7),Segment('source8nti7','N'*8,placeholder=True,feature=feature('sccomplete.i7','sample_index','unknown')),Segment('source right body',tail)]);return s


def small_library_product(precursor):
    reverse = indexed_scene(SHORT_R_TAIL).strands['reverse'].segs
    copied = precursor.strands['small preamp copy'].segs[:-1]
    return Scene.duplex([
        Segment('P5 and Read 1 forward-primer arm', LIB_F[:-13], 'p5', inferred=True),
        *copied,
        *complement_segments(reverse),
    ], label='INFERRED — representative amplicon bounded by the Table S2 primers')

def deplete_ribosomal_cdna(builder, branch):
    # Keep each parallel reaction separate through the kit's serial depletion rounds.
    graph = builder.g
    source = ('Published PMC12276002 JATS line 83; Bio-Rad SEQuoia 10000132295 Ver B '
              'pp. 2–4, first and second depletion, amplification and postamplification cleanup')
    allocated = builder.aliquot(
        branch + "_deplete_input", "Select 50 ng for two parallel SEQuoia reactions",
        "Selected indexed cDNA library", "Untransferred indexed cDNA library",
    )
    inputs = tuple(graph.product(
        branch + f'_deplete_reaction_{number}', f'SEQuoia reaction {number} input; amount unassigned',
        K.MOLECULAR, state=allocated.state) for number in (1, 2))
    parallel = branch + '_deplete_parallel'
    graph.react(parallel, 'Allocate distinct input aliquots to the two depletion reactions',
                S.SPLIT, ((allocated, R.TEMPLATE),), inputs, changes_molecule=False, source=source)
    graph.declare_reviewed_scope((branch + '_deplete_input', parallel), source)
    outputs = []
    for number, material in enumerate(inputs, 1):
        builder.x = material
        key = branch + ('_deplete' if number == 1 else '_deplete_parallel2')
        for cycle in (1, 2):
            prefix = f"{key}_round{cycle}"
            probes = builder.stock(prefix + "_probes", "SEQuoia biotinylated rRNA-cDNA probes", K.OLIGO)
            mix = builder.stock(prefix + "_hyb_mix", "SEQuoia Amplification Mix for hybridization")
            hybrids = builder.op(
                prefix + "_hybridize", f"Hybridize depletion probes, round {cycle}",
                S.HYBRIDIZATION, (probes, mix),
                product="Indexed library with probe-bound rRNA-derived cDNA in the reaction",
                state=builder.x.state, source=source)
            beads = builder.stock(prefix + "_beads", "Streptavidin-coated Purification Beads",
                                  K.SELECTION, R.SELECTION)
            flowthrough = graph.product(prefix + "_supernatant", "Supernatant retained from the bead capture",
                                        K.MOLECULAR, state=hybrids.state)
            captured = graph.product(prefix + "_bead_fraction", "Beads with probe-bound cDNA", K.WASTE)
            graph.react(prefix + "_capture", f"Capture biotin–cDNA hybrids, round {cycle}",
                        S.AFFINITY_CAPTURE, ((hybrids, R.TEMPLATE), beads), (flowthrough, captured),
                        source=source)
            graph.discard(captured, "Separated bead-bound fraction in the Bio-Rad kit procedure.")
            graph.declare_reviewed_scope((probes[0].id, mix[0].id, beads[0].id,
                                          prefix + "_hybridize", prefix + "_capture"), source)
            builder.x = flowthrough
        kit_mix = builder.cat(key + '_mix', 'Catalytic contribution of the SEQuoia Amplification Mix')
        primer_stock = graph.input(key + '_primer_stock', 'SEQuoia Primers stock', K.MOLECULAR)
        primer_pair = tuple(graph.product(key + suffix, label, K.OLIGO) for suffix, label in (
            ('_f', 'Forward contribution of the SEQuoia Primers stock'),
            ('_r', 'Reverse contribution of the SEQuoia Primers stock')))
        primer_inventory = key + '_primer_inventory'
        graph.react(primer_inventory, 'Identify the two co-present primer contributions',
                    S.GENERIC, ((primer_stock, R.TEMPLATE),), primer_pair,
                    changes_molecule=False, source=source)
        builder.op(key + '_pcr', 'Amplify this reaction’s retained second-depletion supernatant',
                   S.PCR, (kit_mix, *((primer, R.STRUCTURAL) for primer in primer_pair)), source=source,
                   geometry=PCRGeometry.unavailable(builder.x.state,
                       reason='The SEQuoia manual gives the primer stock but leaves the study contacts open.'),
                   state=builder.x.state)
        builder.clean(key + '_cleanup', 'Recover this amplified depleted aliquot after SPRISelect cleanup')
        graph.declare_reviewed_scope(
            (kit_mix[0].id, primer_stock.id, primer_inventory, key + '_pcr',
             key + '_cleanup_condition', key + '_cleanup'), source)
        outputs.append(builder.x)
    cohort = graph.product(branch + '_depleted_stock', 'Recovered depleted library contributions; combination point open',
                           K.MOLECULAR, state=outputs[0].state)
    collection = branch + '_depletion_outputs'
    graph.react(collection, 'Track both recovered depletion reactions for this library fraction',
                S.GENERIC, tuple((stock, R.TEMPLATE) for stock in outputs), (cohort,),
                changes_molecule=False, source=source)
    graph.declare_reviewed_scope((collection,), source)
    builder.x = cohort


def protocol_graph():
    b=B('scComplete-seq selectedPBMC totalRNA/ADT/HTO preparation',AUTHORITY,'Actual preparedPBMCconditionpool aftersourceFcblock/0.5ugpermillionhashtag/0.125ugpermillionADTcoc ktail and0.02%FBSwashes; wholeconjugatesunassembled',K.BIOLOGICAL);g=b.g
    b.aliquot('cells_input','Actualsource21.5ulcellpoolselectedfor75ulGEMmix','Actual21.5ulpreparedPBMCmixture','UntransferredpreparedPBMCpool, fateunassigned')
    tso=g.input('lna_tso','Source3ul100uMLNA-TSO',K.OLIGO,state=tso_scene(),chemical_state={'source_ordering':LNA_ORDER,'five_prime':'biotin','literal_U_retained':True,'body_sugar_partition':'unassigned from literal U spelling alone','terminal_LNA':True})
    b.op('gem','Source75ulv3.1mixtureencapsulationonChipG',inputs=((tso,R.STRUCTURAL),b.stock('rt_reagent','Actual18.8ulRTReagentB molecularstock, internalNT/wholecaptureformulationunassembled'),b.cat('rt_enzyme','Source8.7ulRTEnzymeC'),b.cat('pap','Source3ul50UulPAP'),b.stock('atp', 'ATP supplied as the PAP substrate', role=R.NUCLEOTIDES),b.stock('capture_beads','Actualhistoricalv3.1gelbead/capturearmstock, wholeoligosunassembled',chemical_state={'cell_barcode':feature('sccomplete.cell','cell_barcode','unknown'),'umi':feature('sccomplete.umi','umi','unknown'),'lengths':'unassembled'}),b.cond('reducing','Source2ulReducingAgentB')))
    b.op('pap37','Source37C25min permitsRNApolyadenylation, allGEMstocksretained',S.TAILING,inputs=((g.materials['pap'],R.CATALYST),
         (g.materials['atp'],R.NUCLEOTIDES),b.cond('pap_program','Source37C25min')),product='SourceRNA/capture/protein-tagmixture withPAPtailingclasses; occupiedends/lengths/recoveryunassembled')
    b.op('rt53','Copy RNA and the template-switch oligo in the modified GEM',
         S.REVERSE_TRANSCRIPTION,
         inputs=((g.materials['rt_enzyme'],R.CATALYST),(g.materials['capture_beads'],R.STRUCTURAL),
                 b.cond('rt_program','53 °C for 45 minutes, then 85 °C for 5 minutes')),
         product='RNA-derived cDNA with parallel ADT and HTO reporter templates',
         state=copied_tso_precursor())
    b.clean('recover','SourceRecoveryAgentdemulsification/Dynabeads/silanecleanup followinghistoricalv3.1; eluteDNAstock')
    b.aliquot('udg_input','Source30uleluteselected','Actual30ulelutedDNA','Otherrecoveredelutedstock, amount/fateunassembled')
    udg_view = copied_tso_precursor()
    udg_view.strand('free TSO and products', [
        Segment('Residual TSO and possible abasic or heat-processed material',
                '[free TSO and processing products]', placeholder=True),
    ], label='Separate from the copied TSO on cDNA')
    udg_source = 'Published scComplete-seq Methods line 76 and NEB M0280S Product Information'
    b.op('udg','Remove susceptible deoxyuridine bases from residual free TSO',
         S.DIGESTION,(b.cat('udg_enzyme','Source3.5ulUDG-DNAglycosylaseNEBM0280S'),
                      b.cond('udg_buffer','Source3.5ulUDGbuffer'),
                      b.cond('udg_incubation','37 °C for 30 minutes')),
         product='UDG-treated preparation containing copied cDNA, tag templates and possible abasic TSO',
         state=udg_view, source=udg_source)
    b.op('udg_heat', 'Apply the reported 85 °C heat step after UDG treatment',
         S.THERMAL_TREATMENT, (b.cond('udg_heat_program', '85 °C for 5 minutes'),),
         product='Material after heating; TSO remnant structures and residual UDG activity unassigned',
         state=udg_view, source=udg_source)
    g.declare_reviewed_scope(('udg_incubation', 'udg_heat_program', 'udg_heat'), udg_source)
    # Same source100ulpreparedpreampmix contributes three actual whole oligos and molecularNT/enzyme components.
    stock=g.input('preamp_stock','Actualsourcepreampreagentstock:50ul2xAmpMix, final1.5uMforward/reverse/.005uMHTOadd,100ultotalwith37ulDNA',K.MOLECULAR)
    f=g.product('preamp_f','Samepreampforward',K.OLIGO,state=oligo(PRE_F));r=g.product('preamp_r','Reverse primer from the prepared preamp stock',K.OLIGO,
                state=Construct([Segment('Source preamp reverse primer', PRE_R)]));h=g.product('preamp_h','SamepreampHTOadditive',K.OLIGO,state=oligo(HTO_ADD),chemical_state={'source_ordering':SOURCE_ORDERINGS['HTOadd'],'PS_last_two_bonds':True});e=g.product('preamp_enzyme','SameAmpMixenzyme',K.CATALYST);nt=g.product('preamp_nt','SameAmpMixnucleotidecomponent',K.MOLECULAR);buf=g.product('preamp_buffer','Samepreparedpreampconditions',K.CONDITION)
    g.react('preamp_components','Copresentcomponentsofonepreparedpreampstock, notphysicalfractions',S.GENERIC,((stock,R.TEMPLATE),),(f,r,h,e,nt,buf),changes_molecule=False)
    preamp_source = "Published scComplete-seq Methods, PMC12276002 JATS line 76 and Supplementary Table S2"
    selected_contact = StrandPCRGeometry(
        b.x.state,
        (PCRStrandContact("copied TSO", r.id, r.state,
                          len(PRE_R) - 1),),
        "The reverse primer contacts the selected RNA-derived copied TSO on its 19-base "
        "3′ footprint. The original free TSO and ADT/HTO companion species remain distinct. "
        "The forward and protein-tag contacts are open.",
    )
    program = g.input(
        'preamp_program', '98 °C for 3 min, then 12 cycles of 98 °C for 15 s, '
        '63 °C for 20 s and 72 °C for 1 min, then 72 °C for 1 min',
        K.CONDITION, source=preamp_source,
    )
    preamp_copies = Scene()
    preamp_copies.strand('small preamp copy', [
        *bead_arm(),
        Segment('RNA-derived copied interval', 'X' * 12, placeholder=True),
        Segment('Complement of the preamp reverse primer', revcomp(PRE_R), inferred=True),
    ], label='INFERRED — RNA-derived class if the incorporated preamp primer was copied')
    preamp_copies.strand('other products', [role('parallel ADT, HTO and incomplete copies')])
    b.op('preamp','INFERRED — checked reverse-primer contact in the source 12-cycle preamplification',
         S.PCR, ((f,R.STRUCTURAL),(r,R.STRUCTURAL),(h,R.STRUCTURAL),(e,R.CATALYST),
                 (nt,R.NUCLEOTIDES),(buf,R.CONDITION),(program,R.CONDITION)),
         product='Amplified RNA cDNA, ADT and HTO libraries carried together before the four-way allocation',
         geometry=selected_contact, state=preamp_copies, source=preamp_source)
    g.declare_reviewed_scope(
        ('recover', 'recover_condition', 'udg_input', 'udg_enzyme', 'udg_buffer', 'udg',
         'preamp_stock', 'preamp_components', program.id, 'preamp'), preamp_source,
    )
    sm=g.product('small_aliquot','Actual25ulsmallcDNAbranch',K.MOLECULAR,state=preamp_copies);lg=g.product('large_aliquot','Actual25ullargeRNA/ADT/HTObranch',K.MOLECULAR);st1=g.product('stored1','Actual25ulstoredaliquot1',K.MOLECULAR);st2=g.product('stored2','Actual25ulstoredaliquot2',K.MOLECULAR)
    g.react('four_aliquots','Source100ulamplifiedpreparation dividedintofourequal25ulaliquots',S.SPLIT,((b.x,R.TEMPLATE),),(sm,lg,st1,st2));g.mark_terminal(Terminal(st1.id,Disposition.STORED,'Source −20 °C long-term storage'));g.mark_terminal(Terminal(st2.id,Disposition.STORED,'Source −20 °C long-term storage'))
    b.x=lg
    large=g.product('large_fraction','Source.6xpelletlargecDNA',K.MOLECULAR);sn=g.product('protein_supernatant','Actual.6xsupernatantcontinuesto2xselection',K.MOLECULAR)
    g.react('large_select','Source.6xSPRIphysicalpelletandsupernatant',S.SPLIT,((b.x,R.TEMPLATE),b.cond('large_beads','Source.6xSPRI')),(large,sn));b.x=sn
    b.clean('protein_select','Actual.6xsupernatant→2xSPRIprotein/HTOfraction; elutionvolumeunassembled')
    hto=g.product('hto_input','Actual5ulHTOtemplate',K.MOLECULAR);adt=g.product('adt_input','Actual5ulADTtemplate',K.MOLECULAR);rest=g.product('protein_remainder','Untransferredprotein/HTOfraction, amount/fateunassigned',K.MOLECULAR)
    g.react('protein_allocations','Source5ulHTO plusadditional5ulADT andactualstockremainder',S.SPLIT,((b.x,R.TEMPLATE),),(hto,adt,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferredprotein/HTOstock'))
    finished=[]
    for name,start,tail,cycles,program in [('small',sm,SHORT_R_TAIL,11,'65C30s72C1.5min final72C3min'),('adt',adt,SHORT_R_TAIL,15,'60C30s72C20s final72C5min'),('hto',hto,HTO_ADD,15,'64C30s72C20s final72C5min')]:
        b.x=start
        if name=='small':b.clean('small_select','Source1xSPRIretainedsmallcDNA, notlargefraction fragmentation')
        chem={'f':{'source_ordering':SOURCE_ORDERINGS['libF'],'PS_last_two_bonds':True},'r':{'source_ordering':SOURCE_ORDERINGS['HTOr'if name=='hto'else'shortR']}}
        if name=='hto':chem['r']['PS_last_two_bonds']=True
        reverse = indexed_scene(tail)
        if name == 'small':
            reverse = Construct(reverse.strands['reverse'].segs, name='Table S2 small-fraction reverse')
        b.pcr(name+'_pcr',f'Source1xKAPAHiFi/1uMeachwholeprimer;95C3min/{cycles}cycles98C20s/'+program,
              oligo(LIB_F), reverse, primer_chemicals=chem, reverse_contact=name=='small',
              state=small_library_product(b.x.state) if name=='small' else None)
        finished.append((name,b.x))
    b.x=large
    fragmentation = g.input(
        'large_fragmentation_reagent', 'Chromium v3.1 fragmentation, end-repair and dA-tailing reaction',
        K.CATALYST)
    insert_seg = Segment('Large cDNA interior', 'N' * 12, 'insert', placeholder=True,
                         note='Schematic span. Native sequence and length are unassigned.')
    large_top = [*bead_arm(), insert_seg]
    fragment_a = Segment('Fragmentation 3′ dA', 'A', 'insert', inferred=True)
    fragment_scene = Scene()
    fragment_scene.strand('top', [*large_top, fragment_a], label='INFERRED — barcode-proximal large cDNA fragment, end-repaired and dA-tailed')
    fragment_scene.anneal('bottom', complement_segments(large_top), to='top',
                          pair=(bead_arm()[0].name + "'", bead_arm()[0].name))
    fragment_scene.overhang('top', fragment_a.name, polarity='3-prime', owner='substrate', text='3′ dA')
    fragment_scene.note('top', 'The gel-bead end is the preamplification product end; the drawn right end is the fragmented end.')
    fragmented = g.product(
        'large_fragmented_cdna', 'Selected end-repaired, dA-tailed large cDNA',
        K.MOLECULAR, state=fragment_scene)
    g.react('large_fragmentation', 'Fragment, end-repair and dA-tail the large cDNA fraction', S.FRAGMENTATION,
            ((large, R.TEMPLATE), (fragmentation, R.CATALYST)), (fragmented,))
    b.x = fragmented
    large_stock=g.input('large_construct_stock','Actualhistoricalv3.1largeconstructionpreparedstocks; molecularprecursors/formulationsunassembled, knownsourcePCRoligosretained',K.MOLECULAR)
    lf=g.product('large_construct_f','SourceTableS2libraryforward fromsameconstructioninventory',K.OLIGO,state=oligo(LIB_F),chemical_state={'source_ordering':SOURCE_ORDERINGS['libF'],'PS_last_two_bonds':True})
    lr=g.product('large_construct_r','SourceTableS2fragmented-libraryindexedreverse fromsameinventory',K.OLIGO,state=indexed_scene(LONG_R_TAIL),chemical_state={'source_ordering':SOURCE_ORDERINGS['longR']})
    large_amp_polymerase = g.product('large_index_polymerase', 'Polymerase from the historical indexing mix',
                                     K.CATALYST)
    g.react('large_stock_components','CopresentknownsourcePCRoligos andotherhistoricalconstructioninventory, notextraadditions',S.GENERIC,((large_stock,R.TEMPLATE),),(lf,lr,large_amp_polymerase),changes_molecule=False)
    large_source = ('Published scComplete-seq PMC12276002 JATS line 82; named Chromium v3.1 GEX guide '
                    'CG000204 Rev D §3.2–3.5 as conditional procedural reference')
    b.clean('large_size_selection', 'INFERRED — select the fragmented cDNA fraction per cited kit')
    adaptor_stem = Segment('Adaptor Oligos stem', ADAPTOR_STEM, 'r2', inferred=True)
    adaptor_arm = Segment('Adaptor Oligos partial Read 2', ADAPTOR_ARM, 'r2', inferred=True)
    adaptor_t = Segment('Adaptor 3′ T', 'T', inferred=True)
    donor = Scene()
    donor.strand('adaptor top', [adaptor_stem, adaptor_arm], label='INFERRED — PN-2000094 Adaptor Oligos')
    donor.anneal('adaptor bottom', [Segment('Adaptor stem complement', revcomp(ADAPTOR_STEM), 'r2', inferred=True), adaptor_t],
                 to='adaptor top', pair=('Adaptor stem complement', adaptor_stem.name), unpaired=(adaptor_t.name,))
    donor.ligation_end('adaptor bottom', adaptor_t.name, kind='cohesive', polarity='3-prime', owner='adapter',
                       text='3′ T')
    ligation_stock = g.input('large_ligation_adapter', 'Guide Adaptor Oligos PN 2000094',
                             K.ADAPTER, state=donor, source=large_source, inferred=True)
    ligation_enzyme = g.input('large_ligase', 'Guide DNA Ligase PN 220110/220131',
                              K.CATALYST, source=large_source, inferred=True)
    ligation_buffer = g.input('large_ligation_buffer', 'Guide Ligation Buffer PN 2000092',
                              K.CONDITION, source=large_source, inferred=True)
    ligated_top = [*large_top, fragment_a, adaptor_stem, adaptor_arm]
    ligated = Scene()
    ligated.strand('top', ligated_top, label='INFERRED — large cDNA with the Adaptor Oligos ligated')
    ligated.anneal('bottom', [Segment('Adaptor stem complement', revcomp(ADAPTOR_STEM), 'r2', inferred=True), adaptor_t,
                              *complement_segments(large_top)], to='top',
                   pair=(bead_arm()[0].name + "'", bead_arm()[0].name), label='INFERRED — ligated large cDNA')
    ligated.junction('top', fragment_a.name, adaptor_stem.name, 'ligation')
    adaptor_geometry = AdapterLigationGeometry.known(
        'cohesive', fragment_scene, donor,
        statement='The 3′ dA of the fragmented end pairs with the 3′ T of the adaptor bottom strand (CG000204 Rev D, Step 3.3).')
    b.op('large_ligation', 'INFERRED — ligate the Adaptor Oligos to the fragmented end',
         S.LIGATION, ((ligation_stock,R.STRUCTURAL),(ligation_enzyme,R.CATALYST),
                      (ligation_buffer,R.CONDITION)),
         product='Large cDNA with the partial Read 2 adaptor on the fragmented end', state=ligated,
         geometry=adaptor_geometry, source=large_source)
    b.clean('large_ligation_cleanup', 'INFERRED — recover the ligated large cDNA before index PCR')
    index_seg = Segment('Sample index (i7)', 'N' * 8, 'cbc', placeholder=True, feature=feature('sccomplete.i7', 'sample_index', 'unknown'))
    large_lib = Construct((Segment('P5 and Read 1 forward-primer arm', LIB_F[:-13], 'p5', inferred=True),
                           *ligated_top, index_seg, Segment('P7', revcomp(P7), 'p7')), name='INFERRED large-cDNA library')
    template = Construct(tuple(ligated_top), name='ligated large cDNA')
    indexed_large = Scene.duplex(list(large_lib.segments), label='INFERRED — large-cDNA library after the sample index PCR')
    b.op('large_construct','INFERRED — sample index PCR with the Table S2 primers',
         S.PCR, ((lf,R.STRUCTURAL),(lr,R.STRUCTURAL),(large_amp_polymerase,R.CATALYST)),
         product='Large-fraction indexed library', state=indexed_large,
         geometry=PCRGeometry.exact(
             template, PCRPrimer('Library forward primer', LIB_F, 13),
             PCRPrimer('Indexed reverse primer', P7 + 'N' * 8 + LONG_R_TAIL, len(LONG_R_TAIL)),
             statement='The forward primer anneals to the gel-bead partial Read 1 and the indexed reverse primer to the '
                       'ligated adaptor, as in the CG000204 Rev D sample index PCR.'),
         source=large_source)
    g.declare_reviewed_scope((ligation_stock.id, ligation_enzyme.id, ligation_buffer.id, 'large_size_selection',
                              'large_size_selection_condition', 'large_ligation',
                              'large_ligation_cleanup_condition', 'large_ligation_cleanup',
                              large_amp_polymerase.id, 'large_construct', large_stock.id,
                              'large_stock_components'), large_source)
    finished.append(('large',b.x));selected=[]
    for name,prepared in finished:
        b.x=prepared
        if name in ('small','large'):
            deplete_ribosomal_cdna(b, name)
        qc_source = 'Published scComplete-seq library preparation, PMC12276002 JATS line 83'
        aliquot = g.product(name + '_qc_selected', 'Separate library aliquot for Bioanalyzer',
                            K.QC, state=b.x.state)
        remainder = g.product(name + '_qc_remainder', 'Library stock retained for pooling',
                              K.MOLECULAR, state=b.x.state)
        g.react(name + '_qc', 'Allocate a separate library aliquot for QC', S.SPLIT,
                ((b.x, R.TEMPLATE),), (aliquot, remainder), source=qc_source)
        instrument = g.input(name + '_bioanalyzer', 'Agilent 2100 Bioanalyzer', K.CONDITION,
                             source=qc_source)
        measured = g.product(name + '_qc_measured', 'Analyzed library aliquot', K.QC,
                             state=aliquot.state)
        report = g.product(name + '_qc_report', 'Library size and concentration assessment', K.QC)
        g.react(name + '_measure', 'Verify library size and concentration', S.GENERIC,
                ((aliquot, R.TEMPLATE), (instrument, R.CONDITION)), (measured, report),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Assayed material remains separate.'))
        g.mark_terminal(Terminal(report.id, Disposition.QC, 'Library assessment.'))
        g.declare_reviewed_scope((instrument.id, name + '_measure'), qc_source)
        b.x = remainder
        selected.append(b.aliquot(name+'_pool_input','Sourceactualindexedlibrarypoolallocation, volumeunassigned','Selected'+name+'librarypoolaliquot','Untransferred'+name+'librarystock'))
    pool=g.product('library_pool','ActualsourceindexedlargeRNA/smallRNA/ADT/HTOsequencingpool',K.MOLECULAR);g.react('pool','Sourcephysicalindexedfourlibrarypool, exactamounts/indexchoicesunassigned',S.POOL,tuple((x,R.TEMPLATE)for x in selected),(pool,));b.x=pool
    library = g.product('library', 'scComplete-seq selected PBMC four-library pool', K.LIBRARY)
    run_source = 'Published scComplete-seq Data processing, PMC12276002 JATS line 89'
    sequencer = g.input('novaseq_6000', 'Illumina NovaSeq 6000', K.CONDITION, source=run_source)
    g.react('library_load', 'Submit the indexed pool for paired-end acquisition', S.GENERIC,
            ((pool, R.TEMPLATE), (sequencer, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((sequencer.id, 'library_load', library.id), run_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=tuple(
            DepositedReadLayout(
                run, (('Additional read', 8), ('Read 1', 150), ('Read 2', 150)),
                f'https://www.ncbi.nlm.nih.gov/sra/{experiment}',
            )
            for run, experiment in (('SRR28298574', 'SRX23907415'),
                                    ('SRR28298573', 'SRX23907416'))
        ),
        limitation='The published NovaSeq 6000 run acquired both 150 bp mates. Figure S1B labels '
                   'the cell barcode and UMI in Read 1 and transcript-derived sequence in Read 2 '
                   'for the long and short RNA libraries. The selected long-RNA and HTO '
                   'deposits also have one fixed 8-base read. Its physical index assignment '
                   'and exact identifier cycles remain open.',
    ))
    g.declare_reviewed_scope(
        ('source', 'cells_input'),
        'Published scComplete-seq PMC12276002 JATS lines 68 and 72, selected PBMC preparation')
    g.declare_reviewed_scope(
        ('lna_tso', 'gem', 'rt_reagent', 'rt_enzyme', 'pap', 'atp', 'capture_beads',
         'reducing', 'pap37', 'pap_program', 'rt53', 'rt_program'),
        'Published scComplete-seq PMC12276002 JATS lines 72–74, modified GEM stocks and incubation')
    g.declare_reviewed_scope(
        ('four_aliquots', 'large_select', 'large_beads', 'protein_select',
         'protein_select_condition', 'protein_allocations', 'small_select',
         'small_select_condition'),
        'Published scComplete-seq PMC12276002 JATS line 78, allocation and SPRI selection')
    g.declare_reviewed_scope(
        ('large_fragmentation_reagent', 'large_fragmentation',
         *(name + '_pcr' + suffix for name in ('small', 'adt', 'hto')
           for suffix in ('_stock', '_f', '_r', '_components', ''))),
        'Published scComplete-seq PMC12276002 JATS line 81 and Supplementary Table S2; '
        'native PCR program and primer roles, with occupied contacts unspecified')
    g.declare_reviewed_scope(
        tuple(name + '_qc' for name in ('small', 'large', 'adt', 'hto')),
        'Published scComplete-seq PMC12276002 JATS line 83, library material allocated for QC')
    g.declare_reviewed_scope(
        ('pool', *(name + '_pool_input' for name in ('small', 'large', 'adt', 'hto'))),
        'Published scComplete-seq Data processing, PMC12276002 JATS line 89, '
        'the four indexed library contributions pooled before paired-end acquisition.')
    g.add_source_item(SourceItem(
        'large_native_kit_assignment', 'Selected Chromium v3.1 large-RNA workflow and occupied ends',
        'Published scComplete-seq Library construction and Supplementary Table S2. '
        'The specific Chromium v3.1 procedure, adapter stock and exact occupied contacts remain open.',
    ))
    g.annotate(SourceDiscrepancy(
        'large_ligation', 'Adaptor Oligos length: ends CAGTCA in the adaptor drawing, CAGTCAC in the ligation product',
        (SourceClaim('10x CG000204 Rev D, Appendix, Protocol Step 3.3, Adaptor Oligos PN-2000094 drawing',
                     "5′-GATCGGAAGAGCACACGTCTGAACTCCAGTCA-3′ over 3′-TCTAGCCTTCTCG-5′"),
         SourceClaim('10x CG000204 Rev D, Appendix, ligation product drawing, same step',
                     "…AGATCGGAAGAGC ACACGTCTGAACTCCAGTCAC-3′ (ends CAGTCAC)")),
        'The graph draws the adaptor top strand with the final C, as in the ligation-product drawing and the standard '
        'TruSeq Read 2 site that the Table S2 indexed reverse primer (…GTGACTGGAGTTCAGACGTGT) pairs with.',
        'Both drawings are from the same vendor guide and the printed adaptor may omit the C by drafting.',
        'The exact synthesized adaptor length of the kit lot and the study-used revision are not known.'))
    g.annotate(SourceDiscrepancy(
        'small_deplete_round1_hybridize', 'Ribosomal cDNA depletion input: 50 ng in two reactions against 0.1–20 ng per reaction',
        (SourceClaim('Study Methods, PMC12276002 JATS line 83', 'Two depletion reactions for 50 ng of selected input'),
         SourceClaim('Bio-Rad document 10000132295 Ver B, Table 4', '0.1–20 ng of cDNA per reaction')),
        'The graph keeps the study allocation and uses the vendor guide only for reaction order and fraction fates.',
        'The study may have followed a different guide revision or pooled the input; this is not stated.',
        'The load per reaction, guide revision and cycle count used by the authors are unknown.'))
    g.cover_source_item(SourceCoverage('large_native_kit_assignment', 'modelled', target='large_construct', reason=REVIEW))
    return g

REVIEW = ('Reviewed 2026-12-21: published Methods lines 72-89 and Supplementary Table S2 / Fig. S1B; 10x CG000204 Rev D '
          'appendix (gel-bead oligo, Adaptor Oligos PN-2000094, SI PCR primer layout), Step 3.2-3.5; Bio-Rad 10000132295 Ver B. '
          'The large branch is drawn as inferred standard vendor chemistry: bead arm, dA-tailed fragment, adaptor ligation and '
          'the Table S2 sample index PCR.')


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['rt53_product']
    retained = Workflow(MolecularState('RNA-derived cDNA after template switching',
                                       tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('preamp_product', 'Preamplify the copied switch region',
         'A checked reverse-primer contact lies on the copied template-switch region. '
         'The preparation retains parallel reporter molecules.'),
        ('small_select_kept', 'Select the small-cDNA aliquot',
         'The other allocations feed the separate large RNA and protein reporters or are stored.'),
        ('small_pcr_product', 'Amplify and index the small-cDNA library',
         'The selected preamplified class carries a checked local contact in the index PCR.'),
        ('small_depleted_stock', 'Recover the transcript library after ribosomal cDNA depletion',
         'The second capture supernatant feeds its own post-depletion amplification and cleanup.'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=output.label, note=note)
    reads = (
        read_spec('Read 1', 150, 'Cell barcode and molecular UMI in either RNA library', 'extract'),
        read_spec('Read 2', 150, 'Transcript-derived sequence in either RNA library', 'include'),
    )
    from protocol_views import assemble_page
    graph.require_publishable()
    return assemble_page(graph, [
        head(graph.name), '<main class="wrap" data-protocol-complete="true"><h1>scComplete-seq</h1>',
        '<p>scComplete-seq captures total RNA, including non-polyadenylated RNA, in the Chromium v3.1 droplet '
        'chemistry. Poly(A) polymerase adds a poly(A) tail to RNA in the droplet, the gel-bead oligo primes reverse '
        'transcription and a locked-nucleic-acid template-switch oligo marks the 5′ end of the cDNA. Antibody tags and '
        'sample hashtags are carried through as separate libraries. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a> · '
        '<a href="01_sccomplete-seq.html">Research notes</a></p>',
        info('INFERRED — the 10x gel-bead oligo (partial Read 1, 16-base barcode, 12-base UMI and poly(dT)VN) and the '
             'Adaptor Oligos are drawn from the 10x CG000204 Rev D appendix as standard vendor chemistry; this study does '
             'not print them. Barcode, UMI and insert bases are placeholders.'),
        AnnotationSlot.INTRO,
        '<h2>From template-switched cDNA to the short-RNA library</h2>',
        workflow_panel(retained),
        '<details><summary>Full short-RNA preparation, including parallel depletion</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'small_pool_input_selected')),
        '</details>',
        '<details><summary>Large-cDNA fragmentation, adaptor ligation, indexing and depletion</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "large_pool_input_selected", stop_steps={"large_select"})),
        '</details>',
        '<details><summary>Antibody tag and sample hashtag libraries</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'adt_pool_input_selected', stop_steps={'protein_select'})),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'hto_pool_input_selected', stop_steps={'protein_select'})),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">\n<h2>Sequencing readout</h2>',
        '<p>The selected PBMC workflow yields two transcript libraries and two '
        'reporter libraries. For both RNA libraries, Read 1 supplies the cell barcode '
        'and molecular identifier, and Read 2 supplies transcript sequence. '
        'The antibody-derived tag (ADT) identifies a cell '
        'surface marker. The hashtag oligo (HTO) identifies the labelled sample. '
        'Both reporter libraries enter the sequencing pool independently of the '
        'RNA libraries, and their exact mate and identifier boundaries remain open.</p>',
        panel(graph.materials['small_depleted_stock'].state.rows(), cls='long',
              caption='INFERRED — representative short-RNA library after '
                      'ribosomal cDNA depletion. The inner read boundaries '
                      'remain unresolved.'),
        read_spec_table(reads, 'Published NovaSeq 6000 paired-end 150 bp. Supplementary '
                        'Figure S1B assigns these read roles to both RNA libraries.'),
        '<p>The long-RNA and sample hashtag deposits also contain a fixed 8-base '
        'read. The archive leaves its physical index assignment open. NCBI SRA reports lengths 8, 150 and 150 for each '
        'spot: <a href="https://www.ncbi.nlm.nih.gov/sra/SRX23907415">long RNA</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRX23907416">HTO</a>.</p>',
        '</section>',
        '<details><summary>Library size checks and four-library pool</summary>',
        '<p>Bioanalyzer checks use separate aliquots. The retained library stocks feed the indexed pool.</p>',
        *(f'<h3>{label}</h3>' + workflow_panel(workflow_from_protocol_graph(
            graph, f'{name}_qc_measured', stop_steps={f'{name}_qc'}))
          for name, label in (('large', 'Large cDNA'), ('small', 'Small cDNA'),
                              ('adt', 'Antibody tags'), ('hto', 'Sample hashtags'))),
        workflow_panel(workflow_from_protocol_graph(graph, "library")),
        '</details>',
        '<details><summary>Primer contacts and source limits</summary>',
        info(f'<a href="{UDG_SOURCE}">NEB M0280S</a> describes a DNA glycosylase that '
             'removes uracil from susceptible DNA. Abasic TSO, heat-processed material '
             'and residual UDG activity remain unassigned.'),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details></main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('LiteralUretained',g.materials['lna_tso'].chemical_state['literal_U_retained'],True)
    c('OnlyoneTSOaddition',sum(any(p.material=='lna_tso'for p in step.inputs)for step in g.steps.values()),1)
    c('PreamplifiedDNAfourphysicalaliquots',len(g.steps['four_aliquots'].outputs),4)
    c('Secondstoredstocknotsequenced',g.terminals['stored2'].disposition,Disposition.STORED)
    c('Proteinselectionusesactual.6supernatant',g.steps['protein_select'].inputs[0].material,'protein_supernatant')
    c('HTOandADTeachactual5ul',len(g.steps['protein_allocations'].outputs),3)
    c('Reporter libraries skip ribosomal-cDNA capture',
      [step.id for step in g.steps.values()
       if step.kind == S.AFFINITY_CAPTURE and step.id.startswith(('adt_', 'hto_'))], [])
    for branch in ('small', 'large'):
        c(f'{branch} second hybridization consumes first capture supernatant',
          g.steps[f'{branch}_deplete_round2_hybridize'].inputs[0].material,
          f'{branch}_deplete_round1_supernatant')
        c(f'{branch} postdepletion PCR consumes second capture supernatant',
          g.steps[f'{branch}_deplete_pcr'].inputs[0].material,
          f'{branch}_deplete_round2_supernatant')
    c('Fouractualpoolcontributions',len(g.steps['pool'].inputs),4)
    c('ShortRNAdepletionafterindexPCR',g.steps['small_deplete_input'].inputs[0].material,'small_pcr_product')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'nar_gkaf699_supp_gkaf699_supplemental_files_Supplementary_scCompleteseq.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1093/nar/gkaf699')):
        text=''.join(p.read_text().split())
        for name,seq in SOURCE_ORDERINGS.items():c('Wholemodifiedsourceordering '+name,seq in text,True)
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()
if __name__=='__main__':selftest()
