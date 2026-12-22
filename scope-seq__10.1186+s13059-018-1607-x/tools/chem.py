"""Original2018 SCOPE-seq; source-ownedfactory/DNAlookup/cellularRNA partial graph."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,complement_segments,revcomp
import illumina as il
import nextera as nx
import seqprimers as sp
from protocol_graph import AnnotationSlot,DepositedReadLayout,SourceCoverage,DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned',state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy = tuple(self.g.product(key + '_' + name, txt,
                                  K.QC if disposition is Disposition.QC else K.MOLECULAR,
                                  state=self.x.state)
                   for name, txt, disposition in branches)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), yy,
                     changes_molecule=False)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Source retained physical fraction; recovery/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated wash/workup fraction',K.WASTE);self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Source separated workup; no perfect specificity/yield.');self.x=y
from dataclasses import dataclass,replace
from chemdraw import feature
from illumina import P5,P7
from nextera import ADAPTOR_S7
from pcr import PCRGeometry, PCRPrimer
CODES=('GAGTGATTGAACGCCCTC','TGGGTGCTTCGTTATTCC','CTGTGTAGAGGGCGAGAC','GTTTGAAGCACACACACC','CTCGCAGGTACAACATCA','CTGGAATGTCCCTGGTTC','CGTGATCCCGTAAATGCT','TGGCAGACATTCCCAATC','TTGTGGAGTTGAGGAGGG','CGAGAGTCAAATCAGGCA','TTTCACAGATCTCAGCGG','TACTGAAGAAGCCTTGCC')
OBO_PREFIX='TTTTTTUTTTT'
READ1='GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC'
UNIVERSAL=P5+READ1
UNIVERSAL_RAW=UNIVERSAL[:-2]+'*'+UNIVERSAL[-2]+'*'+UNIVERSAL[-1]
NEXTERAPOLYA=ADAPTOR_S7+'A'*30
SMRT='AAGCAGTGGTATCAACGCAGAGT'
LOOKUP_P7=P7+'CGTGTTCA'+'GTCTCGTGGGCTCGG'
# Bead handle inferred from the study's own Table S2 primers: the universal P5 and custom
# Read 1 end in SMRTpcr + AC, so the commercial Macosko-2011-10(V+) bead oligo carries
# SMART handle + AC immediately before the 12-base cell barcode (inferred).
BEAD_CONSTANT = READ1[-2:]
SPACER = READ1[:-len(SMRT) - len(BEAD_CONSTANT)]
if READ1 != SPACER + SMRT + BEAD_CONSTANT:
    raise AssertionError('custom Read 1 must be spacer + SMRTpcr + bead constant')
HANDLE_NOTE = ('Inferred from Table S2: the universal P5 and custom Read 1 primers end in SMRTpcr + AC, '
               'which must pair with the bead oligo before the cell barcode.')
I7 = feature('scope.rna.index1', 'sample_index', 'unknown')


def bead_handle():
    return (Segment('bead SMART handle', SMRT, 'tso', inferred=True, note=HANDLE_NOTE),
            Segment('bead constant AC', BEAD_CONSTANT, inferred=True, note=HANDLE_NOTE))
@dataclass(frozen=True)
class OpticalOligo:
    code:str
    prefix:str=OBO_PREFIX
    spacer:str='/iSp18/'
    terminal:str='C'
    @property
    def ordering(self):return '/5Phos/'+self.prefix+self.spacer+self.code+'/3ddC/'
    @property
    def nucleotide_count(self):return len(self.prefix)+len(self.code)+len(self.terminal)
    @property
    def parts(self):return (('DNA',self.prefix),('non_nucleotide',self.spacer),('DNA',self.code),('modified_DNA',self.terminal,'3ddC'))
    def __post_init__(self):
        if len(self.code)!=18 or set(self.code)-set('ACGT'):raise ValueError('Actualsource18nt opticalcode required')
        if self.spacer!='/iSp18/'or self.terminal!='C':raise ValueError('Thislocaldescriptoronlycoversliteraloriginalsourcechemistry')
def oligo_scene(seq,mod5='',mod3=''):
    s=Scene();s.strand('ordering',[Segment('whole_ordering',seq)],mod5=mod5,mod3=mod3);return s
def lookup_p7_scene():
    s=Scene();s.strand('primer',[Segment('p7',P7),Segment('index','CGTGTTCA',feature=feature('scope.lookup.index1','sample_index','fixed')),Segment('annealing','GTCTCGTGGGCTCGG')]);return s
def optical_pair(n):
    s=Scene();seg='code'+str(n+1);s.strand('code',[Segment(seg,CODES[n],feature=feature('scope.optical.'+str(n+1),'feature_barcode','fixed',group='scope.optical',note='Onecomponentofbead opticalcombination, notRNAUMI'))],label='PartiallocalOBOcodeview; upstreamSp18/DNAprefixanddownstreamddC retainedinchemical_state')
    s.anneal('probe',[Segment('probe',revcomp(CODES[n]))],to='code',pair=('probe',seg),mod5='Cy5');return s
def bead_identifiers():
    return (
        Segment("12-base cell barcode", "N" * 12, placeholder=True,
                feature=feature("scope.cell", "cell_barcode", "unknown",
                                note="Sequencing barcode of the bead in the lookup and RNA libraries")),
        Segment("UMI", "[UMI]", placeholder=True,
                feature=feature("scope.umi", "umi", "random",
                                note="Figure 1b shows this region. Its width remains unresolved.")),
    )


def lookup_extension_view(*, extended=True):
    # Show the oligo(dT) window in a full poly(A)-contact register.
    # This is a representative contact; the native register is unassigned.
    arm, poly_a = NEXTERAPOLYA[:-30], NEXTERAPOLYA[-30:]
    barcode, umi = bead_identifiers()
    capture = (*bead_handle(), barcode, replace(umi, top="XXX...XXX"))

    poly_t = Segment("representative paired dT window", revcomp(poly_a), inferred=True)
    copied = (tuple(replace(part, inferred=True) for part in complement_segments(capture))
              if extended else ())
    scene = Scene()
    scene.strand("bead-free DNA", (*capture, poly_t),
                 label="INFERRED — released capture strand, Fig. 1b")
    scene.anneal("lookup extension",
                 (Segment("NexterapolyA 5′ tail", arm), Segment("NexterapolyA dA tract", poly_a), *copied),
                 to="bead-free DNA", pair=("NexterapolyA dA tract", poly_t.name),
                 label=("INFERRED — Klenow copy retaining the cell barcode and UMI" if extended
                        else "INFERRED — NexterapolyA annealed before Klenow extension"))
    return scene


def lookup_p7_contact(lookup_template, primer_state):
    """Reference contact conditional on copying through the NexterapolyA handle."""
    primer = primer_state.strands["primer"].segs
    footprint = primer[-1]
    copied_handle = lookup_template.strands["lookup extension"].segs[0]
    if not copied_handle.top.startswith(footprint.top):
        raise ValueError("lookup P7 3′ arm must match the installed NexterapolyA prefix")
    site = Segment("Complementary copied Nextera handle", revcomp(copied_handle.top[:len(footprint.top)]),
                   inferred=True)
    view = Scene()
    view.strand("reference copy", (site,), label="Site on a conditional complementary strand",
                mod5="…")
    view.anneal("P7", primer, to="reference copy", pair=(footprint.name, site.name),
                unpaired=tuple(seg.name for seg in primer[:-1]), label="Table S2 P7 primer 1")
    return view


def regional_p5_contact():
    """Reference contact for bead-side recovery after regional tagmentation."""
    # The published Macosko Table S6 bead orderings share this interval.
    common = SMRT + 'AC'
    if not UNIVERSAL.endswith(common):
        raise ValueError('SCOPE-Seq universal P5 must end in the common Drop-seq bead tract')
    footprint = Segment('P5 3′ contact', common, inferred=True)
    prefix = Segment('P5 non-contacting 5′ region', UNIVERSAL[:-len(common)], inferred=True)
    site = Segment('copied bead tract', revcomp(common), inferred=True)
    view = Scene()
    view.strand('reference cDNA copy', [site])
    view.anneal('universal P5', [prefix, footprint], to='reference cDNA copy',
                pair=(footprint.name, site.name), mod3='last two bonds PS')
    return view


def bead_capture_segments():
    return (
        *bead_handle(),
        *bead_identifiers(),
        Segment('capture oligo(dT)', 'TTTTTT', inferred=True,
                note='Representative contact window. The full oligo(dT) extent is unassigned.'),
    )


def bead_capture_view():
    scene = Scene()
    bead_strand = bead_capture_segments()
    scene.strand('bead', bead_strand, label='Bead-linked capture primer')
    scene.anneal('captured RNA', (
        Segment('RNA transcript', '[RNA]', placeholder=True),
        Segment('RNA poly(A) window', revcomp(bead_strand[-1].top), inferred=True),
    ), to='bead', pair=('RNA poly(A) window', bead_strand[-1].name),
        unpaired=('RNA transcript',), label='Selected polyadenylated cellular RNA')
    return scene


def bead_cdna():
    scene = Scene()
    scene.strand('cdna', (
        *bead_capture_segments(),
        Segment('copied transcript', '[cDNA]', placeholder=True),
        Segment('template-switch junction (TSO body unprinted)', '[TSO 3′ part]', placeholder=True),
        Segment('copied TSO SMART handle', revcomp(SMRT), 'tso', inferred=True,
                note='The single SMRTpcr primer amplifies the cDNA, so the TSO must carry this handle (inferred).'),
    ), label='Representative bead-bound first strand')
    scene.note('cdna', 'The TSO sequence beyond its SMART handle is not printed.')
    return scene


def regional_read1_contact(library_state):
    segments = library_state.strands['selected cellular library class'].segs
    p5_end, barcode, umi = segments[:3]
    if not p5_end.top.endswith(READ1):
        raise ValueError('Custom Read 1 must match the selected P5-derived tract')
    footprint = Segment('Complementary Read 1 site', revcomp(READ1), inferred=True)
    scene = Scene()
    scene.strand('conditional read template', (*complement_segments((barcode, umi)), footprint),
                 label='INFERRED — complementary strand of the selected cellular library')
    scene.anneal('custom Read 1', (Segment('printed Read 1 primer', READ1),),
                 to='conditional read template', pair=('printed Read 1 primer', footprint.name))
    return scene


def protocol_graph():
    b=B('Original SCOPE-seq2018 beadfactory/lookup/RNA','PublishedPMC6305572main39–61; publishedAdditionalFile1Methods3–8/97/99; publishedAdditionalFile4TableS2. Threecombinedoriginals, noSCOPE2/vendor/predecessorconstructorinheritance.','Sourceapproximately700,000commercialChemGenesMacosko-2011-10(V+)beads; actualcaptureoligowholebody/UMIlengthunassembled');g=b.g
    # Microplate is a batch of separate compartments, never a one-pot reaction or prematurely pooled DNA.
    lookup=[]
    for rd in [1,2]:
        beads=g.product('factory'+str(rd)+'_beads','Retainedbeadfractions in64separatewellcompartments; underlyingcapturesequencesunassembled',K.MOLECULAR)
        free=g.product('factory'+str(rd)+'_supernatants','64distinctbead-freeDNAsupernatantstocks; NOTphysicallypooled',K.MOLECULAR)
        b.op('sonicate_lookup' + str(rd), 'Vortex and sonicate the bead suspensions in their wells',
             S.GENERIC,
             (b.cond('factory_conditions' + str(rd), 'Vortex for 1 min and bath-sonicate for 5 min'),),
             product='Suspensions in separate wells containing beads and detached material')
        b.op('incubate_lookup' + str(rd), 'Incubate the separate wells at 4 °C',
             S.THERMAL_TREATMENT, (b.cond('lookup_cold' + str(rd), '4 °C for 12 h'),))
        transfer = b.cond('lookup_transfer' + str(rd), 'Transfer each supernatant to its own '
                          'well on a separate plate and store at −20 °C')
        g.react('release' + str(rd), 'Collect detached DNA separately from the retained beads',
                S.CLEANUP, ((b.x, R.TEMPLATE), transfer), (beads, free))
        lookup.append(free)
        b.x = beads
        b.clean('lookup_bead_wash' + str(rd), 'Wash the retained beads in each well with water')
        obos=g.input('obo_round'+str(rd),'Sourceper-wellselectedcombination4uMeachfromsixOBOs; actualwellcombinationunassigned, NOTall-sixonepotaddition',K.ADAPTER,chemical_state={'source_inventory':tuple(OpticalOligo(c)for c in CODES[(rd-1)*6:rd*6]),'well_assignments':'unassembled','stock_semantics':'64separatewell-specificaliquots'})
        b.op('ligate_optical'+str(rd),'Source64separatereactionsRnl1/.7Uul/ATP1mM/PEG25percent/Tween.1percent24hRT',S.MAGIC,((obos,R.STRUCTURAL),b.stock('rnl'+str(rd),'SourceT4RNAligase1per-wellpreparation'),b.cond('ligbuffer'+str(rd),'Source1xRnlbuffer/1mMATP/25percentPEG/.1percentTween')),product='64separatewellbead-boundligated/unligatedOBO/capture-siteclasses; source3ddC blocksfurtherextension, exactoccupancyunassigned')
        b.op('stop_factory'+str(rd),'Source5ul10percentSDS+1ul500mMEDTA5min',S.QUENCHING,(b.cond('stop'+str(rd),'SourceSDS/EDTA'),))
        selected_well, remaining_wells = b.split(
            f'bead_pool_inputs{rd}', 'Track distinct well contents before pooling',
            [('one', 'Bead fraction from one of 64 wells', None),
             ('remaining', 'Bead fractions from the other 63 wells', None)],
        )
        pooled_beads = g.product(
            f'pool_factory{rd}_product', 'Pool of the 64 retained bead fractions', K.MOLECULAR,
        )
        g.react(f'pool_factory{rd}', 'Pool the optical-tagging bead fractions', S.POOL,
                ((selected_well, R.TEMPLATE), (remaining_wells, R.TEMPLATE)), (pooled_beads,))
        b.x = pooled_beads
        b.clean('factory_wash'+str(rd),'SourceTE/TWpoolwash; opticalsiteoccupancy/stocklossunassigned')
    final_beads=b.x
    # One explicit lookup well; other127remainseparate until theirPCRaliquotpool.
    b.x=lookup[0];first,other63=b.split('lookup_well','Sourceoneof64first-roundsupernatantwells selected; identitiesunassigned',[('one','Selectedfirst-roundwell DNAstock; illustrativeP7primer1choice',None),('other63','Other63first-roundsupernatantstocks; separatecompartments',None)])
    b.x=first;b.split('lookup5','Source5ulsupernatantselected',[('selected','Source5ulDNA',None),('rest','Untransferredsupernatantstock',Disposition.UNRESOLVED)])
    np=g.input('nexterapolya','Source10ul1uMNexterapolyA',K.OLIGO,state=oligo_scene(NEXTERAPOLYA))
    b.op('lookup_anneal','Source2ul10xNEBuffer2/95C2min/coolRT',S.HYBRIDIZATION,((np,R.STRUCTURAL),b.cond('lookup_buffer','SourceNEBuffer2/thermalprogramme')),
         state=lookup_extension_view(extended=False))
    template=g.product('lookup_template','Same-tubebead-freeDNAtemplatecomponent',K.MOLECULAR,state=b.x.state);ret=g.product('lookup_retained_primer','PreviouslyaddedNexterapolyAprimercomponent',K.OLIGO,state=oligo_scene(NEXTERAPOLYA));g.react('lookup_components','Same-tubecomponents,nophysicalsplitornewprimeraddition',S.GENERIC,((b.x,R.TEMPLATE),),(template,ret),changes_molecule=False);b.x=template
    b.op('lookup_extend','Source2ul10mMdNTP+1ulKlenow;RT15min37C1h75C20min',S.EXTENSION,((ret,R.STRUCTURAL),b.stock('lookup_klenow','SourceKlenowFragmentM0212S'),b.stock('lookup_nt','Source2ul10mMdNTPmix; conventionunassigned',K.MOLECULAR,R.STRUCTURAL)),state=lookup_extension_view())
    b.split('lookup4','Source4ulextensionreactionselectedforPCR',[('selected','Source4ulPCRtemplate',None),('rest','Untransferredextensionreactionstock',Disposition.UNRESOLVED)])
    p7=g.input('lookup_p7','SourceTableS2P7primer1; selectedexemplar/actualwellpositionunassigned',K.OLIGO,state=lookup_p7_scene());p5=g.input('lookup_p5','SourceuniversalP5 '+UNIVERSAL_RAW,K.OLIGO,state=oligo_scene(UNIVERSAL,mod3='PSatfinal2internucleotidebonds'))
    stock=g.input('lookup_pcr_stock','Source8ulKAPAreadyPCRmix; componentamountsunassembled',K.MOLECULAR);cat=g.product('lookup_pcr_cat','KAPAcatalystcomponent',K.CATALYST);nt=g.product('lookup_pcr_nt','NucleotidesofsamePCRmix',K.MOLECULAR);g.react('lookup_pcr_components','OnepreparedsourcePCRmix, notnewNTaddition',S.GENERIC,((stock,R.TEMPLATE),),(cat,nt),changes_molecule=False)
    lookup_source = ('Published Additional File 1, bead-free DNA library construction, '
                     'and Additional File 4, Table S2')
    lookup_program = g.input(
        'lookup_pcr_program', '95 °C for 3 min, then 14 cycles of 95 °C for 10 s, '
        '55 °C for 30 s and 72 °C for 30 s, then 72 °C for 5 min',
        K.CONDITION, source=lookup_source,
    )
    lookup_input = b.x
    lookup_copy = lookup_input.state.strands['lookup extension'].segs
    p7_order = p7.state.strands['primer'].segs
    if not lookup_copy[0].top.startswith(p7_order[-1].top):
        raise ValueError('Lookup P7 must extend through the complementary copied NexterapolyA tract')
    lookup_product = Scene.duplex([
        Segment('P7 flow-cell end', p7_order[0].top, inferred=True),
        Segment('Lookup well sample index', 'N' * 8, placeholder=True,
                feature=feature('scope.lookup.index1', 'sample_index', 'unknown')),
        *lookup_copy,
        Segment("Read 1 spacer'", revcomp(SPACER), 'r1', inferred=True),
        Segment("P5'", il.P5_RC, 'p5', inferred=True),
    ], label='INFERRED — indexed lookup DNA class')
    lookup_product.note('top', 'The P7-side index travels with the copied bead identifiers; the '
                        'universal P5 adds P5 at the bead end.')
    b.op('lookup_pcr','Source2ul2uMeachP7/P5+8ulKAPA;14cycles95/55/72',S.PCR,((p7,R.STRUCTURAL),(p5,R.STRUCTURAL),(cat,R.CATALYST),(nt,R.STRUCTURAL),(lookup_program,R.CONDITION)),state=lookup_product,geometry=PCRGeometry.unavailable(b.x.state,reason='The selected Klenow extension aliquot is the input. The printed P7 3′ arm matches the NexterapolyA prefix and requires its complement. Occupied P5 registers and full products remain open.'))
    g.annotate(DetailView('lookup_extend', 'INFERRED — selected bead-free lookup copy',
        'The Klenow daughter shares the bead-derived identifiers in this selected class.',
        state=g.materials[g.steps['lookup_extend'].outputs[0]].state))
    g.annotate(DetailView('lookup_pcr', 'INFERRED — P7 contact on a copied NexterapolyA tract',
        'The Klenow output carries the same-sense NexterapolyA tract. P7 therefore '
        'requires a reciprocal copy made during PCR. Primer 1 is a stock example; '
        'the founding P5 register and assigned well remain open.',
        state=lookup_p7_contact(lookup_input.state, p7.state)))
    b.split('lookup_pcr5','Source5ulperPCRforpool',[('selected','Source5ulPCRproductforpool',None),('rest','UntransferredselectedwellPCRstock',Disposition.UNRESOLVED)])
    g.declare_reviewed_scope(
        ('lookup_well', 'lookup5', 'nexterapolya', 'lookup_buffer', 'lookup_anneal',
         'lookup_components', 'lookup_klenow', 'lookup_nt', 'lookup_extend', 'lookup4',
         p7.id, p5.id, stock.id, 'lookup_pcr_components', lookup_program.id,
         'lookup_pcr', 'lookup_pcr5'), lookup_source,
    )
    selected_lookup=b.x
    otherpool=g.product('other_lookup127_aliquots','127separatelyindexedlookupPCR5ulaliquots; atthisoutputstillseparate',K.MOLECULAR);otherrest=g.product('other_lookup127_remainders','UntransferredDNA/extension/PCRstocksforother127separatewells',K.MOLECULAR)
    g.react('other_lookup127','Actualother127wells:5ulDNA/10ul1uMpolyA/Klenow;4ulPCR/14cycles;5ulaliquot, fullperwellstatesunassembled',S.MAGIC,((other63,R.TEMPLATE),(lookup[1],R.TEMPLATE),b.stock('other_lookup_preparation','Sourceother127actualseparateKlenow/PCRpreparedreagents/primers; wellassignmentsunassembled',K.MOLECULAR,R.STRUCTURAL)),(otherpool,otherrest),reason='Sourceparallelpreparationpositive; do notpoolDNAtemplatesorimport128indexchoices.');g.mark_terminal(Terminal(otherrest.id,Disposition.UNRESOLVED,'Actualuntransferredparallelstocks.'))
    pool_state = deepcopy(selected_lookup.state)
    pool_state.strand(
        'other lookup well products',
        [role('Other separately indexed well contributions; member sequences unassigned')],
        label='Other well products in the same post-PCR pool',
    )
    lp = g.product('lookup_pool', 'Pool of separately indexed lookup well products',
                   K.MOLECULAR, state=pool_state)
    g.react('lookup_pool128', 'Pool 5 µL from each well after indexed PCR', S.POOL,
            ((selected_lookup, R.TEMPLATE), (otherpool, R.TEMPLATE)), (lp,))
    b.x = lp
    b.clean('lookup_spri','SourceSPRI2:1')
    b.op('lookup_gel_run','Source10percentTBEpolyacrylamidegelelectrophoresis BEFOREstaining',S.GENERIC,(b.cond('lookup_gel','Source10percentTBEgel/electrophoresis'),),product='SourceelectrophoreticallyseparatedDNAclassesinactualgel; desired bandnotyetcut',state=b.x.state)
    b.op('lookup_stain','Source1xSYBRGoldDNAgelstain',S.GENERIC,(b.stock('sybr','SourceSYBRGoldphysicaldye',K.MOLECULAR,R.STRUCTURAL),),state=b.x.state)
    b.clean('lookup_page','SourceafterSYBRGoldstainingextract~180bpband/gelpurification; unselectedgelphysicalfractions')
    b.split('lookup_qc','SourceBioanalyzerQCaliquot vsstock; volumesunassigned',[('library','LookupDNAproductionstock',None),('qc','SourceBioanalyzerQCaliquot',Disposition.QC)])
    b.split('lookup_load','Sourcequalifiedlookupaliquotforloading',[('aliquot','SelectedlookupDNAaliquot',None),('rest','UntransferredlookupDNAstock',Disposition.UNRESOLVED)])
    phix = g.input('lookup_phix', 'Source 40% PhiX contribution', K.MOLECULAR)
    lib = g.product('lookup_library', 'Lookup DNA and PhiX loading mixture', K.LIBRARY, state=b.x.state)
    g.react('lookup_phix_mix', 'Add the PhiX contribution to the lookup pool', S.GENERIC,
            ((b.x, R.TEMPLATE), (phix, R.SPIKE_IN)), (lib,), changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        read_lengths={'Read 1': 26, 'Index 1 (i7)': 8},
        acquired_roles=('Read 1', 'Index 1 (i7)'),
        deposited_reads=(DepositedReadLayout(
            'SRR7367357', (('Read 1', 26),), 'https://www.ncbi.nlm.nih.gov/sra/SRR7367357',
        ),),
        read_uses={'Read 1': 'extract', 'Index 1 (i7)': 'demultiplex'},
        limitation='Additional File 1 reports NextSeq 500 with custom Read 1 primer ' + READ1 +
                   '. GSM3207051 (SRX4240306) identifies the bead-free DNA pool and describes '
                   'extraction of the 12-base barcode and 8-base index for the lookup counts. '
                   'Whole primer landing and exact library membership remain open.'))
    # CellularRNA branch consumes anactualaliquotofretainedfactorybeads.
    b.x=final_beads;production,rest=b.split('bead_aliquot','Source500beads/ulloadingaliquot; actualvolumeunassigned',[('production','SelectedfactorybeadsforcellularRNAcapture',None),('rest','Untransferredpreparedbeadbatchstock; storage/lateruseunassigned',Disposition.UNRESOLVED)])
    cells=g.input('cells','SourceU87/3T3singlecellsforliveimage/microwellRNAcapture; actualmixproportionsunassigned',K.BIOLOGICAL,primary=True);b.x=cells
    b.op('live_stain','SourcegreenU87/orange3T3separatestainstocks37C15min; exactdyechemicalattachmentunassembled',S.MAGIC,(b.stock('green_dye','SourceC3100MPphysicalcellstain',K.MOLECULAR,R.STRUCTURAL),b.stock('orange_dye','SourceC34851physicalcellstain',K.MOLECULAR,R.STRUCTURAL)),product='Sourceseparatelystained/dissociatedcellsinTBS; notoneuniversaldual-dyelabeledcell')
    b.clean('microwells','Source1700cells/ulload3minsettle/TBSflushuntrappedcells; retainmicrowellcells')
    b.op('bead_load', 'Introduce the prepared beads into the imaged cell-loaded device',
         S.GENERIC, ((production, R.STRUCTURAL),),
         product='Cell-loaded device with introduced bead stock; occupancy unassigned')
    b.clean('bead_load_flush', 'Flush the cell-and-bead device with TBS')
    b.op('introduce_lysis_buffer', 'Introduce the aqueous lysis buffer', S.GENERIC,
         (b.cond('lysis_stock', 'Buffer TCL and 2-mercaptoethanol'),),
         product='Microwells with cells, beads and the introduced lysis buffer')
    b.op('seal_microwells', 'Introduce perfluorinated oil to isolate the microwells', S.GENERIC,
         (b.cond('sealing_oil', 'Source perfluorinated oil'),),
         product='Oil-isolated microwells containing the lysed-cell preparation and beads')
    b.op('warm_lysate', 'Incubate the sealed device at 50 °C to promote lysis',
         S.THERMAL_TREATMENT, (b.cond('lysis_hold', '50 °C for 20 min'),),
         product='Oil-isolated microwells with lysate and capture beads')
    lysate = g.product('capture_lysate', 'Lysate compartment containing released RNA',
                       K.MOLECULAR)
    loaded_beads = g.product('capture_beads', 'Capture beads already loaded in those compartments',
                             K.MOLECULAR)
    g.react('identify_capture_components', 'Identify the co-present lysate and beads',
            S.GENERIC, ((b.x, R.TEMPLATE),), (lysate, loaded_beads), changes_molecule=False)
    b.x = lysate
    b.op('lysis_capture', 'Capture released RNA on the beads in the sealed device',
         S.BINDING, ((loaded_beads, R.STRUCTURAL), b.cond('capture_hold', '25 °C for 90 min')),
         product='Co-present captured and free RNA in the oil-isolated microwells; '
                 'complete occupied capture geometry unassigned', state=bead_capture_view())
    b.clean('unseal_wash', 'Flush with RNase-inhibitor wash buffer to unseal and remove uncaptured RNA')
    t=g.product('retained_rna','Co-retainedRNAtemplatecomponent',K.MOLECULAR);primer=g.product('retained_bead_primer','Samephysicallyretainedbead-boundpolyTprimercomponent; fullcommercialsequenceunassembled',K.OLIGO);g.react('capture_components','RepresentcopresentRNAandbeadprimer, nofreshcaptureprimer/intramolecularSELFclaim',S.GENERIC,((b.x,R.TEMPLATE),),(t,primer),changes_molecule=False);b.x=t
    tso=g.input('tso','Source2.5uMTSO; wholeorderingunassembled, noDropseqinheritance',K.OLIGO)
    b.op('rt','SourceMaximaHMinus10Uul/dNTP1mM/SUPERaseIN1Uul/Tween.1percent25C30min42C90min',S.REVERSE_TRANSCRIPTION,((primer,R.STRUCTURAL),(tso,R.STRUCTURAL),b.stock('maxima','SourceMaximaHMinusEP0752'),b.stock('rt_nt','Source1mMdNTPmolecularsubstrate',K.MOLECULAR,R.STRUCTURAL),b.cond('rt_conditions','Source1xMaximaRTbuffer/SUPERaseIN/Tween')),state=bead_cdna())
    protect=[]
    for n,c in enumerate(CODES):protect.append(b.stock('protect'+str(n+1),'SourceunlabeledOBOcomplement1uMeach, distinctfromCy5opticalprobe',K.OLIGO,R.STRUCTURAL,chemical_state={'source_binding_target':c,'whole_unlabeled_ordering':'unassembled; samewholebodyasCy5probe notestablished'}))
    b.op('protect','Source12unlabeledcomplements1uMeach/washbuffer1hRT',S.HYBRIDIZATION,protect,
         state=b.x.state)
    b.clean('protect_wash','Sourcewashbufferafterunlabeledcomplements')
    b.op('exoi','SourceExoI1Uul1xbuffer37C45min',S.DIGESTION,(b.stock('exoi_enzyme','SourceExoIM0293L'),),
         product='Treated bead preparation with selected retained first-strand cDNA',state=b.x.state)
    b.clean('exoi_wash', 'Rinse the device with TE/TW after exonuclease treatment')
    b.clean('exoi_alkaline_rinse', 'Rinse the retained beads with 150 mM NaOH before optical decoding')
    for n,c in enumerate(CODES):
        p=g.input('cy5probe'+str(n+1),'Sourceopticalcycle'+str(n+1)+'200nMCy5probe',K.OLIGO,state=oligo_scene(revcomp(c),mod5='Cy5'));b.op('optical'+str(n+1),'Sourcecyclebackgroundscan/probehybridRT10min/wash/probescan',S.HYBRIDIZATION,((p,R.STRUCTURAL),),product='Sourceprobehybridizedbead/cDNAmixture; exactoccupancyunassigned',state=b.x.state)
        b.clean('optical_strip'+str(n+1),'Source150mMNaOHRT10minstrip/wash; retainbeads/cDNA, fluorescentprobephysicalreleasedfraction')
    region,otherregions=b.split('regions','Sourcecutdeviceinto10separateregions',[('selected','SelectedregionPDMS/beads, indexidentityunassigned',None),('other9','Other9physicallyseparateregions forindependentlibraryprep',None)])
    extraction = b.cond('extract_conditions', 'Ethanol, vortexing, sonication and centrifugation')
    pellet = g.product('region_extract_product', 'Regional bead pellet carrying cDNA',
                       K.MOLECULAR, state=region.state)
    pdms = g.product('region_pdms', 'Separated PDMS slab removed with tweezers', K.WASTE)
    g.react('region_extract', 'Recover beads from the selected PDMS region',
            S.EXTRACTION, ((region, R.TEMPLATE), extraction), (pellet, pdms),
            changes_molecule=False)
    g.discard(pdms, 'The source removes the slab after separating it from the bead pellet.')
    b.x = pellet
    for key, buffer in (
        ('region_alkaline_wash', '150 mM NaOH'),
        ('region_sds_wash', 'TE/SDS'),
        ('region_tween_wash', 'TE/TW'),
        ('region_wash', 'nuclease-free water'),
    ):
        b.clean(key, f'Wash the extracted regional beads with {buffer}')
    pcrs=b.split('region_two_pcr','Sourceeachregionbeadssplitintotwo50ulPCRs',[('one','First50ulPCRbeadtemplate',None),('two','Second50ulPCRbeadtemplate',None)])
    froms=[]
    for j,templ in enumerate(pcrs):
        b.x = templ
        source = 'SCOPE-Seq Additional file 1; KAPA KK2601 data sheet KR0370 v8.17'
        stock = g.input('region_pcr_stock'+str(j), 'KAPA HiFi HotStart ReadyMix KK2601',
                        K.MOLECULAR, source=source)
        enzyme = g.product('region_cat'+str(j), 'Polymerase in the same ReadyMix', K.CATALYST)
        nts = g.product('region_nt'+str(j), 'dNTPs in the same ReadyMix', K.MOLECULAR)
        buffer = g.product('region_buffer'+str(j), 'Buffer in the same ReadyMix', K.CONDITION)
        g.react('region_components'+str(j), 'Identify the co-present ReadyMix components',
                S.GENERIC, ((stock,R.TEMPLATE),), (enzyme,nts,buffer), changes_molecule=False,
                source=source)
        primer = g.input('region_primer'+str(j), 'Separate Table S2 SMRTpcr primer',
                         K.OLIGO, state=oligo_scene(SMRT), source=source)
        copied = Scene()
        strand = templ.state.strands['cdna'].segs
        copied.strand('regional cDNA copy', strand,
                      label='INFERRED — selected daughter retaining the bead identifiers and transcript')
        b.op('region_pcr'+str(j),'Source12cycles4x98/65/72then8x98/67/72',S.PCR,
             ((enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION),(primer,R.STRUCTURAL)),
             state=copied, geometry=PCRGeometry.symmetric(
                 Construct(list(strand), name='Bead-bound first strand'),
                 PCRPrimer('SMRTpcr', SMRT, len(SMRT)),
                 statement='The single SMRTpcr primer pairs with the copied TSO handle on the first strand '
                           'and with the bead SMART handle on its copy (inferred handle positions).'))
        froms.append(b.x)
    rpool=g.product('region_pcr_pool','ActualselectedregiontwoPCRproductpool',K.MOLECULAR,state=froms[0].state);g.react('region_pool','SourcepooltwoPCRproductsofSAMEregion',S.POOL,tuple((x,R.TEMPLATE)for x in froms),(rpool,));b.x=rpool;b.clean('region_spri','SourceSPRI.6:1')
    b.split('tag_aliquot','Source.6ngcDNAselectedpertagmentation',[('selected','Source.6ngselectedcDNA',None),('rest','UntransferredamplifiedregionalcDNAstock',Disposition.UNRESOLVED)])
    guide = 'Illumina Nextera XT Reference Guide 15031942 v03, pp. 5–8 and 23'
    stock = g.input('xt_stock', 'FC-131-1024 Amplicon Tagment Mix (ATM)',
                    K.MOLECULAR, source=guide)
    transposase = g.product('xt_transposase', 'Transposase within the same ATM stock',
                            K.CATALYST, source=guide)
    adapters = g.product('xt_adapters', 'Loaded adapters within the same ATM stock',
                         K.ADAPTER, source=guide)
    g.react('xt_components', 'Identify the enzyme and adapters within the supplied mixture',
            S.GENERIC, ((stock, R.TEMPLATE),), (transposase, adapters),
            changes_molecule=False, source=guide)
    regional_strand = b.x.state.strands['regional cDNA copy'].segs
    fragment = Scene()
    fragment.strand('retained tag-bearing cDNA', (
        *regional_strand[:-2],
        Segment('Retained transcript-derived interval', '[cDNA interval]', placeholder=True),
        Segment('mosaic end reverse complement', nx.ME_RC, 'me', inferred=True),
        Segment('s7 reverse complement', nx.S7_RC, 's7', inferred=True),
    ), label='INFERRED — bead-end fragment with an s7-side Nextera end')
    b.op('tagment', 'INFERRED — tagment the selected regional cDNA aliquot', S.TAGMENTATION,
         ((transposase, R.CATALYST), (adapters, R.STRUCTURAL),
          b.cond('xt_buffer', 'Reference Nextera XT tagmentation buffer')),
         state=fragment)
    b.op('neutralize_xt', 'INFERRED — neutralize the tagmentation reaction', S.QUENCHING,
         (b.cond('xt_neutralizer', 'Reference Nextera XT Neutralize Tagment Buffer'),),
         state=fragment)
    p5 = b.stock('index_p5', 'Source universal P5 replaces the i5 primer', K.OLIGO,
                 R.STRUCTURAL, state=oligo_scene(UNIVERSAL, mod3='terminal2PSbonds'))
    i7_view = Scene()
    i7_view.strand('regional i7 primer', (
        Segment('P7', P7, 'p7', inferred=True),
        Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7),
        Segment('s7', nx.S7, 's7', inferred=True),
    ))
    i7 = b.stock('region_i7', 'One region-specific i7 primer; selected index unassigned',
                 K.OLIGO, R.STRUCTURAL, state=i7_view)
    polymerase = b.stock('index_stock', 'Reference Nextera PCR Master Mix',
                         K.CATALYST, R.CATALYST, source=guide)
    regional_product = Scene()
    retained_fragment = b.x.state.strands['retained tag-bearing cDNA'].segs
    duplex_fragment = tuple(replace(part, top='XXX...XXX') if part.top.startswith('[') else part
                            for part in retained_fragment)
    final_segments = (
        Segment('P5', P5, 'p5', inferred=True), Segment('Read 1 spacer', SPACER, 'r1', inferred=True),
        *duplex_fragment,
        Segment("i7 index'", 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=I7),
        Segment('P7 reverse complement', il.P7_RC, 'p7', inferred=True),
    )
    regional_product = Scene.duplex(list(final_segments), label='INFERRED — regional indexed cDNA library')
    b.op('regional_index_pcr', 'Amplify the selected cDNA end with universal P5 and region i7',
         S.PCR, (p5, i7, polymerase), state=regional_product, geometry=PCRGeometry.exact(
             Construct(list(retained_fragment), name='Bead-end tagmented fragment'),
             PCRPrimer('Universal P5', UNIVERSAL, len(SMRT) + len(BEAD_CONSTANT)),
             PCRPrimer('Region i7 (Nextera N7xx)', P7 + 'N' * 8 + nx.S7, len(nx.S7), inferred=True),
             statement='The universal P5 ends in SMRTpcr + AC and pairs with the bead end; the region '
                       'i7 primer pairs with the s7 Nextera end, so bead-end fragments amplify.'))
    g.annotate(DetailView('regional_index_pcr', 'INFERRED — regional universal P5 contact',
        'The footprint uses a conditional retained complementary bead tract. Actual primer occupancy and the regional i7 member remain open.',
        state=regional_p5_contact()))
    b.clean('index_spri1','SourceSPRI.6:1');b.clean('index_spri2','SourceSPRI1:1');b.split('regional_load','SourcequalifiedregionalRNA-libraryaliquotforpool',[('selected','Selectedregionlibraryaliquot',None),('rest','Untransferredregionlibrarystock',Disposition.UNRESOLVED)])
    otherlib=g.product('other_region_aliquots','Sourceother9separatelypreparedqualifiedRNA-libraryaliquotsforpool',K.MOLECULAR);otherrest=g.product('other_region_remainders','Untransferredotherregionpreparedlibrary/cDNAstocksandphysicalworkupfractions',K.MOLECULAR)
    g.react('other_region_libraries','Other9physicalregionlibraries:beadextraction/2PCR12cycles/0.6ngXT/universalP5+i7/2SPRI; per-regionwholeproductsunassembled',S.MAGIC,((otherregions,R.TEMPLATE),b.stock('other_region_preparation','ActualotherregionseparateRNA-libraryreagentpreparations',K.MOLECULAR,R.STRUCTURAL)),(otherlib,otherrest),reason='Sourceparallelregionpreparationpositive; nocrossregionDNAtemplatepoolinvented.');g.mark_terminal(Terminal(otherrest.id,Disposition.UNRESOLVED,'Otherregionstocks/workupfractions.'))
    pool=g.product('rna_pooled_library','ActualpooledregionalRNA-libraryaliquots',K.MOLECULAR,state=b.x.state);g.react('rna_pool','SourcepoolseparatequalifiedregionlibrariesAFTERindexing',S.POOL,((b.x,R.TEMPLATE),(otherlib,R.TEMPLATE)),(pool,))
    phix=g.input('rna_phix','Source20percentPhiXDNAcontrollibrary',K.MOLECULAR);out=g.product('rna_library','SourceRNA-derivedlibrarypool+20percentPhiX',K.LIBRARY,state=pool.state);g.react('rna_phix_mix','SourceactualPhiXspike',S.GENERIC,((pool,R.TEMPLATE),(phix,R.SPIKE_IN)),(out,),changes_molecule=False);rna_final = Construct(list(final_segments), name='INFERRED — SCOPE-Seq regional RNA library')
    g.sequence(out,SequencingPlan(library=rna_final, primers=(
            sp.custom('Read 1', 'SCOPE-Seq custom Read 1', READ1, 'Published Additional File 4, Table S2'),
            sp.NEXTERA['I1'], sp.NEXTERA['R2']),
        read_lengths={'Read 1': 21, 'Read 2': 66, 'Index 1 (i7)': 8},
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        read_uses={'Read 1': 'extract', 'Read 2': 'include', 'Index 1 (i7)': 'demultiplex'},
        limitation='Additional File 1 reports NextSeq 500 with custom Read 1 primer ' + READ1 +
                   '. The matched U87/3T3 example GSM3207041 (SRX4240296; SRR7367347) confirms '
                   'paired NextSeq 500 acquisition for PJ061-701. Read 2 and Index 1 use the standard '
                   'Nextera primers on the Nextera XT end (inferred). The physical UMI length and the '
                   'regional i7 member are not reported.'))
    g.declare_reviewed_scope(
        ('other_lookup_preparation', 'other_lookup127', 'lookup_pool128',
         'lookup_spri_condition', 'lookup_spri', 'lookup_gel', 'lookup_gel_run',
         'sybr', 'lookup_stain', 'lookup_page_condition', 'lookup_page',
         'lookup_qc', 'lookup_load', 'lookup_phix', 'lookup_phix_mix', 'lookup_library'),
        'Published Additional file 1, Supplementary Methods line 6, bead-free DNA '
        'library construction, sequencing and analysis, and Figure S2. This records '
        'the physical post-PCR transfers and distinguishes the selected lookup window.')
    g.declare_reviewed_scope(
        ('cells', 'green_dye', 'orange_dye', 'live_stain', 'microwells_condition',
         'microwells', 'bead_aliquot', 'bead_load', 'bead_load_flush_condition',
         'bead_load_flush', 'lysis_stock', 'introduce_lysis_buffer', 'sealing_oil',
         'seal_microwells', 'lysis_hold', 'warm_lysate', 'identify_capture_components',
         'capture_hold', 'lysis_capture',
         'unseal_wash_condition', 'unseal_wash', 'maxima', 'rt_nt', 'rt_conditions',
         'tso', 'rt', 'protect_wash_condition', 'protect_wash', 'exoi_enzyme', 'exoi',
         'exoi_wash_condition', 'exoi_wash', 'exoi_alkaline_rinse_condition',
         'exoi_alkaline_rinse'),
        'Published Additional file 1, Supplementary Methods line 8, cell and bead '
        'loading through post-RT microwell washes. The source establishes these '
        'operations and the TSO role; its exact study strand remains unassigned.')
    g.declare_reviewed_scope(
        ('regions', 'extract_conditions', 'region_extract',
         'region_alkaline_wash_condition', 'region_alkaline_wash',
         'region_sds_wash_condition', 'region_sds_wash', 'region_tween_wash_condition',
         'region_tween_wash', 'region_wash_condition', 'region_wash', 'region_two_pcr',
         'region_pcr_stock0', 'region_components0', 'region_primer0', 'region_pcr0',
         'region_pcr_stock1', 'region_components1', 'region_primer1', 'region_pcr1',
         'region_pool', 'region_spri_condition',
         'region_spri', 'tag_aliquot', 'index_p5', 'region_i7', 'regional_index_pcr',
         'index_spri1_condition', 'index_spri1', 'index_spri2_condition', 'index_spri2',
         'other_region_preparation', 'other_region_libraries', 'rna_pool',
         'regional_load', 'rna_phix', 'rna_phix_mix', 'rna_library'),
        'Published Additional file 1, Supplementary Methods line 8, separate device '
        'regions through pooled cellular RNA library, Figure S4 and Additional file '
        '4 Table S2. The source supplies the allocation, stock roles and order. '
        'Native primer contacts and regional index assignment remain open.')
    g.declare_reviewed_scope(
        ('xt_stock', 'xt_components', 'xt_buffer', 'tagment', 'xt_neutralizer',
         'neutralize_xt', 'index_stock'),
        'Published Additional file 1 regional RNA preparation names Nextera XT FC-131-1024. '
        'Illumina Nextera XT 15031942 v03 pp. 5–8 and 23 supports the inferred ATM, '
        'tagmentation, neutralization and PCR stock roles. SCOPE-specific primer '
        'substitutions and cycling remain governed by Additional file 1 and Table S2.')
    bead_source = ('Published Additional file 1, Supplementary Methods line 4, '
                   'production of dual-barcoded mRNA capture beads and Figure 1A–C.')
    g.declare_reviewed_scope(('source',), bead_source)
    for round_number in (1, 2):
        suffix = str(round_number)
        g.declare_reviewed_scope(
            tuple(prefix + suffix for prefix in (
                'sonicate_lookup', 'factory_conditions', 'incubate_lookup', 'lookup_cold',
                'release', 'lookup_transfer', 'lookup_bead_wash', 'ligate_optical',
                'obo_round', 'rnl', 'ligbuffer', 'stop_factory', 'stop',
                'bead_pool_inputs', 'pool_factory', 'factory_wash'))
            + (f'lookup_bead_wash{suffix}_condition', f'factory_wash{suffix}_condition'),
            bead_source)
    for cycle in range(1, 13):
        g.declare_reviewed_scope(
            (f'protect{cycle}',),
            'Published Additional file 1, Supplementary Methods line 8, '
            'unlabeled OBO-complement treatment. Full unlabeled orders are unassigned.')
        g.declare_reviewed_scope(
            (f'cy5probe{cycle}', f'optical{cycle}', f'optical_strip{cycle}',
             f'optical_strip{cycle}_condition'),
            'Published Additional file 1, Supplementary Methods line 99, sequential '
            'fluorescence hybridization. Additional file 4 Table S2 identifies the '
            'optical probe families. Native occupancy remains open.')
    g.declare_reviewed_scope(
        ('protect', 'capture_components'),
        'Published Additional file 1, Supplementary Methods line 8. The graph '
        'represents the source bead-bound capture system and unlabeled complement treatment.')
    g.add_source_item(SourceItem('unassembled','Fullcommercialcaptureoligo/TSO/junctions/readprimerlanding/history-specificstockformulationsunassembled.','Source3originalcapclosed, noabsenceorfamilyrecipeinheritance.'))
    g.cover_source_item(SourceCoverage('unassembled', 'modelled', 'regional_index_pcr'))
    return g

PAGE_FILE = 'scope-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['unseal_wash_kept']
    retained = Workflow(MolecularState('Cellular RNA paired to the bead-linked capture primer',
                                       tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('rt_product', 'Copy the captured RNA from the bead primer',
         'Reverse transcription preserves the primer’s barcode and UMI on the new cDNA. '
         'The selected strand includes an unresolved template-switch-derived end.'),
        ('region_pcr0_product', 'Copy the bead-bound regional cDNA',
         'Follow the selected copy from one of the two aliquots. Both independent PCR products feed the region pool.'),
        ('tagment_product', 'Tag a fragment that retains the bead identifiers',
         'The selected fragment carries the bead barcode, UMI and part of the transcript-derived DNA.'),
        ('regional_index_pcr_product', 'Add the universal P5 end and the regional index',
         'The primer-derived P5 region is a source-backed example. Exact primer occupancy and the selected index remain open.'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=output.label, note=note)
    title = 'SCOPE-Seq'
    regional = (
        read_spec('Read 1', 21, 'Cell barcode and UMI', 'extract'),
        read_spec('Read 2', 66, 'Transcript-derived sequence', 'include'),
        read_spec('Index 1 (i7)', 8, 'Regional RNA library', 'demultiplex'),
    )
    lookup = (
        read_spec('Read 1', 26, 'Contains the 12-base capture-bead barcode', 'extract'),
        read_spec('Index 1 (i7)', 8, 'Lookup well and associated optical code combination', 'demultiplex'),
    )
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return '\n'.join((
        head(title),
        f'<main class="wrap"{complete}><h1>SCOPE-Seq</h1>',
        '<p><a href="01_scope-seq.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readouts</a></p>',
        '<p>SCOPE-Seq links live-cell imaging to single-cell RNA-seq in a microwell array. Commercial '
        'Drop-seq beads first receive a combinatorial set of optical barcode oligos; DNA released from '
        'each well is sequenced separately to link every bead barcode to its optical code. On the chip, '
        'imaged cells are lysed next to the beads, their mRNA is captured and reverse-transcribed, the '
        'optical code is read by fluorescent probes, and regional cDNA libraries are sequenced.</p>',
        info('INFERRED: the bead SMART handle and AC before the cell barcode follow from the study’s '
             'universal P5 and custom Read 1 primers (Table S2). The TSO beyond its SMART handle, the '
             'UMI width and the regional i7 member are not printed; the Nextera XT end uses the standard '
             'Nextera sequences.'),
        '<h2>From captured RNA to the regional library</h2>',
        workflow_panel(retained),
        '<details><summary>Full cellular RNA preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'rna_library')),
        '</details>',
        '<details><summary>Copying and indexing the separate optical lookup DNA</summary>',
        '<p>The NexterapolyA primer pairs with released capture oligo. Klenow '
        'copies the bead barcode on that molecule. The independently indexed '
        'well then associates the barcode with its optical code combination.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'lookup_extend_product', stop_steps={'lookup_components'})),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'lookup_pcr_product', stop_steps={'lookup4'})),
        '</details>',
        '<details><summary>Independent bead-free DNA lookup preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'lookup_library')),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing and optical readouts</h2>',
        '<p>The cellular RNA reads identify each sequenced bead and its transcripts. '
        'A separate bead-free DNA run connects that bead barcode to the lookup '
        'well’s optical code. On-chip fluorescence decoding matches the optical '
        'code to the imaged cell.</p>',
        '<h3>Regional cellular RNA library</h3>',
        SequencingReadout('rna_library', caption='INFERRED — regional library with the custom Read 1 and Nextera primers',
                          note='Read 1 (21 bases, custom primer) reads the 12-base cell barcode and UMI; '
                               'Read 2 (66 bases) reads cDNA from the Nextera end; Index 1 reads the region index.').render_library(graph),
        '<h3>Bead-free optical lookup library</h3>', read_spec_table(
            lookup, 'Additional File 1 gives the run schedule. The matched lookup deposit '
                    'SRR7367357 preserves one 26-base block with data.'),
        '</section>',
        '<details><summary>Conditional contacts and published read settings</summary>',
        deposited_read_layouts(graph.sequencing['lookup_library']),
        '<p><a href="https://www.ncbi.nlm.nih.gov/sra/SRR7367347">SRR7367347</a> is the separate '
        'regional RNA run for PJ061-701.</p>',
        info(graph.sequencing['rna_library'].limitation),
        info(graph.sequencing['lookup_library'].limitation),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import re
    c=Check();g=protocol_graph();c('Sp18isnotnucleotide',OpticalOligo(CODES[0]).nucleotide_count,30);c('AdditionalterminalddCretained',OpticalOligo(CODES[0]).parts[-1],('modified_DNA','C','3ddC'));c('Uretained',OpticalOligo(CODES[0]).prefix.count('U'),1)
    c('LookupDNAreleasedbeforefirstopticaligation',g.steps['release1'].outputs[1],'factory1_supernatants');c('Secondlookupplatephysicallyretained',g.steps['other_lookup127'].inputs[1].material,'factory2_supernatants');c('DNApoolafterseparateindexedPCR',g.steps['lookup_pool128'].inputs[0].material,'lookup_pcr5_selected');c('Retainedlookupprimer',any(p.material=='lookup_retained_primer'and p.role==R.STRUCTURAL for p in g.steps['lookup_extend'].inputs),True)
    c('FactorybeadssupplyRNAcapture',any(p.material=='bead_aliquot_production'for p in g.steps['bead_load'].inputs),True);c('RTusesretainedexternalbeadprimer',any(p.material=='retained_bead_primer'and p.role==R.STRUCTURAL for p in g.steps['rt'].inputs),True);c('NoSELFprimingclaim',any(p.role==R.SELF_PRIMER for p in g.steps['rt'].inputs),False);c('Opticalcycles12',sum('optical_strip'+str(i)in g.steps for i in range(1,13)),12);c('Regionpooltakes2PCRproducts',len(g.steps['region_pool'].inputs),2);c('Otherregionlibrariesderivephysicalpieces',g.steps['other_region_libraries'].inputs[0].material,'regions_other9');c('PostelectrophoresisSYBRstain',g.steps['lookup_stain'].inputs[0].material,'lookup_gel_run_product');c('PhysicalPhiX2branches',sum(any(p.role==R.SPIKE_IN for p in g.steps[k].inputs)for k in ['lookup_phix_mix','rna_phix_mix']),2)
    lookup = g.materials["lookup4_selected"].state.strands
    c("Klenow copy retains the UMI and cell barcode on the reverse strand",
      [part.feature for part in lookup["lookup extension"].segs if part.feature],
      [part.feature for part in reversed(lookup["bead-free DNA"].segs) if part.feature])
    c('Regional index PCR follows tagmentation neutralization',
      g.steps['regional_index_pcr'].inputs[0].material, 'neutralize_xt_product')
    c('Physical regional PCR primers are universal P5 and selected i7',
      tuple(p.material for p in g.steps['regional_index_pcr'].inputs if p.role == R.STRUCTURAL),
      ('index_p5', 'region_i7'))
    lookup_product = g.materials['lookup_pcr_product'].state.strands['top'].segs
    regional_product = g.materials['regional_index_pcr_product'].state
    regional_strand = regional_product.strands['top'].segs
    c('Each selected strand joins its own index with the bead and UMI identifiers',
      ([part.feature.role for part in lookup_product if part.feature],
       [part.feature.role for part in regional_strand if part.feature]),
      (['sample_index', 'umi', 'cell_barcode'], ['cell_barcode', 'umi', 'sample_index']))
    c('Regional library starts with the printed universal P5 sequence',
      ''.join(part.top for part in regional_strand[:4]), UNIVERSAL)
    capture_primer = g.materials['unseal_wash_kept'].state.strands['bead'].segs
    copied_cdna = g.materials['rt_product'].state.strands['cdna'].segs
    c('RT carries the bead-derived region from RNA capture into cDNA',
      copied_cdna[:len(capture_primer)], capture_primer)
    plan = g.sequencing['rna_library']
    c('Custom Read 1 reads the cell barcode first',
      sp.locate(plan.library, plan.primers[0]).reads_from, '12-base cell barcode')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s13059-018-1607-x_supp_13059_2018_1607_MOESM4_ESM.xlsx.txt'
    if have(c,Source(p,'https://doi.org/10.1186/s13059-018-1607-x')):
        text=re.sub(r'\s+','',p.read_text())
        for n,code in enumerate(CODES):c('OriginalwholemodifiedOBO'+str(n+1),OpticalOligo(code).ordering in text,True);c('OriginalwholeCy5probe'+str(n+1),('/5Cy5/'+revcomp(code))in text,True)
        for name,seq in [('UniversalP5',UNIVERSAL_RAW),('NexterapolyA',NEXTERAPOLYA),('SMRTpcr',SMRT),('customRead1',READ1),('lookupP7primer1',LOOKUP_P7)]:c('Originalwholeprimer'+name,seq in text,True)
    c('Allpartialopticalcodepairscomputed',sum(len(optical_pair(i).strands)for i in range(12)),24);c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True);c.report()
if __name__=='__main__':selftest()
