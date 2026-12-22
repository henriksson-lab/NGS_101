"""Source-qualified CATCH-Seq reference24plex preparation; whole genomic products partial."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, revcomp, feature
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SourceCoverage,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
AUTHORITY='Published2014PMC4214737 mainMethods47–66/Results76–85, actualoriginalPDFp2–4; actualTableS1s005DOCX header/region6cells. Twooriginals. Standard24plex reference recipe; region6PE100 acquisitionexample, not invented exact historical sample recipes.'
T7_ORDERS=('TACTACTAATACGACTCACTATAGGGT','CCCTATAGTGAGTCGTATTAGTAGTA')
TARGET1_ARCHIVE = 'https://www.ncbi.nlm.nih.gov/sra/SRR1313342'
# Standard Illumina paired-end (PE) chemistry, inferred. The 2014 Methods build "standard
# Illumina libraries" and amplify with "each standard Illumina primer" in a recipe
# (PCR buffer, MgCl2, betaine, Platinum Taq, 98/95/62 C) that the same laboratory's
# Day et al. 2013 Genome Biology Methods runs with its "PE1 and PE2 amplification primer
# mix". Illumina document 1000000002694 (obsolete PE oligos): PE PCR Primer 1.0 =
# TRUSEQ_P5_FULL, PE PCR Primer 2.0, PE Adapters 5'-ACACTCTTTCCCTACACGACGCTCTTCCGATCT-3'
# and 5'-P-GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG-3'. The Oblique Bio inline-barcoded
# adapter orders themselves are not printed.
PE_SOURCE = ('Illumina Adapter Sequences 1000000002694, obsolete PE oligos; inferred from the '
             'standard Illumina primer pair (2014 Methods) and PE1/PE2 primers in Day et al. 2013')
PE_ADAPTER_1 = il.TRUSEQ_READ1
PE_ADAPTER_2 = revcomp(il.PE_READ2_PRIMER[4:-1])
if PE_ADAPTER_2 != 'GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG':
    raise ValueError('PE adapter 2 no longer matches the Illumina PE adapter')
PE_PCR_1 = il.TRUSEQ_P5_FULL
PE_PCR_2 = il.PE_PCR_PRIMER_2
PCR_PRIMER_EXCEPTIONS = {}

def t7_oligo(which):
    sc=Scene();sc.strand('oligo',[Segment('source T7 order',T7_ORDERS[which])]);return sc

def t7_duplex():
    a,b=T7_ORDERS
    if a[:-1]!=revcomp(b):raise ValueError('source T7 duplex core no longer pairs')
    sc=Scene();sc.strand('forward',[Segment('promoter core',a[:-1]),Segment('source3T','T')]);sc.anneal('reverse',[Segment('source reverse',b)],to='forward',pair=('source reverse','promoter core'));sc.ligation_end('forward','source3T',kind='cohesive',polarity='3-prime',owner='adapter',text='Known local3T only; source ordered5phosphate/end distributions unassigned');return sc

BAC_INSERT = Segment("unassigned BAC insert", "X" * 24, placeholder=True)


def t7_bac_junction():
    """One local junction supported by the dA-tail and T7 adapter overhang."""
    tail = Segment("fragment 3′ dA", "A", inferred=True)
    core = Segment("T7 adapter core", T7_ORDERS[1], inferred=True)
    scene = Scene.duplex([BAC_INSERT, tail, core], label="One inferred BAC–T7 junction")
    scene.junction("top", tail.name, core.name)
    scene.junction("bottom", BAC_INSERT.name + "'", tail.name + "'")
    scene.note("top", "The A/T pair combines fragment dA and adapter dT. Total end occupancy "
                      "and the opposing BAC end remain unassigned.")
    return scene


def t7_transcription_template():
    """Local promoter duplex with an antisense BAC template continuing 5′ of it."""
    tail = Segment("BAC 3′ dA", "A", inferred=True)
    template = Segment("Promoter template", T7_ORDERS[1], inferred=True)
    forward = Segment("T7F", T7_ORDERS[0], inferred=True)
    scene = Scene()
    scene.strand("antisense BAC DNA", [BAC_INSERT, tail, template])
    scene.anneal("T7F", [forward], to="antisense BAC DNA", pair=(forward.name, tail.name),
                 label="Inferred T7 forward adapter oligo")
    scene.mark("antisense BAC DNA", template.name, "Duplex T7 promoter")
    scene.note("antisense BAC DNA", "Transcription proceeds into the single-stranded BAC interval "
               "to the left. The other end of the template and start/stop positions remain open.")
    return scene


def sample_library_view(index, label, *, duplex=True, probe=False, caps=False):
    """One retained sample-library member, with the barcode-bearing end at left."""
    arm5 = Segment("Read 1 adapter arm", PE_ADAPTER_1[4:] if caps else PE_ADAPTER_1, "r1",
                   inferred=True)
    barcode = Segment("Inline sample barcode", "XXXXXX", "cbc", placeholder=True, inferred=True,
                      feature=feature(f"catch.sample.{index}", "sample_index", "unknown"),
                      note="Schematic width. No bases, length or read offset are assigned.")
    insert = Segment("Captured genomic insert", "X" * 24, placeholder=True)
    tail = Segment("3′ dA-derived junction", "A", inferred=True)
    arm3 = Segment("Read 2 adapter arm", PE_ADAPTER_2, "r2", inferred=True)
    parts = (arm5, barcode, insert, tail, arm3)
    if caps:
        # PE PCR Primer 1.0 adds P5 to the Read 1 arm; PE PCR Primer 2.0 adds ACCG and P7.
        parts = (Segment("Inferred P5 terminus", il.P5, "p5", inferred=True), *parts,
                 Segment("PE PCR Primer 2.0 5′ bases", revcomp(PE_PCR_2)[1 + len(PE_ADAPTER_2):-len(il.P7_RC)],
                         "r2", inferred=True),
                 Segment("Inferred P7 terminus", il.P7_RC, "p7", inferred=True))
    if duplex:
        scene = Scene.duplex(parts, on=tail.name, label=label)
    else:
        scene = Scene()
        scene.strand("top", parts, label=label)
    if probe:
        bait = Segment("Biotinylated RNA probe", "X" * len(insert), "t7", placeholder=True)
        scene.anneal("capture probe", [bait], to="top", pair=(bait.name, insert.name),
                     label="Inferred RNA contact across a genomic interval")
        scene.note("capture probe", "Biotin on the probe supports streptavidin recovery. "
                   "The exact occupied interval and modified residues are unassigned.")
    scene.note("top", "The inline barcode marks a sample. The adapter arms are the standard Illumina "
               "PE adapter sequences (inferred); the Oblique Bio barcode bases, width and exact "
               "position next to the insert are not printed.")
    return scene


def unknown_scene(label='Whole source product unassembled'):
    s=Scene();s.strand('unassembled',[Segment(label,'[unassembled]',placeholder=True)]);return s

def same(x):
    return {'state':x.state,'chemical_state':x.chemical_state}

class T:
    def __init__(self,g,x):self.g=g;self.x=x
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return self.g.input(key,label,kind,**kw),role
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,ports=(),kind=S.MAGIC,geometry=None,product=None,state=None):
        y=self.g.product(key+'_product',product or 'Actual source mixture; complete occupied molecules/end distribution/recovery unassembled',K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source-local operation; whole occupied molecules/historical formulations/individual products and recovery unassembled, not absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(ports),(y,),**kw);self.x=y;return y
    def clean(self,key,label,selection=True,preserve=False,selection_profile=None):
        y=self.g.product(key+'_kept','Actual retained '+label+' fraction; recovery/selectivity unassigned',K.MOLECULAR,**(same(self.x)if preserve else{}));w=self.g.product(key+'_removed','Actual removed workup fraction',K.WASTE)
        ports=((self.x,R.TEMPLATE),self.cond(key+'_conditions',label))
        if selection:ports+=(self.stock(key+'_beads',selection_profile or 'ActualSeraMag1.8xstockallocation,1:40in2.5MNaCl/20percentPEG8000;70percentEtOHwash twice/dry10min',K.SELECTION,R.SELECTION,chemical_state={'physical_stock':selection_profile or 'SourcebeadsinNaCl/PEGbindingbuffer; no independentextraPEGdose','selection':'Source actual retained bead-boundfraction; no perfectselectivity'}),)
        self.g.react(key,label,S.CLEANUP,ports,(y,w));self.g.discard(w,'Actual excluded sourceworkup fraction; no perfectmolecular specificity claim');self.x=y
    def take(self,key,label,rest,qc=False):
        a=self.g.product(key+'_selected',label,K.QC if qc else K.MOLECULAR,**same(self.x));r=self.g.product(key+'_rest',rest,K.MOLECULAR,**same(self.x));self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(a,r));self.g.mark_terminal(Terminal(a.id if qc else r.id,Disposition.QC if qc else Disposition.UNRESOLVED,label if qc else rest));self.x=r if qc else a;return self.x
    def components(self,key,label,items):
        st=self.g.input(key+'_inventory',label,K.MOLECULAR);xs=[self.g.product(key+'_'+name,caption,kind)for name,caption,kind,role in items];self.g.react(key+'_components','Same actual aggregate supply inventory; packaging/stockcounts unassigned unless source names mix',S.GENERIC,((st,R.TEMPLATE),),tuple(xs),changes_molecule=False);return tuple((x,item[3])for x,item in zip(xs,items))

def repair_tail(t,key, *, tail_state=None):
    er=t.components(key+'_repair','ActualNEBNextEndRepairModule aggregateallocation; precisepackaging/doses/historicalformulation unassigned',(('enz','Source end-repair catalyst components',K.CATALYST,R.CATALYST),('other','Source module nucleotide/cofactor/buffer components; exactidentities/doses unassembled',K.MOLECULAR,R.STRUCTURAL)))
    t.op(key+'_end_repair','Repair DNA ends with the NEBNext module',er,kind=S.END_REPAIR);t.clean(key+'_repair_clean','Source1.8xSPRI afterend-repair')
    at=t.components(key+'_tail','ActualNEBNextdA-TailingModule aggregateallocation; precise stockcounts/doses unassigned',(('enz','Source dA-tailcatalyst components',K.CATALYST,R.CATALYST),('other','Source tailmodule nucleotide/cofactor/buffer components; fullformulation unassembled',K.MOLECULAR,R.STRUCTURAL)))
    t.op(key+'_a_tail','Source NEBNext dA-Tailing Module',at,kind=S.TAILING,state=tail_state)
    t.clean(key+'_tail_clean','Source 1.8× SPRI after dA-tailing',preserve=tail_state is not None)

def ligase(t,key):
    return t.components(key,'ActualNEBNextQuickLigationModule aggregateallocation; packaging/formulation/doses unassigned',(('ligase','Source ligationcatalyst class',K.CATALYST,R.CATALYST),('other','Source ligationbuffer/cofactor components; identities/doses unassembled',K.MOLECULAR,R.STRUCTURAL)))

def protocol_graph():
    g=ProtocolGraph('CATCH-Seq standard24plex reference preparation and BAC-derived RNA probes',authority=AUTHORITY,representation='published_instance')
    # Actual independent sample inputs: no physical gDNA pool is invented before separate library preparation.
    shares=[]
    for i in range(1,25):
        k='s'+str(i);dna=g.input(k+'_dna','Actual independent samplegDNA; source700ng–2.5ug range/exactsamplemass unassigned; source priorQCstock volume unassigned',K.MOLECULAR,primary=True);t=T(g,dna)
        t.take(k+'_input_qc','SourceQubitHS orPicogreen and1–3ul1percentagaroseSybrGreen analytical allocations; exactchoices/volumesunassigned','Remaining independent sampleDNA afterQC',qc=True)
        t.op(k+'_volume','Adjust selectedsampleDNA to80ulwater afterinputQC',ports=(t.stock(k+'_water','Actualwaterallocationto80ul; amountunassigned',K.MOLECULAR,R.STRUCTURAL),),kind=S.GENERIC)
        t.op(k+'_shear','CovarisE210:4C/20percentduty/intensity5/200cyclesperburst/165s',ports=(t.cond(k+'_covaris','Actual80ul source referenceafterQC; exactDNArecoveryunassigned'),),kind=S.FRAGMENTATION)
        insert = Construct([Segment('Unassigned sample duplex interval', 'XXXXXXXX', placeholder=True)])
        sample_tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=False),
                                       label='Selected A-tailed sample DNA')
        repair_tail(t,k,tail_state=sample_tailed)
        sc=Scene();sc.strand('adapter',[Segment('Read 1 adapter arm',PE_ADAPTER_1,'r1',inferred=True),Segment('Inline sample barcode','XXXXXX','cbc',placeholder=True,inferred=True,feature=feature('catch.sample.'+str(i),'sample_index','unknown',note='One distinct inline barcode per sample; bases and width are not printed; not a molecular UMI'))],label='INFERRED — barcode-bearing adapter strand (PE Read 1 arm); partner strand not printed')
        ad = g.input(k+'_annealed_adapter', 'Prepared nonmethylated inline-barcoded adapter set',
                     K.ADAPTER, state=sc, source='Published library Methods, Oblique Bio adapter sets')
        before=t.x;t.x=ad;adpart=t.take(k+'_adapter_take','Actual80–100pmoladapter contribution; exactsampledoseunassigned','Untransferred preparedadapterstock');t.x=before
        geom = AdapterLigationGeometry.unavailable(
            'The selected sample duplex is A-tailed. The paper and its supplements do not print the '
            'Oblique Bio inline-barcoded adapter oligos. The barcode bases, their width and their '
            'placement relative to the PE stem and ligating 3′ T are therefore not disclosed, and '
            'the cited HudsonAlpha barcode-design page no longer resolves. The PE adapter arms are '
            'drawn as inferred standard Illumina sequence.',
            sample_tailed, sc,
        )
        t.op(k+'_adapter_ligate','Ligate the inline-barcoded adapter set to sample DNA',
             ((adpart,R.STRUCTURAL),)+ligase(t,k+'_ligation'),kind=S.LIGATION,geometry=geom,
             state=sample_library_view(i, 'Inferred adapter-bearing sample fragment', duplex=False))
        t.clean(k+'_library_clean','Recover the adapter-bearing library with 1.8× SPRI',
                preserve=True)
        t.take(k+'_library_qc','Actual1:20dilution forQubitHS/Picogreen analytical allocation; amountunassigned','Samplelibrary stock afterQC',qc=True)
        t.take(k+'_pool_quant','ActualBioanalyzer/KAPAqPCR analytical allocation forbalancedpooling','Samplelibrary stock afterpoolQC',qc=True)
        t.take(k+'_pool_share','Selected equalmolarcontributionto24plex2ug capturepool; volumesunassigned','Untransferred independent preparedsamplestock');shares.append(t.x)
    pooled=g.product('library_pool','Equal 24-plex nonmethylated library pool, 2 µg reference input',
                     K.MOLECULAR, state=shares[0].state)
    g.react('sample_pool','Combine the 24 independently barcoded sample libraries',S.POOL,
            tuple((x,R.TEMPLATE)for x in shares),(pooled,))
    # BAC source collection and its physical weighted pool remain distinct from the genomic-sample array.
    bac=g.input('bac_stocks','Actual preparedselectedCTD/RP11BACsourcecollection; clonecount/individualmaps/amountsunassembled. Source200mlculture/PureLinkHiPure preparation upstream.',K.MOLECULAR);t=T(g,bac)
    t.take('bac_identity_qc','ActualQubitHS andPCR or1ugHindIII/1.5percentgelidentityQC; exactbranch/cardinalityunassigned','ActualsourceBACstocksremainingafterQC',qc=True)
    t.take('bac_pool_shares','ActualselectedweightedBACstockcontributions; clonecardinality/individualmassallocationsunassembled','UntransferredpreparedBACsource stocks afterselectedweightedcontributions')
    t.op('bac_pool','PhysicalBACpool weightedbytargetcoverage before shearing; typical4ugtotalreference',ports=(t.cond('bac_pool_boundary','Sourcearraynumber/individualmassallocations unassembled; this interface producesactualphysicalpool, not computationalconcatenation'),))
    t.op('bac_shear','SameCovarisprogramme as genomicDNA',ports=(t.cond('bac_shear_conditions','20percentduty/intensity5/200cyclesperburst/165s/4C'),),kind=S.FRAGMENTATION)
    bac_tailed = dA_tailed_scene(EndPreparedDuplex(Construct([BAC_INSERT]), five_prime_phosphate=False),
                                 label='BAC fragment with 3′ dA ends; 5′ chemistry unassigned')
    repair_tail(t,'bac',tail_state=bac_tailed)
    a=g.input('t7_first','ActualsourcefirstT7adapterorder; orderedendmods unassigned',K.OLIGO,state=t7_oligo(0));r=g.input('t7_second','ActualsourcesecondT7adapterorder; orderedendmods unassigned',K.OLIGO,state=t7_oligo(1));ad=g.product('t7_adapter_stock','Actual sourceannealedT7adapterstock:26bpcore/3T',K.ADAPTER,state=t7_duplex(),chemical_state={'whole_orders':T7_ORDERS,'ordered_endmods':'unassigned; no5P invented'})
    g.react('t7_adapter_anneal','Source twoorderedoligos annealed',S.HYBRIDIZATION,((a,R.TEMPLATE),(r,R.STRUCTURAL)),(ad,))
    before=t.x;t.x=ad;adpart=t.take('t7_adapter_take','ActualselectedT7adapterligationcontribution; doseunassigned','Untransferred T7adapterstock');t.x=before
    t.op('bac_t7_ligate','INFERRED local junction — ligate the T7 adapter to dA-tailed BAC DNA',
         ((adpart,R.STRUCTURAL),)+ligase(t,'bac_ligation'),kind=S.LIGATION,
         state=t7_bac_junction(),
         geometry=AdapterLigationGeometry.known(
             'cohesive',t7_duplex(),bac_tailed,
             statement='The paper uses the same dA-tail preparation for BACs and gives both '
                       'T7 adapter strands. One chemically compatible local junction is drawn. '
                       'Phosphate state, occupancy and other product classes remain open.'))
    t.clean('bac_lig_clean','Recover T7-adapted BAC DNA with SPRI',preserve=True)
    t.op('t7f_anneal','Anneal T7F to make a duplex promoter on the antisense BAC template',
         ports=(t.stock('t7f','Inferred T7 forward adapter oligo',K.OLIGO,R.STRUCTURAL,
                        state=t7_oligo(0), inferred=True),
                t.cond('t7f_conditions','100–200 pmol T7F, PCR buffer and 1 µL of 50 mM MgCl₂ '
                       'in 35 µL. Heat at 95 °C for 5 minutes, 50 °C for 5 minutes, then cool to 4 °C.')),
         kind=S.HYBRIDIZATION, state=t7_transcription_template(),
         product='BAC antisense template with a duplex T7 promoter')
    t.clean('ivt_template_clean','Recover the transcription template',selection=False,preserve=True)
    aliquots=[g.product('ivt_template_'+str(i),'Actual12ulDNAtemplate forIVT'+str(i),
                        K.MOLECULAR,state=t.x.state)for i in range(1,4)]
    g.react('ivt_allocate','Allocate the recovered template to three transcription reactions',S.SPLIT,
            ((t.x,R.TEMPLATE),),tuple(aliquots))
    ivts=[]
    for i,x in enumerate(aliquots,1):
        k='ivt'+str(i);t.x=x
        kit=t.components(k+'_kit','ActualMegascriptT7 aggregatekitallocation; packaging/stockcounts/dosesunassembled',(('pol','SourceT7RNApolymerasecomponent',K.CATALYST,R.CATALYST),('nt','SourceRNA-nucleotide supplycomponents; ratios/formulationunassembled',K.MOLECULAR,R.STRUCTURAL),('buf','Sourcekitbuffercomponents; historicalformulationunassembled',K.CONDITION,R.CONDITION)))
        biotin_utp = t.stock(
            k + '_bio_utp', 'Source biotin-11-UTP supplement',
            K.MOLECULAR, R.STRUCTURAL,
        )
        t.op(
            k + '_transcribe', 'Transcribe biotinylated RNA probes from the BAC template',
            ports=kit + (biotin_utp,), kind=S.TRANSCRIPTION,
            product='Biotinylated RNA probe reaction mixture with residual DNA and free '
                    'nucleotides. Transcript boundaries and biotin occupancy are unresolved.',
        )
        t.op(k+'_dnase','SourceDNase treatment afterIVT',ports=(t.stock(k+'_dnase_stock','ActualDNaseallocation; dose/timeunassembled'),),kind=S.DIGESTION)
        t.op(k+'_stop','Actual1ul0.5MEDTA then75C10minDNaseinactivation',ports=(t.stock(k+'_edta','Actual1ul0.5MEDTA',K.MOLECULAR,R.STRUCTURAL),t.cond(k+'_heat','Source75C10min')),kind=S.QUENCHING);ivts.append(t.x)
    probe=g.product('ivt_pool','ActualphysicalpoolofTHREEcompletedIVTreactions',K.MOLECULAR);g.react('ivt_pool_step','PoolcompletedthreeIVTs AFTERseparateDNase/quench',S.POOL,tuple((x,R.TEMPLATE)for x in ivts),(probe,));t.x=probe
    t.take('probe_gel_qc','Actual2ulpooledprobe sample/95C2min/1.5percentgel10ugmlEtBr','UntransferredpooledIVTstock after2ulQC',qc=True)
    t.clean('nucaway','ActualNucAwaygel-filtration removesfreeNTPs',selection=False)
    t.take('probe_quant','ActualQubitRNA/Bioanalyzeranalyticalallocations; dosesunassigned','Probe stock afterQC',qc=True)
    t.take('probe_share','Actualselectedprobemass guidedby2500x theoreticaltargetyield; exacttargetmassunassigned','UntransferredpreparedRNAprobestock')
    probe_share=t.x;t.x=pooled
    t.op('cot1','Add human Cot-1 DNA to the 24-plex library pool',
         ports=(t.stock('cot1_dna','Human Cot-1 competitor DNA, 40-fold in the reference',
                        K.MOLECULAR,R.STRUCTURAL),), state=pooled.state)
    t.op('speedvac','Concentrate the library and Cot-1 mixture to 30 µL',kind=S.GENERIC,
         state=t.x.state)
    t.op('library_denature', 'Denature the pooled library and blocker',
         ports=(t.cond('library_heat', '95 °C for 5 minutes, then 65 °C for 5 minutes'),),
         kind=S.THERMAL_TREATMENT, state=t.x.state)
    ready = g.product('probe_ready', 'Preheated RNA probe solution', K.MOLECULAR)
    g.react('probe_prepare', 'Preheat the RNA probe solution before hybridization', S.THERMAL_TREATMENT,
            ((probe_share, R.TEMPLATE),
             t.stock('superase', 'Source 1–2 µL SUPERase-In contribution', K.MOLECULAR, R.STRUCTURAL),
             t.cond('probe_working_volume', 'Source probe working solution at 65 °C for 2 minutes; final volume convention unassigned')),
            (ready,))
    hybrid_view = sample_library_view(1, 'One library strand hybridized to a capture probe',
                                      duplex=False, probe=True)
    t.op('hybridize', 'Hybridize genomic insert sequences to the RNA probes',
         ports=((ready, R.STRUCTURAL),
                t.stock('hyb_buffer', 'Source 52 µL of preheated 2× hybridization buffer', K.MOLECULAR, R.STRUCTURAL)),
         kind=S.HYBRIDIZATION,
         product='RNA probe and genomic library mixture; occupied products remain unresolved',
         state=hybrid_view)
    raw=g.input('c1_raw','ActualC1streptavidinbeadstock contribution; source35ulper52ulreactionreference, exact104ulscaling/executionunassigned',K.MOLECULAR);washed=g.product('c1_washed','Actualthree-timesprewashedC1beads inbinding/washbuffer',K.SELECTION);w=g.product('c1_prewash_removed','ActualremovedC1prewashfractions',K.WASTE);g.react('c1_prewash','ThreeprewashesBEFOREhybridizationcapture;200ulbinding/washbufferper52ulreference',S.CLEANUP,((raw,R.TEMPLATE),t.cond('c1_prewash_conditions','Actualsourcebinding/washbuffer; referencevs104ulvolumeconventionunassigned')),(washed,w));g.discard(w,'ActualexcludedC1prewashfractions')
    bound=g.product('capture_product','ActualC1-retained probe/librarycomplexes; wholeoccupancy/selectivityunassembled',
                    K.MOLECULAR,state=hybrid_view)
    unbound=g.product('capture_unbound','Actualexcludedunboundhybridizationfraction',K.WASTE)
    g.react('capture','SourceC1capture30min/frequentpulsevortexing',S.AFFINITY_CAPTURE,((t.x,R.TEMPLATE),(washed,R.SELECTION)),(bound,unbound));g.discard(unbound,'Actualunboundcapturefractionremovedbeforebeadwashes, not perfecttargetpurity');t.x=bound
    t.clean('capture_wash_room_temp',
            'Wash captured beads twice with 1× SSC and 0.1% SDS at room temperature',
            selection=False,preserve=True)
    t.clean('capture_wash',
            'Wash the retained beads four times with 0.1× SSC and 0.1% SDS at 65 °C',
            selection=False,preserve=True)
    selected_view = sample_library_view(1, 'Representative captured DNA released from its probe', duplex=False)
    eluate = g.product('standard_eluate', 'Alkaline eluate containing captured library DNA',
                       K.MOLECULAR,state=selected_view)
    beads = g.product('post_elution_beads', 'Residual bead and probe fraction', K.MOLECULAR)
    g.react('standard_elute', 'Elute the captured library from the beads with NaOH', S.EXTRACTION,
            ((t.x, R.TEMPLATE), t.cond('naoh', 'Source 0.1 M NaOH with intermittent mixing for 10 minutes')),
            (eluate, beads))
    g.mark_terminal(Terminal(beads.id, Disposition.UNRESOLVED,
                             'Residual bead and probe material outside the recovered DNA fraction.'))
    t.x = eluate
    t.op('neutralize','Transfereluateto70ul1MTris7.5',ports=(t.stock('tris','Actual70ul1MTrisHCl7.5',K.MOLECULAR,R.STRUCTURAL),t.cond('neutralize_conditions','ActualTrisneutralization; finalpH/bufferconventionunassigned')),kind=S.QUENCHING,state=selected_view)
    t.clean('capture_clean','ActualSPRI/two0.5ml70percentEtOH/dry10min/elute35ulwater',selection_profile='ActualpostcaptureSPRIallocation; ratio/stockformulationunassigned',preserve=True)
    t.take('pcr_template','SelectedcapturedDNAallocationfor50ulPCR; exactvolumeunassigned','Untransferred35ulcaptureeluatestock')
    primers=g.input('pcr_primer_inventory','Standard Illumina primer pair, 0.5 µL of each at 25 µM',K.MOLECULAR,source='Published post-capture Methods; '+PE_SOURCE)
    fw=g.product('pcr_forward','INFERRED — PE PCR Primer 1.0 (adds P5)',K.OLIGO,state=Construct([Segment('PE PCR Primer 1.0',PE_PCR_1)]),inferred=True,source=PE_SOURCE)
    rv=g.product('pcr_reverse','INFERRED — PE PCR Primer 2.0 (adds P7)',K.OLIGO,state=Construct([Segment('PE PCR Primer 2.0',PE_PCR_2)]),inferred=True,source=PE_SOURCE)
    g.react('pcr_primer_classes','Identify the two primers of the standard pair',S.GENERIC,((primers,R.TEMPLATE),),(fw,rv),changes_molecule=False)
    pcr_template=Construct(list(t.x.state.strands['top'].segs),name='captured barcoded library strand')
    amplified_state = sample_library_view(1, 'Representative amplified captured-library duplex', caps=True)
    t.op('postcapture_pcr','Amplify the captured sample library with Illumina primers',ports=((fw,R.STRUCTURAL),(rv,R.STRUCTURAL),t.stock('platinum','Actual1ulPlatinumTaq'),t.stock('pcr_dntp','Actual2.5ul10mMdNTPmix',K.MOLECULAR,R.STRUCTURAL),t.stock('betaine','Actual5ul5MBetaine',K.MOLECULAR,R.STRUCTURAL),t.cond('pcr_conditions','50 µL with PCR buffer and MgCl₂. 98 °C for 1 minute, then 18–22 cycles of 95 °C for 30 seconds and 62 °C for 3 minutes 30 seconds.')),kind=S.PCR,state=amplified_state,geometry=PCRGeometry.exact(pcr_template,PCRPrimer('PE PCR Primer 1.0',PE_PCR_1,anneal_nt=len(PE_ADAPTER_1),inferred=True),PCRPrimer('PE PCR Primer 2.0',PE_PCR_2,anneal_nt=len(PE_ADAPTER_2)+1,inferred=True),statement='Inferred standard Illumina PE primers on the inferred PE adapter arms of the captured strand; the inline barcode between them is not printed.'))
    t.clean('postpcr_clean','SourceSPRIafterpostcapturePCR',selection_profile='ActualpostPCRSPRIallocation; ratio/stockformulationunassigned', preserve=True)
    qc_source = 'Published CATCH-Seq Methods, post-capture amplification and quantification.'
    retained = g.product('library_qc_rest', 'Captured library retained for loading', K.MOLECULAR,
                         state=t.x.state)
    assays = (
        ('bioanalyzer', 'Agilent Bioanalyzer High Sensitivity DNA assay'),
        ('kapa_qpcr', 'KAPA library quantification real-time PCR assay'),
    )
    aliquots = tuple(g.product(key + '_aliquot', 'Independent aliquot for ' + label, K.QC, state=t.x.state)
                     for key, label in assays)
    g.react('library_qc', 'Allocate distinct post-capture QC aliquots', S.SPLIT,
            ((t.x, R.TEMPLATE),), (retained, *aliquots), source=qc_source)
    for (key, label), aliquot in zip(assays, aliquots):
        assay = g.input(key + '_condition', label, K.CONDITION, source=qc_source)
        result = g.product(key + '_result', 'Analytical library concentration estimate', K.QC, state=aliquot.state)
        g.react(key + '_measure', 'Measure library concentration by ' + label, S.GENERIC,
                ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (result,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Assay material remains separate.'))
    t.x = retained
    t.take('loading','Actualselectedfinalpooledloadingaliquot; concentration/volumeunassigned','UntransferredQCedcapturedlibrarypool')
    lib=g.product('library','Standard CATCH-Seq sequencing library',K.LIBRARY,state=t.x.state)
    g.react('load','Select the amplified CATCH-Seq library for sequencing',S.GENERIC,
            ((t.x,R.TEMPLATE),),(lib,),changes_molecule=False)
    final=Construct(list(amplified_state.strands['top'].segs),name='inferred CATCH-Seq PE library')
    seq_primers=(sp.TRUSEQ['R1'],sp.custom('Read 2','PE Read 2 Sequencing Primer',il.PE_READ2_PRIMER,PE_SOURCE))
    g.sequence(lib,SequencingPlan(library=final,primers=seq_primers,acquired_roles=('Read 1','Read 2'),
        read_uses={'Read 1':'extract_then_include','Read 2':'include'},
        read_lengths={'Read 1':100,'Read 2':100},
        limitation='The P5/P7 termini and PE adapter arms are inferred standard Illumina paired-end chemistry '
                   '(standard Illumina primer pair in the Methods). The Oblique Bio inline barcode bases, '
                   'width and read offset are not printed. The Methods distinguish inline sample barcodes '
                   'from optional PCR-added indexes used for further multiplexing.'))
    declare_page_scope(g)
    g.add_source_item(SourceItem('scope',AUTHORITY,'Source-qualified partial graph; not fullmolecule/assaypurity/absence validation.'))
    g.add_source_item(SourceItem('cot1_scope','Methods40foldCot1 recipe; Results typically20:1 and2.5–20series.','SelectMethodsreference40fold, preserveResultsconditions separately, not publication-errorclaim orsilent40→20repair.'))
    g.add_source_item(SourceItem('geometry_scope','Known27/26T7adapterorders yield26bpcore/3T.','One compatible BAC dA/T7 dT junction and the T7F promoter contact are inferred. Ordered end modifications, end occupancy and whole sample-library adapters remain open.'))
    g.cover_source_item(SourceCoverage('scope','modelled','library'))
    g.cover_source_item(SourceCoverage('cot1_scope','modelled','cot1'))
    g.cover_source_item(SourceCoverage('geometry_scope','modelled','t7_adapter_anneal'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import zipfile,xml.etree.ElementTree as ET
    c=Check();g=protocol_graph();t7_duplex()
    c('Typed publication gate',g.publication_problems(),[])
    c('Known adapter core computed from whole orders',T7_ORDERS[0][:-1],revcomp(T7_ORDERS[1]))
    c('Known adapter terminalT typed3prime',[(e.owner,e.polarity)for e in t7_duplex().ligation_ends],[('adapter','3-prime')])
    c('No invented sourceordered5P',g.materials['t7_adapter_stock'].chemical_state['ordered_endmods'],'unassigned; no5P invented')
    c('Sample pool built from24independent preparations',len(g.steps['sample_pool'].inputs),24)
    c('Every source sample is an independent primary input',all(g.materials['s'+str(i)+'_dna'].primary for i in range(1,25)),True)
    c('All actual sample contributions selected not whole-stock consumption',[x.material for x in g.steps['sample_pool'].inputs],['s'+str(i)+'_pool_share_selected'for i in range(1,25)])
    c('WeightedBACpoolusesselectedfractions',g.steps['bac_pool'].inputs[0].material,'bac_pool_shares_selected')
    c('Actual three template aliquots total36ul',g.steps['ivt_allocate'].outputs,('ivt_template_1','ivt_template_2','ivt_template_3'))
    for i in range(1,4):
        k='ivt'+str(i);c('Distinct real IVT template '+k,g.steps[k+'_transcribe'].inputs[0].material,'ivt_template_'+str(i));c('DNase follows same IVT '+k,g.steps[k+'_dnase'].inputs[0].material,k+'_transcribe_product')
    c('IVTs pooled after actual quench',[x.material for x in g.steps['ivt_pool_step'].inputs],['ivt'+str(i)+'_stop_product'for i in range(1,4)])
    c('FreeNTPcleanup follows pooled2ulQC',g.steps['nucaway'].inputs[0].material,'probe_gel_qc_rest')
    c('Probe share leaves remaining preparedstock','probe_share_rest'in g.terminals,True)
    c('ActualC1prewash producedcapturebeads',g.steps['capture'].inputs[1].material,'c1_washed')
    c('Standardeluate neutralized not bisulfitemerged',g.steps['neutralize'].inputs[0].material,'standard_eluate')
    c('PCR uses selected capturealiquot',g.steps['postcapture_pcr'].inputs[0].material,'pcr_template_selected')
    c('Post-capture PCR is typed exact on the inferred PE arms',(g.steps['postcapture_pcr'].kind,g.steps['postcapture_pcr'].geometry.availability),(S.PCR,'exact'))
    c('FinalcaptureSPRIratio not inheritedfrominitiallibraries','ratio/stockformulationunassigned'in g.materials['capture_clean_beads'].label,True)
    c('Postcapture selection state does not inherit initial PEG recipe',g.materials['capture_clean_beads'].chemical_state['physical_stock'],'ActualpostcaptureSPRIallocation; ratio/stockformulationunassigned')
    c('Finalloading preserves pooled remainder',g.steps['load'].inputs[0].material,'loading_selected')
    c('Source Table S1 specifies paired 100-base reads',g.sequencing['library'].read_lengths,
      {'Read 1':100,'Read 2':100})
    c('T7F matches the published forward adapter order',
      t7_transcription_template().strands['T7F'].segs[0].top,T7_ORDERS[0])
    c('The captured and loaded DNA carry the same sample barcode feature',
      [seg.feature for seg in g.materials['standard_eluate'].state.strands['top'].segs if seg.feature],
      [seg.feature for seg in g.materials['library'].state.strands['top'].segs if seg.feature])
    from presentation_audit import Presentation
    markup = render_page()
    before_readout, readout = markup.split('id="sequencing-readout"', 1)
    presentation = Presentation()
    presentation.feed(before_readout)
    presentation.close()
    c('The open route carries the selected library into sequencing before the readout',
      any(group['label'] == g.steps['load'].label
          for _, flow in presentation.open_workflows() for group in flow['groups']), True)
    c('The readout separates the reported 100-base acquisition from archived 93-base alignment records',
      all(text in readout for text in ('paired 100-base', '93 bases', TARGET1_ARCHIVE)), True)
    root=sources_root()/Path(__file__).resolve().parents[1].name
    p=root/'journal.pone.0111756_PMC4214737.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1371/journal.pone.0111756')):
        t=p.read_text();c('Original complete forward order','TAC TAC TAA TAC GAC TCA CTA TAG GGT'in t,True);c('Original complete reverse order','CCC TAT AGT GAG TCG TAT TAG TAG TA'in t,True)
        for title,needle in [('ActualthreeIVTs','three in vitro transcription (IVT) reactions each containing 12 ul'),('Actual2ulpooledQC','a 2 ul aliquot was mixed with gel loading buffer'),('SourceMethodsCot1','40-fold human Cot-1 DNA'),('SeparateResultsCot1','20∶1 concentration of Cot-1')]:c(title,needle in t,True)
    p=root/'journal.pone.0111756_supp_pone.0111756.s005.docx'
    if have(c,Source(p,'https://doi.org/10.1371/journal.pone.0111756.s005')):
        with zipfile.ZipFile(p)as z:
            root=ET.fromstring(z.read('word/document.xml'));ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'};rows=[[''.join(cell.itertext())for cell in row.findall('w:tc',ns)]for row in root.findall('.//w:tr',ns)];row=next(row for row in rows if row[0]=='region 6j');c('OriginalTableS1region6plex/run row',row[:6],['region 6j','3.62','24','24','144','HiSeq 2x100bp'])
    c.report()

# Curator-authored inventories parameterized ONLY by the source's actual24
# independent samples and THREE IVTs. Never enumerate graph keys to cover them.
def declare_page_scope(g):
    sample_targets=(
        'dna','input_qc','water','volume','covaris','shear','repair_inventory',
        'repair_components','end_repair','repair_clean_conditions','repair_clean_beads',
        'repair_clean','tail_inventory','tail_components','a_tail','tail_clean_conditions',
        'tail_clean_beads','tail_clean','annealed_adapter','adapter_take',
        'ligation_inventory','ligation_components','adapter_ligate','library_clean_conditions',
        'library_clean_beads','library_clean','library_qc','pool_quant','pool_share',
    )
    for sample in (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24):
        g.declare_reviewed_scope(tuple(f's{sample}_{target}'for target in sample_targets),
                                'Published main47–50 individual sample library; standard24plex main60/TableS1region6; '+AUTHORITY)
    g.declare_reviewed_scope((
        'sample_pool','bac_stocks','bac_identity_qc','bac_pool_shares','bac_pool_boundary',
        'bac_pool','bac_shear_conditions','bac_shear','bac_repair_inventory',
        'bac_repair_components','bac_end_repair','bac_repair_clean_conditions',
        'bac_repair_clean_beads','bac_repair_clean','bac_tail_inventory','bac_tail_components',
        'bac_a_tail','bac_tail_clean_conditions','bac_tail_clean_beads','bac_tail_clean',
        't7_first','t7_second','t7_adapter_anneal','t7_adapter_take','bac_ligation_inventory',
        'bac_ligation_components','bac_t7_ligate','bac_lig_clean_conditions',
        'bac_lig_clean_beads','bac_lig_clean','t7f','t7f_conditions','t7f_anneal',
        'ivt_template_clean_conditions','ivt_template_clean','ivt_allocate',
        'ivt_pool_step','probe_gel_qc','nucaway_conditions','nucaway','probe_quant','probe_share',
        'cot1_dna','cot1','speedvac','library_heat','library_denature','superase',
        'probe_working_volume','probe_prepare','hyb_buffer','hybridize','c1_raw',
        'c1_prewash_conditions','c1_prewash','capture','capture_wash_room_temp_conditions',
        'capture_wash_room_temp','capture_wash_conditions',
        'capture_wash','naoh','standard_elute','tris','neutralize_conditions','neutralize',
        'capture_clean_conditions','capture_clean_beads','capture_clean','pcr_template',
        'pcr_primer_inventory','pcr_primer_classes','platinum','pcr_dntp','betaine',
        'pcr_conditions','postcapture_pcr','postpcr_clean_conditions','postpcr_clean_beads',
        'postpcr_clean','library_qc','bioanalyzer_condition','bioanalyzer_measure',
        'kapa_qpcr_condition','kapa_qpcr_measure','loading','load','library',
    ),AUTHORITY)
    ivt_targets=('kit_inventory','kit_components','bio_utp','transcribe',
                 'dnase_stock','dnase','edta','heat','stop')
    for reaction in (1,2,3):
        g.declare_reviewed_scope(tuple(f'ivt{reaction}_{target}'for target in ivt_targets),
                                'Published main56: each of three actual12ul-template IVTs; '+AUTHORITY)

PAGE_FILE = 'catch-seq.html'

def render_page():
    from page import head,caveat,table
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from protocol_views import assemble_page,WorkflowSection,SequencingReadout,SourceRead
    from chemistry_validation import check_graph,Status
    g=protocol_graph();g.require_publishable()
    plan = g.sequencing['library']
    overview=(
        '<div class="wrap" data-protocol-complete="true"><h1>CATCH-Seq</h1>'
        '<p>Clone-adapted template capture hybridization enriches genomic DNA libraries with '
        'biotinylated RNA probes transcribed from selected BAC clones.</p>'
        '<p><a href="https://doi.org/10.1371/journal.pone.0111756">Day et al., PLOS ONE (2014)</a> · '
        '<a href="01_catch-seq.html">Research note</a> · <a href="#sequencing-readout">Sequencing readout</a></p>'
    )
    bench_overview = (
        '<h2>Two preparations meet at capture</h2>'
        +table(('Branch','Source-defined preparation','Actual allocation or pool'),(
            ('Sample libraries','QC and shear each genomic sample; repair ends, dA-tail and ligate one inline-barcode adapter set per sample.','24 independent sample inputs are prepared separately before selected balanced contributions form a 2 µg reference capture pool.'),
            ('BAC templates','QC selected BAC stocks, take weighted contributions and physically pool before shearing and T7-adapter ligation.','Unused BAC stocks remain separate; clone number and exact individual masses are unassigned.'),
            ('RNA probes','Anneal source T7F after ligation, clean up and elute 36 µl DNA template.','Three actual 12 µl template allocations feed separate T7 IVTs with biotin-11-UTP.'),
            ('Finish probes','DNase-treat and quench each IVT, then physically pool; remove 2 µl for gel QC and clean with NucAway.','Probe QC and a selected capture-probe share leave untransferred RNA-probe stock.'),
            ('Capture','Hybridize probe and pooled libraries, bind streptavidin C1 beads and wash.','Retain the bead-associated fraction; source capture is enrichment, not perfect target purity.'),
            ('Standard release','Elute with NaOH, transfer to Tris, clean up and amplify for 18–22 cycles.','Keep the standard DNA eluate separate from residual beads and the alternative bisulfite route.'),
            ('Sequence','QC the captured library and select a final loading aliquot.','Unused library and QC fractions have explicit fates; no whole-stock loading is assumed.'),
        ))
    )
    probe_intro = (
        '<p>The 27- and 26-base adapter strands pair across 26 bases, leaving a 3′ T that fits '
        'a dA-tailed BAC fragment. The paper describes annealing the forward adapter oligo '
        'again to make a duplex promoter on a single-stranded BAC template. Three aliquots '
        'of this template produce biotinylated RNA.</p>'
    )
    ligation = workflow_from_protocol_graph(g, 't7f_anneal_product',
                                            stop_steps={'bac_tail_clean'})
    molecules = workflow_panel(ligation, cls='long', caption='Independent BAC-derived capture-probe preparation')
    captured_library = workflow_panel(workflow_from_protocol_graph(
        g, 'library', stop_steps={'s1_tail_clean'},
        omit_unchanged={'s1_library_qc','s1_pool_quant','s1_pool_share','speedvac',
                        'capture_wash_room_temp','neutralize','pcr_template'}),
        cls='long', caption='Label, capture, release and load the amplified genomic library')
    readout = SequencingReadout(
        'library',
        caption='Representative captured genomic DNA with an inline barcode between inferred P5/P7 termini',
        note='Published Table S1 reports paired 100-base HiSeq reads for region 6 after 24-plex '
             'capture. The drawn barcode marks one sample in the pool.',
        reads=(
            SourceRead('Read 1',plan.read_lengths['Read 1'],'Inline sample barcode (bases not printed), then captured genomic sequence from one fragment end','extract_then_include'),
            SourceRead('Read 2',plan.read_lengths['Read 2'],'Captured genomic sequence from the opposite fragment end','include'),
        ),
        after_html=(
            '<p>The study demultiplexed inline barcodes from FASTQ before removing bordering '
            'adapter sequence. The paper does not print the barcode bases or width; the drawing '
            'places it at the start of Read 1 next to the PE Read 1 arm (inferred).</p>'
            '<p>The chromosome 11 comparison archives aligned DNA reads. NCBI reports 93 bases '
            'per archived record for the CATCH-Seq sample; the archive does not show which bases '
            f'were removed before alignment. <a href="{TARGET1_ARCHIVE}">NCBI SRR1313342</a></p>'
        ),
    ).render(g)
    conditions=('<h2>Capture conditions</h2>'
        +table(('Item','Source-defined scope'),(
            ('Reference hybridization','24-plex standard library pool, 2 µg; nominal 104 µl reaction, 65°C for 24–60 hours.'),
            ('Cot-1 wording','Methods prescribe 40-fold Cot-1. Results describe a typical 20:1 ratio and a 2.5–20-fold comparison series. The model selects the Methods reference and preserves these different scopes.'),
            ('Bead scaling','The source gives 35 µl C1 beads per 52 µl reference reaction. Exact execution/scaling for the selected 104 µl workflow remains unassigned.'),
        ))
        +caveat('The nominal hybridization recipe retains its probe-volume and inhibitor-addition wording without silently normalizing volumes. '
                'Reference doses, historical sample-specific optimizations and the differing Cot-1 Results conditions are not claimed to be identical.')
    )
    claims=check_graph(g)
    audit=('<h2>Molecular validation scope</h2>'+table(('Claim status','Computed count'),tuple((s.value,str(sum(c.status==s for c in claims)))for s in Status))
           +'<p>The expanded workflow has all 24 sample preparations and three IVTs, including every QC allocation, warning and terminal fate. '
           'The repeated source inventory is parameterized by those source-declared counts, not inferred by scanning graph nodes.</p>')
    return assemble_page(g,[head('CATCH-Seq — BAC-derived RNA probes and targeted DNA capture'),overview,
        '<h2>Build the BAC probe template</h2>', probe_intro, molecules,
        '<h2>Recover and amplify the captured library</h2>',
        '<p>After separate ligations, the pooled libraries hybridize to the RNA probes. '
        'Streptavidin retains probe-bound DNA during the washes. Alkaline elution releases '
        'the barcoded DNA for amplification.</p>', captured_library,
        '<details><summary>Complete 24-sample preparation, validation warnings and material fates</summary>',
        WorkflowSection('Complete source-qualified workflow'), '</details>',
        readout,
        '<p>The model follows the Methods’ 40-fold Cot-1 reference. The Results describe '
        'a typical 20:1 ratio and a 2.5–20-fold comparison series.</p>',
        '<details><summary>Capture conditions and preparation inventory</summary>',
        bench_overview, conditions, audit, '</details></div>'])

if __name__=='__main__':selftest()
