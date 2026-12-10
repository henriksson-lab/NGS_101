from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import Scene,Segment,Construct,MolecularState,Workflow,duplex_rows,feature,workflow_from_protocol_graph,workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRPrimer
from page import head,info
import seqprimers as sp
PAGE_FILE='chem.html'

class Operations:
    def __init__(self,g):self.g=g
    def op(self,key,x,label,reagent=None,state=None,chemical_state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
        g=self.g;inputs=[(x,R.TEMPLATE)]
        if reagent:
            y=g.input(key+'_condition',reagent,reagent_kind);inputs.append((y,reagent_role))
        y=g.product(key+'_out',label+'; preparation includes unremoved companion species',x.kind,state=state if state is not None else x.state,chemical_state=chemical_state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=kind is not S.GENERIC);return y
    def join(self,key,inputs,label,state=None,chemical_state=None,kind=S.POOL,extras=(),outkind=K.MOLECULAR,geometry=None):
        g=self.g;y=g.product(key+'_out',label+'; reaction components remain until an explicit separation',outkind,state=state,chemical_state=chemical_state)
        g.react(key,label,kind,tuple((x,R.TEMPLATE if i==0 or kind is S.POOL else R.STRUCTURAL) for i,x in enumerate(inputs))+tuple(extras),(y,),geometry=geometry);return y
    def clean(self,key,x,label):
        g=self.g;z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Source physically retained fraction: '+label,x.kind,state=x.state)
        w=g.product(key+'_removed','Source physically removed fractions; exact composition/purity unassigned',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Only the source physical separation; no perfect selectivity asserted.');return y
    def split(self,key,x,label,other_label,other=Disposition.UNRESOLVED):
        g=self.g;y=g.product(key+'_production',label,x.kind,state=x.state)
        z=g.product(key+'_other',other_label,x.kind,state=x.state)
        g.react(key,'Source physical allocation: '+label,S.SPLIT,((x,R.TEMPLATE),),(y,z));g.terminals[z.id]=Terminal(z.id,other,other_label);return y,z
    def qc(self,key,x,label):
        g = self.g
        source = 'Published PMC4914102 Methods, library preparation and sequencing, lines 67–71'
        retained = g.product(key+'_production', 'Production stock for lane pooling', x.kind, state=x.state)
        aliquot = g.product(key+'_assay', label, K.QC, state=x.state)
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (retained, aliquot),
                changes_molecule=False, source=source)
        analyzer = g.input('fragment_analyzer_instrument', 'Fragment Analyzer', K.CONDITION,
                           source=source)
        sized = g.product('fragment_analyzer_result', 'Measured library fragment-size distribution',
                          K.QC, source=source)
        g.react('measure_fragment_sizes', 'Measure fragment sizes on the analytical aliquot',
                S.GENERIC, ((aliquot, R.TEMPLATE), (analyzer, R.CONDITION)), (sized,),
                changes_molecule=False, source=source)
        g.mark_terminal(Terminal(sized.id, Disposition.QC, 'Analytical material outside the pooled library.'))
        g.declare_reviewed_scope((analyzer.id, 'measure_fragment_sizes', sized.id), source)
        return retained
    def opaque(self,key,x,label):
        g=self.g;y=g.product(key+'_out',label,K.MOLECULAR)
        g.react(key,label,S.MAGIC,((x,R.TEMPLATE),),(y,),reason='Selected originals establish this operational continuation; full molecular inventory/geometry remains unassembled.');return y

def finish(g,x,readout):
    g.sequence(x,SequencingPlan(acquired_roles=('Read 1',), read_lengths={'Read 1': 150},
                               read_uses={'Read 1': 'extract_then_include'},
                               limitation=readout + ' The published analysis checks the orientation '
                               'of the target-primer sequence and hairpin relative to the 12-base '
                               'barcode before compiling target consensus sequences.'))
    g.declare_reviewed_scope(REVIEWED_TARGETS,SOURCE)
    g.add_source_item(SourceItem(
        'native_target_assignments', 'Native target/primer and sample index assignments',
        'Published Supplementary Table S1 supplies distinct hairpin variants and TP_4 orders. '
        'The modeled TP_4 uses the standard GG forward body; native target mixtures and '
        'sample-to-index assignments remain open.'))
    g.add_source_item(SourceItem(
        'native_read_register', 'Selected full-run primer and acquisition assignment',
        'Published Methods list MiSeq and HiSeq 2500 with alternative layouts. The TP_4 '
        'contact views support a conditional product. The actual sample schedule and occupied '
        'read and index contacts remain open.'))
    return g

def render_page():
    from model_completeness import markup

    graph = protocol_graph()
    plan = graph.sequencing[ENDPOINT]
    source = "https://doi.org/10.1093/nar/gkw224 (Supplementary Table S1)"
    primers = (
        sp.custom("Read 1", "Table S1 sequencing primer", il.TRUSEQ_READ1, source),
        sp.custom("Index 1 (i7)", "Table S1 index primer", il.INDEX1_PRIMER, source),
    )
    final = graph.materials[ENDPOINT].state
    umi, = (span for span in sp.feature_spans(final, primers, plan.read_lengths)
            if span.read == 'Read 1' and span.feature == UMI)
    start = graph.materials['dna'].state
    route = Workflow(MolecularState('INFERRED — human TP_4 target on hg19', tuple(duplex_rows(start))),
                     track_graph=False)
    for key, title, caption in (
        ('barcode_pcr_out', 'Target-specific copying adds the molecular barcode',
         'The forward hairpin primer contributes the 12-base barcode and its adjacent stem. '
         'The forward and reverse primers supply the PCR2 contacts.'),
        ('library_pcr_out', 'A second PCR completes the library arms',
         'The PCR2 reverse primer adds the sample index and P7 arm. The modeled index member is unassigned.'),
        (ENDPOINT, 'Purified copies enter the multiplexed lane pool',
         'AMPure recovery retains an amplicon-size-dependent fraction. Size checking uses a separate aliquot.'),
    ):
        route.react(title, duplex_rows(graph.materials[key].state), name=title, note=caption)
    return "\n".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        markup(graph),
        '<p>The preview follows the TP53 amplicon TP_4, which Table S1 assigns to the '
        'plasma five-target panel used to measure spiked tumor DNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.diagram(final, primers,
                   caption='INFERRED — standard-GG TP_4 library with a candidate i7 contact'),
        info(f'The insert uses the <a href="{TP4_REFERENCE_URL}">hg19 reference interval</a> '
             'specified in Table S1. The sample genotype and index member remain open.'),
        sp.read_spec_table((
            sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                         f'Bases {umi.cycles} carry the molecular barcode. The following primer-derived '
                         'sequence orients the read. Reads from the target with the same barcode support a consensus.',
                         'extract_then_include'),
        ), plan.limitation),
        '<p>The six-base sample index is a separate physical feature of the PCR2 product. '
        'Its acquisition and the exact TP_4 run mode remain open.</p>',
        '<h2>From the plasma TP_4 target to the indexed amplicon</h2>',
        workflow_panel(route),
        '<details><summary>Full selected TP_4 preparation and sizing aliquot</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)), '</details>',
        '<details><summary>Conditional TP_4 primer contacts</summary>',
        tp4_readout(final, primers),
        '</details>',
        '<details><summary>Hairpin and target source limits</summary>', info(LIMIT),
        '</details></main>',
    ))


from chemdraw import revcomp
from hairpin import Hairpin
from checks import Source,have
from storage import sources_root
import illumina as il
TITLE='SiMSen-Seq — source hairpin-protected molecular barcoding'
SOURCE='PublishedPMC4914102 Methods65–75/Results79–93/Fig1; TableS1File008workbook universalprimers andTP4row,File006SIcaptions'
LIMIT='Private incomplete source model. Source N12 is a molecular identifier and six-basePCRindex identifies samples. Hairpin stem complementarity is computed,not thermal folding probability or perfectmisprimingprotection. Maintext74.0±0.3°C versusFig1caption70.01±0.24°C hairpinTm remains a visible source discrepancy; no value chosen for a calculation. StandardGGprimerinventoryisnotalltargetprimers:TableS1SMA1/SMA4lackGGandSMA2hasGGG;fullvariantorders/allocationunassembled. Complete target mixtures and read-primer landing remain unassigned. Table S1 target-specific orders and their sample allocation are required before extending the modeled TP_4 contact to another target.'
ENDPOINT='loading_production'
STEM='GGACACTCTTTCCC'
ADAPTER='GG'+il.TRUSEQ_READ1
TAIL=revcomp(STEM)
UMI=feature('simsen.molecule','umi','random',note='SourceN12molecularbarcode;consensusfamiliesarecomputational,notphysicalone-to-oneyieldguarantee')
INDEX=feature('simsen.sample','sample_index','unknown',note='Source6ntPCRsampleindex;memberunassigned')
@dataclass(frozen=True)
class StandardProtectedPrimer:
    target:str
    barcode:str='N'*12
    def __post_init__(self):
        if not self.target or set(self.target)-set('ACGT') or len(self.barcode)!=12 or set(self.barcode)-set('ACGTN'):raise ValueError('SourceDNA targetarm and12base molecularbarcode required')
        Hairpin('sourcehairpinsequence',self.sequence,14,len(self.target))
    @property
    def sequence(self):return ADAPTER+self.barcode+'AT'+TAIL+self.target
    def hairpin(self):return Hairpin('sourceconditionalstem',self.sequence,14,len(self.target))

def primer_inventory():
    sc=Scene();sc.strand('source',[Segment('sourceGGstabilizer','GG'),Segment('sourceadapterbody',il.TRUSEQ_READ1),Segment('sourceN12moleculebarcode','N'*12,placeholder=True,feature=UMI),Segment('forcedmismatchdestabilizer','AT'),Segment('complementarystem',TAIL),Segment('unassembledtargetarm','[source target primer]',placeholder=True)],label='SourceTableS1standardGGforwardcomponentexample;otherstabilizervariants/wholemanufacturedtargetoligounassembled')
    return sc

def sample_primer():
    return Construct([Segment('P7',il.P7),Segment('source6ntsampleindex','N'*6,placeholder=True,feature=INDEX),Segment('sourcePCRarm','GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT')])

TP4_FORWARD = "AGACCTCAGGCGGCTCATAG"
TP4_REVERSE = "GTGGAAGGAAATTTGCGTGTGGA"
TP4_LENGTH = 88
# UCSC hg19 chr17:7,578,173–7,578,260, plus strand. The two terminal
# primer footprints match the Table S1 TP_4 orders in the expected orientation.
TP4_REFERENCE_URL = (
    "https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr17;start=7578172;end=7578260"
)
TP4_REFERENCE_INTERIOR = "GGCACCACCACACTATGTCGAAAAGTGTTTCTGTCATCCAAATAC"
REVERSE_ARM = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"


def tp4_geometry():
    target = Construct([
        Segment('TP_4 forward site', TP4_FORWARD),
        Segment('Inferred hg19 TP_4 interior', TP4_REFERENCE_INTERIOR, inferred=True),
        Segment('TP_4 reverse site', revcomp(TP4_REVERSE)),
    ], name='Table S1 TP_4 target on hg19')
    barcoding = PCRGeometry.exact(
        target, PCRPrimer('TP_4 protected forward', StandardProtectedPrimer(TP4_FORWARD).sequence,
                          len(TP4_FORWARD)),
        PCRPrimer('TP_4 reverse', REVERSE_ARM + TP4_REVERSE, len(TP4_REVERSE)),
        statement='Table S1 TP_4 plus the standard universal primer bodies. The physical example assumes the standard GG forward ordering.',
    )
    barcode_product = Construct([
        *primer_inventory().strands['source'].segs[:-1],
        *target.segments,
        Segment('copied reverse universal arm', revcomp(REVERSE_ARM)),
    ], name='Representative TP_4 barcoded duplex')
    library = PCRGeometry.exact(
        barcode_product,
        PCRPrimer('Illumina forward', il.NEBNEXT_UNIVERSAL_PRIMER, len(il.TRUSEQ_READ1)),
        PCRPrimer('Indexed reverse', il.P7 + 'N' * 6 + REVERSE_ARM, len(REVERSE_ARM)),
        statement='The PCR2 primers bind to the arms introduced by PCR1. The sample index remains unassigned.',
    )
    return barcoding, library

def tp4_final_library(barcoded):
    forward_prefix = il.NEBNEXT_UNIVERSAL_PRIMER[:-len(il.TRUSEQ_READ1)]
    return Construct((
        Segment("Forward PCR2 library extension", forward_prefix, inferred=True),
        *barcoded.segments[1:],
        Segment("Sample index complement", "N" * 6, placeholder=True,
                feature=INDEX, inferred=True),
        Segment("P7 complement", revcomp(il.P7), inferred=True),
    ), name="Representative indexed TP_4 duplex")


def tp4_readout(final, primers):
    return sp.section(final, primers, heading="Reference read and index contacts on TP_4",
                      required_roles=(), show_read_content=False,
                      intro="The printed primers pair to the derived TP_4 product. "
                            "The stated production schedules both acquire Read 1 for 150 bases. "
                            "Whether the representative pool also acquired Read 2 and its "
                            "sample-index cycles remains open.")


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);o=Operations(g)
    barcoding, library = tp4_geometry()
    x=g.input('dna','Selected TP_4 interval from the published pooled plasma DNA panel',
              K.MOLECULAR, state=barcoding.template, primary=True, inferred=True,
              source=SOURCE + '; TP_4 interior from the plus-strand hg19 reference: ' + TP4_REFERENCE_URL)
    f=g.input('forward','Sourcehairpin-protectedforwardprimerpool;shownstandardGGcomponentexampleonly,SMAnoGG/GGGvariantsandactualpanelallocationunassembled',K.OLIGO,state=primer_inventory())
    r=g.input('reverse', 'Reverse target primer inventory, inferred complete TP_4 component shown',
              K.OLIGO, state=Construct((
                  Segment('published reverse universal arm', REVERSE_ARM, inferred=True),
                  Segment('published TP_4 target region', TP4_REVERSE),
              )), source=SOURCE)
    ap=g.input('accuprime','Actual source0.2UAccuPrimeTaqHighFidelity',K.CATALYST)
    ab=g.input('accuprime_buffer','Actual1xAccuPrimePCRBufferII contributions; internal nucleotide/formulation inventory unassembled',K.MOLECULAR)
    x=o.join('barcode_pcr',(x,f,r),'AccuPrime3cyclebarcoding,98°C10s/62°C6min/72°C30s after98°C3min;newDNAcopiescarrysourcebarcodewhileoriginaltemplates/reagentsremain',kind=S.PCR,extras=((ap,R.CATALYST),(ab,R.STRUCTURAL)),
             state=library.template,geometry=barcoding)
    x=o.op('dilute_protease',x,'Add20µLTE/protease30ngperµL;65°C15mindigestsTaq,not physicalDNAcleanup','Actual20ulTE/protease contribution; sourcefinal30ngperul protease, not a new independent dose',kind=S.DEPROTEINIZATION,reagent_kind=K.CATALYST,reagent_role=R.CATALYST)
    x=o.op('inactivate',x,'95°C15mininactivatesprotease; fragments/unusedprimers/barcodedcopiesremain','Source95C15min physical conditions',kind=S.THERMAL_TREATMENT)
    x,rest=o.split('pcr2_allocate',x,'Source10µLbarcodingreactiontransferinto40µLPCR2','Otherbarcodingreactionaftertransfer;laterfateunassigned')
    f=g.input('illumina_f','PublishedIlluminaforwardPCRprimer',K.OLIGO,state=Construct([Segment('sourceprimer',il.NEBNEXT_UNIVERSAL_PRIMER)]))
    r=g.input('illumina_r','PublishedP7/six-baseindex/universalreversearmprimer;memberunassigned',K.OLIGO,state=sample_primer())
    q5=g.input('q5_supplies','Actual source Q5HotStartHighFidelityMasterMix contribution for final1xPCR; stock volume/packaging unassigned',K.MOLECULAR)
    qp=g.product('q5_enzyme','Polymerase component of same actual Q5 supply',K.CATALYST);qn=g.product('q5_nucleotides','Copresent nucleotide component of same Q5 supply',K.MOLECULAR);qb=g.product('q5_buffer','Buffer component of same Q5 supply',K.CONDITION)
    g.react('q5_components', 'View co-present components of the same Q5 Master Mix; exact formulation unassigned', S.GENERIC,
            ((q5,R.TEMPLATE),), (qp,qn,qb), changes_molecule=False)
    x=o.join('library_pcr',(x,f,r),'Q5HotStartPCR18–30cyclesaddscompleteIlluminalibraryarms;source80→72→76°Cslowramp,notidenticalbarcodingcycleprogram',kind=S.PCR,extras=((qp,R.CATALYST),(qn,R.STRUCTURAL),(qb,R.CONDITION)),outkind=K.LIBRARY,geometry=library,state=tp4_final_library(library.template))
    x,rest=o.split('clean_allocate',x,'Source36µLPCR2productforpurification','OtherPCR2materialnotforcedintocleanup')
    x=o.clean('ampure',x,'Source0.83–1.0xAMPuredependingampliconlength;20µLTEelution')
    x = o.qc('fragment_analyzer', x, 'Separate Fragment Analyzer analytical sizing aliquot')
    peers = g.input('other_samples', 'Other prepared libraries for full-run lane multiplexing; '
                    'batch membership and normalization procedure unassigned', K.LIBRARY)
    x = o.join('pool', (x, peers), 'Multiplex the full-run libraries per lane',
               kind=S.POOL, outkind=K.LIBRARY, state=x.state)
    source = 'Published PMC4914102 Methods, library preparation and sequencing, line 71'
    device = g.input('sequencing_platform', 'Illumina MiSeq or HiSeq 2500',
                     K.CONDITION, source=source)
    loading = g.product(ENDPOINT, 'Full-run library pool submitted for sequencing',
                        K.LIBRARY, state=x.state)
    g.react('loading', 'Submit the multiplexed lane pool for sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (device, R.CONDITION)), (loading,),
            changes_molecule=False, source=source)
    g.declare_reviewed_scope((device.id,), source)
    return finish(g, loading, 'Full-production sequencing was on MiSeq or HiSeq 2500 in single- '
                  'or paired-end 150-base mode. The representative TP_4 pool is not assigned '
                  'to one of those modes. Neither index read nor Read 2 is assigned for this pool. Some libraries were checked separately with '
                  'low-depth MiSeq Nano Kit v2 single-end 150-base sequencing. Consensus '
                  'calling does not physically alter library DNA.')



# Literal independently reviewed inventory: published main67-69 and TableS1.
# Full variant/target/product geometry remains behind original unassembled.
REVIEWED_TARGETS=tuple('dna forward reverse accuprime accuprime_buffer barcode_pcr dilute_protease_condition dilute_protease inactivate_condition inactivate pcr2_allocate illumina_f illumina_r q5_supplies q5_components library_pcr clean_allocate ampure_selection ampure fragment_analyzer other_samples pool pool_out loading loading_production'.split())

def selftest():
    from checks import Check
    c=Check();p=StandardProtectedPrimer(TP4_FORWARD);h=p.hairpin();g=protocol_graph()
    c('Source PCR reactions are typed',(g.steps['barcode_pcr'].kind,g.steps['library_pcr'].kind),(S.PCR,S.PCR))
    c('Q5 nucleotides derive from actual same stock',g.steps['q5_components'].outputs,('q5_enzyme','q5_nucleotides','q5_buffer'))
    c('Library stock handoff preserves library class',g.materials['fragment_analyzer_production'].kind,K.LIBRARY)
    c('Source declares PCR2 products sequencer-ready',g.materials['pool_out'].kind,K.LIBRARY)
    target = g.materials['dna'].state
    c('TP_4 reference has the published amplicon length', len(target), TP4_LENGTH)
    c('Native target and run obligations remain open', g.publication_problems(), [
        "authoritative source item 'native_target_assignments' is not accounted for",
        "authoritative source item 'native_read_register' is not accounted for",
    ])
    c('Sourcehairpinrightstemcomputedfromleft',h.right_stem,revcomp(h.left_stem))
    c('Sourcehairpintargetarmremainsoutsidefold',h.overhang_3,p.target)
    c('BarcodeandATretainedinhairpinloop',h.loop.endswith('N'*12+'AT'),True)
    c.raises('Wrongbarcodewidthrejected',lambda:StandardProtectedPrimer('ACGT','N'*11))
    c('ProteasedigestiondoesnotdiscardPCR1DNA',g.steps['inactivate'].inputs[0].material,'dilute_protease_out')
    c('PCR2receivesactualtransferredfraction',g.steps['library_pcr'].inputs[0].material,'pcr2_allocate_production')
    c('PCR2leftovernotdiscardedbyassumption',g.terminals['clean_allocate_other'].disposition,Disposition.UNRESOLVED)
    c('Pooldoesnotreceiveanalyticalsizealiquot',g.steps['pool'].inputs[0].material,'fragment_analyzer_production')
    src=Source(sources_root()/'simsen-seq__10.1093+nar+gkw224'/'nar_gkw224_supp_gkw224_Supplementary_Data_nar-03291-met-g-2015-File008.xlsx.txt','PublishedTableS1universalforward/hairpin/targetTP4rows')
    if have(c,src,label='Sourcehairpincomponenttranscription'):
        t=src.path.read_text();c('Wholegenericforwardbodymatchesoriginal',ADAPTER+'N'*12+'AT'+TAIL+'-fwd target primer' in t,True)
        row = next(x for x in t.splitlines() if x.startswith('TP_4\t')).split('\t')
        c('Selected forward target matches the Table S1 row', p.target, row[11])
        c('Selected reverse target matches the Table S1 row', TP4_REVERSE, row[12])
        c('Selected target is in the published plasma panel', row[5], 'x')
        c('Universal reverse arm occurs in Table S1', REVERSE_ARM in t, True)
    c('Incompletegeometrynopublicpromotion',g.publishable,False);c.report()
