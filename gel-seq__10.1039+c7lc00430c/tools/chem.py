"""Source-local bounded partial model; no inherited kit recipe or finished library claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass
from chemdraw import Construct, Scene, Segment, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from pcr import PCRGeometry, PCRPrimer
from protocol_views import render_annotations
from page import head,info
PAGE_FILE='chem.html'

def unknown(label):return Construct([Segment(label,'[unassembled]',placeholder=True)])
def cleanup(g,key,x,label,procedure,state=None):
    sel=g.input(key+'_selection',procedure,K.SELECTION)
    kept=g.product(key+'_kept',label,K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Physically separated '+key+' rejects',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste))
    g.discard(waste,'Source-described physical separation; purity and quantitative recovery are not assumed')
    return kept

def aliquot(g,key,x,label):
    chosen=g.product(key+'_chosen',label,K.MOLECULAR)
    rest=g.product(key+'_remainder','Untransferred '+key+' material',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(chosen,rest))
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source aliquot remainder fate is not specified in the inspected section; no disposal inferred'))
    return chosen

def render_page():
    g=protocol_graph()
    return '\n'.join([head(TITLE),'<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="'+NOTE+'">Research notes</a></p>',
        info('Private incomplete source model. '+LIMIT),
        info(f'<a href="{ESI}">Published supplementary sequencing methods</a> report MiSeq v3, at least 50 Read 1 cycles and two 8-cycle index reads.'),detail(),
        ''.join(f'<h2>{label}</h2>' + workflow_panel(workflow_from_protocol_graph(g, endpoint))
                for label, endpoint in ENDPOINTS),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW), '</main>'])

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Historical Nextera XT workflow remains a required source', g.publication_problems(),
      ["authoritative source item 'unassembled_source' is not accounted for"])
    c('Private preview has no completion marker','data-protocol-complete=' in render_page(),False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/SOURCE_FILE
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for seq in TRANSCRIBED:c('Original transcription '+seq,seq.upper() in source,True)
    else:c.skip('Source transcription','External original unavailable')
    source_checks(c,g)
    c.report()
import rt
TITLE='Gel-seq — pre-separation RT and independent genomic/cDNA branches'
NOTE='01_gel_seq.html'
SOURCE='Published LabChip2017 VOR DOI10.1039/c7lc00430c; institutional qt4120h56x.pdf pp2620–2624'
LIMIT = ('The two fractions generate independent libraries. The RT diagram shows an '
         'inferred primer-derived cDNA interval. The historical Nextera XT Rev E chemistry, '
         'exact historical SMART-Seq reagent sequences and full library geometry remain open. '
         'The primer companion view shows a conditional copied SMART duplex.')
ESI = 'https://www.rsc.org/suppdata/c7/lc/c7lc00430c/c7lc00430c1.pdf'
SOURCE_FILE='qt4120h56x.pdf.txt'
RANDOM_PRIMER=rt.SMART_HANDLE+'AC'+'N'*6
TRANSCRIBED=(RANDOM_PRIMER,)
ENDPOINTS = (('Genomic DNA library', 'genomic_loading'), ('Transcript-derived library', 'transcript_loading'))


def random_primer_segments():
    return [Segment('Source SMART priming handle', RANDOM_PRIMER[:-6]),
            Segment('Random priming hexamer', 'N' * 6, placeholder=True)]

def primer_iia_reference():
    """Compute local matches for the published substitute on a copied SMART duplex."""
    template = Construct([
        *random_primer_segments(),
        Segment('Transcript and switch junction', 'X' * 24, placeholder=True),
        Segment('Assumed copied SMART switch window', revcomp(rt.SMART_HANDLE), inferred=True),
    ], name='Conditional duplex of a random-primed switched cDNA')
    primer = PCRPrimer('Published custom Primer II A reference', rt.SMART_HANDLE,
                       len(rt.SMART_HANDLE))
    return PCRGeometry.symmetric(
        template, primer,
        statement='The named reference primer binds the shared SMART ends if the switched '
                  'cDNA has already been copied. The 2017 kit oligo and first copying '
                  'events in the recovered hybrid preparation remain unresolved.')



@dataclass(frozen=True)
class GelFraction:
    population:str
    position:str
    def __post_init__(self):
        expected={'genomic DNA':'low-density loading boundary','RNA/cDNA hybrids':'high-density interface'}
        if self.population not in expected or self.position!=expected[self.population]:raise ValueError('Only the two source-described retention populations/positions are represented')
    def scene(self):
        sc=Scene();sc.strand('population',[Segment(self.population,'[variable '+self.population+']',placeholder=True)],label=self.population+' at '+self.position)
        sc.note('population','Source-declared enrichment/retention; no assertion of perfect separation or quantified diffusion')
        return sc
G=GelFraction('genomic DNA','low-density loading boundary')
C=GelFraction('RNA/cDNA hybrids','high-density interface')

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells=g.input('cells','100–1000 intact cells in source diluted SMART-Seqv4 lysis buffer',K.BIOLOGICAL,primary=True)
    lys=g.input('lysis','SMART-Seqv4 lysis/RNase inhibitor;72°C3min',K.CONDITION)
    lysate=g.product('lysate','Coexisting genomic DNA and cellular RNA after lysis',K.MOLECULAR)
    g.react('lyse','Lyse cells while limiting genomic DNA shearing',S.GENERIC,((cells,R.TEMPLATE),(lys,R.CONDITION)),(lysate,),changes_molecule=False,reason='Physical cell lysis; no purification or DNA amplification is inferred')
    primer = g.input('rt_primers', '3′ SMART-Seq CDS Primer II A', K.OLIGO)
    random_primer = g.input('random_rt_primer', 'Source random hexamer with SMART handle',
                            K.OLIGO, state=Construct(random_primer_segments()))
    rt_scene = Scene()
    rt_scene.strand('local cDNA', [*random_primer_segments(),
                                  Segment('Unknown copied transcript', 'N', placeholder=True,
                                          inferred=True)],
                    label='INFERRED — cDNA from the random-primed subpopulation')
    tso=g.input('tso','Source SMART-Seqv4 oligos; polymers unassembled',K.OLIGO)
    enzyme=g.input('reverse_transcriptase','SMARTScribe;42°C90min then70°C10min',K.CATALYST)
    mixed=g.product('mixed','Genomic DNA and RNA/cDNA hybrid populations before separation',K.MOLECULAR,state=rt_scene)
    g.react('rt', 'INFERRED — local cDNA interval after reverse transcription',
            S.REVERSE_TRANSCRIPTION, ((lysate,R.TEMPLATE),(primer,R.STRUCTURAL),
             (random_primer,R.STRUCTURAL),(tso,R.STRUCTURAL),(enzyme,R.CATALYST)), (mixed,),
            reason='The source also uses CDS priming and template switching. The diagram does '
                   'not assign all cDNA structures; genomic DNA remains in the sample.')
    gel=g.input('gel_device','Source4%T/3%C low-density and30%T/5%C high-density polyacrylamide layers;210V30min',K.SELECTION)
    gdna=g.product('gdna_gel','Excised genomic-DNA-containing gel region',K.MOLECULAR,state=G.scene(),chemical_state=G)
    cdna=g.product('cdna_gel','Separate excised RNA/cDNA-hybrid gel region',K.MOLECULAR,state=C.scene(),chemical_state=C)
    rejected=g.product('gel_reject','Uncollected gel/buffer regions',K.WASTE)
    g.react('separate','Electrophorese then excise two spatially distinct source fractions',S.SELECTION,((mixed,R.TEMPLATE),(gel,R.SELECTION)),(gdna,cdna,rejected));g.discard(rejected,'Physical gel-region collection boundary; retained fractions are not assumed pure')
    recovered={}
    for key,x,volume in (('genomic',gdna,40),('transcript',cdna,80)):
        soak=g.input(key+'_soak',str(volume)+'µl water;crush/soak37°C8–12h',K.CONDITION)
        soluble=g.product(key+'_soaked','Eluted '+key+' nucleic acids mixed with gel fragments',K.MOLECULAR,state=x.state)
        g.react(key+'_elution','Diffuse nucleic acids out of excised/crushed gel',S.EXTRACTION,((x,R.TEMPLATE),(soak,R.CONDITION)),(soluble,))
        recovered[key]=cleanup(g,key+'_filter',soluble,'Gel-filtered '+key+' fraction','8µm mesh filter;2600RCF5min',state=soluble.state)
    protease=g.input('protease','Qiagen protease0.9AU/ml;50°C15min then70°C15min',K.CATALYST)
    deproteinized=g.product('deproteinized','Genomic DNA plus proteolysis products; nucleosomes depleted, not physically purified by protease',K.MOLECULAR)
    g.react('deproteinize','Proteolyse genomic fraction before NexteraXT',S.DEPROTEINIZATION,((recovered['genomic'],R.TEMPLATE),(protease,R.CATALYST)),(deproteinized,))
    gcon=g.product('gdna_concentrated','5µl concentrated genomic fraction, including nonvolatile proteolysis products',K.MOLECULAR)
    water=g.product('genomic_water','Evaporated water fraction',K.WASTE)
    vacuum=g.input('vacuum','Source vacufuge; do not equate concentration with DNA purification',K.CONDITION)
    g.react('genomic_concentration','Reduce genomic sample volume to5µl',S.CLEANUP,((deproteinized,R.TEMPLATE),(vacuum,R.CONDITION)),(gcon,water));g.discard(water,'Water physically evaporated; proteins/reaction products not assumed removed')
    tcon=g.product('cdna_concentrated','10µl concentrated RNA/cDNA fraction',K.MOLECULAR,
                   state=recovered['transcript'].state)
    twater=g.product('transcript_water','Evaporated transcript-fraction water',K.WASTE)
    g.react('transcript_concentration','Reduce RNA/cDNA sample volume to10µl',S.CLEANUP,((recovered['transcript'],R.TEMPLATE),(vacuum,R.CONDITION)),(tcon,twater));g.discard(twater,'Only water removal claimed')
    single=g.input('pcr_primer','Source PCRPrimerIIA12µM, one declared species; full polymer unassembled',K.OLIGO)
    stock = g.input('pcr_mix', 'Prepared 2× KAPA SYBR Fast qPCR master mix', K.MOLECULAR)
    poly = g.product('pcr_polymerase', 'Polymerase supplied by the KAPA master mix', K.CATALYST)
    dntps = g.product('pcr_nucleotides', 'Nucleotides from the same master mix', K.MOLECULAR)
    dye = g.product('pcr_dye', 'SYBR dye from the same master mix', K.MOLECULAR)
    mix_buffer = g.product('pcr_buffer', 'Buffer contribution from the master mix', K.CONDITION)
    g.react('pcr_mix_inventory', 'Track the constituents of the one prepared master mix',
            S.GENERIC, ((stock, R.TEMPLATE),), (poly, dntps, dye, mix_buffer),
            changes_molecule=False)
    water = g.input('qpcr_water', 'Water added to the qPCR reaction', K.CONDITION)
    amplified=g.product('amplified_cdna','Amplified cDNA plus unassigned original RNA and reaction-material fractions',K.MOLECULAR)
    g.react('cdna_pcr','Amplify cDNA for 20–30 cycles before Nextera XT',S.PCR,((tcon,R.TEMPLATE),(single,R.STRUCTURAL),(poly,R.CATALYST),(dntps,R.STRUCTURAL),(dye,R.STRUCTURAL),(mix_buffer,R.CONDITION),(water,R.CONDITION)),(amplified,),
        geometry=PCRGeometry.unavailable(tcon.state,symmetric_species=True,reason='The recovered input is a hybrid preparation. The actual Primer II A '
                        'ordering and first-cycle copying are unresolved. The companion view '
                        'checks both contacts on a conditional copied SMART duplex.'))
    reference = primer_iia_reference()
    g.annotate(DetailView(tcon.id, 'INFERRED — Primer II A contacts on a copied SMART reference',
                          reference.statement, state=reference.rows()))
    clean=cleanup(g,'cdna_purified',amplified,'AMPure-recovered amplified cDNA; carryover unquantified','SMART-Seq v4 manual section V.C: AMPure XP retention, ethanol washes and elution; exact scaled allocations unassigned')
    for branch, material in (('genomic', gcon), ('transcript', clean)):
        kit = g.input(branch + '_xt_kit', 'Nextera XT library kit for half-volume reactions',
                      K.CONDITION)
        prepared = g.product(branch + '_library', f'Independent {branch} Nextera XT library',
                             K.LIBRARY)
        g.react(branch + '_xt_prep', f'Construct the {branch} Nextera XT library',
                S.MAGIC, ((material, R.TEMPLATE), (kit, R.CONDITION)), (prepared,),
                reason='The source explicitly delegates the half-volume library reactions '
                       'to the Rev E guide. Exact kit operations and reagent polymers remain open.')
        loading = g.product(branch + '_loading', f'{branch.title()} sequencing contribution', K.LIBRARY)
        remainder = g.product(branch + '_library_stock', 'Unassigned untransferred library stock',
                              K.LIBRARY)
        g.react(branch + '_load_allocate', 'Allocate the prepared library for sequencing',
                S.SPLIT, ((prepared, R.TEMPLATE),), (loading, remainder))
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The original does not establish remaining amount or fate.'))
        g.sequence(loading, SequencingPlan(acquired_roles=('Read 1', 'Index 1', 'Index 2'),
            read_lengths={'Index 1': 8, 'Index 2': 8},
            limitation='Supplemental sequencing methods report MiSeq v3, at least 50 '
                       'Read 1 cycles and two 8-cycle index reads. Exact Read 1 count, '
                       'additional read layout and primer/index identities remain open.'))

    g.declare_reviewed_scope(REVIEWED + (
        'random_rt_primer', 'pcr_mix_inventory', 'qpcr_water', 'genomic_xt_kit',
        'genomic_xt_prep', 'genomic_load_allocate', 'genomic_loading',
        'transcript_xt_kit', 'transcript_xt_prep', 'transcript_load_allocate',
        'transcript_loading'), SOURCE)
    g.add_source_item(SourceItem('unassembled_source',
        'Nextera XT Rev E library chemistry and sequencing geometry',
        'Published Experimental methods reference 13 explicitly names guide 15031942 Rev E.'))
    return g


def detail():return panel(G.scene().rows(),caption='Genomic fraction')+panel(C.scene().rows(),caption='Separate transcript-derived fraction; no shared molecule is implied')
def source_checks(c,g):
    c('Reverse transcription precedes physical fractionation',g.steps['separate'].inputs[0].material,'mixed')
    c('Distinct genomic and transcript fractions survive selection',tuple(g.steps['separate'].outputs),('gdna_gel','cdna_gel','gel_reject'))
    c('Proteolysis is restricted to genomic branch',g.steps['deproteinize'].inputs[0].material,'genomic_filter_kept')
    c('Random hexamer is priming sequence, not a declared UMI',len(RANDOM_PRIMER)-len(rt.SMART_HANDLE+'AC'),6)

REVIEWED=('cells', 'lysis', 'lysate', 'rt_primers', 'tso', 'reverse_transcriptase', 'mixed', 'gel_device', 'gdna_gel', 'cdna_gel', 'gel_reject', 'genomic_soak', 'genomic_soaked', 'genomic_filter_selection', 'genomic_filter_kept', 'genomic_filter_waste', 'transcript_soak', 'transcript_soaked', 'transcript_filter_selection', 'transcript_filter_kept', 'transcript_filter_waste', 'protease', 'deproteinized', 'vacuum', 'gdna_concentrated', 'genomic_water', 'cdna_concentrated', 'transcript_water', 'pcr_primer', 'pcr_mix', 'amplified_cdna', 'cdna_purified_selection', 'cdna_purified_kept', 'cdna_purified_waste', 'lyse', 'rt', 'separate', 'genomic_elution', 'genomic_filter', 'transcript_elution', 'transcript_filter', 'deproteinize', 'genomic_concentration', 'transcript_concentration', 'cdna_pcr', 'cdna_purified')
