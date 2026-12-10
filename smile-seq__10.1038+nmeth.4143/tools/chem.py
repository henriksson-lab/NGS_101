from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import TRUSEQ_READ1
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from page import head
from pcr import PCRGeometry
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=False);return y
    def clean(key,x,label):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR,state=x.state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g):
    g.declare_reviewed_scope(SI_CAPTURE_SCOPE,SOURCE)
    g.declare_reviewed_scope((
        'proteinase_k', 'release_buffer', 'library_boundary', 'kapa_hifi',
        'pcr_dntps', 'pcr_buffer', 'pcr_water', 'amplify',
        'minelute_selection', 'minelute', 'library_handoff', 'library',
        'ga2_forward', 'ga2_reverse',
    ), 'Author Protocol Exchange v1 steps 3.5–4.3; scoped to named operations and materials.')
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g


from dataclasses import dataclass,replace
from protocol_graph import Terminal,Disposition

def join(g,key,inputs,label):
    y=g.product(key+'_product',label+'; unremoved companion species remain',K.MOLECULAR)
    g.react(key,label,S.MAGIC,tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)),(y,),changes_molecule=False,reason='Source-reported physical surface/complex preparation; exact immobilization and association chemistry unassembled. No DNA-copy or ligation claim.');return y

def render_page():
    graph = protocol_graph()
    bait = graph.materials['wash_kept'].state
    route = Workflow(MolecularState('Table 6 bait in the recovered protected fraction', tuple(bait.rows())),
                     track_graph=False)
    for key, action, note in (
        ('released_dna', 'Recover bait DNA from the retained complexes',
         'Proteolytic release transfers the selected DNA to the outlet fraction.'),
        ('amplified_dna', 'Copy the retained bait and its two flanking barcodes',
         'The model follows the bait interior. The full GA2seq primer contacts and outer amplicon ends remain open.'),
        ('library', 'Recover a library contribution for the sequencing pool',
         'The companion workflow sequences the purified copies with other compatible libraries.'),
    ):
        output = graph.materials[key]
        route.react(action, output.state.rows(), name=action, note=note)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>SMiLE-seq</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<p>The eukaryotic transcription-factor assay sequences DNA recovered from the protected fraction.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Sequencing output', 'Unresolved', 'The companion analysis trims the demultiplexed '
                      'output to the 30-base binding interval used for motif analysis.', 'include'),
        ), graph.sequencing[ENDPOINT].limitation),
        '<p>The example bait carries two flanking identifiers. The 30-base interval is the '
        'sequence scored for binding, after barcode and flank processing.</p>',
        '<p>The original study’s MAX archive has single-end HiSeq 2000 runs. Replicate 1 '
        'stores 101 bases per read, and replicate 2 stores a variable-length read. The '
        'archive leaves the precise bait and barcode assignment of this diagram open.</p>',
        '<h2>From the recovered DNA to the library contribution</h2>',
        workflow_panel(route),
        '<details><summary>Original study MAX archive</summary>',
        '<p><a href="https://www.ncbi.nlm.nih.gov/sra/SRR3405065">MAX replicate 1</a> stores '
        'one fixed 101-base read. <a href="https://www.ncbi.nlm.nih.gov/sra/SRR3405067">MAX '
        'replicate 2</a> reports a populated read field averaging 84.58 bases (SD 1.07) and '
        'an empty second field. These lengths describe the deposited reads.</p></details>',
        '<details><summary>Cy5 primer on the representative bait</summary>',
        panel(cy5_contact().rows(), caption='Companion protocol, step 1.2. Cy5 labels the primer’s 5′ end.'), '</details>',
        '<details><summary>Full capture and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)), '</details></main>',
    ))

TITLE='SMiLE-seq — published microfluidic TF-binding front end'
SOURCE='Published supplement MOESM206 Fig. 1, Fig. 5a, Supplementary Table 6; companion Protocol Exchange v1, steps 1.2, 3.5–4.3 and 5.1'
LIMIT='Exact surface chemistry, the original study’s assignment of bait and dye-linked material, full GA2seq primer orders and study acquisition remain open.'
ADAPTOR_RV = 'GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG'
CY5_PRIMER = 'CAAGCAGAAGACGGCATACG'
ENDPOINT='library'
SI_CAPTURE_SCOPE=('antibody','chip','surface','dna_bait','tf1','tf2','load','trap_reagent','trap','observe','wash_selection','wash')


def published_bait():
    return Scene.duplex([
        Segment('Adaptor FW', TRUSEQ_READ1),
        Segment('R30_B1 barcode FW', 'CATGCTC',
                feature=feature('smile.bait_fw', 'inline_barcode', 'fixed')),
        Segment('30-base randomized binding interval', 'N' * 30, placeholder=True),
        Segment('R30_B1 barcode RV', 'GAGCATG',
                feature=feature('smile.bait_rv', 'inline_barcode', 'fixed')),
        Segment('Adaptor RV', ADAPTOR_RV),
    ], label='Table 6 R30_B1 bait with the companion Cy5 primer', mod5='Cy5')


def cy5_contact():
    scene = Scene()
    contact = Segment('Adaptor RV terminal interval', ADAPTOR_RV[-len(CY5_PRIMER):])
    primer = Segment('Table 6 Cy5 primer', CY5_PRIMER)
    if revcomp(primer.top) != contact.top:
        raise ValueError('Table 6 Cy5 primer does not pair with Adaptor RV')
    scene.strand('bait', [contact])
    scene.anneal('Cy5 primer', [primer], to='bait', pair=(primer.name, contact.name), mod5='Cy5')
    return scene


@dataclass(frozen=True)
class ReporterInventory:
    body:str
    reporter:str
    attachment:str='unreviewed'
    def __post_init__(self):
        if (self.body,self.reporter) not in {('dsDNA','Cy5'),('TF1','eGFP'),('TF2','mCherry'),('anti-eGFP antibody','biotin')}:raise ValueError('Selected source reporter/body pair required')
    @property
    def dna_bases(self):return None

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    antibody=g.input('antibody','Source biotinylated anti-eGFP antibody; biotin linkage/surface geometry unreviewed',K.MOLECULAR,chemical_state=ReporterInventory('anti-eGFP antibody','biotin'))
    chip=g.input('chip','Source PDMS chip on plasma-activated glass, with flexible membrane/button and control/flow channels',K.MOLECULAR)
    x=join(g,'surface',(chip,antibody),'Fig5a Step1: source antibody immobilization under button; exact chemistry/workup unassembled')
    bait = published_bait()
    dna=g.input('dna_bait','R30_B1 representative duplex with a companion-protocol labelled primer',
                K.OLIGO,primary=True,state=bait,chemical_state=ReporterInventory('dsDNA','Cy5','companion primer 5′ end'))
    tf1=g.input('tf1','Source eGFP-tagged dimerizing TF1; full protein/association not instantiated',K.MOLECULAR,chemical_state=ReporterInventory('TF1','eGFP'))
    tf2=g.input('tf2','Source mCherry-tagged TF2 partner; full protein/association not instantiated',K.MOLECULAR,chemical_state=ReporterInventory('TF2','mCherry'))
    x=join(g,'load',(x,dna,tf1,tf2),'Fig5a Step2: introduce tagged partners and labelled DNA; bound/unbound species coexist')
    x=op('trap',x,'Fig5a Step3: trap a selected bait-bearing class under the PDMS membrane',
         'Source control microvalves/button; no occupancy or guaranteed co-binding prediction',state=dna.state)
    x=op('observe',x,'Observe the fluorescent on-chip signal without altering bait DNA',state=x.state)
    x=clean('wash',x,'Fig5a Step4: wash outside-button unbound molecules and molecular complexes; retain source membrane-protected preparation')
    release = g.input('proteinase_k', 'Protocol Exchange step 3.5 Proteinase K', K.CATALYST)
    release_buffer = g.input('release_buffer', 'Protocol Exchange step 3.5 TE', K.CONDITION)
    eluate = g.product('released_dna', 'DNA collected from the chip outlet after proteolytic release',
                       K.MOLECULAR, state=x.state)
    g.react('library_boundary', 'Release protected DNA from the recovered complexes',
            S.EXTRACTION, ((x, R.TEMPLATE), (release, R.CATALYST), (release_buffer, R.CONDITION)),
            (eluate,))
    g.annotate(DetailView('dna_bait','Table 6 Cy5 primer contact',
        'The printed primer pairs with the end of Adaptor RV. Companion step 1.2 locates Cy5 at its 5′ end.',
        state=cy5_contact()))
    forward = g.input('ga2_forward', 'GA2seq FW primer', K.OLIGO)
    reverse = g.input('ga2_reverse', 'GA2seq RV primer', K.OLIGO)
    polymerase = g.input('kapa_hifi', 'KAPA HiFi polymerase', K.CATALYST)
    nucleotides = g.input('pcr_dntps', 'Protocol Exchange PCR dNTP mix', K.MOLECULAR)
    buffer = g.input('pcr_buffer', 'Separate KAPA HF buffer addition', K.CONDITION)
    water = g.input('pcr_water', 'Water added to the reported final PCR volume', K.CONDITION)
    retained_bait = eluate.state.strands['top']
    copied_bait = Scene.duplex(retained_bait.segs, label='Representative copy of the recovered bait interior')
    copied_bait.note('top', 'Both bait identifiers are copied. Complete GA2seq PCR ends remain unassigned.')
    amplified = g.product('amplified_dna', 'PCR-amplified DNA recovered from the chip',
                          K.MOLECULAR, state=copied_bait)
    g.react('amplify', 'Amplify the chip eluate with the GA2seq primer pair', S.PCR,
            ((eluate, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (nucleotides, R.NUCLEOTIDES),
             (buffer, R.CONDITION), (water, R.CONDITION)),
            (amplified,), geometry=PCRGeometry.unavailable(
                eluate.state, reason='Table 6 gives the bait arms and the Cy5 primer. The GA2seq '
                            'primer orders, outer amplicon regions and exact contacts remain open.'))
    cleaned = clean('minelute', amplified, 'Recover the purified PCR library by MinElute')
    library = g.product('library', 'Purified SMiLE-seq DNA library contribution', K.LIBRARY, state=cleaned.state)
    g.react('library_handoff', 'Supply cleaned DNA to the sequencing pool', S.GENERIC,
            ((cleaned, R.TEMPLATE),), (library,), changes_molecule=False)
    end(g, library, 'The companion method names HiSeq or NextSeq 500 and trims to the 30-base '
                    'binding interval for analysis. The defining study identifies SRP073361 as '
                    'the assay archive. Original-study cycles, indexes and exact primer geometry remain open.')
    return incomplete(g)
def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    c=Check();g=protocol_graph()
    c('Cy5 reporter is not converted into DNA bases',ReporterInventory('dsDNA','Cy5').dna_bases,None)
    try:ReporterInventory('DNA','eGFP');bad=False
    except ValueError:bad=True
    c('Reject source-incompatible DNA/protein reporter pair',bad,True)
    c('Source surface is prepared before ligand/partner loading',g.steps['load'].inputs[0].material,'surface_product')
    c('Physical washing follows membrane trapping',g.steps['wash'].inputs[0].material,'observe_product')
    c('Library continuation consumes retained fraction',g.steps['library_boundary'].inputs[0].material,'wash_kept')
    c('Companion 5′ label stays on the retained bait strand',
      (g.materials['released_dna'].state.strands['bottom'].mod5, cy5_contact().strands['Cy5 primer'].mod5),
      ('Cy5', 'Cy5'))
    c('Representative recovered library copies the bait interior without copying the dye',
      (g.materials['library'].state.strands['top'].segs,
       g.materials['library'].state.strands['bottom'].mod5),
      (g.materials['released_dna'].state.strands['top'].segs, ''))
    c('Fluorescent observation does not produce a copied DNA molecule',g.steps['observe'].changes_molecule,False)
    c('Source-limited graph remains private',g.publishable,False)
    original = Source(
        sources_root() / Path(__file__).resolve().parents[1].name / 'nmeth.4143_41592_2017_BFnmeth4143_MOESM206_ESM.pdf.txt',
        'Published SMiLE-seq Supplementary Table 6',
    )
    if have(c, original):
        table = original.path.read_text().split('Supplementary Table 6.', 1)[1].split('References', 1)[0]
        bait_parts = g.materials['dna_bait'].state.strands['top'].segs
        c('The source has the selected fixed bait and labelling-primer components',
          all(part.top in table for part in bait_parts if not part.placeholder)
          and CY5_PRIMER in ''.join(table.split()), True)
    c.report()
