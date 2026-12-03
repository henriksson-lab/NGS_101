"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, SequencingPlan, SourceItem
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def render_page():
    import html
    g = protocol_graph()
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             info('Private incomplete model. ' + CAVEAT)]
    for label, terminal in PREVIEWS:
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(workflow_from_protocol_graph(g, terminal))])
    parts.extend([info(READOUT),
                  f'<p>The <a href="{SUPPLEMENT}">publisher supplement</a> remains unread.</p>',
                  '</main>'])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('The actual Supplemental Methods remains a required source', g.publication_problems(),
      ["authoritative source item 'supplemental_methods' is not accounted for"])
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c.report()

PAGE_FILE = 'excision-seq.html'
TITLE = 'Excision-seq — source-limited uracil pre/post-digestion branches'
NOTES = '01_excision-seq.html'
SOURCE = '<a href="https://doi.org/10.1101/gr.174052.114">Bryan et al. (2014)</a>; published PMC4158761, Results/Figure1 and Methods. Detailed Supplemental Methods remain uninspected.'
CAVEAT = 'Selected uracil branches only. UDG, abasic and gap classes are schematic source events without genomic coordinates, exact termini or conversion efficiency. Detailed Supplemental Methods, source-printed enzyme identity and complete library geometry remain unresolved. Broken DNA is not physically discarded simply because it cannot seed the represented PCR. UVDE/photolyase branches remain separate and unassembled.'
READOUT = 'Source names Illumina MiSeq/HiSeq2000. Predigestion read starts report the removed base immediately upstream; post-digestion coverage reports relative survival/amplification and is inversely related to modified-base content. Exact run/adapter/index geometry is unassembled.'
SUPPLEMENT = 'https://genome.cshlp.org/content/suppl/2014/07/14/gr.174052.114.DC1'
PREVIEWS = (('Predigestion uracil branch', 'pre_output'), ('Post-digestion uracil branch', 'post_output'))


def post_adapter_figure():
    scene = Scene()
    flank = Segment('Unassigned adapter interval', 'N', placeholder=True)
    top = Segment('Figure 1B DNA with dU', 'UAAAU')
    bottom = Segment('Figure 1B intact complementary DNA', 'ATTTA')
    scene.strand('upper', [flank, top, Segment('Opposite adapter interval', 'N', placeholder=True)],
                 label='5′ strand with deoxyuridine in the printed example')
    scene.anneal('lower', [Segment('Opposite adapter interval complement', 'N', placeholder=True),
                           bottom, Segment('Adapter interval complement', 'N', placeholder=True)],
                 to='upper', pair=(bottom.name, top.name),
                 label='Complementary strand in the printed example')
    scene.note('upper', 'Illustrative duplex from Figure 1B. Adapter outlines have no assigned sequence or length.')
    return scene


@dataclass(frozen=True)
class ExcisionState:
    stage: str
    def __post_init__(self):
        if self.stage not in {'input','abasic','gap','post_mixture','pre_library','post_library'}:
            raise ValueError('unsupported Excision-seq state')
    def rows(self):
        if self.stage == 'input':
            return molecule('source uracil-containing DNA class', (role('genomic flank'),Segment('embedded deoxyuridine base symbol','U'),role('genomic flank'))).rows()
        if self.stage == 'abasic':
            return mixture(('abasic DNA', (role('genomic flank'),role('abasic DNA site; scaffold/end chemistry unassigned'),role('genomic flank'))),('excised nucleobase', (role('free uracil nucleobase; not a DNA polymer'),))).rows()
        if self.stage == 'gap':
            return mixture(('DNA cleavage population', (role('gap-containing DNA and possible released genomic fragments; complementary strand geometry unassigned'),)),('reaction products', (role('excised base/abasic-site products; retained until documented separation'),))).rows()
        if self.stage == 'post_mixture':
            return mixture(('PCR-competent class', (role('intact adapter-bearing DNA strands'),)),('interrupted class', (role('excision-interrupted adapter-bearing strands and small products; remain in tube'),))).rows()
        if self.stage == 'pre_library':
            return mixture(('source amplicon library roles',(role('unassembled source adapter end'),role('genomic fragment derived from excision-associated boundary'),role('opposite unassembled end'))),('unassigned carryover',(role('nonamplified DNA and reaction components; final workup not reconstructed'),))).rows()
        return mixture(('source amplicon library roles',(role('amplified intact original strand-derived genomic sequence'),)),('nonamplified physical molecules',(role('broken DNA, residual templates and reaction components; no physical disposal established'),))).rows()

def protocol_graph():
    g = ProtocolGraph(TITLE,authority='Published PMC4158761 Results/Figure1 and Methods; detailed recipes deferred')
    pre = g.input('pre_dna', 'Genomic DNA for predigestion, uracil-containing budding yeast',
                  K.MOLECULAR, state=ExcisionState('input'), primary=True)
    post = g.input('post_dna', 'Genomic DNA for post-digestion, uracil-containing budding yeast',
                   K.MOLECULAR, state=ExcisionState('input'), primary=True)
    udg = g.input('udg','source UDG; full original conditions deferred',K.CATALYST)
    ap = g.product('abasic','UDG-treated DNA and released nucleobases',K.MOLECULAR,state=ExcisionState('abasic'))
    g.react('base_excision','Remove uracil nucleobase with UDG',S.DIGESTION,((pre,R.TEMPLATE),(udg,R.CATALYST)),(ap,))
    endo = g.input('gap_enzyme','main-text “T4 endonuclease IV”; exact source identity requires Supplemental Methods',K.CATALYST)
    gaps = g.product('gaps','source single-base-gap/fragment population and excision products',K.MOLECULAR,state=ExcisionState('gap'))
    g.react('gap_creation','Source gap-producing enzyme treatment; preserve all physical products',S.DIGESTION,((ap,R.TEMPLATE),(endo,R.CATALYST)),(gaps,))
    pre_recipe = g.input('pre_recipe','Figure 1A chew-back/fill-in, polishing, A-tailing, adapter ligation and PCR; exact inventories unreviewed',K.CONDITION)
    pre_library = g.product('pre_output','source predigestion library plus unassigned physical carryover',K.LIBRARY,state=ExcisionState('pre_library'))
    g.react('pre_library_boundary','Predigestion library preparation boundary',S.MAGIC,((gaps,R.TEMPLATE),(pre_recipe,R.CONDITION)),(pre_library,),reason='Main source names the operations but full original conditions, separations, oligos and exact products are unreviewed. No workup or perfect excision selection invented.')
    shear = g.input('shear_condition','source mechanical shearing; detailed settings deferred',K.CONDITION)
    sheared = g.product('sheared','mechanically sheared post-digestion input',K.MOLECULAR,state=post.state)
    g.react('shear','Shear before adapter preparation in post-digestion route',S.FRAGMENTATION,((post,R.TEMPLATE),(shear,R.CONDITION)),(sheared,))
    post_recipe = g.input('post_recipe','source end polishing and adapter ligation before excision; exact recipe deferred',K.CONDITION)
    adapted = g.product('post_adapted','source adapter-bearing fragments before enzyme selection',K.MOLECULAR,state=post_adapter_figure())
    g.react('post_adapter_boundary','Prepare adapters before post-digestion selection',S.MAGIC,((sheared,R.TEMPLATE),(post_recipe,R.CONDITION)),(adapted,),reason='Detailed Supplemental Methods not read; no other library recipe or exact oligos imported.')
    interrupted = g.product('post_interrupted','intact and excision-interrupted DNA coexist',K.MOLECULAR,state=ExcisionState('post_mixture'))
    g.react('post_digest','Interrupt modified-base-bearing strands; do not physically discard them',S.DIGESTION,((adapted,R.TEMPLATE),(udg,R.CATALYST),(endo,R.CATALYST)),(interrupted,))
    amplification = g.input('post_pcr_recipe','source PCR and library workup, exact primers/conditions unassembled',K.CONDITION)
    post_library = g.product('post_output','amplicons from intact strands plus unassigned physical carryover',K.LIBRARY,state=ExcisionState('post_library'))
    g.react('post_pcr_boundary','Amplify intact strands without treating digestion as physical purification',S.MAGIC,((interrupted,R.TEMPLATE),(amplification,R.CONDITION)),(post_library,),reason='PCR-competent intact strands are preferentially amplified; broken DNA remains physical material. Exact PCR and any actual workup await Supplemental Methods.')
    for product in (pre_library, post_library):
        g.sequence(product, SequencingPlan(
            limitation='Methods report Illumina MiSeq or HiSeq 2000. Per-library '
                       'instrument, read layout and primer/index geometry remain unassigned.',
            acquisition='unspecified'))
    g.declare_reviewed_scope(('pre_dna','post_dna','pre_output','post_output','udg','base_excision','gap_enzyme','gap_creation','pre_recipe','pre_library_boundary','shear_condition','shear','post_recipe','post_adapter_boundary','post_digest','post_pcr_recipe','post_pcr_boundary'),g.authority)
    g.add_source_item(SourceItem('supplemental_methods','Detailed published Supplemental Methods and oligonucleotides','Main Methods explicitly assigns recipes and oligos to the published source at ' + SUPPLEMENT))
    return g
