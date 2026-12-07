"""Source-local bounded partial model; no inherited kit recipe or finished library claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import Construct,Scene,Segment,feature,revcomp,panel,complement_segments,workflow_from_protocol_graph,workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,DetailView,AnnotationSlot
from pcr import PCRGeometry, PCRPrimer
from protocol_model import role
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

def limit(g,x):
    g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,LIMIT))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    g.add_source_item(SourceItem('unassembled_source','Remaining source library/input chemistry and full strand/read assembly',LIMIT))
    return g

def render_page():
    g=protocol_graph()
    return '\n'.join([head(TITLE),'<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="'+NOTE+'">Research notes</a></p>',
        info('Private incomplete source model. '+LIMIT),detail(),
        ''.join(workflow_panel(workflow_from_protocol_graph(g,x)) for x in ENDPOINTS),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW), '</main>'])

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Unassembled source and endpoint remain unpublished',g.publishable,False)
    c('Private preview has no completion marker','data-protocol-complete=' in render_page(),False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/SOURCE_FILE
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for seq in TRANSCRIBED:c('Original transcription '+seq,seq.upper() in source,True)
    else:c.skip('Source transcription','External original unavailable')
    source_checks(c,g)
    c.report()
import nextera as nx
TITLE='ClickTags — independent probe assay and cDNA handoff'
NOTE='01_clicktags.html'
SOURCE='Published SI DOI10.1038/s41587-019-0372-z; MOESM1 SupplementaryFig1c, renderedPDFp2; MOESM4 modified-oligo inventory'
LIMIT='The probe activity assay is separate from the downstream cDNA and ClickTag workups. The short-fragment route shows a conditional tag-side primer contact. The cDNA finish uses the named Chromium v2 workflow at revision-family scope. Main published Methods remain unavailable. Actual assay DNA sequence/lane identity, DNA activation workup, fixed-cell tagging, capture, library and run chemistry remain unassembled; BC21 inventory is not asserted to be an assayed lane. Its variable8base sample-tag interpretation is derived from the source oligo family, not a source-assigned assay-lane sequence.'
SOURCE_FILE='s41587-019-0372-z_41587_2019_372_MOESM4_ESM.xlsx.txt'
HANDLE=nx.ADAPTOR_S5[:23]
TAG='AGCAGTTA'
BC21=HANDLE+TAG+'CAGB'+'A'*25
BC42_TAG = 'TAAGCCAC'
BC42 = HANDLE + BC42_TAG + 'CAGB' + 'A' * 25
TAG_REVERSE_PRIMER = ('CAAGCAGAAGACGGCATACGAGATCTAAACGGGTGACTGGAGTTCAGACGTGTGCTCTTCCG'
                      'ATCTATGGGATTCGTCGGCAGC')
TAG_FORWARD_PRIMER = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGAT'
TRANSCRIBED = ('/5AmMC6/' + BC21, BC42 + '/3AmMO/', TAG_FORWARD_PRIMER, TAG_REVERSE_PRIMER)
CHROMIUM_V2_GUIDE = (
    'Chromium Single Cell 3′ Reagent Kits v2 User Guide, CG00052 Rev D, §§3.1–3.2'
)
ENDPOINTS=('assay_product', 'selected_cdna_kept', 'size_selected_clicktag_kept')
@dataclass(frozen=True)
class ProbePath:
    methyltetrazine:bool=True
    cy5_appended:bool=False
    dna_backbone_retained:bool=True
    def __post_init__(self):
        if not self.dna_backbone_retained:raise ValueError('Selected IEDDA coupling does not delete barcode DNA')
        if self.cy5_appended and self.methyltetrazine:raise ValueError('Selected coupled handle is not an unreacted methyltetrazine')
    def couple(self):
        if not self.methyltetrazine or self.cy5_appended:raise ValueError('A fresh complementary reactive handle is required')
        return replace(self,methyltetrazine=False,cy5_appended=True)

def inventory():
    sc=Scene();sc.strand('BC21',[Segment('source handle',HANDLE),Segment('sample tag',TAG,'idx',inferred=True,feature=feature('clicktags.sample','sample_index','fixed')),
        Segment('source CAGB window','CAGB',placeholder=True,note='B source degeneracy retained; no UMI role inferred'),Segment('polyA','A'*25)],mod5='amine-C6',label='BC21 source inventory; not assigned to an assay lane')
    return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    dna=g.input('mtz_dna','Published Fig1c methyltetrazine-activated ClickTag DNA; exact assayed strand unassigned',K.MOLECULAR,primary=True,chemical_state=ProbePath())
    tco=g.input('tco_cy5','TCO-Cy5 as printed in published SI Fig1c',K.MOLECULAR)
    conditions=g.input('conditions','Published Fig1c reaction conditions unassigned; no time/buffer/catalyst invented',K.CONDITION,inferred=True)
    product=g.product('assay_product','Selected Cy5-labeled DNA class plus unreacted dye/DNA fractions; no quantitative yield',K.MOLECULAR,chemical_state={'selected':ProbePath().couple(),'other_species':'unreacted dye/DNA remain until actual PAGE separation'})
    g.react('iedda','Published probe IEDDA coupling; no RNA/base conversion or invented copper catalyst',S.CHEMICAL_CONVERSION,((dna,R.TEMPLATE),(tco,R.STRUCTURAL),(conditions,R.CONDITION)),(product,))
    add_transcriptome_handoff(g)
    return limit(g,product)

def add_transcriptome_handoff(graph):
    authority = ("Published Supporting Information Fig. 19; source-author patent publication "
                 "US20190276818A1, Example 5, Multiplexed scRNA-Seq Proof of Concept and Species Mixing and ClickTag Multiplexing")
    amplified = graph.input("mixed_amplified_dna", "Amplified cDNA and ClickTag products from prepared fixed cells",
                            K.MOLECULAR, source=authority)
    beads = graph.input("cdna_size_selection", "SPRI size separation after co-amplification",
                        K.SELECTION, source=authority)
    retained = graph.product("retained_cdna", "Retained long transcriptome cDNA", K.MOLECULAR)
    supernatant = graph.product("tag_supernatant", "Short ClickTag-containing supernatant", K.MOLECULAR)
    graph.react("split_cdna_and_tags", "Separate amplified cDNA and ClickTags by SPRI size selection",
                S.SPLIT, ((amplified, R.TEMPLATE), (beads, R.SELECTION)), (retained, supernatant))
    add_clicktag_recovery(graph, supernatant, authority)
    fragmentation_mix = graph.input("cdna_fragmentation_condition",
                            "Chromium v2 fragmentation buffer and enzyme blend",
                            K.CATALYST, inferred=True, source=CHROMIUM_V2_GUIDE)
    fragmented = graph.product("fragmented_cdna", "Fragmented transcriptome cDNA", K.MOLECULAR)
    graph.react("fragment_cdna", "INFERRED — fragment retained transcriptome cDNA", S.FRAGMENTATION,
                ((retained, R.TEMPLATE), (fragmentation_mix, R.CATALYST)), (fragmented,))
    body = Segment('cDNA duplex interval', 'N' * 12, placeholder=True,
                   note='Schematic span; sequence and length unresolved')
    tail = Segment('3′ dA tail', 'A', inferred=True)
    complement = complement_segments([body])
    prepared_state = Scene()
    prepared_state.strand('top', [body, tail])
    prepared_state.anneal('bottom', [*complement, tail], to='top',
                          pair=(complement[0].name, body.name))
    for strand in ('top', 'bottom'):
        prepared_state.overhang(strand, tail.name, polarity='3-prime', text='3′ dA')
    prepared = graph.product("end_prepared_cdna", "End-prepared and A-tailed cDNA fragments",
                             K.MOLECULAR, state=prepared_state, inferred=True,
                             source=CHROMIUM_V2_GUIDE)
    graph.react("prepare_cdna_ends", "INFERRED — end repair and A-tailing in the same reaction",
                S.END_REPAIR, ((fragmented, R.TEMPLATE), (fragmentation_mix, R.CATALYST)), (prepared,))
    selected = cleanup(graph, "selected_cdna", prepared, "Retained cDNA size interval",
                       "Chromium v2 double-sided SPRI size selection after end preparation",
                       state=prepared.state)
    graph.mark_terminal(Terminal(selected.id, Disposition.UNRESOLVED,
                                 "Selected cDNA handoff. Exact study guide revision, downstream "
                                 "adapter and index occupancy, and physical run layout remain open."))
    graph.declare_reviewed_scope(("mixed_amplified_dna", "cdna_size_selection", "split_cdna_and_tags"),
                                 authority)
    graph.declare_reviewed_scope(("fragment_cdna", "prepare_cdna_ends", "selected_cdna"),
                                 CHROMIUM_V2_GUIDE + "; study modification and scope from " + authority)

def add_clicktag_recovery(graph, supernatant, authority):
    human_tag_scope = ('Published Supplementary Table 1, human one-tag sample 2; '
                       'MOESM4 sheet1 REAP_BC42_v4; source-author Example 5 for recovery')
    template = Construct([
        role('Chromium-derived region and remainder of copied ClickTag'),
        Segment('Complement of BC42 sample tag', revcomp(BC42_TAG), inferred=True,
                feature=feature('clicktags.bc42', 'sample_index', 'fixed')),
        Segment('Complement of copied ClickTag handle', revcomp(HANDLE), inferred=True),
    ], name='Representative BC42-derived duplex for the human one-tag input cohort')
    recovered = cleanup(graph, 'recover_short_tags', supernatant,
                        'Recover short ClickTag products from the supernatant',
                        'SPRI recovery, ethanol washes and water elution', state=template)
    assay_source = 'US20190276818A1, Example 5, Multiplexed scRNA-Seq Proof of Concept.'
    retained = graph.product('retained_short_tags', 'Recovered short tags retained for amplification',
                             K.MOLECULAR, state=recovered.state, inferred=True, source=human_tag_scope)
    aliquot = graph.product('short_tag_qc', 'Reference aliquot for Qubit quantification', K.QC,
                            inferred=True)
    graph.react('allocate_short_tag_qc', 'INFERRED from Example 5 — reserve short-tag QC material',
                S.SPLIT, ((recovered, R.TEMPLATE),), (retained, aliquot),
                changes_molecule=False, source=assay_source)
    assay = graph.input('short_tag_qc_assay', 'Qubit High-Sensitivity DNA assay', K.CONDITION,
                        inferred=True, source=assay_source)
    result = graph.product('short_tag_qc_result', 'Analytical short-tag concentration result', K.QC)
    graph.react('measure_short_tags', 'INFERRED from Example 5 — quantify the short tags',
                S.GENERIC, ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (result,),
                changes_molecule=False, source=assay_source)
    graph.mark_terminal(Terminal(result.id, Disposition.QC, 'Assay material does not enter PCR.'))
    graph.declare_reviewed_scope(('allocate_short_tag_qc', assay.id, 'measure_short_tags'), assay_source)
    forward = graph.input('tag_pcr_forward', 'R1-P5 forward PCR primer', K.OLIGO,
                          state=Construct([Segment('R1-P5', TAG_FORWARD_PRIMER)]))
    reverse = graph.input('tag_pcr_reverse', 'Candidate staggered P7+A1.2 primer',
                          K.OLIGO, state=Construct([Segment('P7+A1.2', TAG_REVERSE_PRIMER)]),
                          source=authority, inferred=True)
    enzyme = graph.input('tag_pcr_enzyme', 'Source KAPA HiFi PCR enzyme', K.CATALYST)
    reference = PCRGeometry.single_contact(
        retained.state, PCRPrimer('Staggered P7+A1.2', TAG_REVERSE_PRIMER, anneal_nt=11),
        strand='top', statement='The selected supplementary primer pairs to the copied ClickTag '
                                'handle. Its actual use and the Chromium-side primer site remain open.')
    graph.annotate(DetailView(retained.id, 'INFERRED — P7+A1.2 contact on the BC42 reference',
                              reference.statement, state=reference.rows()))
    geometry = PCRGeometry.unavailable(
        retained.state, reason='The actual retained precursor and occupied tag-PCR sites remain unresolved.')
    selected_tag = next(part for part in retained.state.segments if part.feature is not None)
    daughter = Scene.duplex(
        [Segment('unassigned Chromium-side region', 'X' * 8, placeholder=True),
         selected_tag,
         Segment('unassigned indexed library arm', 'X' * 8, placeholder=True)],
        label='INFERRED — PCR daughter for the selected BC42 reference')
    daughter.note('top', 'The tag interval follows the retained reference. The native '
                         'primer boundaries and selected library index remain open.')
    products = graph.product('amplified_clicktag', 'ClickTag amplification reaction',
                             K.MOLECULAR, state=daughter, inferred=True)
    graph.react('tag_pcr', 'Separate amplification of recovered ClickTag products',
                S.PCR, ((retained, R.TEMPLATE), (forward, R.STRUCTURAL),
                        (reverse, R.STRUCTURAL), (enzyme, R.CATALYST)),
                (products,), geometry=geometry)
    selected = cleanup(graph, 'size_selected_clicktag', products,
                       'Collect the ClickTag library fraction after PippinPrep selection',
                       'PippinPrep, 3% agarose, 200–250 bp fraction', state=products.state)
    graph.mark_terminal(Terminal(selected.id, Disposition.UNRESOLVED,
                                 'The complete sequence of the selected library and its run geometry remain open.'))
    graph.declare_reviewed_scope(
        ('recover_short_tags_selection', 'recover_short_tags', 'tag_pcr_forward',
         'tag_pcr_reverse', 'tag_pcr_enzyme', 'tag_pcr', 'size_selected_clicktag_selection',
         'size_selected_clicktag'), authority)


def detail():return info('Published Fig1a/b yeast assay uses NHS-TCO then MTZ-Cy5; Fig1c instead couples MTZ-DNA to TCO-Cy5. Those assays are not merged into an invented full cell-DNA labeling recipe.')+panel(inventory().rows(),caption='INFERRED — BC21 variable8base sample-tag interpretation; source oligo/modification is verbatim, assay-lane mapping unassigned')
def source_checks(c,g):
    c('Fragmentation consumes retained transcriptome cDNA',
      g.steps['fragment_cdna'].inputs[0].material, 'retained_cdna')
    c('ClickTag supernatant remains on its own recovery route',
      g.steps['recover_short_tags'].inputs[0].material, 'tag_supernatant')
    p=ProbePath().couple()
    c('IEDDA labeling retains DNA while consuming selected handle',(p.cy5_appended,p.methyltetrazine,p.dna_backbone_retained),(True,False,True))
    c('BC21 retains constrained B rather than a UMI declaration',next(s.top for s in inventory().strands['BC21'].segs if s.name=='source CAGB window'),'CAGB')
    c('Assay sequence is not silently filled with BC21',g.materials['mtz_dna'].state,None)

REVIEWED=('mtz_dna', 'tco_cy5', 'conditions', 'assay_product', 'iedda')
