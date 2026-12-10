"""Source-local bounded partial model; no inherited kit recipe or finished library claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      duplex_rows, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceItem,
                            StepKind as S, Terminal)
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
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
    from seqprimers import read_spec, read_spec_table

    g=protocol_graph()
    start = g.materials['tag_supernatant']
    workflow = Workflow(MolecularState(start.label, tuple(duplex_rows(start.state))), track_graph=False)
    for key, action, note in (
        ('retained_short_tags', 'Recover the short ClickTag fraction',
         'SPRI recovery retains short tag copies from the supernatant while the long transcriptome cDNA follows its own route.'),
        ('amplified_clicktag', 'Amplify the ClickTag library separately',
         'The inferred tag-side founder copies the BC42 interval and the native handle. The complete Chromium-side contact remains open.'),
        ('tag_submission', 'Size-select and submit the recovered ClickTag library',
         'The selected fraction retains the BC42 interval. The paired transcriptome library is prepared independently.'),
    ):
        output = g.materials[key]
        rows = duplex_rows(output.state) if isinstance(output.state, Construct) else output.state.rows()
        workflow.react(action, rows, name=action, note=note)
    reads = read_spec_table((
        read_spec('Read 1', 150, 'Chromium-derived end. For the selected library class, the cell '
                  'barcode and molecular UMI link ClickTag and transcriptome observations to cells.', 'extract'),
        read_spec('Read 2', 150, 'ClickTag sequence assigns the sample. In the separate '
                  'transcriptome library this mate covers transcript sequence.', 'include'),
    ), note='The authors’ matching species-mixing example reports nominal NovaSeq paired 150-base reads. '
            'Read-side assignment follows the named Chromium v2 library architecture. '
            'The native sequencing-primer register and run index acquisition remain open.')
    return '\n'.join([head(TITLE),'<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p>The selected human one-tag input cohort carries BC42. Its short tag products and '
        'long transcriptome cDNA follow separate library preparations.</p>',
        '<h2>Sequencing readout</h2>', reads,
        '<p>The ClickTag sample sequence, Chromium cell barcode and molecular UMI identify '
        'different levels of the same observation. The tag-PCR index oligo and exact cycle spans remain open.</p>',
        '<p>The <a href="https://data.caltech.edu/records/a73n8-3pa89">CaltechDATA deposit</a> '
        'lists R1, R2 and I1 files for the study. Assignment of specific submitted files '
        'to the selected human cohort remains open.</p>',
        '<h2>From the recovered short tag to its sequencing library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full ClickTag recovery and amplification</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'tag_submission')),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>Independent transcriptome cDNA preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'selected_cdna_kept')), '</details>',
        '<details><summary>Separate fluorescent probe assay and BC21 reference inventory</summary>',
        detail(), workflow_panel(workflow_from_protocol_graph(activity_assay_graph(), 'assay_product'),
                                 reference=True),
        '</details>',
        '<p><a href="'+NOTE+'">Research notes</a></p></main>'])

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
SPECIES_MIXING = ('US20190276818A1, Example 5, Species Mixing and ClickTag Multiplexing; '
                  'published Supplementary Table 1, human one-tag cohort')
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

def activity_assay_graph():
    g=ProtocolGraph('Independent ClickTag fluorescent activity assay',authority=SOURCE)
    dna=g.input('mtz_dna','Published Fig1c methyltetrazine-activated ClickTag DNA; exact assayed strand unassigned',K.MOLECULAR,primary=True,chemical_state=ProbePath())
    tco=g.input('tco_cy5','TCO-Cy5 as printed in published SI Fig1c',K.MOLECULAR)
    conditions=g.input('conditions','Published Fig1c reaction conditions unassigned; no time/buffer/catalyst invented',K.CONDITION,inferred=True)
    product=g.product('assay_product','Selected Cy5-labeled DNA class plus unreacted dye/DNA fractions; no quantitative yield',K.MOLECULAR,chemical_state={'selected':ProbePath().couple(),'other_species':'unreacted dye/DNA remain until actual PAGE separation'})
    g.react('iedda','Published probe IEDDA coupling; no RNA/base conversion or invented copper catalyst',S.CHEMICAL_CONVERSION,((dna,R.TEMPLATE),(tco,R.STRUCTURAL),(conditions,R.CONDITION)),(product,))
    g.mark_terminal(Terminal(product.id, Disposition.UNRESOLVED,
                             'Selected activity assay; exact PAGE fractions remain open.'))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    return g


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    add_transcriptome_handoff(g)
    g.add_source_item(SourceItem(
        'unassembled_source', 'Native fixed-cell producer and complete library/read geometry', LIMIT))
    return g

def add_transcriptome_handoff(graph):
    authority = ("Published Supporting Information Fig. 19; source-author patent publication "
                 "US20190276818A1, Example 5, Multiplexed scRNA-Seq Proof of Concept and Species Mixing and ClickTag Multiplexing")
    amplified = graph.input("mixed_amplified_dna", "Amplified cDNA and ClickTag products from prepared fixed cells",
                            K.MOLECULAR, source=authority, primary=True)
    beads = graph.input("cdna_size_selection", "SPRI size separation after co-amplification",
                        K.SELECTION, source=authority)
    retained = graph.product("retained_cdna", "Retained long transcriptome cDNA", K.MOLECULAR)
    template = Construct([
        Segment('Unassigned Chromium-derived region and remaining copied tag', 'XXXXXXXX', placeholder=True),
        Segment('Complement of BC42 sample tag', revcomp(BC42_TAG), inferred=True,
                feature=feature('clicktags.bc42', 'sample_index', 'fixed')),
        Segment('Complement of copied ClickTag handle', revcomp(HANDLE), inferred=True),
    ], name='Representative BC42-derived duplex for the human one-tag input cohort')
    supernatant = graph.product("tag_supernatant", "Short ClickTag-containing supernatant",
                                 K.MOLECULAR, state=template, source=SPECIES_MIXING, inferred=True)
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
    graph.declare_reviewed_scope(("cdna_fragmentation_condition", "fragment_cdna", "prepare_cdna_ends",
                                  "selected_cdna_selection", "selected_cdna"),
                                 CHROMIUM_V2_GUIDE + "; study modification and scope from " + authority)

def add_clicktag_recovery(graph, supernatant, authority):
    human_tag_scope = ('Published Supplementary Table 1, human one-tag sample 2; '
                       'MOESM4 sheet1 REAP_BC42_v4; source-author Example 5 for recovery')
    recovered = cleanup(graph, 'recover_short_tags', supernatant,
                        'Recover short ClickTag products from the supernatant',
                        'SPRI recovery, ethanol washes and water elution', state=supernatant.state)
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
    copied = PrimerExtension(retained.state, reverse.state, 11, reference.statement).product()
    daughter = Scene.duplex(copied.segments,
                            label='INFERRED — candidate tag-side PCR daughter and opposing copy')
    daughter.note('top', 'The BC42 bases follow the selected parent. The staggered P7 order '
                        'is a candidate primer and its native use remains open.')
    products = graph.product('amplified_clicktag', 'ClickTag amplification reaction',
                             K.MOLECULAR, state=daughter, inferred=True)
    graph.react('tag_pcr', 'Separate amplification of recovered ClickTag products',
                S.PCR, ((retained, R.TEMPLATE), (forward, R.STRUCTURAL),
                        (reverse, R.STRUCTURAL), (enzyme, R.CATALYST)),
                (products,), geometry=geometry)
    selected = cleanup(graph, 'size_selected_clicktag', products,
                       'Collect the ClickTag library fraction after PippinPrep selection',
                       'PippinPrep, 3% agarose, 200–250 bp fraction', state=products.state)
    platform = graph.input('tag_novaseq', 'NovaSeq used for the source-author species-mixing pool',
                           K.CONDITION, source=SPECIES_MIXING)
    submitted = graph.product('tag_submission', 'ClickTag contribution to the source sequencing pool',
                              K.LIBRARY, state=selected.state)
    graph.react('submit_tags', 'Submit the selected ClickTag library fraction for paired-end acquisition',
                S.GENERIC, ((selected, R.TEMPLATE), (platform, R.CONDITION)), (submitted,),
                changes_molecule=False, source=SPECIES_MIXING)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        limitation='Matching species-mixing author patent Example 5 reports nominal NovaSeq PE150. '
                   'Native primer contact, sequence geometry, index layout and archive file assignment remain open.'))
    graph.declare_reviewed_scope((platform.id, 'submit_tags', submitted.id), SPECIES_MIXING)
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
    c('Assay sequence is not silently filled with BC21',
      activity_assay_graph().materials['mtz_dna'].state,None)
    native = g.materials['tag_submission'].state.strands['top'].segs
    c('PCR and selection retain the copied BC42 interval and identifier',
      tuple((part.top, part.feature.id) for part in native if part.feature),
      ((BC42_TAG, 'clicktags.bc42'),))
    c('Source-author copy is sequenced separately from its transcriptome handoff',
      tuple(g.sequencing), ('tag_submission',))

REVIEWED=('mtz_dna', 'tco_cy5', 'conditions', 'assay_product', 'iedda')
