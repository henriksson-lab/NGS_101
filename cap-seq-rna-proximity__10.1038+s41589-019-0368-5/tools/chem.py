"""Protocol-owned source-qualified partial graph; no finished-publication marker."""
from copy import deepcopy
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, oligo, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_model import role
from protocol_graph import (AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, Terminal, Disposition, SourceCoverage,
                            SourceItem, SequencingPlan)
from protocol_views import render_annotations
from pcr import PCRGeometry, PCRPrimer

def clean(g,key,x,procedure):
    reagent=g.input(key+'_condition',procedure,K.CONDITION)
    out=g.product(key+'_kept','Recovered source preparation; exact molecular recovery/carryover unquantified',K.MOLECULAR)
    waste=g.product(key+'_separated','Actual separated source workup fractions; no ideal molecular partition assumed',K.WASTE)
    g.react(key,procedure,S.CLEANUP,((x,R.TEMPLATE),(reagent,R.CONDITION)),(out,waste));g.discard(waste,'Actual source physical workup only.');return out

def op(g,key,x,label,kind,*,reagent=None,catalyst=False,product=None,reason='',changes_molecule=True,molecular=False,state=None):
    ports=[(x,R.TEMPLATE)]
    if reagent:
        stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION);ports.append((stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION))
    if molecular and kind in {S.CHEMICAL_CONVERSION,S.CROSS_LINKING}:
        cond=g.input(key+'_conditions',label+'; sourceconditions, notanotherphysicaldose',K.CONDITION);ports.append((cond,R.CONDITION))
    out=g.product(key+'_product',product or label+'; reaction remnants/carryover remain unassigned',K.MOLECULAR,state=state)
    g.react(key,label,kind,ports,(out,),reason=reason,changes_molecule=changes_molecule);return out

SOURCE='Wang et al.2019 DOI10.1038/s41589-019-0368-5; published SI MOESM15 Fig1–7/13–18,especially Fig16 ordered preparation. Main Methods/whole library geometry unreviewed.'
@dataclass(frozen=True)
class SelectedRNA:
    sequence:str
    marks:tuple[str,...]=()
    def __post_init__(self):
        if not self.marks:object.__setattr__(self,'marks',('native',)*len(self.sequence))
        if not self.sequence or set(self.sequence)-set('ACGU') or len(self.marks)!=len(self.sequence) or any(m not in {'native','oxidized_class','PA_adduct','clicked_biotin'} or (m!='native' and b!='G') for b,m in zip(self.sequence,self.marks)):raise ValueError('selected G-origin productive classes only; no universal site or adduct-structure prediction')
    def advance(self,positions,from_mark,to_mark):
        if (from_mark,to_mark) not in {('native','oxidized_class'),('oxidized_class','PA_adduct'),('PA_adduct','clicked_biotin')}:raise ValueError('only explicitly selected source-qualified reaction classes permitted')
        positions=frozenset(positions)
        if any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='G' or self.marks[i]!=from_mark for i in positions):raise ValueError('actual supplied substrate chemical class required')
        return replace(self,marks=tuple(to_mark if i in positions else m for i,m in enumerate(self.marks)))


PAGE_FILE = 'cap-seq.html'
TITLE = 'CAP-seq — RNA proximity labeling'


def selected_fragment(note, *, mod5='', mod3=''):
    scene = Scene()
    site = Segment('G-origin labeling site', 'G', inferred=True)
    scene.strand('Selected RNA', [role('RNA flank'), site, role('RNA flank toward 3′ end')],
                 label='INFERRED — RNA origin at a selected guanosine', mod5=mod5, mod3=mod3)
    scene.note('Selected RNA', note)
    return scene


MTND1_ORDERS = (
    ('MTND1 forward', 'CGATTCCGCTACGACCAACT'),
    ('MTND1 reverse', 'GGAATGCTGGAGATTGTAATGGG'),
)
MTND1_WINDOW = 'AACTTCCTACCACTCACCCT'
MTND1_QPCR_REFERENCE = (
    'CGATTCCGCTACGACCAACTCATACACCTCCTATGAAAAAACTTCCTACCACTCACCCTAGC'
    'ATTACTTATATGATATGTCTCCATACCCATTACAATCTCCAGCATTCC'
)
MTND1_QPCR_START = 4141

MTND1_SOURCE = ('Source Data Figure 2, sheet A-Mito enriched RNAs, MT-ND1; '
                'NC_012920.1 positions 4180–4199')


def rt_qpcr_orders():
    """Exact validation orders in published Supplementary Table 3."""
    for name, sequence in MTND1_ORDERS:
        yield oligo(name, [Segment(name, sequence)])


def mtnd1_qpcr_reference():
    forward, reverse = (PCRPrimer(name, sequence) for name, sequence in MTND1_ORDERS)
    template = Construct([Segment('MT-ND1 reference interval 4141–4250', MTND1_QPCR_REFERENCE)])
    return PCRGeometry.exact(template, forward, reverse,
                             statement='Both published qPCR primers bind the MT-ND1 reference interval.')


def mtnd1_rna_window():
    scene = Scene()
    site = Segment('Internal MT-ND1 RNA interval', MTND1_WINDOW.replace('T', 'U'), note=MTND1_SOURCE)
    scene.strand('RNA template', (site,), label='Conditional MT-ND1 template interval')
    scene.note('RNA template', 'The position of the CAP label relative to this window is unassigned.')
    return scene, site


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    acquisition = graph.sequencing['library_for_ngs']
    start = graph.materials['bound']
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('eluate', 'Recover captured RNA for reverse transcription',
         'The selected MT-ND1 reference window represents one reported enriched transcript. '
         'Its exact fragment ends and label position remain open.'),
        ('cdna', 'Copy a selected RNA interval into cDNA',
         'The conditional local hybrid shows complementary bases in this window. '
         'The actual RT primer and occupied contact remain open.'),
        ('library_for_ngs', 'Carry the copied interval into the indexed library',
         'Known insert sequence persists in the representative duplex. The adapter bodies '
         'and the way the index is attached remain open.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=output.label, note=caption)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_cap_seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Sequencing output', None,
                                   'RNA-derived cDNA supports transcript abundance comparisons', 'include'),),
                        'The published output identifies MT-ND1 in the mitochondrial-matrix '
                        'analysis. The library indexes alternate between biological replicates. '
                        'Read and index cycles remain open.'),
        '<h2>From the recovered RNA to the library</h2>',
        workflow_panel(route),
        '<details><summary>Full fragment recovery and library workflow</summary>',
        info(acquisition.limitation),
        workflow_panel(workflow_from_protocol_graph(graph, 'library_for_ngs')),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<details><summary>Independent MT-ND1 qPCR assay</summary>',
        info('Supplementary Figure 20 reports MT-ND1 as an RT-qPCR target. '
             'The Table 3 primers have inward-facing contacts on the MT-ND1 reference interval. '
             'These contacts pertain to the analytical assay.'),
        panel(mtnd1_qpcr_reference().rows(), caption='Table 3 primers on MT-ND1 reference DNA'),
        *rt_qpcr_orders(),
        '</details>',
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph('CAP-seq RNA proximity — published SI Fig16 route',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Source miniSOG-expressing cells; compartment/probe/illumination conditions for exact sequencing samples unassembled',K.MOLECULAR,primary=True)
    x=op(g,'photo_label',cells,'Source miniSOG/blue-light/PA photo-oxidative RNA labeling',S.CHEMICAL_CONVERSION,reagent='Actual source PA reactiveprobe; miniSOG alreadyincells, nofreshfreephotosensitizer',molecular=True,product='Selected PA-conjugated RNA plus oxidized/unmodified/background molecules; productive polymeric adduct identity unassembled')
    x=op(g,'extract',x,'Extract RNA from the labeled cells',S.EXTRACTION,
         reagent='Fig. 16 RNA extraction conditions; reagents unassigned',
         product='Recovered RNA preparation containing labeled and unlabeled RNA; carryover unassigned',
         reason='The figure establishes RNA recovery before fragmentation. Remaining cellular fractions and extraction chemistry are open.')
    x=op(g,'fragment',x,'Source Fig16 RNA fragmentation BEFORE click conjugation',S.FRAGMENTATION,reagent='source RNA-fragmentation conditions unreviewed',product='Fragmented modified/unmodified RNA and reaction remnants; no exact sizes/termini assigned',
         state=selected_fragment('Selected RNA fragment carrying a PA-derived alkyne.'))
    g.annotate(DetailView(
        x.id, 'INFERRED — Fragment ends if generated with the listed E6150S module',
        'The study reagent table lists E6150S. NEB describes 5′ hydroxyl and 3′ phosphate '
        'as product ends of magnesium fragmentation. The exact study assignment remains open.',
        state=selected_fragment('Conditional internal RNA fragment carrying the selected label.',
                                mod5='OH', mod3='p')))
    x=op(g,'click',x,'Source biotin-azide conjugation of extracted fragmented alkynyl RNA',S.CHEMICAL_CONVERSION,reagent='Actual source biotin-azide/click molecularsupplies; exactsequencing-sampleconditions/packagingunassembled',molecular=True,product='Selected clicked-biotin RNA adducts, residual PA/unmodified RNA and free reagent/products retained',
         state=selected_fragment('Click chemistry adds biotin to the selected RNA-associated label.'))
    beads=g.input('beads','Source streptavidin-coated beads',K.SELECTION)
    bound=g.product('bound','Source biotin-associated RNA fraction plus possible nonspecific/carryover species',
                    K.MOLECULAR, state=selected_fragment('Selected biotin-associated RNA retained on streptavidin.'))
    other=g.product('capture_other','Source nonselected companion fraction; exact further workup/disposal unassembled',K.MOLECULAR)
    g.react('capture','Source Fig16 streptavidin enrichment',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'No uninspected washing/disposal recipe assumed.'))
    fa = g.input('formamide', '95% formamide eluent', K.CONDITION)
    rna_window, reference_site = mtnd1_rna_window()
    eluate = g.product('eluate', 'Recovered RNA-containing eluate', K.MOLECULAR,
                       state=rna_window, inferred=True)
    residual = g.product('residual', 'Remaining bead-associated preparation', K.MOLECULAR)
    g.react('elute', 'Elute enriched RNA from the beads', S.EXTRACTION,
            ((bound, R.TEMPLATE), (fa, R.CONDITION)), (eluate, residual),
            changes_molecule=False,
            reason='Fig. 16 establishes the physical transfer into eluate. Adduct chemistry, '
                   'RNA conformation and recovery are unassigned.')
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Residual bead material and its downstream fate are unassigned.'))
    primer=g.input('rt_primer','Source RT primer, exact body/member/end unreviewed',K.OLIGO);rt=g.input('rt_enzyme','Source RT enzyme/recipe unreviewed',K.CATALYST)
    copied = deepcopy(eluate.state)
    cdna_insert = Segment('Illustrative internal MT-ND1 cDNA interval', revcomp(MTND1_WINDOW),
                          inferred=True, note=MTND1_SOURCE)
    copied.anneal('cDNA class', (cdna_insert,), to='RNA template',
                  pair=(cdna_insert.name, reference_site.name),
                  label='INFERRED — newly copied cDNA interval')
    copied.note('cDNA class', 'Fragment boundaries and the RT primer remain open.')
    cdna=g.product('cdna','Source RNA-derived cDNA plus original RNA/adduct/reagent remnants; copying outcomes unassigned',
                   K.MOLECULAR, state=copied, inferred=True)
    g.react('rt','INFERRED — copy RNA from the retained formamide eluate',S.REVERSE_TRANSCRIPTION,((eluate,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST)),(cdna,))
    validation_source = 'Supplementary Figures 16 and 20 and Supplementary Table 3'
    analytical_cdna = g.product('analytical_cdna', 'Separate cDNA for the MTND1 analytical route',
                                K.MOLECULAR, state=cdna.state, inferred=True)
    production_cdna = g.product('production_cdna', 'cDNA continuing to library preparation',
                                K.MOLECULAR, state=cdna.state, inferred=True)
    g.react('allocate_cdna_routes', 'INFERRED — distinguish analytical and sequencing contributions',
            S.SPLIT, ((cdna, R.TEMPLATE),), (analytical_cdna, production_cdna),
            changes_molecule=False, source=validation_source,
            reason='The figure shows two uses after RT. Their physical allocation and whether '
                   'one stock supplied both are unassigned.')
    assay_primers = []
    for key, (name, bases) in zip(('mtnd1_forward', 'mtnd1_reverse'), MTND1_ORDERS):
        order = Scene()
        order.strand('oligo', [Segment(name, bases)])
        assay_primers.append(g.input(key, name, K.OLIGO, state=order, source=validation_source))
    assay_mix = g.input('mtnd1_qpcr_mix', 'Analytical PCR polymerase supply; exact stock unassigned',
                        K.CATALYST)
    amplicon = Scene.duplex(
        [Segment('Source MTND1 amplicon interval', 'X' * 24, placeholder=True)],
        label='Representative analytical MTND1 amplicon duplex',
    )
    assay = g.product('mtnd1_qpcr', 'Independent MTND1 analytical PCR product',
                      K.QC, state=amplicon)
    measurement = g.product('mtnd1_qpcr_measurement', 'MTND1 qPCR measurement', K.QC)
    g.react('mtnd1_assay', 'Analyze the separate MTND1 cDNA preparation', S.PCR,
            ((analytical_cdna, R.TEMPLATE), (assay_primers[0], R.STRUCTURAL),
             (assay_primers[1], R.STRUCTURAL), (assay_mix, R.CATALYST)), (assay, measurement),
            geometry=PCRGeometry.unavailable(analytical_cdna.state,
                                             reason='The gene target and primer orders are published; '
                                                    'the actual occupied cDNA is unresolved.'),
            source=validation_source)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical material outside the sequencing library.'))
    g.mark_terminal(Terminal(measurement.id, Disposition.QC, 'Separate analytical result.'))
    prep=g.input('ngs_reagents','Actual source-delegated NGS molecularsupplies; identities/packaging blockedonunreviewedmain, notqPCRrecipe',K.MOLECULAR)
    # Figure 16 depicts a duplex with distinct terminal blocks at both ends.
    library_view = Scene.duplex((
        Segment('First library end', 'XXX', placeholder=True),
        cdna_insert,
        Segment('Second library end', 'XXX', placeholder=True),
    ), on=cdna_insert.name, label='INFERRED — duplex library with unassigned ends')
    library_view.note('top', 'Terminal blocks denote unidentified library ends. '
                             'Their widths in the figure give no base counts.')
    library = g.product('library', 'Source CAP-seq cDNA library with unresolved end geometry',
                        K.LIBRARY, state=library_view, inferred=True)
    g.react('library_boundary','Opaque source NGS library continuation',S.MAGIC,((production_cdna,R.TEMPLATE),(prep,R.STRUCTURAL)),(library,),reason='Supplementary Fig. 16 depicts the duplex library. The assembly operations, adapter identities and cleanup remain open.')
    acquisition_source = "Published Supplementary Figure 16 and Reporting Summary, Randomization"
    index_context = g.input('replicate_index_context', 'Library index allocation alternates between replicates',
                            K.CONDITION, source=acquisition_source)
    acquired = g.product('library_for_ngs', 'Prepared CAP-seq replicate library sent to sequencing',
                         K.LIBRARY, state=library.state)
    g.react('submit_library', 'Send the indexed replicate library to high-throughput sequencing',
            S.GENERIC, ((library, R.TEMPLATE), (index_context, R.CONDITION)),
            (acquired,), changes_molecule=False, source=acquisition_source,
            reason='Reported alternation assigns replicate identity at acquisition. '
                   'The earlier index installation step and physical placement remain unresolved.')
    g.declare_reviewed_scope((index_context.id, 'submit_library', acquired.id), acquisition_source)
    g.sequence(acquired, SequencingPlan(
        acquisition='unspecified',
        limitation='The published Reporting Summary specifies alternation of library indexes '
                   'between biological replicates. The selected index orders, acquisition roles, '
                   'read cycles and priming sites remain unresolved. Supplementary Figure 20 '
                   'compares RT enzymes for the qPCR branch. The sequencing abundance '
                   'comparison in Figure 21 does not specify the production RT selection.'))
    g.add_source_item(SourceItem(
        'replicate_indexes', 'Published Reporting Summary, Research design: Randomization',
        'Library indexes were alternated between biological replicates. '
        'The source does not assign members or place the indices physically.'))
    g.cover_source_item(SourceCoverage('replicate_indexes', 'modelled', index_context.id))
    g.declare_reviewed_scope(('cells','photo_label_reagent','photo_label_conditions','photo_label','extract_reagent','extract','fragment_reagent','fragment','click_reagent','click_conditions','click','beads','capture','formamide','elute'),SOURCE)
    g.declare_reviewed_scope(('rt', 'rt_primer', 'rt_enzyme', 'cdna', 'ngs_reagents',
                              'library_boundary', 'library'),
                             'Published Supplementary Figure 16, recovered RNA to RT and NGS. '
                             'Primer, enzyme and library reagents identify functional roles. Exact stocks remain open.')
    g.declare_reviewed_scope(('allocate_cdna_routes', 'mtnd1_assay', 'mtnd1_forward',
                              'mtnd1_reverse', 'mtnd1_qpcr_mix'), validation_source)
    g.add_source_item(SourceItem('unreviewed_main','Defining main Methods and full original library/readout geometry','https://doi.org/10.1038/s41589-019-0368-5'))
    return g

def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();x=SelectedRNA('ACGGU');o=x.advance({2},'native','oxidized_class');p=o.advance({2},'oxidized_class','PA_adduct');b=p.advance({2},'PA_adduct','clicked_biotin')
    c('productive selected chemistry preserves full RNA sequence',b.sequence,x.sequence)
    c('clicked adduct is chemically distinct from current free PA-alkyne class',b.marks,('native','native','clicked_biotin','native','native'))
    try:x.advance({2},'PA_adduct','clicked_biotin');bad=False
    except ValueError:bad=True
    c('click cannot bypass supplied alkynyl substrate',bad,True)
    c('oxidation alone does not assert all sites acquired PA',o.marks[2],'oxidized_class')
    g=protocol_graph();c('published fragment-before-click order retained',g.steps['click'].inputs[0].material,'fragment_product')
    copied = g.materials['cdna'].state.strands['cDNA class'].segs[0]
    c('Internal MT-ND1 cDNA interval remains in the retained library',
      g.materials['library_for_ngs'].state.strands['top'].segs[1], copied)
    c('The MT-ND1 template and cDNA view share the same reference register',
      (g.materials['cdna'].state.strands['cDNA class'].partner,
       revcomp(g.materials['eluate'].state.strands['RNA template'].segs[0].top.replace('U', 'T'))),
      ('RNA template', copied.top))
    reference = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'refseq-NC_012920.1.fasta',
                       'https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1')
    if have(c, reference):
        chromosome = ''.join(reference.path.read_text().splitlines()[1:])
        offset = MTND1_QPCR_START - 1
        c('The separate qPCR comparison uses the exact reference amplicon',
          chromosome[offset:offset + len(MTND1_QPCR_REFERENCE)], MTND1_QPCR_REFERENCE)
        reference_geometry = mtnd1_qpcr_reference()
        c('The reference geometry checks both source qPCR primer contacts',
          (reference_geometry.forward_hit.start, reference_geometry.reverse_hit.end),
          (0, len(MTND1_QPCR_REFERENCE)))
    c('source geometry boundary prevents finished publication',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
