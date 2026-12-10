"""Private native DAP source route; no ampDAP or newer recipe inheritance."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, StrandPCRGeometry
from illumina import P7, TRUSEQ_READ2
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

AUTHORITY='Associated manuscript PMC4907330 Experimental Procedures 148/150/156/178 and published Cell correction 10.1016/j.cell.2016.08.063. Full supplements remain open.'
CORRECTION = 'Published Cell correction 10.1016/j.cell.2016.08.063, p. 1598'
CORRECTED_B = 'GATCGGAAGAGCACACGTCTG'
CORRECTED_INDEX_BODY = TRUSEQ_READ2[:-1]
DEPOSIT_EXAMPLE = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1925487'


def corrected_index_parts():
    return [
        Segment('TruSeq P7', P7),
        Segment('Six-base study index', 'N' * 6, placeholder=True,
                feature=feature('dap.sample_index', 'sample_index', 'unknown')),
        Segment('Index primer adapter-binding body', CORRECTED_INDEX_BODY),
    ]


def protocol_graph():
    b=B('DAP-seq nativeDNA associated-manuscript coarse preparation',AUTHORITY,'SourceyoungArabidopsisleaves; nativeDNAmodificationpositionsunassigned');g=b.g
    b.op('extract','SourceextractgDNAfromyoungArabidopsisleaves',S.EXTRACTION,(b.stock('extraction_preparation','ActualsourcegDNAextractionstock, exactformulation/internalphysicalfatesunassembled',K.MOLECULAR,R.STRUCTURAL),b.cond('extraction_conditions','SourcegenomicDNAextractionconditionsunassembled')))
    insert = Segment('Unknown Arabidopsis genomic DNA interval', 'X' * 24, placeholder=True,
                     note='Schematic span; physical length and terminal groups unassigned')
    fragmented = Scene.duplex([insert], label='Internal duplex interval of fragmented native DNA')
    b.op('fragment', 'Fragment native Arabidopsis genomic DNA', S.FRAGMENTATION,
         (b.cond('fragment_conditions', 'Study-specific fragmentation conditions unresolved'),),
         state=fragmented)
    adapter_inventory = Scene()
    adapter_inventory.strand('B', [Segment('Corrected Adaptor B', CORRECTED_B)], mod5='P')
    adapter = g.input('truncated_truseq','Truncated TruSeq stock with corrected Adaptor B',
                      K.ADAPTER,state=adapter_inventory,source=CORRECTION)
    adapted = Scene()
    attached = Segment('Ligated Adaptor B', CORRECTED_B, inferred=True)
    adapted.strand('B-bearing strand', (insert, attached),
                   label='INFERRED — selected genomic strand carrying Adaptor B')
    opposite_insert, = complement_segments([insert])
    adapted.anneal('opposite interval', (opposite_insert,), to='B-bearing strand',
                   pair=(opposite_insert.name, insert.name),
                   label='Paired genomic interval; adaptor continuation unresolved')
    adapted.junction('B-bearing strand', insert.name, attached.name,
                     'Inferred use of the 5′ phosphate to attach Adaptor B')
    geometry = AdapterLigationGeometry.unavailable(
        'The corrected Adaptor B order and 5′ phosphate are shown. The opposite strand, '
        'ligating register and occupied native junction remain open.', b.x.state, adapter_inventory)
    library=b.op('adapter_ligate','SourceligatetruncatedTruSeqadapter togenomicfragments',S.LIGATION,((adapter,R.STRUCTURAL),b.stock('ligation_preparation','Actualsourceadapterligationpreparedstock, enzyme/donor/formulationunassembled',K.MOLECULAR,R.STRUCTURAL)),geometry=geometry,state=adapted,product='Native gDNA adapterlibrary plus incomplete/unligatedclasses, native modification positions unassigned; no sourcepre-bindingPCR inselectedroute')
    b.x=g.input('tf_expression_preparation','ActualseparateHaloTF wheatgermexpressionpreparation, template/wholemolecularformulationunassembled',K.MOLECULAR)
    b.op('tf_expression','SourceHalo-taggedTFexpressed invitrowheatgermsystem',S.MAGIC,reason='Positive separateproteinexpression route; completeTF/template/translationproducts/internalmolecularstocks unassembled. Not anew sequencingDNAtemplate.')
    b.op('tf_immobilize','SourceimmobilizeexpressedHaloTFonMagneHaloTagbeads',S.BINDING,(b.stock('halo_beads','SourceMagneHaloTagbeads',K.SELECTION,R.SELECTION),))
    b.clean('tf_wash','SourcewashTFbeads beforeDNA libraryincubation')
    tfbeads=g.product('washed_tf_beads','Same physically washed HaloTF/bead selection preparation, not a fresh addition',K.SELECTION)
    g.react('tf_selection_component','Represent retained washed preparation as the actual selection reagent',S.GENERIC,((b.x,R.TEMPLATE),),(tfbeads,),changes_molecule=False);b.x=library
    bound=g.product('dna_bound','SourceHaloTFbead-retainedDNApreparation; unbound/offtarget/unligated populations andrecoveryunassigned',K.MOLECULAR,state=library.state);unbound=g.product('dna_unbound','ActualnonretainedDNA/workupfraction, laterfateunassigned',K.MOLECULAR)
    g.react('dna_capture','SourceincubatepreparednativeDNA librarywithwashedHaloTFbeads',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(tfbeads,R.SELECTION),b.cond('dna_binding_conditions','Actualsourcebindingconditions/quantitiesunassembled')),(bound,unbound));g.mark_terminal(Terminal(unbound.id,Disposition.UNRESOLVED,'Nonretainedcapturefraction notimplicitlysequenced.'));b.x=bound
    b.clean('dna_wash','SourcewashDNA-boundTFbeads')
    eluted = g.product('elute_product', 'DNA eluted from the washed capture beads',
                       K.MOLECULAR, state=b.x.state)
    beads = g.product('elution_beads', 'Capture beads and any retained material', K.MOLECULAR)
    g.react('elute', 'Elute DNA from the washed capture beads', S.EXTRACTION,
            ((b.x, R.TEMPLATE), b.cond('elution_conditions', 'Source elution operation; chemistry unassigned')),
            (eluted, beads))
    g.mark_terminal(Terminal(beads.id, Disposition.UNRESOLVED, 'Fate after elution is unassigned.'))
    pcr_source = 'Associated PMC4907330 DAP-seq Methods Summary, line 148'
    forward = g.input('indexed_forward', 'Forward priming role; order and packaging unassigned',
                      K.OLIGO, source=pcr_source)
    primer = Construct(corrected_index_parts(), name='Corrected index primer')
    corrected_index = Scene()
    corrected_index.strand('index primer', primer.segments)
    reverse = g.input('indexed_reverse', 'Corrected TruSeq index primer family', K.OLIGO,
                      state=corrected_index, chemical_state=primer, source=CORRECTION)
    polymerase = g.input('indexed_polymerase', 'PCR catalyst; identity and packaging unassigned',
                         K.CATALYST, source=pcr_source)
    geometry = StrandPCRGeometry(
        eluted.state,
        (PCRStrandContact('B-bearing strand', reverse.id, primer, len(CORRECTED_B)),),
        'INFERRED — the corrected index primer contacts Adaptor B on the selected eluted strand. '
        'Its 3′ end faces the insert. The opposite primer and native ligation occupancy remain open.',
    )
    founder, = geometry.bindings()
    indexed_view = Scene()
    indexed_view.strand('indexed first copy', [replace(part, inferred=True)
                                               for part in founder.product()],
                        label='INFERRED — first copy from the corrected index primer')
    b.x = g.product('index_pcr_product', 'Indexed capture amplicons and reaction companions',
                    K.MOLECULAR, state=indexed_view, inferred=True)
    g.react('index_pcr', 'Amplify the recovered DNA with indexed TruSeq primers', S.PCR,
         ((eluted, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
          (polymerase, R.CATALYST)), (b.x,), source=pcr_source,
         geometry=geometry)
    g.annotate(DetailView('index_pcr', 'INFERRED — corrected TruSeq index primer contact',
                          geometry.statement, state=founder.rows()))
    run_source = 'Associated PMC4907330 DAP-seq Methods Summary, line 148'
    device = g.input('hiseq_2500', 'Illumina HiSeq 2500', K.CONDITION, source=run_source)
    lib = g.product('library', 'Native Arabidopsis DNA capture library submitted for sequencing',
                    K.LIBRARY, state=b.x.state)
    g.react('load', 'Submit the recovered plant DAP-seq library for single-read acquisition',
            S.GENERIC, ((b.x, R.TEMPLATE), (device, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((device.id, 'load', lib.id), run_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 100},
        limitation='The published DAP-seq Methods report HiSeq 2500 single-read sequencing. '
                   'Native primer landing and index acquisition remain open.',
    ))
    g.declare_reviewed_scope(
        ('source', 'extraction_preparation', 'extraction_conditions', 'extract',
         'fragment_conditions', 'fragment', 'ligation_preparation', 'adapter_ligate',
         'dna_binding_conditions', 'dna_capture', 'dna_wash_condition', 'dna_wash',
         'elution_conditions', 'elute', 'indexed_forward', 'indexed_polymerase', 'index_pcr'),
        'Associated PMC4907330 DAP-seq and ChIP-seq Experiments, Methods Summary. '
        'This supports the operation order for native Arabidopsis DNA and the indexed PCR role. '
        'Exact reagents, contacts, and counterpart adapter remain open.',
    )
    g.declare_reviewed_scope(
        ('truncated_truseq', 'indexed_reverse'),
        CORRECTION + ' Corrected printed Adaptor B and index-primer family only.',
    )
    g.add_source_item(SourceItem('unavailable_sources','Actual Supplemental Experimental Procedures PDFs mmc1/mmc5 remain unavailable.','The published correction supplies Adaptor B and the index primer, with the opposite strand, full ligation geometry and final source coverage still open.'));return g

PAGE_FILE = 'dap-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_views import render_annotations
    from protocol_graph import AnnotationSlot
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'Native Arabidopsis DAP-seq library preparation'
    start = graph.materials['fragment_product']
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('adapter_ligate_product', 'Attach truncated TruSeq adapters',
         'The corrected 5′ phosphate supports ligation of Adaptor B to the selected strand. '
         'The opposite adapter strand remains unresolved.'),
        ('dna_bound', 'Retain DNA bound by the transcription factor',
         'The selected DNA stays with the affinity fraction.'),
        ('elute_product', 'Release the captured DNA',
         'The recovered DNA carries the same insert and adapter region into PCR.'),
        ('library', 'Copy the captured insert from the indexed primer',
         'The inferred first copy retains the genomic interval and acquires a six-base sample index. '
         'The second priming site and final duplex remain open.'),
    ):
        output = graph.materials[key]
        workflow.react(action, output.state.rows(), name=action, note=note)
    return '\n'.join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_dap-seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', 100, 'Genomic sequence from the selected affinity fraction',
                                   'include'),),
                        'HiSeq 2500 single-end sequencing. GEO sample GSM1925487 matches native '
                        'Col-0 DNA captured with MYB98 on the same instrument. The native read '
                        'primer and index acquisition remain open.'),
        f'<p><a href="{DEPOSIT_EXAMPLE}">Native Arabidopsis archive example</a></p>',
        '<h2>From native DNA to the indexed capture library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full affinity capture and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>Corrected index primer at the Adaptor B region</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('DNAadapterlibrarymadebeforebinding',g.steps['dna_capture'].inputs[0].material,'adapter_ligate_product')
    c('TFbeadfactoryactuallywashed',g.steps['tf_selection_component'].inputs[0].material,'tf_wash_kept')
    c('NoPCRerasurebeforebinding',list(g.steps).index('index_pcr')>list(g.steps).index('dna_capture'),True)
    c('ElutionuseswashedboundDNA',g.steps['elute'].inputs[0].material,'dna_wash_kept')
    c('Indexing references the physical eluate', g.steps['index_pcr'].geometry.template is
      g.materials['elute_product'].state, True)
    founder, = g.steps['index_pcr'].geometry.bindings()
    c('Indexed first copy follows the genomic insert and keeps the sample index',
      (founder.site()[1] - founder.site()[0], sum(bool(feature) for feature in founder.product().feature_axis()),
       founder.product().top() == ''.join(
           part.top for part in g.materials['library'].state.strands['indexed first copy'].segs)),
      (len(CORRECTED_B), 6, True))
    c('ProteinpreparationnotprimaryDNAtemplate',g.materials['tf_expression_preparation'].primary,False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.cell.2016.04.038_PMC4907330.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.cell.2016.04.038')):
        t=p.read_text();c('OriginalnativeDNAplusseparatewheatgermTF','truncated Illumina TruSeq adaptor' in t and 'in vitro wheat germ system' in t,True)
        c('OriginalsourceHiSeqSRmask','HiSeq 2500 with 100-bp SR reads' in t,True)
    c('Privatepartialremainsunready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
