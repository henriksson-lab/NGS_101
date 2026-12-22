"""Private native DAP source route; no ampDAP or newer recipe inheritance."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage,SourceDiscrepancy,SourceClaim,AnnotationSlot
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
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

AUTHORITY = 'O’Malley et al., Cell 165 pp. 1280–1292, and the original Supplemental Experimental Procedures.'
SUPPLEMENT = 'O’Malley et al., Supplemental Experimental Procedures, DAP-seq genomic library preparation and capture.'
CORRECTION = 'Published Cell correction 10.1016/j.cell.2016.08.063, p. 1598'
ADAPTOR_A = 'CACGACGCTCTTCCGATCT'
ADAPTOR_CORE = 12
UNIVERSAL = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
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


def adaptor_parts():
    return (
        Segment('Adaptor A free arm', ADAPTOR_A[:-ADAPTOR_CORE - 1]),
        Segment('Adaptor A paired core', ADAPTOR_A[-ADAPTOR_CORE - 1:-1]),
        Segment('Adaptor A 3′ dT', ADAPTOR_A[-1]),
        Segment('Adaptor B paired core', CORRECTED_B[:ADAPTOR_CORE]),
        Segment('Adaptor B free arm', CORRECTED_B[ADAPTOR_CORE:]),
    )


def truncated_adaptor_scene():
    a_arm, a_core, a_tail, b_core, b_arm = adaptor_parts()
    scene = Scene()
    scene.strand('A', (a_arm, a_core, a_tail), label='Adaptor A')
    scene.anneal('B', (b_core, b_arm), to='A', pair=(b_core.name, a_core.name),
                 label='Corrected Adaptor B', mod5='P', unpaired=(a_arm.name, b_arm.name))
    scene.overhang('A', a_tail.name, polarity='3-prime', owner='adapter')
    return scene


def ligated_reference(insert):
    a_arm, a_core, a_tail, b_core, b_arm = adaptor_parts()
    tail = Segment('Genomic 3′ dA', 'A', inferred=True)
    opposite, = complement_segments((insert,))
    scene = Scene()
    scene.strand('top', (a_arm, a_core, a_tail, insert, tail, b_core, b_arm),
                 label='Selected sealed strand')
    scene.anneal('bottom', (a_arm, a_core, a_tail, opposite, tail, b_core, b_arm),
                 to='top', pair=(opposite.name, insert.name),
                 label='Selected complementary sealed strand', unpaired=(a_arm.name, b_arm.name))
    for strand, body in (('top', insert), ('bottom', opposite)):
        scene.junction(strand, a_tail.name, body.name)
        scene.junction(strand, tail.name, b_core.name)
    return scene


def protocol_graph():
    b=B('DAP-seq native Arabidopsis DNA affinity library',AUTHORITY,'SourceyoungArabidopsisleaves; nativeDNAmodificationpositionsunassigned');g=b.g
    b.op('extract','SourceextractgDNAfromyoungArabidopsisleaves',S.EXTRACTION,(b.stock('extraction_preparation','ActualsourcegDNAextractionstock, exactformulation/internalphysicalfatesunassembled',K.MOLECULAR,R.STRUCTURAL),b.cond('extraction_conditions','SourcegenomicDNAextractionconditionsunassembled')))
    insert = Segment('Unknown Arabidopsis genomic DNA interval', 'X' * 24, placeholder=True,
                     note='Schematic span; physical length and terminal groups unassigned')
    fragmented = Scene.duplex([insert], label='Internal duplex interval of fragmented native DNA')
    b.op('fragment', 'Fragment native Arabidopsis genomic DNA', S.FRAGMENTATION,
         (b.cond('fragment_conditions', 'Covaris S2 fragment preparation'),),
         state=fragmented)
    b.clean('fragment_cleanup', 'Recover fragmented DNA from the Sera-Mag preparation')
    insert_construct = Construct([insert], name='Selected native DNA interval')
    b.op('repair', 'Polish the duplex ends', S.END_REPAIR,
         (b.stock('end_it', 'Epicentre End-It DNA End-Repair Kit'),),
         state=blunt_duplex_scene(insert_construct), product='End-repaired genomic duplex')
    b.clean('repair_cleanup', 'Recover end-repaired DNA after precipitation')
    tailed = dA_tail_only(insert_construct, top_five_prime_phosphate=None,
                          bottom_five_prime_phosphate=None, inferred=True)
    b.op('tail', 'Add a 3′ dA to each end', S.TAILING,
         (b.stock('tail_polymerase', 'Klenow exo−'),
          b.stock('tail_datp', 'dATP', K.MOLECULAR, R.NUCLEOTIDES)),
         state=dA_tailed_scene(tailed), product='Representative dA-tailed genomic duplex')
    b.clean('tail_cleanup', 'Recover dA-tailed DNA after precipitation')
    adapter_inventory = truncated_adaptor_scene()
    adapter = g.input('truncated_truseq', 'Truncated TruSeq A/B adaptor preparation',
                      K.ADAPTER, state=adapter_inventory, source=SUPPLEMENT + ' ' + CORRECTION)
    template = b.x.state
    adapter_end, = adapter_inventory.overhangs
    geometry = AdapterLigationGeometry.known(
        'cohesive', template, adapter_inventory,
        statement='INFERRED — the printed A/B orders form a 12-base stem with a 3′ dT. '
                  'A compatible copy can contact the genomic 3′ dA at each end. '
                  'The product depicts the selected class with both nicks sealed at each end.',
        contact_pairs=tuple((adapter_end, substrate_end) for substrate_end in template.overhangs),
    )
    b.op('adapter_ligate', 'Ligate truncated TruSeq adaptors to the genomic fragment', S.LIGATION,
         ((adapter, R.STRUCTURAL), b.stock('ligation_preparation', 'Promega T4 DNA Fast Ligase')),
         geometry=geometry, state=ligated_reference(insert),
         product='Selected genomic duplex with an A/B adaptor at both ends')
    b.clean('adapter_cleanup', 'Recover adapter-ligated DNA from the Sera-Mag preparation')
    library = b.x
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
    pcr_source = SUPPLEMENT + ' ' + CORRECTION
    universal = Construct([Segment('Universal TruSeq primer', UNIVERSAL)], name='Universal TruSeq primer')
    forward_scene = Scene()
    forward_scene.strand('universal primer', universal.segments)
    forward = g.input('indexed_forward', universal.name, K.OLIGO,
                      chemical_state=universal, state=forward_scene, source=SUPPLEMENT)
    primer = Construct(corrected_index_parts(), name='Corrected index primer')
    corrected_index = Scene()
    corrected_index.strand('index primer', primer.segments)
    reverse = g.input('indexed_reverse', 'Corrected TruSeq index primer family', K.OLIGO,
                      state=corrected_index, chemical_state=primer, source=CORRECTION)
    polymerase = g.input('indexed_polymerase', 'Phusion DNA polymerase',
                         K.CATALYST, source=SUPPLEMENT)
    geometry = StrandPCRGeometry(
        eluted.state,
        (PCRStrandContact('top', reverse.id, primer, len(CORRECTED_B)),
         PCRStrandContact('bottom', forward.id, universal, ADAPTOR_CORE + 1)),
        'INFERRED — the index primer contacts Adaptor B. The universal primer '
        'pairs to the opposite strand across the dA and the 12-base Adaptor B stem.',
    )
    founder, universal_contact = geometry.bindings()
    first_copy = founder.product(name='First indexed copy')
    reciprocal = PrimerExtension(first_copy, universal, len(ADAPTOR_A),
                                  'The first copy creates the full Adaptor A-complement site.')
    top = [replace(part, inferred=True) for part in reciprocal.product()]
    indexed_view = Scene.duplex(top, label='INFERRED — indexed A/B library from the captured duplex')
    b.x = g.product('index_pcr_product', 'Indexed capture amplicons and reaction companions',
                    K.MOLECULAR, state=indexed_view, inferred=True)
    g.react('index_pcr', 'Amplify the recovered DNA with indexed TruSeq primers', S.PCR,
            ((eluted, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST)), (b.x,), source=pcr_source, geometry=geometry)
    for label, contact in (('First index-primer contact', founder),
                           ('First universal-primer contact', universal_contact),
                           ('Reciprocal universal-primer contact', reciprocal)):
        g.annotate(DetailView('index_pcr', 'INFERRED — ' + label,
                              contact.statement, state=contact.rows()))
    b.clean('pcr_cleanup', 'Recover indexed products after precipitation')
    run_source = 'Cell 165, p. 1290, DAP-seq and ChIP-seq Experiments'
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
         'fragment_conditions', 'fragment', 'fragment_cleanup_condition', 'fragment_cleanup',
         'end_it', 'repair', 'repair_cleanup_condition', 'repair_cleanup', 'tail_polymerase',
         'tail_datp', 'tail', 'tail_cleanup_condition', 'tail_cleanup', 'ligation_preparation',
         'adapter_ligate', 'adapter_cleanup_condition', 'adapter_cleanup',
         'tf_expression_preparation', 'tf_expression', 'tf_immobilize', 'halo_beads',
         'tf_wash', 'tf_wash_condition', 'tf_selection_component', 'dna_binding_conditions',
         'dna_capture', 'dna_wash_condition', 'dna_wash', 'elution_conditions', 'elute',
         'indexed_forward', 'indexed_polymerase', 'index_pcr', 'pcr_cleanup_condition',
         'pcr_cleanup'),
        SUPPLEMENT,
    )
    g.declare_reviewed_scope(('truncated_truseq', 'indexed_reverse'), SUPPLEMENT + ' ' + CORRECTION)
    g.add_source_item(SourceItem(
        'selected_geometry', 'Native library occupancy and delegated preparation',
        'The original supplement and correction support the compatible geometry. '
        'The exact End-It revision, physical occupancy and assignment of the study index remain open.'))
    g.cover_source_item(SourceCoverage(
        'selected_geometry', 'modelled', 'adapter_ligate',
        'Reviewed 2026-12-21 against the published Methods, mmc1 DAP-seq library section, '
        'mmc5 and the p. 1598 correction. End-It is a standard T4 polymerase/PNK end-repair kit; '
        'its blunt 5′-phosphorylated product does not depend on the kit revision (vendor rule '
        '2026-12-20). Ligation and PCR occupancy are drawn as scoped inferences from the corrected '
        'orders. The per-sample six-base index is a source-declared NNNNNN family, kept as a '
        'labelled sample-index placeholder.'))
    g.annotate(SourceDiscrepancy(
        'truncated_truseq', 'Adaptor B 5′ phosphate in the supplement and the correction',
        (SourceClaim('Original Supplemental Experimental Procedures (mmc1), DAP-seq library',
                     'Adapter B: GATCGGAAGAGCACACGTCTG, printed without a 5′ modification.'),
         SourceClaim(CORRECTION, 'Adaptor B: 5′ P-GATCGGAAGAGCACACGTCTG.')),
        'The model uses the corrected 5′-phosphorylated Adaptor B.',
        'The correction states that the phosphate required for ligation was omitted from the supplement.',
        'None for the drawn sequence; the authors corrected the printed order.'))
    g.annotate(SourceDiscrepancy(
        'indexed_reverse', 'TruSeq Index primer orientation in the supplement and the correction',
        (SourceClaim('Original Supplemental Experimental Procedures (mmc1), DAP-seq library',
                     '5′-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-NNNNNN-ATCTCGTATGCCGTCTTCTGCTTG.'),
         SourceClaim(CORRECTION, '5′-CAAGCAGAAGACGGCATACGAGAT-NNNNNN-GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC.')),
        'The model uses the corrected primer orientation.',
        'The correction states that the supplement printed the reverse complement of the primer used.',
        'The six-base index of each sample remains a placeholder.'))
    return g

PAGE_FILE = 'dap-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_views import render_annotations
    from protocol_graph import AnnotationSlot
    from seqprimers import diagram, read_spec, read_spec_table, TRUSEQ

    graph = protocol_graph()
    graph.require_publishable()
    title = 'Native Arabidopsis DAP-seq library preparation'
    start = graph.materials['repair_cleanup_kept']
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('tail_product', 'Add a 3′ dA at each end', 'The two 3′ tails are on opposite strands.'),
        ('adapter_ligate_product', 'Attach truncated TruSeq adaptors',
         'The 3′ dT on Adaptor A pairs with the genomic 3′ dA. Adaptor B supplies the corrected '
         '5′ phosphate at the other nick on each end.'),
        ('dna_bound', 'Retain DNA bound by the transcription factor',
         'The selected DNA stays with the affinity fraction.'),
        ('elute_product', 'Release the captured DNA',
         'The recovered DNA carries the same insert and adapter region into PCR.'),
        ('library', 'Copy and index the captured insert',
         'The first indexed copy creates the full reciprocal universal-primer site. '
         'The final duplex carries the same insert and a six-base sample index.'),
    ):
        output = graph.materials[key]
        workflow.react(action, output.state.rows(), name=action, note=note)
    return '\n'.join((
        head(title),
        '<main class="wrap" data-protocol-complete="true"><h1>' + title + '</h1>',
        '<p><a href="01_dap-seq.html">Research notes</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From native DNA to the indexed capture library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full affinity capture and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>TruSeq primer contacts before and after the first copy</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        diagram(Construct(graph.materials['library'].state.strands['top'].segs),
                (TRUSEQ['R1'],), caption='INFERRED — indexed library and candidate Read 1 site'),
        read_spec_table((read_spec('Read 1', 100, 'Genomic sequence from the selected affinity fraction',
                                   'include'),),
                        'The paper reports HiSeq 2500 single-end sequencing. The native Col-0 '
                        'MYB98 run SRR2926557 stores one fixed 100-base read. The six-base sample '
                        'index is present in the library. Its acquisition settings remain open.'),
        f'<p><a href="{DEPOSIT_EXAMPLE}">Native Arabidopsis archive example</a></p>',
        '</section>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('DNAadapterlibrarymadebeforebinding',g.steps['dna_capture'].inputs[0].material,'adapter_cleanup_kept')
    c('TFbeadfactoryactuallywashed',g.steps['tf_selection_component'].inputs[0].material,'tf_wash_kept')
    c('NoPCRerasurebeforebinding',list(g.steps).index('index_pcr')>list(g.steps).index('dna_capture'),True)
    c('ElutionuseswashedboundDNA',g.steps['elute'].inputs[0].material,'dna_wash_kept')
    c('Indexing references the physical eluate', g.steps['index_pcr'].geometry.template is
      g.materials['elute_product'].state, True)
    founder, universal_contact = g.steps['index_pcr'].geometry.bindings()
    c('Adaptor contacts both substrate tails', g.steps['adapter_ligate'].geometry.cohesive_end_compatibility(), True)
    c('Indexed first copy preserves six index positions',
      sum(bool(marker) for marker in founder.product().feature_axis()), 6)
    c('PCR footprints on the eluted duplex',
      (founder.anneal_nt, universal_contact.anneal_nt), (len(CORRECTED_B), 13))
    c('Final duplex preserves both primer ends',
      (g.materials['library'].state.strands['top'].segs[0].top,
       ''.join(part.top for part in g.materials['library'].state.strands['bottom'].segs).startswith(P7)),
      (UNIVERSAL, True))
    c('ProteinpreparationnotprimaryDNAtemplate',g.materials['tf_expression_preparation'].primary,False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.cell.2016.04.038_PMC4907330.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.cell.2016.04.038')):
        t=p.read_text();c('OriginalnativeDNAplusseparatewheatgermTF','truncated Illumina TruSeq adaptor' in t and 'in vitro wheat germ system' in t,True)
        c('OriginalsourceHiSeqSRmask','HiSeq 2500 with 100-bp SR reads' in t,True)
    c('Publishable graph',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
