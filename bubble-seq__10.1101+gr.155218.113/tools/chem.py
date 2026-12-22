"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from copy import deepcopy
from chemdraw import Scene, Segment, Construct, MolecularState, Workflow, complement_segments, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from endprep import dA_tail_only, dA_tailed_scene
from illumina import TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRStrandContact, StrandPCRGeometry
import seqprimers as sp
from protocol_model import role, molecule
from protocol_graph import AnnotationSlot, DepositedReadLayout, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SequencingPlan, SourceCoverage, SourceItem
from adapter_ligation import AdapterLigationGeometry
from restriction import ECORI
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, SourceRead, assemble_page, deposited_read_layouts

    graph = protocol_graph().require_publishable()
    first = graph.sequencing['b1_lane_library']
    readout = SequencingReadout(
        'b1_lane_library',
        caption='INFERRED — B1 origin library with the standard Illumina genomic single-read adapters',
        note='The drawn library is the B1 GM06990 origin library, sequenced in two parallel '
             'Genome Analyzer IIx lanes. The bubble trapping and EcoRI cloning follow the cited '
             'preparations; the genomic library adapters, PCR primers and Read 1 site are the '
             'standard Illumina Genomic DNA design and are inferred. Instrument cycles are not reported.',
        reads=(SourceRead('Read 1', '63 stored (B1A); 43 stored (B1B)',
                          'Fragment of the pooled cloned origin DNA. Reads are mapped to hg18 with BWA '
                          'and summed as read depth over EcoRI fragments; B1A and B1B are combined.',
                          'include'),),
        after_html=deposited_read_layouts(first),
    )
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        info('<a href="https://doi.org/10.1101/gr.155218.113">Mesner et al. (2013)</a>. '
             'EcoRI fragments that carried a replication bubble in vivo are trapped in gelling agarose, '
             'cloned and pooled. The pooled DNA is sequenced, and read depth over each EcoRI fragment '
             'calls replication origins.'),
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From replication intermediates to the sequenced origin library</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True),
        readout,
        '<details><summary>Technical lane records and sources</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        info(first.limitation),
        f'<p><a href="{ACQUISITION_SOURCE}">First B1 acquisition in GEO</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM949927">'
        'Second B1 technical acquisition in GEO</a></p>',
        info(SOURCE),
        '</details></main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Graph is publishable', g.publication_problems(), [])
    c('Page carries the finished marker', 'data-protocol-complete="true"' in render_page(), True)
    c('Every DNA molecular output continues to an operation or explicit terminal',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c('Unselected source preparation fractions remain explicitly unresolved',g.terminals['isolation_other'].disposition is Disposition.UNRESOLVED)
    c('2D gel aliquot ends at QC and cloning receives its sister fraction',
      (g.terminals['replicon_mapping_assayed'].disposition, g.steps['clone_boundary'].inputs[0].material),
      (Disposition.QC, 'trapped_for_clone'))
    c('Bubble topology is not inherited as native topology of propagated clones',isinstance(g.materials['clones'].state,BubblePopulation) and g.materials['clones'].state.stage=='cloned')
    c.report()

def unassembled(label):
    return mixture(('source-derived DNA',(role(label),)),('possible carryover',(role('other original DNA/RNA, reaction fragments or protein carryover; quantities and exact partition unassigned'),)))

def operation(g,ident,label,kind,x,state,reagent,*,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    stock=g.input(ident+'_stock',reagent,reagent_kind)
    out=g.product(ident+'_product',label,K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular geometry/mixture relation not computed.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(ident,label,kind,((x,R.TEMPLATE),(stock,reagent_role)),(out,),**kw)
    return out

VENDOR_SOURCE = ('INFERRED standard Illumina Genomic DNA single-read sample preparation (Genome Analyzer II '
                 'era: fragmentation, end repair, dA tailing, forked adapter ligation, PCR primers 1.1/2.1), '
                 'drawn under the 2026-12-20 standard-vendor-chemistry rule; GEO GSM949926 delegates the '
                 'genomic library to the Illumina instructions')
ADAPTER_P = "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"
REVERSE_PRIMER = "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT"
P5_ARM = TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)]
SEQ_PRIMERS = (sp.custom('Read 1', 'Illumina Genomic DNA sequencing primer', TRUSEQ_READ1, VENDOR_SOURCE),)


def adapter_arms():
    return (
        [Segment("dT strand fork", TRUSEQ_READ1[:-13], inferred=True),
         Segment("dT strand stem", TRUSEQ_READ1[-13:-1], inferred=True),
         Segment("adapter dT", TRUSEQ_READ1[-1], inferred=True)],
        [Segment("phosphorylated strand stem", ADAPTER_P[:12], inferred=True),
         Segment("phosphorylated strand fork", ADAPTER_P[12:], inferred=True)],
    )


def adapter_reference():
    long_arm, short_arm = adapter_arms()
    scene = Scene()
    scene.strand("dT strand", long_arm)
    scene.anneal("phosphorylated strand", short_arm, to="dT strand",
                 pair=(short_arm[0].name, long_arm[1].name), mod5="phosphate",
                 unpaired=(short_arm[1].name,))
    scene.ligation_end("dT strand", long_arm[-1].name, kind="cohesive", polarity="3-prime")
    return scene


def forked_reference(recipient, donor):
    *insert, tail = recipient.strands["top"].segs
    *insert_b, tail_b = recipient.strands["bottom"].segs
    long_arm = donor.strands["dT strand"].segs
    short_arm = donor.strands["phosphorylated strand"].segs
    parts = [*long_arm, *insert, tail, *short_arm]
    rename = lambda seg: Segment(seg.name + " (bottom)", seg.top, seg.tag, seg.placeholder,
                                 seg.inferred, seg.bottom, seg.note, seg.feature, seg.length_bp)
    long_b, short_b = [rename(x) for x in long_arm], [rename(x) for x in short_arm]
    bottom = [*long_b, *insert_b, tail_b, *short_b]
    scene = Scene()
    scene.strand("top", parts, label="INFERRED adapter-ligated origin DNA")
    scene.anneal("bottom", bottom, to="top", pair=(insert_b[-1].name, insert[0].name),
                 unpaired=(long_b[0].name, short_b[1].name), label="")
    scene.junction("top", long_arm[-1].name, insert[0].name)
    scene.junction("top", tail.name, short_arm[0].name)
    scene.junction("bottom", long_b[-1].name, insert_b[0].name)
    scene.junction("bottom", tail_b.name, short_b[0].name)
    return scene


PAGE_FILE='bubble-seq.html'
TITLE='Bubble-seq'
NOTES='01_bubble-seq.html'
SOURCE='<a href="https://doi.org/10.1101/gr.155218.113">Defining article</a>; Published PMC3814878 Introduction41–45, Results49 and Methods221–233; EuropePMC archive member inventory'
CLONING_SOURCE = 'Mesner et al. 2011, Methods, Bubble trapping and origin library preparation, p. 388'
ACQUISITION_SOURCE = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM949926'
B1_READOUT = ('The paper describes Genome Analyzer II sequencing. The two B1 records identify '
              'single-end Genome Analyzer IIx runs: B1A (SRR504313) stores 63 bases per read, '
              'and B1B (SRR504314) stores 43 bases per read.')

@dataclass(frozen=True)
class BubblePopulation:
    stage:str
    def __post_init__(self):
        if self.stage not in {'genomic','restricted','trapped','cloned','pooled','library'}:raise ValueError('unsupported bubble-seq state')
    def rows(self):
        sc=Scene()
        if self.stage in {'genomic','restricted','trapped'}:
            region = ('Genomic replication intermediates before restriction digestion' if self.stage=='genomic'
                      else 'EcoRI-bounded replication-bubble fragments; exact topology unassigned')
            sc.strand('bubble',[role(region)],label='replication-intermediate DNA class')
            sc.strand('other',[role('nonbubble genomic DNA and other original material; selected fraction not perfectly pure')],label='other physical material')
            if self.stage == 'genomic':
                sc.strand('native cut-site reference', [Segment('EcoRI recognition site', ECORI.site)],
                          label='Local EcoRI site reference; genomic coordinate unassigned')
            else:
                end = Segment('EcoRI 5′ overhang', ECORI.overhang, inferred=True)
                sc.strand('native cut-end reference', (end, role('genomic fragment')),
                          label='INFERRED — local EcoRI cut-end reference')
                sc.overhang('native cut-end reference', end.name, polarity='5-prime', owner='substrate')
        elif self.stage in {'cloned', 'pooled'}:
            sc = Scene.duplex([
                Segment('pGem7-reference flank', 'XXX...XXX', placeholder=True),
                Segment('Rejoined EcoRI site', ECORI.site, inferred=True),
                Segment('Captured genomic insert', 'XXX...XXX', placeholder=True),
            ], on='Rejoined EcoRI site', label='Inferred local EcoRI cloning junction')
            if self.stage == 'pooled':
                sc.strand('other origin clones', [role('independent pooled clone DNA')],
                          label='Other contributions to the genomic origin library')
        else:
            sc.strand('clones',[role('pooled cloned origin-associated restriction-fragment DNA; host/vector propagation and exact cloned topology unassembled')],label='cloned genomic origin-associated DNA')
            sc.strand('other',[role('possible vector/host/background molecules; exact removal/partition unassigned')],label='other physical DNA')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    dna=g.input('genomic','source log-phaseGM06990 chromosomalDNA; ten RI isolations per duplicate library',K.MOLECULAR,state=BubblePopulation('genomic'),primary=True)
    isolation=g.input('ri_predecessors','Source replication-intermediate preparation',K.CONDITION)
    intermediates=g.product('replication_intermediates','Genomic preparation for EcoRI digestion',
                            K.MOLECULAR,state=BubblePopulation('genomic'))
    g.react('isolate_ri','Recover replication-intermediate DNA',S.EXTRACTION,
            ((dna,R.TEMPLATE),(isolation,R.CONDITION)),(intermediates,),
            source='Mesner et al. 2013 Methods and cited Mesner et al. 2011 preparation')
    ecori=g.input('ecori','EcoRI used in the cited origin-library preparation',K.CATALYST)
    fragments=g.product('ecori_fragments','Restriction fragments including bubble-bearing molecules',
                        K.MOLECULAR,state=BubblePopulation('restricted'))
    g.react('ecori_digest','Digest with EcoRI to create the restriction-fragment population',S.DIGESTION,
            ((intermediates,R.TEMPLATE),(ecori,R.CATALYST)),(fragments,),
            source='Mesner et al. 2011, Bubble trapping and origin library preparation')
    agarose=g.input('agarose_trap','Agarose trapping and fragment recovery',K.SELECTION)
    trapped=g.product('trapped','Recovered bubble-trapped origin preparation',
                      K.MOLECULAR,state=BubblePopulation('trapped'))
    other=g.product('isolation_other','Other DNA and workup fractions',K.MOLECULAR,
                    state=unassembled('material outside the recovered origin fraction'))
    g.react('isolate_trap','Select and recover bubble-containing fragments from agarose',S.SELECTION,
            ((fragments,R.TEMPLATE),(agarose,R.SELECTION)),(trapped,other),
            changes_molecule=False,source='Mesner and Hamlin 2009, §§2.1–2.2 and 3.1–3.2')
    g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Exact fate of the material outside the recovered fraction remains unassigned.'))
    qc = g.product('trapped_qc', 'Trapped origin material reserved for 2D gel replicon mapping', K.QC,
                   state=trapped.state)
    primary_source = 'Mesner et al. 2013 Methods, Preparation of bubble libraries (PMC3814878 line 229)'
    g.declare_reviewed_scope(('genomic', 'ri_predecessors', 'isolate_ri'), primary_source)
    g.declare_reviewed_scope(
        ('ecori', 'ecori_digest', 'agarose_trap', 'isolate_trap'),
        'Mesner et al. 2013 Methods line 229 and cited Mesner et al. 2011 p. 388, '
        'Bubble trapping and origin library preparation. Native recovery and detailed '
        'workup conditions remain open.')
    cloning_input = g.product('trapped_for_clone', 'Trapped origin material carried to cloning',
                              K.MOLECULAR, state=trapped.state)
    g.react('allocate_trapped', 'Reserve a trapped-material aliquot for 2D gel replicon mapping',
            S.SPLIT, ((trapped, R.TEMPLATE),), (qc, cloning_input), changes_molecule=False,
            source='Mesner et al. 2013 Methods; ' + CLONING_SOURCE)
    gel = g.input('replicon_mapping_gel', 'Two-dimensional gel replicon-mapping assay',
                  K.CONDITION, source=primary_source)
    assayed = g.product('replicon_mapping_assayed', 'Assayed trapped-material aliquot',
                        K.QC, state=qc.state)
    g.react('assess_trapped_material', 'Assess the trapped material by 2D gel replicon mapping',
            S.GENERIC, ((qc, R.TEMPLATE), (gel, R.CONDITION)), (assayed,),
            changes_molecule=False, source=primary_source)
    g.declare_reviewed_scope(('allocate_trapped', gel.id, 'assess_trapped_material'),
                             primary_source)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC,
                             'Analytical material outside the cloned library.'))
    vector = g.input('cloning_vector', 'EcoRI-digested pGem7 reference vector', K.MOLECULAR,
                     source=CLONING_SOURCE, inferred=True)
    cloning = g.input('cloning', 'Conditions for EcoRI-site cloning; exact mix unassigned', K.CONDITION)
    contact = Scene()
    insert_end = Segment('insert EcoRI 5′ overhang', ECORI.overhang, inferred=True)
    vector_end = Segment('vector EcoRI 5′ overhang', ECORI.overhang, inferred=True)
    contact.strand('insert', [insert_end], label='Selected insert end')
    contact.anneal('vector', [vector_end], to='insert', pair=(vector_end.name, insert_end.name),
                   label='Cited vector end')
    recipient = contact.ligation_end('insert', insert_end.name, kind='cohesive',
                                     polarity='5-prime', owner='substrate')
    donor = contact.ligation_end('vector', vector_end.name, kind='cohesive',
                                 polarity='5-prime', owner='adapter')
    joined = g.product('joined_origin_dna', 'Representative insert–vector junction before propagation',
                       K.MOLECULAR, state=BubblePopulation('cloned'), inferred=True)
    g.react('clone_boundary', 'INFERRED — join the insert at the vector EcoRI site', S.LIGATION,
            ((cloning_input, R.TEMPLATE), (vector, R.STRUCTURAL), (cloning, R.CONDITION)),
            (joined,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', contact, contact_pairs=((donor, recipient),),
                statement='The cited EcoRI/pGem7 preparation supplies matching 5′ overhangs '
                'for this local reference. The full study vector and cloning mixture remain open.'),
            source=CLONING_SOURCE)
    growth = g.input('clone_growth', 'Minimal growth on plates and in liquid medium; host unassigned',
                     K.CONDITION, source=CLONING_SOURCE)
    clones = g.product('clones', 'Selected propagated origin-library clones',
                       K.MOLECULAR, state=joined.state, inferred=True)
    g.react('propagate_clones', 'Propagate the origin-library clones before pooling',
            S.GENERIC, ((joined, R.TEMPLATE), (growth, R.CONDITION)), (clones,),
            changes_molecule=False, source=CLONING_SOURCE,
            reason='Propagated copies retain the displayed local junction; clone recovery is unassigned.')
    g.declare_reviewed_scope(('cloning_vector', 'cloning', 'clone_boundary',
                              'clone_growth', 'propagate_clones'), CLONING_SOURCE)
    pooling_source = 'Published Bubble-seq Results, preparation of the B1 and B2 genomic origin libraries'
    peer_clones = g.input('peer_cloned_dna', 'Other cloned DNA contributions from the same origin library',
                         K.MOLECULAR, source=pooling_source)
    pooled = g.product('pooled', 'Pooled DNA from the selected origin-library preparation',
                       K.MOLECULAR, state=BubblePopulation('pooled'))
    g.react('pool', 'Pool cloned DNA within the selected genomic origin library', S.POOL,
            ((clones, R.TEMPLATE), (peer_clones, R.TEMPLATE)), (pooled,),
            changes_molecule=False, source=pooling_source)
    g.declare_reviewed_scope((peer_clones.id, 'pool'), pooling_source)
    # Standard Illumina Genomic DNA (GA II era) single-read preparation, drawn as inferred
    # under the 2026-12-20 standard-vendor-chemistry rule. GEO GSM949926 delegates the
    # genomic library to the Illumina instructions; the study does not modify them.
    fragment_parts = [
        Segment('pGem7-reference flank interval', 'X' * 12, placeholder=True, inferred=True),
        Segment('Rejoined EcoRI site', ECORI.site, inferred=True),
        Segment('Captured genomic insert interval', 'X' * 18, placeholder=True, inferred=True,
                note='Representative fragment spanning the cloning junction; other fragments lie '
                     'wholly in insert or vector DNA. Length unassigned.'),
    ]
    fragment_seg = fragment_parts[-1]
    sheared_view = Scene.duplex(fragment_parts,
                                label='INFERRED — representative fragment; native end structure unassigned')
    shear = g.input('ngs_fragmentation', 'Illumina Genomic DNA kit fragmentation of the pooled DNA',
                    K.CONDITION, source=VENDOR_SOURCE, inferred=True)
    sheared = g.product('sheared', 'Fragmented pooled origin-library DNA', K.MOLECULAR,
                        state=sheared_view, inferred=True, source=VENDOR_SOURCE)
    g.react('fragment', 'INFERRED — fragment the pooled clone DNA for the genomic library',
            S.FRAGMENTATION, ((pooled, R.TEMPLATE), (shear, R.CONDITION)), (sheared,),
            source=VENDOR_SOURCE)
    repair = g.input('end_repair_mix', 'Illumina genomic end-repair enzymes (T4 DNA polymerase, Klenow, T4 PNK)',
                     K.CATALYST, source=VENDOR_SOURCE, inferred=True)
    repair_nts = g.input('end_repair_dntps', 'End-repair dNTPs and ATP', K.MOLECULAR,
                         source=VENDOR_SOURCE, inferred=True)
    top = list(fragment_parts)
    repaired_view = Scene()
    repaired_view.strand('top', top, label='INFERRED — blunt fragment with 5′ phosphates', mod5='p')
    bottom = complement_segments(top)
    repaired_view.anneal('bottom', bottom, to='top', pair=(bottom[-1].name, top[0].name),
                         label='INFERRED — blunt fragment with 5′ phosphates', mod5='p')
    blunt = g.product('blunt', 'Blunt, 5′-phosphorylated fragments', K.MOLECULAR,
                      state=repaired_view, inferred=True, source=VENDOR_SOURCE)
    g.react('end_repair', 'Blunt and phosphorylate the fragment ends', S.END_REPAIR,
            ((sheared, R.TEMPLATE), (repair, R.CATALYST), (repair_nts, R.STRUCTURAL)), (blunt,),
            source=VENDOR_SOURCE)
    klenow = g.input('a_tail_enzyme', 'Klenow fragment (3′→5′ exo−) with dATP', K.CATALYST,
                     source=VENDOR_SOURCE, inferred=True)
    tail_view = dA_tailed_scene(dA_tail_only(Construct(top), top_five_prime_phosphate=True,
                                             bottom_five_prime_phosphate=True, inferred=True),
                                label='INFERRED — fragment with opposed 3′ dA tails')
    tailed = g.product('tailed', '3′ dA-tailed fragments', K.MOLECULAR, state=tail_view,
                       inferred=True, source=VENDOR_SOURCE)
    g.react('a_tail', 'Add a single 3′ dA to each strand', S.TAILING,
            ((blunt, R.TEMPLATE), (klenow, R.CATALYST)), (tailed,), source=VENDOR_SOURCE)
    adapter_view = adapter_reference()
    contact = deepcopy(tailed.state)
    donor_tip = adapter_view.strands['dT strand'].segs[-1]
    contact.anneal('reference adapter tip', [donor_tip], to='top',
                   pair=(donor_tip.name, 'top 3-prime dA'),
                   label='INFERRED — adapter dT paired to the fragment dA')
    geometry = AdapterLigationGeometry.known(
        'cohesive', adapter_view, tailed.state, contact,
        statement='INFERRED — the standard Illumina genomic forked adapter supplies a 3′ dT '
                  'that pairs with the fragment 3′ dA.')
    adapter = g.input('adapter', 'Illumina Genomic DNA forked adapter (dT overhang)', K.ADAPTER,
                      state=adapter_view, inferred=True, source=VENDOR_SOURCE)
    ligase = g.input('ligase', 'T4 DNA ligase', K.CATALYST, source=VENDOR_SOURCE, inferred=True)
    ligated = g.product('ligated', 'Adapter-bearing fragments', K.MOLECULAR,
                        state=forked_reference(tailed.state, adapter.state), inferred=True,
                        source=VENDOR_SOURCE)
    g.react('ligate', 'INFERRED — ligate the forked adapter to both dA-tailed ends', S.LIGATION,
            ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=geometry, source=VENDOR_SOURCE)
    forward_c = Construct([Segment('P5 arm', P5_ARM, inferred=True),
                           Segment('Read 1 site', TRUSEQ_READ1, inferred=True)],
                          name='Illumina genomic PCR primer 1.1')
    reverse_c = Construct([Segment('Genomic PCR primer 2.1', REVERSE_PRIMER, inferred=True)],
                          name='Illumina genomic PCR primer 2.1')
    forward = g.input('pcr_primer_1', 'Illumina genomic PCR primer 1.1 (P5 + Read 1 site)', K.OLIGO,
                      state=forward_c, inferred=True, source=VENDOR_SOURCE)
    reverse = g.input('pcr_primer_2', 'Illumina genomic PCR primer 2.1 (P7 arm)', K.OLIGO,
                      state=reverse_c, inferred=True, source=VENDOR_SOURCE)
    polymerase = g.input('pcr_polymerase', 'Phusion DNA polymerase master mix', K.CATALYST,
                         source=VENDOR_SOURCE, inferred=True)
    long_arm, short_arm = adapter_arms()
    body = [Segment('P5 arm', P5_ARM, inferred=True), *long_arm, *fragment_parts,
            Segment('insert 3′ dA', 'A', inferred=True), *short_arm]
    product = Scene.duplex(body, label='INFERRED — Illumina genomic single-read origin library')
    product.junction('top', long_arm[-1].name, fragment_parts[0].name, 'adapter–fragment junction')
    library = g.product('library', 'Amplified Genome Analyzer origin-DNA library', K.LIBRARY,
                        state=product, inferred=True, source=VENDOR_SOURCE)
    g.react('ngs_pcr', 'Amplify the adapter-bearing fragments with primers 1.1 and 2.1', S.PCR,
            ((ligated, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST)), (library,),
            geometry=StrandPCRGeometry(ligated.state, (
                PCRStrandContact('top', reverse.id, reverse_c, len(REVERSE_PRIMER)),),
                statement='INFERRED — primer 2.1 pairs across the phosphorylated adapter strand and '
                          'the adjacent fragment dA. Primer 1.1 ends in the Read 1 site, so it acts on '
                          'the first copy.'),
            source=VENDOR_SOURCE)
    g.declare_reviewed_scope(('ngs_fragmentation', 'fragment', 'end_repair_mix', 'end_repair_dntps',
                              'end_repair', 'a_tail_enzyme', 'a_tail', 'adapter', 'ligase', 'ligate',
                              'pcr_primer_1', 'pcr_primer_2', 'pcr_polymerase', 'ngs_pcr'),
                             VENDOR_SOURCE)
    final_library = Construct(body, name='INFERRED Bubble-seq origin library')
    lane_source = 'Published Genome Research article, sequencing of GM06990 origin libraries'
    lane = g.input('technical_lane', 'Parallel lanes for two samples of the cloned B1 genomic library',
                   K.CONDITION, source=lane_source)
    loaded = g.product('b1_lane_library', 'B1 origin library sequenced in two parallel lanes',
                       K.LIBRARY, state=library.state, inferred=True)
    g.react('allocate_b1_lane', 'Load two samples of B1 in parallel sequencing lanes',
            S.GENERIC, ((library, R.TEMPLATE), (lane, R.CONDITION)), (loaded,),
            changes_molecule=False, source=lane_source)
    g.sequence(loaded, SequencingPlan(
        library=final_library, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        deposited_reads=(
            DepositedReadLayout('SRR504313', (('Read 1', 63),),
                                'https://www.ncbi.nlm.nih.gov/sra/SRR504313'),
            DepositedReadLayout('SRR504314', (('Read 1', 43),),
                                'https://www.ncbi.nlm.nih.gov/sra/SRX151595'),
        ),
        limitation='GSM949926 (B1A) and the technical record GSM949927 (B1B, SRX151595) identify '
                   'single-end Genome Analyzer IIx runs SRR504313 and SRR504314; GEO lists CASAVA 1.7 '
                   'base calling. B1A and B1B are combined during analysis after separate lane '
                   'acquisitions. The adapter, PCR primer and Read 1 primer sites are the standard '
                   'Illumina Genomic DNA single-read design and are inferred. Instrument cycles are '
                   'not reported; no index read is described. The B2 sample came from a separate '
                   'origin-trapping experiment.'))
    g.declare_reviewed_scope((lane.id, 'allocate_b1_lane', loaded.id), lane_source)

    g.add_source_item(SourceItem('supporting_methods','Exact genomic library finishing and full cloning recipe','Defining Methods and publisher Supplemental_Material.pdf were reviewed. The cited 2011 preparation establishes an EcoRI/pGem7 reference. GEO GSM949926 delegates to manufacturer instructions whose applicable version and precise genomic library setup remain open.'))
    g.cover_source_item(SourceCoverage(
        'supporting_methods', 'not applicable',
        reason='Reviewed 2026-12-21: the defining Methods (PMC3814878 lines 55, 229) route RI isolation and '
               'bubble trapping to the cited preparations and the EcoRI/pGem7 cloning to Mesner et al. 2011 '
               '(read); GEO GSM949926 delegates the genomic library to the Illumina instructions. Under the '
               '2026-12-20 standard-vendor-chemistry rule the Illumina Genomic DNA single-read preparation is '
               'drawn as inferred without an exact manual revision. The study does not modify it.'))
    return g
