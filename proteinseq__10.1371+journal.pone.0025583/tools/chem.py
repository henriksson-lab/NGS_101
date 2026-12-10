from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      duplex_rows, feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan, DetailView, AnnotationSlot
from page import head,info
import seqprimers as sp
from protocol_views import render_annotations
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=kind is not S.BINDING);return y
    def clean(key,x,label,*,state=None):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR,state=state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g, x, limitation):
    g.sequence(x, SequencingPlan(acquired_roles=('Read 1',), read_lengths={'Read 1': 95},
                                 read_uses={'Read 1': 'extract_then_include'}, limitation=limitation))
def incomplete(g):
    g.declare_reviewed_scope(tuple(g.materials)+tuple(g.steps),SOURCE)
    g.add_source_item(SourceItem(
        'unassembled', 'Production reporter continuity and sequenced library contacts',
        'Main Methods separates universal PCR, sample indexing and enrichment. Published '
        'Table S8 assigns the indexing and enrichment orders. Table S7 belongs to the '
        'separate multiplex qPCR endpoint. Native NGS universal primer assignment, '
        'complete retained reporter strands and occupied GAIIx contacts remain open, '
        'along with unassigned study pools and delegated reagent preparation.'))
    return g


from protocol_graph import Terminal,Disposition

def save(g,key,x,label):
    take=g.product(key+'_aliquot',label,K.MOLECULAR,state=x.state,
                   inferred=x.inferred,source=x.source)
    rest=g.product(key+'_remainder','Remaining preparation; later use unassigned',K.MOLECULAR)
    g.react(key,'Physical aliquot: '+label,S.SPLIT,((x,R.TEMPLATE),),(take,rest),
            changes_molecule=False)
    g.terminals[rest.id]=Terminal(rest.id,Disposition.STORED,'Remainder retained explicitly; later fate unassigned.')
    return take


def measure(g,key,x,label):
    aliquot = g.product(key+'_aliquot', 'Separate analytical aliquot; volume unassigned',
                        K.MOLECULAR, state=x.state)
    keep = g.product(key+'_production', 'Production stock retained separately from qPCR',
                     K.MOLECULAR, state=x.state)
    g.react(key+'_split', 'Separate analytical sample: '+label, S.SPLIT,
            ((x,R.TEMPLATE),), (aliquot,keep), changes_molecule=False)
    measured=g.product(key+'_qc','Analytically assayed aliquot: '+label,K.QC)
    estimate = g.product(key+'_estimate', 'qPCR quantification result; pooling rule unassigned', K.QC)
    forward = g.input(key+'_forward', 'Forward primer for library quantification; order unassigned', K.OLIGO)
    reverse = g.input(key+'_reverse', 'Reverse primer for library quantification; order unassigned', K.OLIGO)
    enzyme = g.input(key+'_polymerase', 'Library qPCR enzyme role; reagent identity unassigned', K.CATALYST)
    g.react(key, label, S.PCR,
            ((aliquot, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (enzyme, R.CATALYST)), (measured,estimate),
            geometry=PCRGeometry.unavailable(aliquot.state,
                reason='The Methods distinguish quantification of the E-Gel-selected sequencing products '
                       'from reporter-specific qPCR. The Platinum Taq named for sequencing '
                       'production does not identify this analytical reagent or its primer pair.'))
    g.terminals[measured.id]=Terminal(measured.id,Disposition.QC,'Analytical aliquot not the production material pooled for sequencing.')
    g.mark_terminal(Terminal(estimate.id, Disposition.QC, 'Quantification recorded; its use in pooling is unassigned.'))
    return keep

def render_page():
    graph = protocol_graph()
    plan = graph.sequencing[ENDPOINT]
    ready, _ = probe_1_join()
    workflow = Workflow(MolecularState("Selected probe pair on the sliding splint", tuple(ready.rows())),
                        track_graph=False)
    for key, action, note in (
        ("ligation_product", "Join the selected probe ends",
         "The sealed DNA junction identifies the selected reporter."),
        ("universal_pcr_product", "Copy and amplify the joined reporter",
         "The selected duplex uses compatible Table S7 contacts. Native sequencing-production primer occupancy remains open."),
        ("indexed", "Add the inline index by primer extension",
         "The two extensions place the index-bearing tail and the opposite flow-cell tail on different daughters."),
        ("enrich_product", "Copy the tails and amplify the indexed reporter",
         "The conditional Table S8 product spans 195 bases. The source reports a nominal 199-base gel band."),
        ("egel_kept", "Recover the selected sequencing library",
         "The gel-selected material is represented by its reported library regions."),
    ):
        output = graph.materials[key]
        rows = duplex_rows(output.state) if isinstance(output.state, Construct) else output.state.rows()
        workflow.react(action, rows, name=output.label, note=note)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>', info(LIMIT),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(
            (sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                          'Six-base sample index and protein-specific DNA reporter sequence',
                          plan.read_uses['Read 1']),),
            plan.limitation),
        info('Count uniquely mapped reporter reads by protein after sample demultiplexing.'),
        '<h2>Join the selected reporter and add the sequencing index</h2>',
        workflow_panel(workflow),
        '<details><summary>Full production path and library quantification</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)), '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))


from illumina import P5,P7
TITLE='ProteinSeq — published solid-phase PLA and NGS continuation'
SOURCE='Published PMC3183061 Methods194–274, Figure S3 and Table S8 (s012 DOCX)'
LIMIT='Private incomplete graph. A selected probe pair has source-backed sliding-splint contacts and conditional copying views. Native NGS preamplification primer assignment, complete reporter and read geometry, production pools, and delegated reagent preparation remain open.'
ENDPOINT='loaded_pool'
INDEX1=P5+'TCTTTCCCTACACGACGCTCTTCCGATC'+'CGTGAT'+'GCGAAACCTGGTCCGGTATC'
REVERSE=P7+'CGATTCGAGAACGTGACTGC'
def index_primer():
    return Construct([Segment('source P5 prefix',P5),Segment('source intervening sequence','TCTTTCCCTACACGACGCTCTTCCGATC'),Segment('source index1','CGTGAT',feature=feature('proteinseq.index1','sample_index','fixed',note='Printed TableS8 member; not an assigned experimental sample.')),Segment('source primer body','GCGAAACCTGGTCCGGTATC')])
UNIVERSAL_FORWARD = "CGATTCGAGAACGTGACTGC"
UNIVERSAL_REVERSE = "GCGAAACCTGGTCCGGTATC"


def indexing_precursor(reporter):
    """Conditional amplified core copied from the carried joined reporter."""
    sequence = reporter.top()
    left = sequence.index(UNIVERSAL_FORWARD) + len(UNIVERSAL_FORWARD)
    right = sequence.index(revcomp(UNIVERSAL_REVERSE))
    return Construct([
        Segment("Index forward binding arm", UNIVERSAL_REVERSE, inferred=True),
        Segment("Copy of selected reporter interior", revcomp(sequence[left:right]), inferred=True),
        Segment("Index reverse binding arm", revcomp(UNIVERSAL_FORWARD), inferred=True),
    ], name="Conditional preamplified probe 1 reporter")


def first_index_extension(template, forward, reverse):
    """Show the two separate duplex classes produced by one indexing extension."""
    forward_tail = tuple(replace(part, inferred=True) for part in forward.segments[:-1])
    reverse_tail = replace(reverse.segments[0], name="P7 extension", inferred=True)
    paired_core = complement_segments(template.segments)
    anchor = template.segments[0].name
    scene = Scene()
    scene.strand("forward_daughter", (*forward_tail, *template.segments),
                 label="INFERRED — P5/index-bearing daughter")
    scene.anneal("reverse_parent", paired_core, to="forward_daughter",
                 pair=(anchor + "'", anchor), label="parental strand")
    scene.strand("forward_parent", template.segments, label="parental strand")
    scene.anneal("reverse_daughter", (reverse_tail, *paired_core), to="forward_parent",
                 pair=(anchor + "'", anchor), label="INFERRED — P7-bearing daughter")
    scene.blank(before="forward_parent")
    return scene


PROBE_1_ACCEPTOR = 'AAAAACGATTCGAGAACGTGACTGCCATGGCTATTATGATGTCTGAGGCCCTATCCCTG'
PROBE_1_DONOR = 'AGTCTATATGCCCGATGCTGAATTAGTATCGATCGATACCGGACCAGGTTTCGCAAAAA'
PAIR_1_SPLINT = 'GGAUAGGGACUCAGAUAUAC'[::-1]


def probe_1_join():
    """Figure S1 pair 1, with exact local template and unassigned occupancy."""
    acceptor = Segment('Probe 1 free 3′ arm', PROBE_1_ACCEPTOR[-10:])
    donor = Segment('Probe 1 free 5′ arm', PROBE_1_DONOR[:10])
    donor_splint = Segment('Splint interval at donor side', PAIR_1_SPLINT[:10])
    acceptor_splint = Segment('Splint interval at acceptor side', PAIR_1_SPLINT[10:])
    annealed = Scene()
    annealed.strand('splint', (donor_splint, acceptor_splint))
    annealed.anneal('acceptor', (acceptor,), to='splint', pair=(acceptor.name, acceptor_splint.name),
                    label='Probe 1 acceptor, local window', mod3='OH')
    annealed.anneal('donor', (donor,), to='splint', pair=(donor.name, donor_splint.name),
                    label='Probe 1 donor, local window', mod5='p')
    annealed.ligation_end('acceptor', acceptor.name, kind='splinted', polarity='3-prime',
                         owner='substrate')
    annealed.ligation_end('donor', donor.name, kind='splinted', polarity='5-prime',
                         owner='adapter')
    joined = Scene()
    joined.strand('probe pair 1', (
        Segment('Acceptor upstream sequence', PROBE_1_ACCEPTOR[:-10]), acceptor,
        donor, Segment('Donor downstream sequence', PROBE_1_DONOR[10:]),
    ), label='INFERRED — selected joined reporter from probe pair 1',
        mod5='antibody-linked end', mod3='antibody-linked end')
    joined.junction('probe pair 1', acceptor.name, donor.name, 'Sealed probe junction')
    return annealed, joined

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    x=g.input('sample','Source diluted protein/plasma preparation',K.BIOLOGICAL,primary=True)
    x=op('capture',x,'Incubate 5µL pooled capture-antibody beads with45µL sample;1.5h RT rotation','Source biotinylated capture-antibody streptavidin beads/PLA buffer;manufacturing predecessor unreviewed',kind=S.BINDING,reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL)
    x=clean('capture_wash',x,'Two magnetic PBS/0.05%Tween washes;keep beads and associated classes')
    x=op('probe',x,'50µL paired antibody–DNA probe mix,1.5h RT rotation','Source antibody conjugates carrying5′ or3′ thiol-associated DNA;sequences/conjugation geometry unreviewed',kind=S.BINDING,reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL)
    x=clean('probe_wash',x,'Two magnetic washes;keep bead fraction,do not assert perfect binding specificity')
    annealed, joined = probe_1_join()
    splint_stock = Scene()
    splint_stock.strand('splint', (Segment('Figure S1 pair 1 splint interval', PAIR_1_SPLINT),))
    splint = g.input('splint', 'Sliding splint with the Figure S1 pair 1 window',
                    K.OLIGO, state=splint_stock)
    ligase = g.input('ampligase', 'Source AmpLigase', K.CATALYST)
    nad = g.input('ligation_nad', 'Source NAD in ligation mixture', K.MOLECULAR)
    y = g.product('ligation_product', 'Ligation preparation with a selected sealed reporter',
                  K.MOLECULAR, state=joined, inferred=True)
    g.react('ligation', 'INFERRED — seal a cognate probe pair on the sliding splint',
            S.LIGATION, ((x,R.TEMPLATE),(splint,R.STRUCTURAL),(ligase,R.CATALYST),
                         (nad,R.STRUCTURAL)), (y,),
            geometry=AdapterLigationGeometry.known(
                'splinted', annealed,
                statement='Figure S1 places both 10-base terminal contacts at the same nick '
                          'for pair 1. Tables S5 and S6 establish the probe orders.'))
    x=clean('ligation_wash',y,'One source bead wash after ligation;associated DNA and proteins remain',state=joined)
    uf = g.input('universal_forward', 'Universal forward primer role', K.OLIGO)
    ur = g.input('universal_reverse', 'Universal reverse primer role', K.OLIGO)
    taq = g.input('universal_polymerase', 'Platinum Taq DNA polymerase for universal PCR',
                  K.CATALYST, source=SOURCE + '; Universal PCR amplification')
    ung = g.input('universal_ung', 'Uracil-N-glycosylase in the reported NGS preamplification mix',
                  K.CATALYST, source=SOURCE)
    nucleotides = g.input('universal_dntps', 'Source Fermentas dNTP mix; nucleotide composition unassigned',
                          K.MOLECULAR, source=SOURCE)
    buffer = g.input('universal_buffer', 'Source potassium acetate, Tris acetate and magnesium acetate buffer',
                     K.CONDITION, source=SOURCE)
    reporter = Construct(x.state.strands['probe pair 1'].segs, name='Selected joined probe 1 reporter')
    y = g.product('universal_pcr_product', 'New PCR copies plus original reaction classes',
                  K.MOLECULAR, state=indexing_precursor(reporter), inferred=True, source=SOURCE)
    reverse_probe = PCRPrimer('Table S7 universal reverse', UNIVERSAL_REVERSE,
                              len(UNIVERSAL_REVERSE))
    initial_copy = PrimerExtension(
        reporter, Construct([Segment(reverse_probe.name, reverse_probe.sequence)]),
        reverse_probe.anneal_nt,
        'The Table S7 reverse order can bind the joined reporter before a complementary strand exists.',
    )
    opposite = PCRGeometry.exact(
        y.state, reverse_probe,
        PCRPrimer('Table S7 universal forward', UNIVERSAL_FORWARD, len(UNIVERSAL_FORWARD)),
        statement='Conditional duplex bounded by the Table S7 universal primer sites. '
                  'Study-specific NGS preamplification orders and occupancy remain unverified.',
    )
    g.annotate(DetailView(x.id, 'INFERRED — first copy from the joined probe pair',
                         initial_copy.statement, state=initial_copy.rows()))
    g.annotate(DetailView(x.id, 'INFERRED — later contacts on the selected PCR duplex',
                         opposite.statement, state=opposite.rows()))
    g.react('universal_pcr', 'Preamplify the recovered reporter preparation for 35 cycles',
            S.PCR, ((x, R.TEMPLATE), (uf, R.STRUCTURAL), (ur, R.STRUCTURAL), (taq, R.CATALYST),
                    (ung, R.CATALYST), (nucleotides, R.STRUCTURAL), (buffer, R.CONDITION)),
            (y,), geometry=PCRGeometry.unavailable(
                x.state, reason='The checked order comparison covers the Table S7 assay. Native '
                                'NGS primer assignments and occupancy are still open.'))
    x = y
    x=save(g,'preamp_split',x,'24µL preamplification preparation for indexing')
    index_source = 'ProteinSeq Methods, DNA sequencing, PMC3183061 line 248'
    index_stock = g.input('index_stock', '26 µL prepared indexing mixture', K.MOLECULAR,
                          source=index_source)
    f = g.product('index_forward', 'Table S8 Index 1 forward example', K.OLIGO,
                  state=index_primer())
    r = g.product('index_reverse', 'Table S8 reverse primer', K.OLIGO,
                  state=Construct([Segment('source P7 prefix', P7),
                                   Segment('source reverse body', 'CGATTCGAGAACGTGACTGC')]))
    index_mix = g.product('index_pcr_mix', 'Platinum Taq in the indexing mixture', K.CATALYST)
    index_nt = g.product('index_dntps', 'dNTPs in the indexing mixture', K.MOLECULAR)
    index_buffer = g.product('index_buffer', 'Special PCR buffer in the indexing mixture', K.CONDITION)
    g.react('index_mix_inventory', 'Identify the co-present indexing-mix contributions',
            S.GENERIC, ((index_stock,R.TEMPLATE),), (f,r,index_mix,index_nt,index_buffer),
            changes_molecule=False, source=index_source)
    y = g.product("indexed", "Indexed DNA extensions and carried-through material",
                  K.MOLECULAR, state=first_index_extension(x.state, f.state, r.state), inferred=True, source=SOURCE)
    reference = PCRGeometry.exact(
        x.state,
        PCRPrimer("Table S8 Index 1 forward", INDEX1, anneal_nt=len(x.state.segments[0])),
        PCRPrimer("Table S8 reverse", REVERSE, anneal_nt=len(x.state.segments[-1])),
        statement="Figure S3 places the index outside the preamplified core. "
                  "Table S8 supplies the local primer sequences for this reference.")
    g.annotate(DetailView(x.id, "INFERRED — indexing contacts on the representative preamplified core",
                          reference.statement, state=reference.rows()))
    index_program = g.input(
        'index_program', 'Initial 95 °C for 10 min. One cycle of 95 °C for 15 s, '
        '62 °C for 1 min and 72 °C for 1 min', K.CONDITION, source=index_source,
    )
    g.react("indexing", "INFERRED — install sample index and flow-cell tails by primer extension",
            S.PCR, ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                    (index_mix, R.CATALYST), (index_nt, R.STRUCTURAL),
                    (index_buffer, R.CONDITION), (index_program, R.CONDITION)), (y,),
            geometry=PCRGeometry.unavailable(
                x.state, reason="The incoming modeled duplex is conditional on the preamplification primer orders. "
                                "Table S8 supplies indexing orders and supports both contacts on that comparison. "
                                "The native NGS preamplification primer orders are needed to verify the two template ends."),
            source=index_source)
    x=save(g,'indexed_split',y,'10µL indexed preparation for enrichment')
    ef = g.product('enrich_forward', 'Published Table S8 enrich forward primer', K.OLIGO,
                 state=Construct([Segment('Enrich forward', P7)]))
    er = g.product('enrich_reverse', 'Published Table S8 enrich reverse primer', K.OLIGO,
                 state=Construct([Segment('Enrich reverse', P5[:25])]))
    enriched_template = Construct([
        *x.state.strands['forward_daughter'].segs,
        *complement_segments(x.state.strands['reverse_daughter'].segs[:1]),
    ], name='Conditional duplex copied through both indexing tails')
    enrichment_reference = PCRGeometry.exact(
        enriched_template,
        PCRPrimer('Enrich reverse on the P5 side', er.state.top(), len(er.state)),
        PCRPrimer('Enrich forward on the P7 side', ef.state.top(), len(ef.state)),
        statement='Both contacts require complementary copies of the corresponding '
                  'two separately extended indexing tails. Figure S3 supplies the '
                  'relative inline-index, sequencing-primer and bridge positions.',
    )
    g.annotate(DetailView(
        x.id, 'INFERRED — enrichment contacts after copying the indexing tails',
        enrichment_reference.statement, state=enrichment_reference.rows(),
    ))
    enrich_source = 'ProteinSeq Methods, DNA sequencing, PMC3183061 line 250'
    enrich_stock = g.input('enrich_stock', '40 µL prepared enrichment mixture', K.MOLECULAR,
                           source=enrich_source)
    enrich_mix = g.product('enrich_mix', 'Platinum Taq in the enrichment mixture', K.CATALYST)
    enrich_nt = g.product('enrich_dntps', 'dNTPs in the enrichment mixture', K.MOLECULAR)
    enrich_buffer = g.product('enrich_buffer', 'Special PCR buffer in the enrichment mixture', K.CONDITION)
    g.react('enrich_mix_inventory', 'Identify the co-present enrichment-mix contributions',
            S.GENERIC, ((enrich_stock,R.TEMPLATE),), (ef,er,enrich_mix,enrich_nt,enrich_buffer),
            changes_molecule=False, source=enrich_source)
    enrich_program = g.input(
        'enrich_program', '95°C for 10 min, then 3 cycles of 95°C for 15 s, '
        '65°C for 30 s and 72°C for 30 s', K.CONDITION, source=enrich_source,
    )
    y = g.product('enrich_product', 'Enrichment PCR products and residual material', K.MOLECULAR,
                  state=enriched_template, inferred=True, source=enrich_source)
    g.react('enrich', 'INFERRED — amplify the indexed aliquot for three cycles', S.PCR,
            ((x, R.TEMPLATE), (ef, R.STRUCTURAL), (er, R.STRUCTURAL),
             (enrich_mix, R.CATALYST), (enrich_nt, R.STRUCTURAL),
                    (enrich_buffer, R.CONDITION), (enrich_program, R.CONDITION)), (y,),
            geometry=PCRGeometry.unavailable(
                x.state, reason='The incoming preparation includes newly extended indexing strands. '
                'Its occupied enrichment primer sites and complete complementary copies are unverified.'))
    x = y
    x=clean('gfx',x,'GFX column purification; retained DNA eluate', state=x.state)
    egel = g.input('egel_selection', '2% size-selection E-gel with a 50 bp ladder', K.SELECTION)
    selected_regions = Construct([
        Segment('Sequencing-primer-side region', 'XXX...XXX', placeholder=True),
        Segment('Inline sample index', 'N' * 6, 'cbc', placeholder=True,
                feature=feature('proteinseq.index1', 'sample_index', 'unknown')),
        Segment('Protein-specific reporter', 'XXX...XXX', placeholder=True),
        Segment('Opposite flow-cell region', 'XXX...XXX', placeholder=True),
    ], name='Reported regions of gel-selected ProteinSeq DNA')
    selected = g.product('egel_kept', 'Recovered nominal 199 bp library fraction for qPCR and pooling',
                         K.MOLECULAR, state=selected_regions, inferred=True)
    excluded = g.product('egel_removed', 'Fractions outside the selected 199 bp product',
                         K.WASTE)
    g.react('egel', 'Select and recover the reported 199 bp product', S.SELECTION,
            ((x, R.TEMPLATE), (egel, R.SELECTION)), (selected, excluded),
            changes_molecule=False, source=SOURCE)
    g.discard(excluded, 'Gel fractions outside the reported product.')
    x = selected
    x = measure(g, 'quantify', x, 'Quantify a separate analytical aliquot by qPCR')
    peers = g.input('other_indexed_reactions',
                    'Other independently indexed and quantified reactions in the selected group',
                    K.MOLECULAR)
    pool_source = 'Published PMC3183061, Library preparation for sequencing, line 252'
    pooled = g.product('pool_product', 'Selected group from seven reported 12-index pools',
                       K.LIBRARY, state=x.state)
    g.react('pool', 'Combine quantified indexed reactions into one sequencing group', S.POOL,
            ((x, R.TEMPLATE), (peers, R.TEMPLATE)), (pooled,), changes_molecule=False,
            source=pool_source)
    run_source = 'Published PMC3183061, Sequencing, line 256'
    instrument = g.input('gaiix', 'Illumina Genome Analyzer IIx', K.CONDITION,
                         source=run_source)
    flow_cell = g.input('single_end_flow_cell', 'Single-end flow cell', K.CONDITION,
                        source=run_source)
    loaded = g.product(ENDPOINT, 'Selected library group at single-end flow-cell loading',
                       K.LIBRARY, state=pooled.state)
    g.react('load_pool', 'Load the indexed library pool for single-end acquisition',
            S.GENERIC, ((pooled, R.TEMPLATE), (instrument, R.CONDITION), (flow_cell, R.CONDITION)),
            (loaded,), changes_molecule=False, source=run_source)
    end(g, loaded, 'The published GAIIx single-end run generated 95 bases. Demultiplexing uses '
                    'the six-base sample index recovered from the read before reporter assignment. '
                    'The seven index groups and eight available channels do not identify a '
                    'group-to-channel assignment. Exact sequencing-primer landing and physical '
                    'index coordinates remain open.')
    return incomplete(g)
def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Index semantic role distinct from analyte identity',index_primer().segments[2].feature.role,'sample_index')
    c('Indexing uses aliquot,not whole preamp',g.steps['indexing'].inputs[0].material,'preamp_split_aliquot')
    c("Source-derived indexing geometry belongs to the actual aliquot",
      g.steps["indexing"].geometry.template is g.materials["preamp_split_aliquot"].state, True)
    c("Enrichment aliquot inherits the separately extended indexing strands",
      g.materials["indexed_split_aliquot"].state is g.materials["indexed"].state, True)
    daughters = g.materials["indexed"].state.strands
    c("Each indexing daughter pairs with its own parental strand",
      (daughters["reverse_parent"].partner, daughters["reverse_daughter"].partner),
      ("forward_daughter", "forward_parent"))
    c("Enrichment can render its actual incoming mixture and unresolved contacts",
      bool(g.steps["enrich"].geometry.rows()), True)
    c('Saved preamp remainder retained',g.terminals['preamp_split_remainder'].disposition,Disposition.STORED)
    c('Enrichment follows indexed aliquot',g.steps['enrich'].inputs[0].material,'indexed_split_aliquot')
    c('Probe wash physically precedes ligation',g.steps['ligation'].inputs[0].material,'probe_wash_kept')
    c('Pooled library is retained production preparation,not qPCR tube',g.steps['pool'].inputs[0].material,'quantify_production')
    c('Conditional indexed sequence has 195 bases before the nominal 199-base selection',
      len(g.materials['enrich_product'].state.top()), 195)
    c('Loaded pool carries an unassigned sample index instead of the conditional member',
      next(s.feature.encoding for s in g.materials[ENDPOINT].state if s.feature), 'unknown')
    c('Private incomplete source scope',g.publishable,False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'journal.pone.0025583_supp_pone.0025583.s012.docx.txt'
    if p.exists():
        table = p.read_text()
        c('Whole printed index and reverse primers', all(v in table for v in (INDEX1, REVERSE)), True)
        rows = [line.split() for line in table.splitlines()]
        c('Whole printed enrichment primers',
          (['Enrich', 'forward', 'primer', P7] in rows and
           ['Enrich', 'reverse', 'primer', P5[:25]] in rows), True)
    else:c.skip('Original TableS8','External original absent')
    c.report()
