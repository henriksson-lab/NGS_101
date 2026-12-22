"""Source-local 2013 DNA circle-sequencing preparation, with explicit unresolved SI."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow, YAdapterVisual,
                      feature, panel, revcomp, strand_row, workflow_from_protocol_graph,
                      workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry, PCRPrimer
from seqprimers import TRUSEQ
from page import head
from protocol_model import Drawing, molecule, role
from circular import circularize_ssdna,rolling_circle,RCAProduct,CircularizationGeometry
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem,
                            SourceCoverage, SequencingPlan, Terminal, Disposition)
SOURCE=('Lou et al., PNAS 110:19872–19877 (2013), DOI 10.1073/pnas.1319590110: published article '
        '(UC repository original, Results 128–177/215–260, Methods 499–513) and published '
        'SI Materials and Methods, Circle-Sequencing Biochemical Protocol, steps 1–20 (SI pp. 1–2).')
SI = 'Lou et al. 2013, published SI Materials and Methods, Circle-Sequencing Biochemical Protocol'
TRUSEQ_SOURCE = ('INFERRED standard Illumina TruSeq single-index Y-adapter and P5/P7 PCR primers '
                 '(Illumina adapter sequences; 2026-12-20 standard-chemistry rule). The SI names '
                 'TruSeq adapter ligation per manufacturer and P5/P7 PCR primers.')

@dataclass(frozen=True)
class SelectedRCAReference:
    """Caller-selected exact pairing/traversal, not a genomic product or yield prediction."""
    product:RCAProduct
    inferred:bool=True
    def scene(self):
        s=Scene();s.strand('caller-selected ideal copy',[Segment('selected traversal '+str(i+1),self.product.unit,inferred=self.inferred)for i in range(self.product.copies)]);return s

def selected_reference(template,primer,copies,*,five_prime_phosphate,three_prime_oh):
    if not template or set(template+primer)-set('ACGT') or type(copies)is not int or copies<1:raise ValueError('Explicit DNA, primer and positive integer traversal count required')
    c=Construct([Segment('caller-selected strand',template,inferred=True)],'Caller-selected hypothetical circular substrate')
    circle=circularize_ssdna(c,five_prime_phosphate=five_prime_phosphate,three_prime_oh=three_prime_oh)
    return SelectedRCAReference(rolling_circle(circle,primer,copies=copies))

def separated_strand(label, duplex, strand):
    incoming = duplex.strands[strand]
    scene = Scene()
    scene.strand(label, incoming.segs, mod5=incoming.mod5, label=label)
    return scene


def concatemer_population():
    scene=Scene()
    repeats=[Segment(f'representative copy {i}','N'*12,placeholder=True,inferred=True)
             for i in (1,2,3)]
    scene.strand('single strand',repeats,label='Single-stranded tandem-copy product')
    scene.strand('duplex template',repeats,label='Product with secondary priming')
    opposite=[Segment(f'opposite copied span {i}','N'*12,placeholder=True,inferred=True)
              for i in (3,2,1)]
    scene.anneal('secondary copy',opposite,to='duplex template',
                 pair=('opposite copied span 1','representative copy 1'),
                 label='Representative complementary span')
    return scene


def sheared_concatemer(concatemers):
    """Illustrate one cut phase with a retained repeat between partial repeats."""
    first, middle, last = concatemers.strands['duplex template'].segs
    parts = (
        replace(first, name='Partial repeat at the first sheared end', top=first.top[-5:]),
        middle,
        replace(last, name='Partial repeat at the second sheared end', top=last.top[:7]),
    )
    result = Scene.duplex(parts, label='INFERRED — fragment spanning one repeat and parts of its neighbors')
    result.note('top', 'Symbolic cut positions and repeat lengths. The fragment may start '
                        'at a different phase from either end.')
    return result



TRUSEQ_UNIVERSAL = P5 + TRUSEQ_READ1[4:]          # P5-side universal adapter strand, 3' T
TRUSEQ_INDEXED_HEAD = revcomp(TRUSEQ_READ2)[1:]   # indexed strand after its 5' dA-pairing base


def index_segment():
    return Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                   feature=feature('circle.truseq.index', 'sample_index', 'fixed'),
                   note='Six-base TruSeq single index; the per-sample index is not reported.')


def tandem_insert():
    return Segment('Sheared tandem-copy insert', 'N' * 24, placeholder=True, inferred=True,
                   note='Repeated copies of one circularized yeast strand; cut phase varies.')


class TruSeqLigatedFork:
    """INFERRED standard TruSeq Y-adapter sealed to both dA ends of one fragment."""

    def __init__(self, insert):
        self.insert = Construct([insert])
        self.universal = TRUSEQ_UNIVERSAL
        self.indexed = 'A' + TRUSEQ_INDEXED_HEAD + 'N' * 6 + revcomp(P7)
        self.stem = 13
        assert revcomp(self.universal[-self.stem:]) == self.indexed[:self.stem]

    @staticmethod
    def _title(name, sequence):
        return Segment(name, sequence, inferred=True).hover_text() + '; INFERRED standard TruSeq'

    def rows(self):
        gutter = len(self.indexed) + 12
        tail = ' ' * gutter
        top = strand_row(self.insert, 'top', prefix=' ' * gutter + "5'- ", suffix=" -3'" + tail)
        bottom = strand_row(self.insert, 'bottom', prefix=' ' * gutter + "3'- ", suffix=" -5'" + tail)
        u = ('P5 universal arm', self.universal, self._title('P5 universal adapter strand', self.universal))
        i = ('Indexed P7 arm (6-base index)', self.indexed,
             self._title('dA + indexed adapter strand (NNNNNN index)', self.indexed))
        top.visual = (top.visual,
                      YAdapterVisual(top.visual.start, 'left', *u, *i, self.stem),
                      YAdapterVisual(top.visual.end, 'right', *i, *u, self.stem))
        return [Row(), Row(), top, bottom, Row(), Row()]


def truseq_y_adapter():
    """INFERRED standard TruSeq single-index Y-adapter before ligation."""
    universal = [Segment('P5 universal arm', TRUSEQ_UNIVERSAL[:-13], 'p5', inferred=True),
                 Segment('universal stem', TRUSEQ_UNIVERSAL[-13:-1], 'r1', inferred=True),
                 Segment('3′ dT overhang', 'T', 'r1', inferred=True)]
    indexed = [Segment('indexed stem', TRUSEQ_INDEXED_HEAD[:12], 'r2', inferred=True),
               Segment('indexed arm', TRUSEQ_INDEXED_HEAD[12:], 'r2', inferred=True),
               index_segment(),
               Segment('P7 arm complement', revcomp(P7), 'p7', inferred=True)]
    sc = Scene()
    sc.strand('universal', universal, label='INFERRED — TruSeq universal adapter strand')
    sc.anneal('indexed', indexed, to='universal', pair=('indexed stem', 'universal stem'),
              label='INFERRED — TruSeq indexed adapter strand', mod5='p',
              unpaired=('indexed arm', 'i7 sample index', 'P7 arm complement'))
    sc.ligation_end('universal', '3′ dT overhang', kind='cohesive', polarity='3-prime',
                    owner='adapter')
    return sc


def circle_library(insert):
    return Construct((
        Segment('P5 and Read 1 arm', P5 + TRUSEQ_READ1[4:], 'p5', inferred=True),
        insert,
        Segment('Read 2 arm complement', revcomp(TRUSEQ_READ2), 'r2', inferred=True),
        index_segment(),
        Segment('P7 arm complement', revcomp(P7), 'p7', inferred=True),
    ), name='INFERRED — TruSeq library carrying a tandem-copy insert')


def cleanup(g, key, x, label, condition, *, kind=K.MOLECULAR, state=None, source=SI):
    st = g.input(key + '_condition', condition, K.CONDITION, source=source)
    y = g.product(key + '_kept', 'Recovered preparation; recovery unquantified', kind,
                  state=x.state if state is None else state)
    w = g.product(key + '_waste', 'Physically separated cleanup fractions', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (st, R.CONDITION)), (y, w), source=source)
    g.discard(w, 'Physical cleanup fraction; no perfect partition implied.')
    g.declare_reviewed_scope((st.id, key), source)
    return y


def finish_library(g, sheared):
    """SI steps 15–20: standard TruSeq library from the sheared RCA product."""
    x = cleanup(g, 'minelute_sheared', sheared, 'Purify the sheared tandem-copy DNA',
                'QIAGEN MinElute column, 20 µl water elution (SI step 16)')
    insert = tandem_insert()
    blunt = Scene.duplex([insert], label='INFERRED — blunt tandem-copy fragment')
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct([insert])),
                             label='INFERRED — tandem-copy fragment with opposite 3′ dA ends')
    prep = ('SI step 17: adaptor ligation prepared as suggested by the manufacturer (e.g. TruSeq). '
            'TruSeq DNA end repair and dA tailing precede its adapter ligation; inferred.')
    for key, label, kind, state in (
        ('end_repair', 'Blunt and phosphorylate the fragment ends', S.END_REPAIR, blunt),
        ('a_tail', 'Add a 3′ dA to each strand', S.TAILING, tailed),
    ):
        mix = g.input(key + '_mix', 'TruSeq DNA kit ' + kind.value + ' reagent', K.CATALYST,
                      inferred=True, source=prep)
        product = g.product(key + '_product', label, K.MOLECULAR, state=state,
                            inferred=True, source=prep)
        g.react(key, 'INFERRED — ' + label, kind, ((x, R.TEMPLATE), (mix, R.CATALYST)),
                (product,), source=prep)
        g.declare_reviewed_scope((mix.id, key), prep)
        x = product
    geometry = AdapterLigationGeometry.known(
        'cohesive', truseq_y_adapter(), x.state,
        statement='INFERRED dA/dT contact between the dA-tailed fragment and the standard '
                  'TruSeq single-index Y-adapter named in SI step 17.')
    adapter = g.input('truseq_adapters', 'Illumina TruSeq single-index adapter (inferred standard Y-adapter)',
                      K.ADAPTER, state=geometry.scenes[0], inferred=True, source=TRUSEQ_SOURCE)
    ligase = g.input('ligase', 'TruSeq kit DNA ligase', K.CATALYST, inferred=True, source=prep)
    ligated = g.product('ligated', 'Ligated fragments, free adapters and reaction companions',
                        K.MOLECULAR, state=TruSeqLigatedFork(insert), inferred=True)
    g.react('ligation', 'INFERRED — ligate the TruSeq Y-adapter to both dA ends', S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,),
            geometry=geometry, source=SI + ', step 17')
    g.declare_reviewed_scope((adapter.id, ligase.id, 'ligation'), TRUSEQ_SOURCE)
    x = cleanup(g, 'ampure_ligation', ligated, 'Remove unligated adapters by bead size selection',
                '0.6× Ampure XP beads, two 70% ethanol washes, 70 µl TE elution (SI step 18)')
    p5 = g.input('p5_pcr_primer', 'P5 PCR primer (inferred standard Illumina P5)', K.OLIGO,
                 state=Construct([Segment('P5 PCR primer', P5, inferred=True)]), inferred=True,
                 source=TRUSEQ_SOURCE)
    p7 = g.input('p7_pcr_primer', 'P7 PCR primer (inferred standard Illumina P7)', K.OLIGO,
                 state=Construct([Segment('P7 PCR primer', P7, inferred=True)]), inferred=True,
                 source=TRUSEQ_SOURCE)
    kapa = g.input('kapa_hifi', 'KAPA HiFi DNA polymerase (KK2101)', K.CATALYST, source=SI)
    dntps = g.input('pcr_dntps', 'dNTPs in the library PCR', K.MOLECULAR, source=SI)
    program = g.input('pcr_program', '10 cycles: 98 °C 20 s, 60 °C 15 s, 72 °C 2 min; 72 °C 5 min',
                      K.CONDITION, source=SI + ', step 19')
    library_state = circle_library(insert)
    amplified = g.product('amplified', 'Amplified TruSeq library, original DNA and free primers',
                          K.MOLECULAR, state=library_state, inferred=True)
    g.react('library_pcr', 'Amplify the adapter-ligated fragments with P5 and P7 primers', S.PCR,
            ((x, R.TEMPLATE), (p5, R.STRUCTURAL), (p7, R.STRUCTURAL), (kapa, R.CATALYST),
             (dntps, R.NUCLEOTIDES), (program, R.CONDITION)), (amplified,),
            geometry=PCRGeometry.exact(
                library_state, PCRPrimer('P5 PCR primer', P5, inferred=True),
                PCRPrimer('P7 PCR primer', P7, inferred=True),
                statement='INFERRED standard P5/P7 primers on the completed TruSeq ends. On the '
                          'forked ligation product the P5 site exists only after the first copy.'),
            source=SI + ', step 19')
    g.declare_reviewed_scope((p5.id, p7.id), TRUSEQ_SOURCE)
    g.declare_reviewed_scope((kapa.id, dntps.id, program.id, 'library_pcr'), SI + ', step 19')
    library = cleanup(g, 'ampure_library', amplified, 'Size-select the amplified library',
                      '0.6× Ampure XP beads as in step 18; alternatively 1% low-melting agarose '
                      'gel extraction of 1.5 kb fragments (SI step 20)', kind=K.LIBRARY)
    instrument = g.input('miseq', 'Illumina MiSeq, 2 × 250 reads', K.CONDITION, source=SI)
    loaded = g.product('library', 'TruSeq tandem-copy library at MiSeq acquisition', K.LIBRARY,
                       state=library.state)
    g.react('load_miseq', 'Load the purified library on the MiSeq', S.GENERIC,
            ((library, R.TEMPLATE), (instrument, R.CONDITION)), (loaded,),
            changes_molecule=False, source=SI)
    g.declare_reviewed_scope((instrument.id, 'load_miseq', loaded.id), SI)
    g.sequence(loaded, SequencingPlan(
        library=library_state, primers=(TRUSEQ['R1'], TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 250, 'Read 2': 250},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        unassigned_roles=('Index 1 (i7)',),
        limitation='The SI protocol produces MiSeq 2 × 250 libraries; the main text also reports '
                   '2 × 150 runs. TruSeq read sites are inferred from the standard adapter, consistent '
                   'with the SI premature-adapter filter (shared AGATCGGAAGAGC prefix). The SI refers '
                   'to indexed samples but does not report the index sequences or index-read program.'))


def protocol_graph():
    g=ProtocolGraph('DNA circle sequencing — finalmain glycosylase-containing route',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','Source extractedS288C yeastgDNA; reference sequence/cut coordinates unassigned',K.MOLECULAR,primary=True)
    shear=g.input('shearing','Covaris S220 shearing of genomic DNA in TE to 150 bp (SI step 1)',K.CONDITION);y=g.product('sheared','Fragmented genomicDNA plus all fragments; no exact boundaries predicted',K.MOLECULAR);g.react('shear','Source genomicDNA shearing',S.FRAGMENTATION,((x,R.TEMPLATE),(shear,R.CONDITION)),(y,))
    gel=g.input('gel','Source1.5percentlowmeltingagarose/narrow150bpslice; full extraction workup unreviewed',K.SELECTION);x=g.product('selected','Source physically selected DNA fraction; no perfect length cutoff or purity assertion',K.MOLECULAR);w=g.product('outside_slice','Actual material outside selected gel slice',K.WASTE);g.react('gel_select','Source narrow150bp nominal slice',S.SELECTION,((y,R.TEMPLATE),(gel,R.SELECTION)),(x,w));g.discard(w,'Physical gel selection, not computationally deleted reads.')
    e = g.input('phosphorylation_stock', 'T4 polynucleotide kinase with ATP (SI step 4)',
                K.CATALYST)
    end_source = 'Published PNAS Circle Sequencing, Materials and Methods lines 499–504'
    span = Segment('unknown genomic span', 'N' * 20, placeholder=True, inferred=True)
    duplex = Scene()
    duplex.strand('top', [span], mod5='p')
    duplex.anneal('bottom', [span], to='top', pair=(span.name, span.name), mod5='p')
    y = g.product('phosphorylated', 'Representative phosphorylated duplex and other reaction classes',
                  K.MOLECULAR, state=duplex, inferred=True, source=end_source)
    g.react('phosphorylate', 'INFERRED end view — phosphorylate the selected yeast DNA',
            S.PHOSPHORYLATION, ((x, R.TEMPLATE), (e, R.CATALYST)), (y,),
            source=end_source, reason='The Methods specify phosphorylation. The duplex '
            'represents the selected ligation-competent class; exact termini and occupancy are open.')
    heat = g.input('denature_condition', 'Source DNA denaturation conditions', K.CONDITION)
    top = g.product('denature_top', 'Original top-strand class in the denatured preparation',
                    K.MOLECULAR, state=separated_strand('Original top strand', duplex, 'top'))
    bottom = g.product('denature_bottom', 'Original bottom-strand class in the same preparation',
                       K.MOLECULAR, state=separated_strand('Original bottom strand', duplex, 'bottom'))
    remaining=g.product('denature_remaining','Residual duplex and reaction companions',
                         K.MOLECULAR)
    g.react('denature','INFERRED — expose both original phosphorylated strands in one preparation',
            S.STRAND_SEPARATION,((y,R.TEMPLATE),(heat,R.CONDITION)),(top,bottom,remaining))
    ligase = g.input('circligase', 'Source CircLigase II ssDNA ligase', K.CATALYST)
    circles = tuple(
        circularize_ssdna(Construct(strand.state.strands[label].segs, name=label),
                          five_prime_phosphate=True, three_prime_oh=True)
        for strand, label in ((top, 'Original top strand'), (bottom, 'Original bottom strand'))
    )
    closed_rows = tuple(row for circle in circles for row in circle.rows())
    recovery_source = 'Published PNAS Circle Sequencing, Materials and Methods lines 499–506'
    closure_mixture = g.product(
        'closure_mixture', 'Separately closed strands and other reaction material',
        K.MOLECULAR, state=Drawing((*closed_rows, *molecule('Other closure classes', (
            role('Unclosed DNA and reaction companions'),)).rows())), inferred=True)
    g.react('circle', 'INFERRED — close selected single strands intramolecularly',
            S.CIRCULARIZATION, ((top, R.TEMPLATE), (bottom, R.TEMPLATE),
                                 (remaining, R.STRUCTURAL), (ligase, R.CATALYST)),
            (closure_mixture,), geometry=CircularizationGeometry.known(
                'single-strand intramolecular ligation',
                statement='Figure 1B and Methods establish separate strand closure. The selected '
                          'ligation-compatible ends are modeled, with native sequence and yield unassigned.'),
            source=recovery_source)
    exo = g.input('exonuclease', 'Exonuclease I and Exonuclease III (SI step 10)', K.CATALYST)
    survivors = g.product(
        'post_exo', 'Closed strands and remaining material after exonuclease',
        K.MOLECULAR, state=Drawing((*closed_rows, *molecule('Other post-exonuclease classes', (
            role('Hydrolysis products, reagents and possible surviving open DNA'),)).rows())),
        inferred=True)
    g.react('digest_linear', 'Digest uncircularized DNA', S.DIGESTION,
            ((closure_mixture, R.TEMPLATE), (exo, R.CATALYST)), (survivors,),
            source=recovery_source)
    primer = g.input('random_primers', 'Exo-resistant random primers, Thermo SO181 (SI step 12)', K.OLIGO)
    conditions = g.input('anneal_conditions', 'Source annealing conditions, detailed workup unassigned',
                         K.CONDITION)
    y = g.product('primed_mixture', 'Primed and unprimed circles and remaining preparation',
                  K.MOLECULAR, state=survivors.state, inferred=True)
    g.react('anneal', 'Anneal random primers to the retained circles', S.HYBRIDIZATION,
            ((survivors, R.TEMPLATE), (primer, R.STRUCTURAL), (conditions, R.CONDITION)),
            (y,), source=recovery_source,
            reason='Random priming does not assign a unique occupied template position.')
    g.declare_reviewed_scope(('phosphorylate', 'denature', 'circle', 'digest_linear', 'random_primers', 'anneal'),
                             recovery_source)
    pol=g.input('phi29','SourcePhi29DNApolymerase',K.CATALYST);ppase=g.input('pyrophosphatase','Sourceinorganicpyrophosphatase',K.CATALYST);glyco=g.input('glycosylases','MainselectedUDG+Fpg; earlier/noenzyme comparator remains separate; excision is not faithful base repair',K.CATALYST);mix=g.input('rca_mix','Source reaction buffer and BSA; exact composition unreviewed',K.CONDITION);nts=g.input('rca_dntps','Source dNTPs',K.MOLECULAR)
    x=g.product('rca_mixture','Source tandemcopy ss/dsDNA products, original circles/otherDNA, primers and reagent/lesion-processing remnants; no copy-number/yield/independent-error guarantee',K.MOLECULAR,state=concatemer_population())
    g.react('rca','INFERRED — Phi29 strand displacement and secondary priming; UDG/Fpg co-treatment',S.EXTENSION,((y,R.TEMPLATE),(pol,R.CATALYST),(ppase,R.CATALYST),(glyco,R.CATALYST),(mix,R.CONDITION),(nts,R.NUCLEOTIDES)),(x,))
    g.declare_reviewed_scope((
        'genomic', 'shearing', 'shear', 'gel', 'gel_select', 'phosphorylation_stock',
        'denature_condition', 'circligase', 'exonuclease', 'anneal_conditions',
        'phi29', 'pyrophosphatase', 'glycosylases', 'rca_mix', 'rca_dntps', 'rca',
    ), 'Published PNAS Circle Sequencing: Results, Circle Sequencing Library Preparation, '
       'Figure 1B and Materials and Methods. The original specifies the preparation and '
       'reagent functions. Exact early reagent identities and doses remain open.')
    fragmentation_source = ('Published PNAS 2013, Figure 1B and Results, '
                            'paragraph beginning “We next examined the theoretical efficiency of circle sequencing”')
    shear_condition = g.input('concatemer_shearing', 'Random fragmentation of tandem-copy DNA',
                              K.CONDITION, source=fragmentation_source)
    sheared = g.product('sheared_concatemer', 'Sheared tandem-copy fragments for standard library preparation',
                        K.MOLECULAR, state=sheared_concatemer(x.state), inferred=True)
    g.react('shear_concatemer', 'Fragment the tandem-copy DNA', S.FRAGMENTATION,
            ((x, R.TEMPLATE), (shear_condition, R.CONDITION)), (sheared,), source=fragmentation_source)
    g.declare_reviewed_scope((shear_condition.id, 'shear_concatemer'), fragmentation_source)
    finish_library(g, sheared)
    g.add_source_item(SourceItem('pending', 'SI Materials and Methods detailed preparation and library inventory',
        'Published SI Circle-Sequencing Biochemical Protocol, steps 1–20 and reagent list A1–A29 '
        '(user-supplied PNAS SI PDF, read 2026-12-22).'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'library_pcr'))
    return g

PAGE_FILE = 'dna-circle-sequencing.html'


def render_page():
    from page import info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    terminal = 'library'
    route = workflow_from_protocol_graph(graph, terminal, stop_steps={'gel_select'})
    return assemble_page(graph, [
        head('DNA circle sequencing'),
        '<main class="wrap" data-protocol-complete="true"><h1>DNA circle sequencing</h1>',
        '<p>Each strand of a short yeast genomic fragment is closed into a single-stranded '
        'circle and copied repeatedly by Phi29 polymerase. The tandem copies are sheared and '
        'converted into a standard TruSeq library, so that one read pair samples several copies '
        'of the same original strand. <a href="#sequencing-readout">Jump to the sequencing '
        'readout</a>.</p>',
        '<p><a href="https://doi.org/10.1073/pnas.1319590110">Lou et al., PNAS (2013)</a> · '
        '<a href="01_dna_circle.html">Research notes and source evidence</a></p>',
        info('The Supporting Information gives the circle and amplification workup and states that '
             'the library is a standard Illumina MiSeq TruSeq preparation with P5/P7 PCR primers. '
             'The adapter, PCR primers and read sites are therefore the standard Illumina parts, '
             'drawn as inferred. Genomic bases, repeat lengths and cut positions are symbolic. '
             'The per-sample index is not reported.'),
        '<h2>From the size-selected yeast duplex to the tandem-copy library</h2>',
        workflow_panel(route),
        SequencingReadout(
            terminal,
            caption='INFERRED — TruSeq library with a sheared tandem-copy insert',
            reads=(SourceRead('Read 1', 250, 'Tandem copies from one end of the sheared fragment', 'include'),
                   SourceRead('Read 2', 250, 'Tandem copies from the opposite end; aligned with Read 1 to '
                              'place the repeat offset and build the consensus', 'include'))),
        '<details><summary>Library PCR primer contacts</summary>',
        panel(graph.steps['library_pcr'].geometry.rows(),
              caption='INFERRED — P5 and P7 PCR primers on the completed TruSeq ends'),
        '</details>',
        '</main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();ref=selected_reference('ACGTTGCA','AAC',2,five_prime_phosphate=True,three_prime_oh=True)
    c('Selectedcopycandidate inferredbydefault',ref.inferred,True);c('Selectedcopy scene inherits uncertainty',bool(ref.scene()),True)
    try:selected_reference('ACGTTGCA','AAC',2,five_prime_phosphate=False,three_prime_oh=True);bad=False
    except ValueError:bad=True
    c('No ideal closure without explicitphosphate',bad,True)
    g=protocol_graph();c('Main exonuclease not drawn as invented beadcleanup',g.steps['anneal'].inputs[0].material,'post_exo');c('RCA uses already annealed primers without a second addition',not any(i.material=='random_primers'for i in g.steps['rca'].inputs),True);c('Glycosylases remain source co-treatment inputs',any(i.material=='glycosylases'for i in g.steps['rca'].inputs),True);c('Every authoritative source item is accounted for',g.publication_problems(),[]);c('Library PCR follows the post-ligation bead selection',g.steps['library_pcr'].inputs[0].material,'ampure_ligation_kept');c('Publishable page carries the graph-complete marker','data-protocol-complete="true"' in render_page(),True)
    src=Source(sources_root()/'dna-circle-sequencing__10.1073+pnas.1319590110'/'source_pdf_25b44e781411953c4d40.pdf.txt','UC published2013original,Methods499–505')
    if have(c,src,label='PublishedMain'):
        t=src.path.read_text();c('Printed definingtitle/DOI identity','High-throughput DNA sequencing errors are reduced'in t and'10.1073/pnas.1319590110'in t,True);c('ActualCircleMethods catalyst inventory','CircLigase II ssDNA ligase'in t and'inorganic pyrophosphatase, uracil-DNA glycosylase'in t,True)
    c.report()
if __name__=='__main__':selftest()
