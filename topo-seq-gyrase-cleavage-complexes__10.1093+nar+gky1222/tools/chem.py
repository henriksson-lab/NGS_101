"""Topo-Seq (Sutormin et al. 2019): gyrase cleavage-complex capture and a Swift Accel-NGS 1S library.

Sources: published article PMC6379681 (Methods lines 72–78, Introduction line 50, Results line 128),
published Supplementary Figure S1, correction gky1312 (bibliographic only), Swift Accel-NGS 1S Plus
manual DL-IL1SP-12/48 (15-0300, June 2015) and Swift technical note 16-0853 (04/16).  The Adaptase
tail and the truncation points of the two Swift adapters are undisclosed vendor chemistry (user
decision 2026-12-23).  The outer TruSeq-format ends are standard vendor chemistry (2026-12-20 rule),
corroborated by bounded adapter read-through in GSE117186 (SRR7527717 and three other runs).
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_graph import (ProtocolGraph, AnnotationSlot, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem,
                            SequencingPlan, Terminal, Disposition)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from illumina import P5, P7, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2
import seqprimers as sp

PAGE_FILE = 'topo-seq.html'
TITLE = 'Topo-Seq'
ARTICLE = 'https://doi.org/10.1093/nar/gky1222'
NOTES = '01_topo-seq.html'
METHODS = 'Published PMC6379681 Methods, Topo-Seq step I, line 72'
LIBRARY_METHODS = 'Published PMC6379681 Methods, Topo-Seq step II, line 76'
FIG_S1 = 'Published Supplementary Figure S1C–E and caption'
KIT = 'Swift Accel-NGS 1S Plus manual DL-IL1SP-12/48 (15-0300, June 2015), pp. 5–11'
READS = ('GSE117186 bounded sample, first 20,000 spots of SRR7527717, SRR7527718, SRR7527733 '
         'and SRR7527715 (fastq-dump -X)')

# Standard TruSeq-format ends (Swift: "Illumina-compatible adapter sequences"), inferred.  The
# adapter read-through in every sampled run is exactly revcomp(TruSeq Read 2) after the tail
# (Read 1) and revcomp(TruSeq Read 1) directly after genomic sequence (Read 2).
FIRST_STUB = Segment('First truncated adapter (Read 2 site)', revcomp(TRUSEQ_READ2), inferred=True,
                     note='Attached by Adaptase; Swift does not print where the truncation ends.')
SECOND_STUB = Segment('Second truncated adapter (Read 1 site)', TRUSEQ_READ1, inferred=True,
                      note='Ligated to the free 5′ end; Swift does not print where the truncation ends.')
EXTENSION_PRIMER = complement_segments((FIRST_STUB,))[0]
INSERT = Segment('Genomic DNA strand', 'N' * 12, placeholder=True,
                 note='Selected strand; its 3′ end is the gyrase cleavage position in captured complexes.')
TAIL = Segment('Adaptase tail (undisclosed)', 'X' * 8, placeholder=True,
               note='Undisclosed vendor sequence of variable length (Swift: about 8 nt on average). '
                    'Observed: C/T-rich on this strand, G/A at the start of Read 2.')
# Swift DI-IL1SP-48 members observed in the adapter read-through of SRR7527717 (Cfx Rep 2 +A+IP).
I5 = feature('topo.i5', 'sample_index', 'fixed', note='Swift Index D508, observed in SRR7527717 read-through')
I7 = feature('topo.i7', 'sample_index', 'fixed', note='Swift Index D707, observed in SRR7527717 read-through')
D508, D707 = 'GTACTGAC', 'CTGAAGCT'
I5_PRIMER = P5 + D508 + TRUSEQ_READ1
I7_PRIMER = P7 + revcomp(D707) + TRUSEQ_READ2

STEP_SOURCES = {}


def single_strand(*, tailed=False):
    scene = Scene()
    parts = [INSERT] + ([TAIL, FIRST_STUB] if tailed else [])
    scene.strand('original', parts, label='Original strand with a free 5′ end')
    if tailed:
        scene.junction('original', TAIL.name, FIRST_STUB.name, 'Adaptase attachment; junction undisclosed')
    return scene


def extended(*, ligated=False):
    scene = Scene()
    top = ([SECOND_STUB] if ligated else []) + [INSERT, TAIL, FIRST_STUB]
    scene.strand('original', top, label='Original strand')
    copy = [EXTENSION_PRIMER, *complement_segments([TAIL, INSERT])]
    scene.anneal('copy', copy, to='original', pair=(EXTENSION_PRIMER.name, FIRST_STUB.name),
                 label='Extension copy (not sequenced)')
    if ligated:
        scene.anneal('adapter bottom', complement_segments([SECOND_STUB]), to='original',
                     pair=(SECOND_STUB.name + "'", SECOND_STUB.name),
                     label='Second adapter partner strand')
        scene.junction('original', SECOND_STUB.name, INSERT.name,
                       'Ligated to the free 5′ end; peptide-linked 5′ ends ligate inefficiently')
    else:
        scene.ligation_end('original', INSERT.name, kind='blunt', polarity='5-prime',
                           owner='substrate', text='Free blunt end')
    return scene


def second_adapter():
    scene = Scene.duplex([SECOND_STUB], label='INFERRED — double-stranded second adapter')
    scene.ligation_end('top', SECOND_STUB.name, kind='blunt', polarity='3-prime',
                       owner='adapter', text='Blunt adapter end')
    return scene


def primer_scene(side):
    s = Scene()
    if side == 'i5':
        s.strand('primer', [Segment('P5', P5, inferred=True),
                            Segment('i5 index D508', D508, 'cbc', inferred=True, feature=I5),
                            Segment('Read 1 site', TRUSEQ_READ1, inferred=True)])
    else:
        s.strand('primer', [Segment('P7', P7, inferred=True),
                            Segment('i7 index D707 (reverse complement)', revcomp(D707), 'cbc',
                                    inferred=True, feature=I7),
                            Segment('Read 2 site complement', TRUSEQ_READ2, inferred=True)])
    return s


def library_scene():
    scene = Scene.duplex([
        Segment('P5', P5, inferred=True),
        Segment('i5 index D508', D508, 'cbc', inferred=True, feature=I5),
        SECOND_STUB, INSERT, TAIL, FIRST_STUB,
        Segment('i7 index D707', D707, 'cbc', inferred=True, feature=I7),
        Segment('P7 complement', P7_RC, inferred=True),
    ], label='INFERRED — dual-indexed Accel-NGS library (TruSeq format)')
    return scene


class B:
    def __init__(self, g, start):
        self.g = g
        self.x = start

    def cond(self, key, label, source=METHODS):
        return (self.g.input(key, label, K.CONDITION, source=source), R.CONDITION)

    def stock(self, key, label, kind=K.CATALYST, role=R.CATALYST, source=METHODS, **kw):
        return (self.g.input(key, label, kind, source=source, **kw), role)

    def op(self, key, label, kind, inputs=(), *, product, state=None, geometry=None,
           source=METHODS):
        y = self.g.product(key + '_product', product, K.MOLECULAR, state=state)
        kw = {'changes_molecule': False} if kind == S.GENERIC else {}
        if geometry is not None:
            kw['geometry'] = geometry
        self.g.react(key, label, kind, ((self.x, R.TEMPLATE),) + tuple(inputs), (y,),
                     source=source, **kw)
        self.x = y
        return y

    def clean(self, key, label, condition, *, source=METHODS):
        kept = self.g.product(key + '_kept', 'Recovered material; carryover unassigned',
                              K.MOLECULAR, state=self.x.state)
        waste = self.g.product(key + '_waste', 'Separated wash or workup fraction', K.WASTE)
        self.g.react(key, label, S.CLEANUP,
                     ((self.x, R.TEMPLATE), self.cond(key + '_condition', condition, source)),
                     (kept, waste), source=source)
        self.g.discard(waste, 'Physical separation; specificity and yield are unassigned.')
        self.x = kept

    def split(self, key, label, branches, *, source=METHODS):
        out = tuple(self.g.product(key + '_' + name, text, K.MOLECULAR, state=self.x.state)
                    for name, text, _ in branches)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), out, source=source)
        for y, (_, text, disposition) in zip(out, branches):
            if disposition is not None:
                self.g.mark_terminal(Terminal(y.id, disposition, text))
        self.x = out[0]
        return out


def capture_and_extract(g, b):
    """Topo-Seq step I, Methods line 72."""
    b.split('culture_split', 'Divide the mid-log culture into treated and control halves',
            [('treated', 'Half that receives the gyrase poison', None),
             ('untreated', 'Untreated control half; its own preparation is not drawn',
              Disposition.UNRESOLVED)])
    b.op('trap', 'Trap gyrase cleavage complexes with a gyrase poison', S.CHEMICAL_CONVERSION,
         (b.cond('poison', 'Ciprofloxacin 0.9 or 10 µM, oxolinic acid 120 µM or microcin B17 '
                 '10 or 50 µM; 15 min at 37 °C with shaking'),),
         product='Cells with poison-stabilized gyrase–DNA cleavage complexes')
    b.clean('wash_cells', 'Pellet and wash the cells twice in TES',
            'Centrifuge at 4500 g, 10 °C; resuspend in 10 ml TES (10 mM Tris-Cl pH 7.5, '
            '1 mM EDTA, 250 mM NaCl); repeat twice; resuspend in 1 ml TESS')
    b.op('rna_digest', 'Digest RNA in TESS lysis buffer', S.DIGESTION,
         (b.stock('rnase', 'RNase A (Thermo Scientific)'),
          b.cond('tess', 'TESS: 10 mM Tris-Cl pH 7.5, 1 mM EDTA, 250 mM NaCl, 0.02% SDS, '
                 '0.2% Tween-20, cOmplete ultra EDTA-free protease inhibitors')),
         product='Lysate with RNA digested; cleavage complexes retained')
    b.op('sonicate', 'Shear the lysate to 200–700 bp fragments', S.FRAGMENTATION,
         (b.cond('sonicator', 'SONOPULS HD 3100, 24 cycles of 10 s on / 20 s off, 65% power'),),
         product='Sheared chromatin with gyrase covalently attached at cleavage sites')
    production, mock = b.split(
        'mock_split', 'Set aside a sonicated lysate aliquot as the mock control',
        [('production', 'Lysate for immunoprecipitation', None),
         ('mock', '100 µl sonicated lysate (mock, −IP)', None)])
    b.x = mock
    b.op('mock_pk', 'Deproteinize the mock aliquot', S.DEPROTEINIZATION,
         (b.stock('mock_proteinase', 'Proteinase K (Sigma-Aldrich), as for the IP sample'),),
         product='Deproteinized mock lysate')
    b.clean('mock_extract', 'Extract the mock DNA', 'Phenol/chloroform extraction and ethanol precipitation')
    g.mark_terminal(Terminal(b.x.id, Disposition.UNRESOLVED,
                             'Mock (−IP) DNA control; its library follows the same kit route and is not redrawn.'))
    b.x = production
    b.op('dilute', 'Dilute the lysate with TES', S.GENERIC,
         (b.cond('tes_dilution', '1 ml TES buffer'),), product='Diluted lysate')
    bound = g.product('flag_bound', 'Anti-FLAG gel with bound GyrA-SPA complexes', K.MOLECULAR)
    unbound = g.product('flag_unbound', 'Unbound lysate', K.MOLECULAR)
    g.react('flag', 'Immunoprecipitate GyrA-SPA complexes on anti-FLAG M2 gel', S.AFFINITY_CAPTURE,
            ((b.x, R.TEMPLATE),
             (g.input('flag_resin', '100 µl ANTI-FLAG M2 affinity gel (Sigma-Aldrich)', K.SELECTION,
                      source=METHODS), R.SELECTION),
             b.cond('flag_conditions', '1.5–2 h at room temperature with moderate mixing')),
            (bound, unbound), source=METHODS)
    g.mark_terminal(Terminal(unbound.id, Disposition.UNRESOLVED, 'Not recovered in the source route.'))
    b.x = bound
    b.clean('wash_flag', 'Wash the affinity gel four times',
            'Twice 1 ml TESS, once 1 ml TES, once 1 ml TE')
    b.op('proteinase', 'Digest gyrase with proteinase K', S.DEPROTEINIZATION,
         (b.stock('pk', 'Proteinase K (Sigma-Aldrich), 0.5 mg/ml'),
          b.cond('pk_buffer', 'Gel brought to 200 µl with TES; 55 °C for at least 3 h')),
         product='DNA released from the gel; a gyrase peptide stays on the 5′ end at each cleavage site')
    sup = g.product('proteinase_supernatant', 'Supernatant with released DNA', K.MOLECULAR)
    res = g.product('proteinase_pellet', 'Residual gel pellet', K.MOLECULAR)
    g.react('clarify', 'Collect the supernatant', S.CLEANUP,
            ((b.x, R.TEMPLATE), b.cond('centrifuge', '2 min at 2000 g, room temperature')),
            (sup, res), source=METHODS)
    g.mark_terminal(Terminal(res.id, Disposition.UNRESOLVED, 'Residual gel is not assumed DNA-free.'))
    b.x = sup
    b.clean('extract', 'Extract the released DNA',
            'Phenol/chloroform extraction and ethanol precipitation')


def accel_library(g, b):
    """Swift Accel-NGS 1S route, drawn from the manufacturer manual the Methods follow."""
    b.op('melt', 'Denature the DNA into single strands', S.THERMAL_TREATMENT,
         (b.cond('melt_conditions', '95 °C for 2 min, then ice for 2 min', KIT),),
         product='Free single strands, including strands with a peptide-linked 5′ end',
         state=single_strand(), source=KIT)
    adaptase = b.stock('adaptase_mix', 'Adaptase mix (Buffer G1, Reagents G2–G3, Enzymes G4–G6; '
                       'proprietary)', K.CATALYST, R.CATALYST, source=KIT)
    stub = b.stock('first_adapter', 'First truncated adapter in the Adaptase mix (Read 2 site, inferred)',
                   K.ADAPTER, R.STRUCTURAL, source=KIT, inferred=True)
    b.op('adaptase', 'INFERRED adapter — Adaptase tails the 3′ end and attaches the first truncated adapter',
         S.ADAPTER_ATTACHMENT,
         (adaptase, stub, b.cond('adaptase_program', '37 °C for 15 min, 95 °C for 2 min, 4 °C hold', KIT)),
         product='Tailed strand carrying the first truncated adapter', state=single_strand(tailed=True),
         source=KIT)
    b.op('extension', 'INFERRED primer — extension copies the strand from the first adapter', S.EXTENSION,
         (b.stock('extension_primer', 'Reagent Y1, inferred extension primer (Read 2 primer sequence)',
                  K.OLIGO, R.STRUCTURAL, source=KIT, inferred=True),
          b.stock('extension_enzyme', 'Enzyme W4', source=KIT),
          b.stock('extension_w2', 'Reagent W2 (composition undisclosed)', K.MOLECULAR, R.NUCLEOTIDES,
                  source=KIT),
          b.cond('extension_program', 'Low-EDTA TE and Buffer W3; 98 °C 30 s, 63 °C 15 s, '
                 '68 °C 5 min', KIT)),
         product='Duplex with a free blunt end at the original 5′ end', state=extended(), source=KIT)
    b.clean('extension_spri', 'Recover the extended DNA on SPRI beads',
            'SPRIselect 1.2× (200 bp) or 0.8× (350 bp); 80% ethanol washes; 20 µl elution', source=KIT)
    filled = b.x
    adapter = b.stock('second_adapter', 'Reagent B2, inferred double-stranded second adapter (Read 1 site)',
                      K.ADAPTER, R.STRUCTURAL, source=KIT, inferred=True, state=second_adapter())
    b.op('ligate', 'INFERRED adapter — the second truncated adapter joins the free 5′ end', S.LIGATION,
         (adapter, b.stock('ligase', 'Enzyme B3', source=KIT),
          b.cond('ligation_program', 'Low-EDTA TE, Buffer B1; 25 °C for 15 min', KIT)),
         geometry=AdapterLigationGeometry.known(
             'blunt', adapter[0].state, filled.state,
             statement='Figure S1D draws double-stranded Adapter 2 joining free blunt ends. The kit '
                       'places the second adapter on the 5′ end. Peptide-linked 5′ ends ligate '
                       'inefficiently, which removes most cleaved strands carrying gyrase.'),
         product='Strand carrying both truncated adapters', state=extended(ligated=True), source=KIT)
    b.clean('ligation_spri', 'Recover the ligated DNA on SPRI beads',
            'SPRIselect 1.0× (200 bp) or 0.8× (350 bp); 20 µl elution', source=KIT)
    stock = g.input('index_reagents', 'Swift dual-index reagents Index D508 and Index D707', K.MOLECULAR,
                    source=KIT)
    fwd = g.product('i5_primer', 'INFERRED — Index D508 primer (P5, i5, Read 1 site)', K.OLIGO,
                    state=primer_scene('i5'), inferred=True)
    rev = g.product('i7_primer', 'INFERRED — Index D707 primer (P7, i7, Read 2 site)', K.OLIGO,
                    state=primer_scene('i7'), inferred=True)
    g.react('index_components', 'Identify the two indexing primers', S.GENERIC, ((stock, R.TEMPLATE),),
            (fwd, rev), changes_molecule=False, source=KIT)
    template = Construct([SECOND_STUB, INSERT, TAIL, FIRST_STUB], name='Ligated original strand')
    b.op('pcr', 'INFERRED — indexing PCR adds the indexes and flow-cell ends', S.PCR,
         ((fwd, R.STRUCTURAL), (rev, R.STRUCTURAL),
          b.stock('pcr_enzyme', 'Enzyme W4', source=KIT),
          b.stock('pcr_w2', 'Reagent W2 (composition undisclosed)', K.MOLECULAR, R.NUCLEOTIDES, source=KIT),
          b.cond('pcr_program', 'Low-EDTA TE, Buffer W3; 98 °C 30 s, then cycles of 98 °C 10 s, '
                 '60 °C 30 s, 68 °C 60 s; cycle number set by input', KIT)),
         geometry=PCRGeometry.exact(
             template,
             PCRPrimer('Index D508 primer', I5_PRIMER, len(TRUSEQ_READ1), inferred=True),
             PCRPrimer('Index D707 primer', I7_PRIMER, len(TRUSEQ_READ2), inferred=True),
             statement='INFERRED — TruSeq-format indexing primers prime on the two read sites. '
                       'The adapter read-through in SRR7527717 shows these index members and outer ends.'),
         product='Indexed library', state=library_scene(), source=KIT)
    b.clean('pcr_spri', 'Purify the library on SPRI beads', 'SPRIselect 0.85×; 20 µl elution', source=KIT)


def protocol_graph():
    g = ProtocolGraph('Topo-Seq gyrase cleavage complexes', representation='published_instance',
                      authority='Published PMC6379681 Methods lines 72–78 and Supplementary Figure S1; '
                                'Swift Accel-NGS 1S Plus manual for the kit steps the Methods delegate.')
    start = g.input('source', 'Mid-log E. coli DY330 GyrA-SPA culture (100 ml, OD600 0.6–0.8)',
                    K.MOLECULAR, primary=True, source=METHODS)
    b = B(g, start)
    capture_and_extract(g, b)
    accel_library(g, b)
    b.split('loading_split', 'Take the library aliquot for sequencing',
            [('aliquot', 'Library aliquot for the NextSeq run', None),
             ('remainder', 'Remaining library stock', Disposition.UNRESOLVED)], source=LIBRARY_METHODS)
    library = g.product('library', 'Topo-Seq library sequenced on the NextSeq', K.LIBRARY, state=b.x.state)
    g.react('load', 'Sequence the library on an Illumina NextSeq', S.GENERIC,
            ((b.x, R.TEMPLATE), (g.input('nextseq', 'Illumina NextSeq 500, 150-base paired reads',
                                         K.CONDITION, source=LIBRARY_METHODS), R.CONDITION)),
            (library,), changes_molecule=False, source=LIBRARY_METHODS)
    g.sequence(library, SequencingPlan(
        library=Construct(library.state.strands['top'].segs, name='INFERRED — Topo-Seq Accel-NGS library'),
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['I2'], sp.TRUSEQ['R2']),
        unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='The Methods report 150-base paired NextSeq reads; deposited mates are 151 bases in '
                   'most runs. Read 2 begins with the Adaptase tail and then the 3′ end of the original '
                   'strand, which for captured complexes is the gyrase cleavage position. GEO reports '
                   'alignment of untrimmed reads with BWA-MEM. Index cycles are not reported.'))
    discrepancies(g)
    coverage(g)
    return g


def discrepancies(g):
    g.annotate(SourceDiscrepancy(
        'adaptase', 'First-end chemistry: Figure S1 versus the kit and the reads',
        (SourceClaim('Published Supplementary Figure S1C caption',
                     'TdT adds Gs to the free 3′ ends; single-stranded Adapter 1 anneals with its oligo-C '
                     'tract; Klenow fills the gap.'),
         SourceClaim('Published Methods, line 76',
                     'Libraries were prepared with the Swift Accel NGS 1S kit according to the '
                     'manufacturer’s protocol.'),
         SourceClaim('Swift 1S Plus manual, Protocol Overview and Data Analysis, pp. 5 and 10',
                     'Adaptase simultaneously tails 3′ ends and ligates the first truncated adapter; the '
                     'low-complexity tail averages 8 bases and appears at the start of Read 2.'),
         SourceClaim('GSE117186 reads, first 20,000 spots of four runs',
                     'Read 2 starts G/A (G 72–84%, C and T ≤0.3% each at base 1); before the Read 1 '
                     'adapter read-through the tail is C/T (C 82–84%, G 0%).')),
        'Draw the manufacturer’s Adaptase route with the tail as an undisclosed vendor component.',
        'The Methods delegate to the kit. The reads place a C/T-rich tail on the 3′ end of the '
        'sequenced original strand, which reads as G/A in Read 2. A G tail as drawn in Figure S1 '
        'would read as C there. Figure S1 follows the cited TdT/oligo-dC method (ref. 51).',
        'The tail bases, its exact length and the adapter truncation points remain undisclosed. '
        'Fig. S1 may be a schematic of the principle rather than a description of the kit.'))
    g.annotate(SourceDiscrepancy(
        'trap', 'Poison incubation temperature',
        (SourceClaim('Published Methods, line 72', 'Cultures were incubated at 37 °C for 15 min.'),
         SourceClaim('GEO GSM3273132–GSM3273162 treatment protocol', 'Cultures were incubated at 32 °C for 15 min.')),
        'Use the published Methods value.',
        'The published article is the version of record; the GEO text was deposited earlier.',
        'Which temperature the deposited runs used is not stated elsewhere.',
        slot=AnnotationSlot.AFTER_WORKFLOW))


def coverage(g):
    g.declare_reviewed_scope((
        'source', 'culture_split', 'trap', 'poison', 'wash_cells', 'wash_cells_condition', 'rna_digest',
        'rnase', 'tess', 'sonicate', 'sonicator', 'mock_split', 'mock_pk', 'mock_proteinase',
        'mock_extract', 'mock_extract_condition', 'dilute', 'tes_dilution', 'flag', 'flag_resin',
        'flag_conditions', 'wash_flag', 'wash_flag_condition', 'proteinase', 'pk', 'pk_buffer', 'clarify',
        'centrifuge', 'extract', 'extract_condition'), METHODS)
    g.declare_reviewed_scope((
        'melt', 'melt_conditions', 'adaptase', 'adaptase_mix', 'first_adapter', 'adaptase_program',
        'extension', 'extension_primer', 'extension_enzyme', 'extension_w2', 'extension_program',
        'extension_spri', 'extension_spri_condition', 'ligate', 'second_adapter', 'ligase',
        'ligation_program', 'ligation_spri', 'ligation_spri_condition', 'index_reagents',
        'index_components', 'pcr', 'pcr_enzyme', 'pcr_w2', 'pcr_program', 'pcr_spri',
        'pcr_spri_condition'), KIT + '; ' + LIBRARY_METHODS + '; index members from ' + READS)
    g.declare_reviewed_scope(('loading_split', 'load', 'nextseq', 'library'), LIBRARY_METHODS)
    g.add_source_item(SourceItem(
        'figure_s1_route', 'Supplementary Figure S1 library principle and peptide-blocked ligation',
        FIG_S1))
    g.cover_source_item(SourceCoverage('figure_s1_route', 'modelled', 'ligate'))
    g.add_source_item(SourceItem(
        'adaptase_vendor_chemistry', 'Undisclosed Adaptase tail and adapter truncation points',
        KIT + '; Swift technical note 16-0853 (04/16); ' + READS))
    g.cover_source_item(SourceCoverage('adaptase_vendor_chemistry', 'modelled', 'adaptase'))


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph()
    route = workflow_from_protocol_graph(graph, 'pcr_product', stop_steps={'melt'},
                                         omit_unchanged={'extension_spri', 'ligation_spri'})
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return '\n'.join((
        head(TITLE),
        f'<main class="wrap"{complete}><h1>{TITLE}</h1>',
        f'<p><a href="{ARTICLE}">Published article</a> · <a href="{NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>A gyrase poison traps DNA gyrase in its cleavage complex, where each cut strand stays '
        'covalently bound to the enzyme by its 5′ end. Tagged gyrase is immunoprecipitated and digested '
        'with proteinase K, leaving a peptide on those 5′ ends. A single-stranded library then attaches '
        'one adapter to every free 3′ end, but the second adapter cannot join a peptide-blocked 5′ end. '
        'Sequenced strands therefore end at their 3′ end on the cleavage site, giving a 4-base gap '
        'between the two strands’ read ends at each gyrase cleavage site.</p>',
        info('INFERRED: the library follows the Swift Accel-NGS 1S manufacturer route that the Methods '
             'name. The Adaptase tail is undisclosed vendor sequence and is shown as a labelled '
             'placeholder. In the study’s reads it is C/T-rich on the sequenced strand, which reads as '
             'G/A at the start of Read 2, with a median run of about 6–8 bases. The truncated '
             'adapters and indexing primers are drawn as the TruSeq-format sequences that appear as '
             'adapter read-through in the deposited reads; Swift does not print where each truncated '
             'adapter ends.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From captured DNA strands to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Full capture, extraction and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Culture treatment temperature in GEO and the Methods</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<details><summary>Independent mock (−IP) DNA control</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'mock_extract_kept', stop_steps={'mock_split'}),
                       reference=True),
        '</details>',
        SequencingReadout(
            'library', caption='INFERRED — representative dual-indexed library (Cfx Rep 2 +A+IP, D508/D707)',
            note='Read 1 starts at the free 5′ end of the original strand. Read 2 starts with the '
                 'Adaptase tail and then reads the strand’s 3′ end, the gyrase cleavage position. Other '
                 'runs used single-index Swift reagents (Index I4 or I19) instead of D50X/D7XX.').render(graph),
        '<details><summary>Read evidence and read handling</summary>',
        info(graph.sequencing['library'].limitation + ' Bounded sample of four runs (20,000 spots each): '
             'Read 2 has a leading G/A run of median 6–8 bases; Read 1 adapter read-through is preceded '
             'by a C/T run of median 6–7 bases and followed by revcomp(TruSeq Read 2), the i7 index and '
             'P7. Read 2 read-through follows the genomic sequence directly with revcomp(TruSeq Read 1), '
             'the i5 index (dual-index runs) and P5. NextSeq records G as a dark cycle; the C/T read-through '
             'calls in Read 1 confirm the tail composition independently.'),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c = Check()
    g = protocol_graph()
    c('Graph is publishable', g.publication_problems(), [])
    c('Library capture excludes the mock aliquot', g.steps['dilute'].inputs[0].material,
      'mock_split_production')
    c('Proteinase treatment precedes supernatant recovery', g.steps['clarify'].inputs[0].material,
      'proteinase_product')
    c('Adaptase acts on the denatured strands', g.steps['adaptase'].inputs[0].material, 'melt_product')
    c('Second adapter is ligated after the post-extension cleanup',
      g.steps['ligate'].inputs[0].material, 'extension_spri_kept')
    top = [s.name for s in g.sequencing['library'].library]
    c('Adaptase tail sits between the insert and the Read 2 site',
      top[top.index(TAIL.name) - 1: top.index(TAIL.name) + 2], [INSERT.name, TAIL.name, FIRST_STUB.name])
    c('Read 1 site follows the i5 index directly (no duplicated ACAC)',
      ''.join(s.top for s in g.sequencing['library'].library)[:len(P5) + 8 + len(TRUSEQ_READ1)],
      P5 + D508 + TRUSEQ_READ1)
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()


if __name__ == '__main__':
    selftest()
