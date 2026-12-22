"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from protocol_graph import DepositedReadLayout, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceCoverage, SourceItem, SequencingPlan, Terminal, Disposition
from adapter_ligation import AdapterLigationGeometry

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def oligo(g, key, name, bases, **mods):
    parts = []
    for i, block in enumerate(bases.split('[BtndT]')):
        if i: parts.append(Segment('Internal biotin-dT', 'T', note='Source [BtndT]; physical modification not inherited by copies'))
        if block: parts.append(Segment(key + str(i), block, placeholder=bool(set(block)-set('ACGTU')), note='IUPAC synthesis pattern retained; full landing unassembled'))
    sc = Scene(); sc.strand(key, parts, **mods)
    return g.input(key, name, K.OLIGO, state=sc)

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=()):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label, *, recovered_state=None):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified',
                     K.MOLECULAR, state=recovered_state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept

HELA_PAL_DEPOSIT = DepositedReadLayout(
    'SRR1146560', (('Read 1', 40),),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR1146560&rettype=full&retmode=xml',
)


def finish(g, lib, limitation):
    g.declare_reviewed_scope((lib.id,), SOURCE)
    g.sequence(lib, SequencingPlan(acquired_roles=('Read 1',), read_lengths={'Read 1': 36},
                                  read_uses={'Read 1': 'include'},
                                  deposited_reads=(HELA_PAL_DEPOSIT,),
                                  limitation=limitation +
                                  ' The same flow cell undergoes three additional cleavage cycles before the '
                                  'wash, block and background image. Subsequent streptavidin binding and '
                                  'imaging measure incorporated biotin separately from base acquisition. '
                                  'The cytoplasmically enriched HeLa sample GSM1316812 independently '
                                  'identifies Genome Analyzer II. Its SRR1146560 archive stores one fixed '
                                  '40-base read per spot alongside separate raw and normalized GEO tail '
                                  'intensity files. The extra archive positions lack a verified origin.'))
    g.add_source_item(SourceItem(
        'cluster_stock_and_surface', 'Historical cluster kit stock and occupied surface strands',
        'Published PAL-seq Methods and the referenced cBot workflow show preparation before '
        'tail copying. The native cluster substrate and study kit stock remain unresolved.'))
    g.add_source_item(SourceItem(
        'native_tail_and_insert_primer', 'Native tail-copy and sequencing primer occupancy',
        'Figure 1a and the February 2014 author protocol identify the same Illumina gDNA '
        'primer for tail extension and insert acquisition. The exact ordered primer '
        'and native occupied contact remain open.'))
    g.cover_source_item(SourceCoverage(
        'cluster_stock_and_surface', 'modelled', 'linearized_cbot',
        reason='Reviewed 2026-12-21: published Methods (PAL-seq; Bartel-lab final article PDF) load the '
               'denatured single-stranded cDNA on a cBot flow cell, and the cBot guide 15006165 Rev C '
               'gives standard cluster amplification, linearization and blocking. Under the 2026-12-20 '
               'vendor-chemistry rule the standard Illumina P5/P7 surface chemistry needs no exact '
               'historical cluster-kit stock. The cluster template is drawn from the printed left '
               'adapter (P7-bearing DNA arm) to the copied RT-primer P5 end, marked inferred.'))
    g.cover_source_item(SourceCoverage(
        'native_tail_and_insert_primer', 'modelled', 'tail_extension_product',
        reason='Reviewed 2026-12-21: Figure 1a and the February 2014 author protocol (Steps 8–10) name '
               'the Illumina genomic DNA sequencing primer for both tail extension and insert reads. '
               'Its standard order (ACACTCTTTCCCTACACGACGCTCTTCCGATCT; Illumina Adapter Sequences '
               '1000000002694 v01) is drawn as inferred standard vendor chemistry; the printed RT primer '
               'and capture adapter computationally supply its full site on the cluster template.'))
    return g

SOURCE = ('Published Nature 508, 66–71 (2014), Methods “PAL-seq” and Figure 1a; '
          'operative passages and oligos checked against PMC4086860 author manuscript.')
AUTHOR_PROTOCOL = 'https://bartellab.wi.mit.edu/protocols/PAL-seq%20Protocol.pdf'
AUTHOR_FLOW_SOURCE = 'Subtelny, Bartel lab PAL-seq protocol (February 2014), Steps 8–10.'

from illumina import INDEX2_PRIMER_RC,P5,TRUSEQ_READ1
CAPTURE = INDEX2_PRIMER_RC + 'AGACACATAC'
SPLINT = 'TTCCGATCTTTTTTTTT'
CAPTURE_ARM_NT = 9
RT = P5 + TRUSEQ_READ1[4:18]
LEFT_DNA = 'CAAGCAGAAGACGGCATACGAGTTCAGAGTTCTA'
LEFT_RNA = 'CAGUCCGACGAUC'

def capture_geometry():
    """The printed DNA splint straddles the RNA–capture-adapter bond."""
    split = CAPTURE_ARM_NT
    donor_site, tail_site = SPLINT[:split], SPLINT[split:]
    sc = Scene()
    sc.strand("splint", [Segment("adapter-binding arm", donor_site),
                         Segment("tail-binding arm", tail_site)], label="printed DNA splint")
    sc.anneal("capture adapter", [Segment("adapter 5′ arm", CAPTURE[:split]),
                                 Segment("remaining adapter", CAPTURE[split:])],
              to="splint", pair=("adapter 5′ arm", "adapter-binding arm"),
              label="capture adapter", mod5="phosphate", mod3="biotin")
    sc.anneal("poly(A) RNA", [
        Segment("upstream RNA and tail", "[variable RNA and upstream poly(A)]", placeholder=True),
        Segment("terminal poly(A) window", "A" * len(tail_site)),
    ], to="splint", pair=("terminal poly(A) window", "tail-binding arm"),
       label="representative terminal RNA window", mod3="OH", above=True)
    sc.ligation_end("capture adapter", "adapter 5′ arm", kind="splinted", polarity="5-prime")
    sc.ligation_end("poly(A) RNA", "terminal poly(A) window", kind="splinted",
                    polarity="3-prime", owner="substrate")
    return AdapterLigationGeometry.known("splinted", sc,
        statement="The source oligos form one splint over the terminal poly(A) window and the capture adapter 5′ phosphate.")


def capture_product(*, bound=False, phosphorylated=False, left_ligated=False, splint_view=False):
    sc = Scene()
    name = "joined RNA and DNA"
    parts = [
        Segment("variable RNA and upstream poly(A)", "[RNA and remaining poly(A)]", placeholder=True),
        Segment("terminal poly(A) window", "A" * (len(SPLINT) - CAPTURE_ARM_NT)),
        Segment("covalently joined capture adapter", CAPTURE),
    ]
    if left_ligated:
        parts[:0] = [Segment("left DNA arm", LEFT_DNA), Segment("left RNA arm", LEFT_RNA)]
    mod5 = "C3 spacer" if left_ligated else "phosphate" if phosphorylated else ""
    sc.strand(name, parts, label="representative selected RNA–DNA product",
              mod5=mod5, mod3="biotin on bead" if bound else "biotin")
    sc.junction(name, "terminal poly(A) window", "covalently joined capture adapter")
    if left_ligated:
        sc.junction(name, "left RNA arm", "variable RNA and upstream poly(A)")
    if splint_view:
        sc.strand("DNA splint", [Segment("Printed splint", SPLINT)],
                  label="Separate noncovalent splint; local retention unassigned")
    sc.strand("companions", [Segment("unligated material", "[possible remaining RNA and adapter]",
                                    placeholder=True)])
    return sc


def rt_register():
    """Find the unique maximal 3′-terminal primer match in the printed adapter."""
    width = max(n for n in range(1, len(RT) + 1) if revcomp(RT[-n:]) in CAPTURE)
    target = revcomp(RT[-width:])
    if CAPTURE.count(target) != 1:
        raise ValueError('PAL-seq RT register must be unique at maximal contact width')
    start = CAPTURE.index(target)
    return start, width


def rt_view(*, extended=False, released=False):
    start, width = rt_register()
    primer_tail = Segment('RT primer 5′ tail', RT[:-width])
    primer_match = Segment('RT primer 3′ contact', RT[-width:])
    primer_parts = [primer_tail, primer_match]
    unpaired = [primer_tail.name]
    tail_width = len(SPLINT) - CAPTURE_ARM_NT
    if extended:
        primer_parts.extend([
            Segment('copy of proximal capture adapter', revcomp(CAPTURE[:start]), inferred=True),
            Segment('copy of terminal poly(A) window', 'T' * tail_width, inferred=True),
            Segment('remaining upstream cDNA extent', '[cDNA extent]', placeholder=True),
        ])
        unpaired.append(primer_parts[-1].name)
    view = Scene()
    if released:
        view.strand('cDNA', primer_parts, label='INFERRED — representative liberated first-strand cDNA')
        return view
    parts = capture_product(bound=True, left_ligated=True).strands['joined RNA and DNA'].segs
    view.strand('adapted RNA', [
        *parts[:-1],
        Segment('capture-adapter prefix', CAPTURE[:start]),
        Segment('capture-adapter RT binding site', CAPTURE[start:start + width]),
        Segment('distal capture adapter', CAPTURE[start + width:]),
    ], label='Bead-associated RNA with covalently attached capture adapter', mod5='C3 spacer',
        mod3='biotin on bead')
    view.junction('adapted RNA', 'terminal poly(A) window', 'capture-adapter prefix')
    view.junction('adapted RNA', 'left RNA arm', 'variable RNA and upstream poly(A)')
    view.anneal('cDNA' if extended else 'RT primer', primer_parts,
                to='adapted RNA', pair=(primer_match.name, 'capture-adapter RT binding site'),
                unpaired=tuple(unpaired), label='INFERRED — selected cDNA copy' if extended else
                'INFERRED — computed contact of RT primer with capture adapter')
    return view


def conditional_full_first_strand():
    """Compute the possible opposite terminus from the source mixed left adapter."""
    parts = list(rt_view(extended=True, released=True).strands['cDNA'].segs)
    copied_rna = Segment('Copy of the RNA portion of the left adapter',
                         revcomp(LEFT_RNA.replace('U', 'T')), inferred=True)
    copied_dna = Segment('Copy of the DNA portion of the left adapter',
                         revcomp(LEFT_DNA), inferred=True)
    view = Scene()
    view.strand('conditional cDNA', [*parts, copied_rna, copied_dna],
                label='INFERRED — first-strand copy with both adapter-derived ends')
    view.junction('conditional cDNA', parts[-1].name, copied_rna.name,
                  'copy of the upstream RNA–adapter junction')
    return view


def conditional_flowcell_contact(*, extended=False, primed=True):
    """Use the printed RT and capture sequences to derive the compatible primer site."""
    start, _ = rt_register()
    copied_adapter = RT + revcomp(CAPTURE[:start])
    if not copied_adapter.endswith(TRUSEQ_READ1):
        raise ValueError('Selected first strand must supply the standard Read 1 footprint')
    primer = Segment('Compatible legacy Read 1 primer', TRUSEQ_READ1, inferred=True)
    site = Segment('Copied sequencing-primer site', revcomp(primer.top), inferred=True)
    tail = Segment('Representative copied poly(A) window', 'A' * (len(SPLINT) - CAPTURE_ARM_NT),
                   inferred=True)
    overlap = 4
    if not RT.startswith(P5) or not P5.endswith(TRUSEQ_READ1[:overlap]):
        raise ValueError('RT primer must begin with P5, which overlaps the Read 1 site by four bases')
    p5_end = Segment('Copy of the RT-primer P5 end', revcomp(P5[:-overlap]), inferred=True)
    view = Scene()
    view.strand('cluster template', [
        Segment('Surface-proximal copy of the left DNA arm', LEFT_DNA, inferred=True),
        Segment('DNA copy of the left RNA arm', LEFT_RNA.replace('U', 'T'), inferred=True),
        Segment('Poly(A)-proximal cDNA', 'X' * 24, placeholder=True), tail, site, p5_end,
    ], label='INFERRED — representative complementary cluster strand')
    fill = [Segment('Extended pyrimidine tract', revcomp(tail.top), inferred=True,
                    note='T denotes the complementary base class. A subset can be biotin-dU.')] if extended else []
    if primed:
        view.anneal('priming strand', [primer, *fill], to='cluster template',
                    pair=(primer.name, site.name),
                    label='INFERRED — compatible primer after extension' if extended
                    else 'INFERRED — compatible primer before extension')
    return view


@dataclass(frozen=True)
class RetainedTailCopy:
    body: str
    tail_length: int
    def __post_init__(self):
        if not self.body or set(self.body)-set('ACGU') or type(self.tail_length)is not int or self.tail_length<0:
            raise ValueError('ExplicitselectedRNAbodyandtailrequired')
    def extension(self):
        return 'T'*self.tail_length + revcomp(self.body.replace('U','T'))
    def tail_removal(self):
        raise ValueError('PAL selected preparation retains tail for copying; no3P-seqRNaseHstep')
@dataclass(frozen=True)
class MixedLeftAdapter:
    dna: str=LEFT_DNA
    rna: str=LEFT_RNA
    def scene(self):
        sc=Scene();sc.strand('left',[Segment('DNAarm',self.dna),Segment('RNAarm',self.rna,note='Physicalsource lowercaseRNA')],mod5='C3.spacer');return sc

def protocol_graph():
    g=ProtocolGraph('PAL-seq — selected published 2014 preparation',authority=SOURCE,representation='published_instance')
    rna = g.input('rna', 'Sample RNA before addition of standards', K.MOLECULAR, primary=True)
    standards = [g.input(f'tail_standard_mix_{number}', f'Tail-length standard mix {number}',
                         K.MOLECULAR) for number in (1, 2)]
    trace = Scene()
    trace_parts = [
        Segment('Trace RNA before the published internal label', 'UGAGGUAGUAGGUUGUAUAGU'),
        Segment('Remaining trace RNA and its terminal tail', 'CAAUCCUAAUCAUUCCAAUCCUAAUCAUUCAAAAAAAAAA'),
    ]
    trace.strand('marker', trace_parts, label='Source trace marker RNA')
    trace.junction('marker', trace_parts[0].name, trace_parts[1].name,
                   'Internal ³²P position marked by the source asterisk')
    marker = g.input('trace_rna', 'RNA with an internal ³²P marker', K.MOLECULAR,
                     state=trace, source=SOURCE)
    supplemented = Scene()
    supplemented.strand('sample', [Segment('Sample RNA', '[sample RNA]', placeholder=True)])
    supplemented.strand('standards', [Segment('Both tail-standard mixes', '[distinct calibration RNAs]',
                                              placeholder=True)])
    supplemented.strand('marker', trace_parts, label='Source trace marker RNA')
    supplemented.junction('marker', trace_parts[0].name, trace_parts[1].name,
                          'Internal ³²P position marked by the source asterisk')
    x = g.product('supplemented_rna', 'Sample RNA, two tail-length standard mixes and trace RNA',
                  K.MOLECULAR, state=supplemented)
    g.react('add_standards', 'Add both tail-length standard mixes and the trace RNA',
            S.GENERIC, ((rna, R.TEMPLATE), *((stock, R.SPIKE_IN) for stock in (*standards, marker))),
            (x,), changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope(('rna', 'tail_standard_mix_1', 'tail_standard_mix_2',
                              'trace_rna', 'add_standards'),
                             SOURCE + ' Extended Data Fig. 1b qualifies tail heterogeneity.')
    adapter=g.input('capture_adapter','Source5Pall-DNAadapter3biotin',K.ADAPTER,state=scene('capture','[exactcaptureadapterbelow]'))
    adapter.state.strands.clear();adapter.state.strand('capture',[Segment('CaptureDNA',CAPTURE)],mod5='phosphate',mod3='biotin')
    splint=oligo(g,'splint','SourceDNApolyAsplint',SPLINT)
    ligase = g.input('capture_ligation_reagent', 'T4 Rnl2', K.CATALYST)
    ligated = g.product('capture_ligation_product', 'Selected ligated RNA and companion material',
                        K.MOLECULAR, state=capture_product(splint_view=True))
    g.react('capture_ligation', 'Splint-ligate the capture adapter to the RNA 3′ end', S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (splint, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=capture_geometry())
    x = ligated
    t1_source = ('Subtelny et al., PAL-seq Methods and ref. 39; Jan et al., 2011 published '
                 '3P-seq Methods, partial RNase T1 digestion')
    enzyme = g.input('t1_reagent', 'Ambion RNase T1 for the cited partial digestion', K.CATALYST,
                     source=t1_source)
    conditions = g.input('t1_reference_conditions', 'Cited 3P-seq digest: 20 minutes at 22 °C',
                         K.CONDITION, inferred=True, source=t1_source)
    digested = g.product('t1_product', 'Partly digested RNA, including capture-adapter-bearing fragments',
                          K.MOLECULAR, state=x.state)
    g.react('t1', 'Partially digest the ligated RNA with RNase T1', S.DIGESTION,
            ((x,R.TEMPLATE),(enzyme,R.CATALYST),(conditions,R.CONDITION)), (digested,),
            source=t1_source,
            reason='The defining method delegates the partial digest. Exact PAL-seq enzyme loading and native fragment distribution remain open.')
    g.declare_reviewed_scope((enzyme.id, conditions.id, 't1'), t1_source)
    x = digested
    x = clean(g, 'rna_organic_extraction', x,
              'Recover the aqueous RNA fraction after phenol–chloroform extraction')
    x = clean(g, 'rna_precipitation', x, 'Precipitate and recover the extracted RNA with ethanol')
    gel_source = 'Published PAL-seq Methods, PMC4086860 JATS lines 434–442'
    gel = g.input('rna_gel_condition', 'Denaturing PAGE for the reported 104–750 nt range',
                  K.SELECTION, source=gel_source)
    selected_rna = g.product('rna_gel_kept', 'Recovered RNA fragments with ligated capture adapter',
                             K.MOLECULAR, state=capture_product())
    excluded = g.product('rna_gel_removed', 'Excluded gel regions and residual unreacted capture adapter',
                         K.WASTE, state=adapter.state)
    g.react('rna_gel', 'Separate the ligated RNA fragments from unreacted adapter',
            S.SELECTION, ((x,R.TEMPLATE),(gel,R.SELECTION)), (selected_rna,excluded),
            changes_molecule=False, source=gel_source)
    g.discard(excluded, 'The free adapter shown is one source-described component of the excluded fraction.')
    x = selected_rna
    beads=g.input('beads','StreptavidinM280beads',K.SELECTION);bound=g.product('bound','BiotinboundRNA/DNA/beadcomplexesandcarryover',K.MOLECULAR,state=capture_product(bound=True));other=g.product('unbound','Separatedcaptureunboundfraction',K.WASTE)
    g.react('capture','SourceM280capture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,other));g.discard(other,'Physicalcaptureselection; notperfectpolyAclassification')
    pnk = g.input('pnk_reagent', '3′-phosphatase-deficient T4 PNK', K.CATALYST)
    phosphorylated = g.product('pnk_product', 'On-bead RNA with 5′ phosphate',
                               K.MOLECULAR, state=capture_product(bound=True, phosphorylated=True))
    g.react('pnk', 'Phosphorylate the captured RNA 5′ end', S.END_REPAIR,
            ((bound, R.TEMPLATE), (pnk, R.CATALYST)), (phosphorylated,))
    left = g.input('left_adapter', 'Source C3-blocked mixed DNA/RNA 5′ adapter',
                   K.ADAPTER, state=MixedLeftAdapter().scene(), chemical_state=MixedLeftAdapter())
    left_end = deepcopy(left.state)
    left_end.ligation_end('left', 'RNAarm', kind='single-strand', polarity='3-prime',
                          text='adapter RNA 3′ hydroxyl')
    rna_end = deepcopy(phosphorylated.state)
    rna_end.ligation_end('joined RNA and DNA', 'variable RNA and upstream poly(A)',
                         kind='single-strand', polarity='5-prime', owner='substrate',
                         text='PNK-installed RNA 5′ phosphate')
    rnl1 = g.input('left_ligation_reagent', 'T4 Rnl1', K.CATALYST)
    both = g.product('left_ligation_product', 'Selected on-bead RNA with both adapters ligated',
                     K.MOLECULAR, state=capture_product(bound=True, left_ligated=True))
    g.react('left_ligation', 'Ligate the mixed DNA/RNA adapter to the phosphorylated RNA', S.LIGATION,
            ((phosphorylated, R.TEMPLATE), (left, R.STRUCTURAL), (rnl1, R.CATALYST)), (both,),
            geometry=AdapterLigationGeometry.known('single-strand', rna_end, left_end,
                statement='The mixed adapter terminates with RNA 3′ OH; the captured RNA supplies the PNK-installed 5′ phosphate.'))
    primer = oligo(g, 'rt_primer', 'Source SuperScript II RT primer', RT)
    primed = g.product('rt_primed', 'Selected on-bead template with RT primer annealed',
                       K.MOLECULAR, state=rt_view(), inferred=True)
    g.react('anneal_rt_primer', 'INFERRED — place the RT primer on the capture adapter',
            S.HYBRIDIZATION, ((both, R.TEMPLATE), (primer, R.STRUCTURAL)), (primed,),
            source=SOURCE)
    rt = g.input('rt_reagent', 'SuperScript II', K.CATALYST)
    copied = g.product('rt_product', 'Tail-copying first-strand cDNA and companion material',
                       K.MOLECULAR, state=rt_view(extended=True), inferred=True)
    g.react('rt', 'INFERRED — copy the proximal adapter and native poly(A) tract into cDNA',
            S.REVERSE_TRANSCRIPTION, ((primed, R.TEMPLATE), (primed, R.SELF_PRIMER),
                                     (rt, R.CATALYST)), (copied,), source=SOURCE)
    base = g.input('hydrolysis_reagent', 'Source base hydrolysis condition', K.CONDITION)
    released = g.product('hydrolysis_product', 'Liberated cDNA, RNA hydrolysis products '
                         'and residual adapter and bead companions',
                         K.MOLECULAR, state=rt_view(extended=True, released=True), inferred=True)
    g.react('hydrolysis', 'Liberate cDNA by base hydrolysis of the RNA template',
            S.CHEMICAL_CONVERSION, ((copied, R.TEMPLATE), (base, R.CONDITION)), (released,),
            source=SOURCE)
    x = clean(g, 'cdna_gel', released, 'Recover 166–790 nt DNA by denaturing PAGE',
              recovered_state=released.state)
    alkali = g.input('denature_alkali', '5–100 mM NaOH for denaturation', K.MOLECULAR)
    denature_temperature = g.input('denature_temperature', 'Room temperature', K.CONDITION)
    g.declare_reviewed_scope((denature_temperature.id,), SOURCE)
    denatured = g.product('denatured_cdna', 'Denatured cDNA library preparation',
                           K.MOLECULAR, state=x.state)
    g.react('denature', 'Denature the purified cDNA at room temperature', S.THERMAL_TREATMENT,
            ((x, R.TEMPLATE), (alkali, R.STRUCTURAL), (denature_temperature, R.CONDITION)),
            (denatured,),
            changes_molecule=False, source=SOURCE)
    ht1 = g.input('denature_ht1', 'Illumina HT1 hybridization buffer', K.CONDITION)
    x = g.product('denature_product', 'Neutralized cDNA for flow-cell loading',
                  K.MOLECULAR, state=denatured.state)
    g.react('neutralize', 'Neutralize with HT1 before loading the flow cell', S.QUENCHING,
            ((denatured, R.TEMPLATE), (ht1, R.CONDITION)), (x,), source=SOURCE)
    g.declare_reviewed_scope((
        'capture_adapter', 'splint', 'capture_ligation_reagent', 'capture_ligation',
        'rna_organic_extraction', 'rna_organic_extraction_condition',
        'rna_precipitation', 'rna_precipitation_condition', 'rna_gel', 'rna_gel_condition',
        'beads', 'capture', 'pnk_reagent', 'pnk', 'left_adapter', 'left_ligation_reagent',
        'left_ligation', 'rt_primer', 'anneal_rt_primer', 'rt_reagent', 'rt',
        'hydrolysis_reagent', 'hydrolysis', 'cdna_gel', 'cdna_gel_condition',
        'denature_alkali', 'denature', 'denature_ht1', 'neutralize',
    ), SOURCE + '; published Methods, PAL-seq library preparation before cBot loading')
    loading = g.input('flowcell_loading_conditions', 'Source typical loading concentration 1.0–1.2 pM',
                      K.CONDITION, source=SOURCE)
    loaded = g.product('loaded_cbot_flowcell', 'Flow cell receiving the neutralized cDNA preparation',
                       K.MOLECULAR, state=x.state)
    g.react('load_cbot', 'Apply neutralized cDNA to the cBot flow cell', S.GENERIC,
            ((x, R.TEMPLATE), (loading, R.CONDITION)), (loaded,), changes_molecule=False,
            source=SOURCE)
    x = loaded
    cbot = 'Illumina cBot guide 15006165 Rev C, reagent plate p. 38 and Select a Protocol p. 43'
    amplification = g.input('cluster_catalyst', 'Reference cBot amplification reagents', K.CATALYST,
                            inferred=True, source=cbot)
    clusters = g.product('clustered_cbot', 'Amplified cBot clusters on the flow cell',
                         K.MOLECULAR, inferred=True)
    g.react('cluster', 'INFERRED — amplify surface-associated DNA in cBot clusters', S.EXTENSION,
            ((x, R.TEMPLATE), (amplification, R.CATALYST)), (clusters,), source=cbot)
    linearization = g.input('cluster_linearization', 'Reference cBot linearization solution',
                           K.CONDITION, inferred=True, source=cbot)
    linearized = g.product('linearized_cbot', 'Linearized surface-associated sequencing templates',
                           K.MOLECULAR, state=conditional_flowcell_contact(primed=False),
                           inferred=True)
    g.react('linearize_clusters', 'INFERRED — linearize the cluster templates',
            S.CHEMICAL_CONVERSION, ((clusters, R.TEMPLATE), (linearization, R.CONDITION)),
            (linearized,), source=cbot)
    blocker = g.input('cluster_blocker', 'Reference cBot Blocking Mix', K.CONDITION,
                      inferred=True, source=cbot)
    blocked = g.product('blocked_cbot', 'Surface template preparation after 3′ end blocking',
                        K.MOLECULAR, state=linearized.state, inferred=True)
    g.react('block_clusters', 'INFERRED — block exposed 3′ ends before sequencing-primer annealing',
            S.CHEMICAL_CONVERSION, ((linearized, R.TEMPLATE), (blocker, R.CONDITION)), (blocked,),
            source=cbot)
    primer = g.input('cluster_sequencing_primer', 'Author-protocol Illumina gDNA sequencing primer',
                     K.OLIGO, state=Construct([Segment('Illumina genomic DNA sequencing primer', TRUSEQ_READ1,
                                                inferred=True)]),
                     inferred=True, source=AUTHOR_FLOW_SOURCE)
    x = g.product('cluster_product', 'Primer-hybridized clustered PAL-seq flow cell',
                  K.MOLECULAR, state=conditional_flowcell_contact(), inferred=True)
    g.react('anneal_cluster_primer', 'INFERRED — anneal sequencing primer on the prepared flow cell',
            S.HYBRIDIZATION, ((blocked, R.TEMPLATE), (primer, R.STRUCTURAL)), (x,),
            source=AUTHOR_FLOW_SOURCE)
    g.declare_reviewed_scope(('cluster_catalyst', 'cluster', 'cluster_linearization',
                              'linearize_clusters', 'cluster_blocker', 'block_clusters',
                              'cluster_sequencing_primer', 'anneal_cluster_primer'), cbot)
    run_source = SOURCE
    transferred = g.product('cluster_station_flowcell', 'Clustered flow cell on the Genome Analyzer Cluster Station',
                            K.MOLECULAR, state=x.state, inferred=True)
    g.react('transfer_flowcell', 'Move the clustered flow cell from cBot to the Cluster Station',
            S.GENERIC, ((x, R.TEMPLATE),), (transferred,), changes_molecule=False, source=run_source)
    extension_mix = g.input('tail_extension_nucleotides',
                            'Prepared Klenow extension mix for mammalian PAL-seq',
                            K.MOLECULAR, source=run_source)
    polymerase = g.product('tail_extension_reagent', 'Klenow polymerase contribution', K.CATALYST)
    dtp = g.product('tail_extension_dttp', 'dTTP contribution to the flow-in extension mix',
                    K.MOLECULAR)
    biotin_dutp = g.product('tail_extension_biotin_dutp',
                           'Biotin-16-dUTP contribution for the selected mammalian preparation',
                           K.MOLECULAR)
    g.react('tail_extension_components', 'Identify components of the flow-in extension mix',
            S.GENERIC, ((extension_mix, R.TEMPLATE),), (polymerase, dtp, biotin_dutp),
            changes_molecule=False, source=run_source)
    flow_in = g.input('tail_extension_flow_in',
                      'Fresh aliquots of the same extension formulation replenished every 2 min',
                      K.CONDITION, source=run_source)
    x = g.product('tail_extension_product',
                  'Flow-cell DNA with extended tail copies and variable biotin incorporation',
                  K.MOLECULAR, state=conditional_flowcell_contact(extended=True), inferred=True)
    g.react('tail_extension', 'INFERRED — show the sequencing primer after poly(A)-directed extension',
            S.EXTENSION, ((transferred, R.TEMPLATE), (polymerase, R.CATALYST),
                          (dtp, R.NUCLEOTIDES), (biotin_dutp, R.NUCLEOTIDES),
                          (flow_in, R.CONDITION)), (x,), source=run_source)
    g.declare_reviewed_scope(
        ('transfer_flowcell', 'tail_extension_reagent', 'tail_extension_nucleotides',
         dtp.id, biotin_dutp.id,
         'tail_extension_components', 'tail_extension_flow_in', 'tail_extension'),
        'Published PAL-seq Methods and Fig. 1a; compatible legacy Read 1 from Illumina 1000000002694 v01')
    ht2 = g.input('tail_extension_stop_buffer', 'HT2 supplemented with EDTA',
                  K.CONDITION, source=AUTHOR_FLOW_SOURCE)
    stopped = g.product('tail_extension_stopped', 'Tail-extended flow cell after the HT2 stop',
                        K.MOLECULAR, state=x.state, inferred=True)
    spent_extension = g.product('tail_extension_effluent', 'Displaced tail-extension mixture',
                                K.WASTE)
    g.react('stop_tail_extension', 'Stop tail extension with the EDTA-containing wash',
            S.QUENCHING, ((x, R.TEMPLATE), (ht2, R.CONDITION)), (stopped, spent_extension),
            changes_molecule=False, source=AUTHOR_FLOW_SOURCE)
    g.discard(spent_extension, 'The stop solution displaces the prior reagent flow.')
    ht1 = g.input('tail_extension_handoff_buffer', 'HT1 buffer exchanged before sequencing',
                  K.CONDITION, source=AUTHOR_FLOW_SOURCE)
    conditioned = g.product('tail_extension_conditioned', 'Same extended primer after HT1 exchange',
                             K.MOLECULAR, state=stopped.state, inferred=True)
    spent_stop = g.product('tail_stop_effluent', 'Displaced stop solution', K.WASTE)
    g.react('condition_tail_flowcell', 'Exchange into HT1 before the sequencing transfer',
            S.CLEANUP, ((stopped, R.TEMPLATE), (ht1, R.CONDITION)), (conditioned, spent_stop),
            changes_molecule=False, source=AUTHOR_FLOW_SOURCE)
    g.discard(spent_stop, 'The HT1 exchange displaces the stop solution.')
    g.declare_reviewed_scope((ht2.id, 'stop_tail_extension', ht1.id, 'condition_tail_flowcell'),
                             AUTHOR_FLOW_SOURCE)
    tail_measurement_source = ('Published PAL-seq Figure 1a, original MOESM6 artwork, and '
                               'associated PMC4086860 PAL-seq Methods, lines 463–480')
    optics = g.input('insert_sbs', 'Genome Analyzer II for sequencing by synthesis',
                     K.CONDITION, source=tail_measurement_source)
    acquired = g.product('genome_analyzer_flowcell', 'Extended PAL-seq flow cell on the Genome Analyzer II',
                         K.MOLECULAR, state=conditioned.state, inferred=True)
    g.react('transfer_to_sequencer', 'Transfer the tail-extended flow cell for sequencing by synthesis',
            S.GENERIC, ((conditioned, R.TEMPLATE), (optics, R.CONDITION)), (acquired,),
            changes_molecule=False, source=tail_measurement_source)
    g.declare_reviewed_scope(('flowcell_loading_conditions', 'load_cbot'), run_source)
    g.declare_reviewed_scope(('transfer_to_sequencer',), tail_measurement_source)
    sbs_polymerase = g.input('insert_sbs_polymerase', 'Sequencing synthesis polymerase; stock identity unassigned',
                             K.CATALYST, source=tail_measurement_source)
    sbs_nucleotides = g.input('insert_sbs_nucleotides', 'Sequencing nucleotides; formulation unassigned',
                              K.MOLECULAR, source=tail_measurement_source)
    template = acquired.state.strands['cluster template'].segs
    extended_primer = acquired.state.strands['priming strand'].segs
    insert_seg = next(seg for seg in template if seg.name == 'Poly(A)-proximal cDNA')
    site_seg = next(seg for seg in template if seg.name == 'Copied sequencing-primer site')
    insert_copy, = complement_segments((insert_seg,))
    sbs_view = Scene()
    sbs_view.strand('cluster template', template,
                    label='INFERRED — the same representative cluster strand')
    sbs_view.anneal('priming strand', [*extended_primer, insert_copy], to='cluster template',
                    pair=(extended_primer[0].name, site_seg.name),
                    label='INFERRED — the tail-extended primer after insert synthesis')
    sbs_view.note('priming strand', 'The copied insert window is schematic. The source '
                  'reports 36 SBS cycles and leaves actual insert bases unassigned.')
    sequenced = g.product('flowcell_after_sbs', 'Flow cell after 36 cycles of insert SBS',
                          K.MOLECULAR, state=sbs_view, inferred=True)
    g.react('sequence_insert', 'Acquire the insert read by sequencing by synthesis',
            S.EXTENSION, ((acquired, R.TEMPLATE), (optics, R.CONDITION),
                          (sbs_polymerase, R.CATALYST), (sbs_nucleotides, R.NUCLEOTIDES)),
            (sequenced,),
            source=tail_measurement_source)
    cleavage_source = ('PMC4086860 PAL-seq Methods and Bartel lab PAL-seq protocol, '
                       'February 2014, Sequencing and Streptavidin Binding')
    cleavage = g.input('post_sbs_cleavage_cycle', 'Final SBS cleavage and two further cleavage cycles',
                       K.CONDITION, source=cleavage_source)
    cleared = g.product('flowcell_after_cleavage', 'Sequenced flow cell after fluorophore cleavage',
                        K.MOLECULAR, state=sequenced.state)
    g.react('remove_sbs_fluorophores', 'Clear residual SBS fluorophores before tail imaging',
            S.CHEMICAL_CONVERSION, ((sequenced, R.TEMPLATE), (cleavage, R.CONDITION)),
            (cleared,), source=tail_measurement_source)
    blocker = g.input('tail_imaging_blocker', 'Wash and streptavidin-binding buffer for background image',
                      K.CONDITION, source=tail_measurement_source)
    background = g.product('flowcell_background', 'Blocked flow cell after background imaging',
                           K.MOLECULAR, state=cleared.state)
    background_record = g.product('tail_background_image', 'Zero-streptavidin fluorescence record', K.QC)
    g.react('record_tail_background', 'Wash, block, wash again and image the background',
            S.GENERIC, ((cleared, R.TEMPLATE), (blocker, R.CONDITION)), (background, background_record),
            changes_molecule=False, source=tail_measurement_source)
    g.mark_terminal(Terminal(background_record.id, Disposition.QC, 'Background record for tail signal subtraction.'))
    current = background
    imaging_steps = []
    for key, dose, record_label in (
        ('30_nm', '30 nM', 'Initial streptavidin fluorescence record'),
        ('first_100_nm', '100 nM', 'Raw tail signal used for tail-length analysis'),
        ('second_100_nm', '100 nM', 'Tail fluorescence record for the saturation check'),
    ):
        step_id = 'measure_tails_' + key
        final_image = key == 'second_100_nm'
        x = g.product('library' if final_image else 'flowcell_after_' + key,
                      'Same flow cell after tail imaging',
                      K.LIBRARY if final_image else K.MOLECULAR, state=current.state)
        record = g.product('tail_signal_' + key, record_label, K.QC)
        dye = g.input('tail_fluorescent_streptavidin_' + key,
                      dose + ' Alexa Fluor 532 streptavidin for this flow-in',
                      K.MOLECULAR, source=tail_measurement_source)
        g.react(step_id, 'Bind fluorescent streptavidin at ' + dose + ' and acquire the image',
                S.BINDING, ((current, R.TEMPLATE), (dye, R.STRUCTURAL)), (x, record),
                changes_molecule=False, source=tail_measurement_source)
        g.mark_terminal(Terminal(record.id, Disposition.QC,
                                 'Optical record separate from the retained flow cell.'))
        imaging_steps.extend((dye.id, step_id))
        current = x
    g.declare_reviewed_scope((optics.id, sbs_polymerase.id, sbs_nucleotides.id, 'sequence_insert',
                              cleavage.id, 'remove_sbs_fluorophores', blocker.id,
                              'record_tail_background', *imaging_steps),
                             tail_measurement_source)
    return finish(g, x, 'The Genome Analyzer II records 36 SBS cycles after tail extension. '
                  'Fluorescent streptavidin imaging measures tail length separately. The '
                  'Arabidopsis branch excludes its first low-quality cycle. Native cluster '
                  'and primer geometry remain open.')

PAGE_FILE = 'pal-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info, table
    from protocol_views import sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    start = graph.materials['rna_gel_kept']
    route = Workflow(MolecularState('Size-selected RNA carrying the splint-ligated capture adapter',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('left_ligation_product', 'Ligate the mixed DNA/RNA adapter to the RNA 5′ end',
         'After streptavidin capture and PNK phosphorylation, T4 Rnl1 joins the C3-blocked adapter '
         'RNA 3′ end to the RNA 5′ phosphate.'),
        ('rt_product', 'INFERRED — reverse-transcribe from the capture adapter through the tail',
         'The RT primer 3′ end pairs with the capture adapter; the cDNA copies the poly(A) tail as T.'),
        ('hydrolysis_product', 'Release the cDNA by base hydrolysis of the RNA',
         'The liberated first strand carries P5 and the Read 1 site at its 5′ end.'),
        ('linearized_cbot', 'INFERRED — cluster amplification keeps the complementary strand',
         'Bridge amplification and linearization leave the strand that carries the Read 1 site at its 3′ end.'),
        ('tail_extension_product', 'Copy the poly(A) tail and incorporate biotin',
         'The gDNA sequencing primer extends through the tail using dTTP and biotin-dUTP. '
         'The drawing leaves individual biotin positions open.'),
        ('flowcell_after_sbs', 'Continue from the same primer into the insert',
         'Base acquisition starts after the tail extension. Relative to the starting RNA, '
         'the insert is read from the 3′ end toward the 5′ end.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=output.label, note=caption)
    from protocol_views import assemble_page
    library_state = graph.materials['library'].state
    return assemble_page(graph, (
        head('PAL-seq — library preparation and tail profiling'),
        '<main class="wrap" data-protocol-complete="true"><h1>PAL-seq — library preparation and tail profiling</h1>',
        '<p>PAL-seq measures poly(A)-tail length and the 3′ end of each mRNA on the same flow-cell '
        'cluster: the sequencing primer first copies the tail with biotin-dUTP, the insert is then '
        'sequenced, and fluorescent streptavidin reports how much biotin the tail copy took up. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="https://doi.org/10.1038/nature13007">Subtelny et al. 2014, Nature</a> · '
        '<a href="01_chem.html">Research notes</a></p>',
        info('INFERRED — the RT and flow-cell views use the printed capture adapter, left adapter and RT '
             'primer with the standard Illumina genomic DNA sequencing primer named in the author '
             'protocol. Individual biotin positions and the insert bases are not assigned.'),
        '<h2>From adapter-ligated RNA to tail copying and the insert read</h2>',
        workflow_panel(route),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(library_state.rows(), caption='INFERRED — representative cluster strand with the '
              'tail-extended primer and the insert read.'),
        read_spec_table((read_spec('Read 1', f"{plan.read_lengths['Read 1']} reported",
                                   'RNA-derived insert for alignment after extension through '
                                   'the poly(A) tail.', 'include'),)),
        table(('Separate measurement', 'Reported output'), (
            ('Fluorescence on the same cluster', 'Measure biotin incorporated during tail copying. Subtract background, normalize by cluster sequencing fluorescence and calibrate with tail-length standards.'),
        )),
        sequencing_limitation(plan),
        '</section>',
        '<details><summary>Full library, flow-cell and imaging preparation</summary>',
        f'<p>The <a href="{AUTHOR_PROTOCOL}">February 2014 author protocol</a> identifies '
        'the primer, fluid exchanges and separate streptavidin measurement.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>Conditional first-strand adapter copy</summary>',
        panel(conditional_full_first_strand().rows(),
              caption='INFERRED — copy of the complete printed mixed 5′ adapter if first-strand synthesis reaches its end.'),
        '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=RetainedTailCopy('ACGU',7);c('Selected firstcopy retains fulltail length',a.extension(),'T'*7+'ACGT')
    try:a.tail_removal();rejected=False
    except ValueError:rejected=True
    c('PAL rejects inserting3Ptailremoval',rejected,True)
    g=protocol_graph();c('Onbeadphosphorylationactsaftercapture',g.steps['pnk'].inputs[0].material,'bound')
    c('NativeRNAhydrolysisonlyaftercopying',g.steps['hydrolysis'].inputs[0].material,'rt_product')
    c('Cluster Station receives the clustered flow cell',
      g.steps['transfer_flowcell'].inputs[0].material, 'cluster_product')
    c('Primer extension uses the transferred flow cell',
      g.steps['tail_extension'].inputs[0].material, 'cluster_station_flowcell')
    tail_priming = g.materials['tail_extension_product'].state.strands['priming strand'].segs
    insert_priming = g.materials['flowcell_after_sbs'].state.strands['priming strand'].segs
    c('Insert SBS continues the same tail-extended primer after the two fluid exchanges',
      (g.steps['transfer_to_sequencer'].inputs[0].material, insert_priming[:-1]),
      ('tail_extension_conditioned', tail_priming))
    c('FragmentationdoesnotdiscardRNAbyitself',g.steps['t1'].outputs,('t1_product',))
    c('Published route is publishable',g.publication_problems(),[])
    src=Source(sources_root()/'pal-seq__10.1038+nature13007'/'nature13007_PMC4086860.xml.txt','get_sources --slugs pal-seq__10.1038+nature13007')
    if have(c,src,label='PALassociatedAMMethods'):
        t=src.path.read_text();c('CaptureDNAtranscription',CAPTURE in t,True);c('ActualRTprimertranscription',RT in t,True)
        c('Internaltraceasteriskis32PlabelnotPSbond','32P-label (*)' in t,True)
    c.report()
if __name__=='__main__':selftest()
