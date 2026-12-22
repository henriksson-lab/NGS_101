"""Study RRredBS and matchedBS arms; source5fC→5hmC→CMS remains physical."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import Construct, Scene, Segment, feature, revcomp
import illumina as il
from protocol_graph import ProtocolGraph,InputRole as R,MaterialKind as K,StepKind as S,SequencingPlan,Disposition,Terminal
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from protocol_model import Drawing,role
from restriction import Digest,MSPI
import seqprimers as sp
PAGE_FILE='redbs-seq.html';TITLE='redBS-seq — genomic5fC reduction with matchedBS comparator';NOTES='01_redbs-seq.html'
PUBLISHED_PDF = 'https://link.springer.com/content/pdf/10.1038/nchem.1893.pdf'
SUPPLEMENT = ('https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnchem.1893/'
              'MediaObjects/41557_2014_BFnchem1893_MOESM165_ESM.pdf')
SOURCE = (f'<a href="{PUBLISHED_PDF}">Booth et al. (2014)</a>, Methods and published Supplementary '
          'Methods, pp. 5–6. MspI cleavage from the '
          '<a href="https://www.neb.com/en/products/r0106-mspi">enzyme specification</a>.')
TRUSEQ_GUIDE = (
    "Illumina TruSeq DNA Sample Preparation Guide 15026486 Rev. C (July 2012), "
    "LS pp. 63–70 and HS pp. 99–106; historical kit-family reference."
)
TRUSEQ_OLIGOS = ("Illumina Adapter Sequences #1000000002694, TruSeq Single Indexes, "
                 "universal adapter and Index Adapters 1–12")
CAVEAT = ("INFERRED adapter and primer sequences: the Supplementary Methods name the Illumina "
          "TruSeq kit and an 'Illumina Primer Mix' without sequences. The page draws the TruSeq "
          "single-index adapter and the standard P5/P7 TruSeq PCR Primer Cocktail primers. "
          "The study does not report the LT/HT kit edition, its sample indexes, or how the "
          "adapter cytosines were protected from bisulfite conversion. "
          "Each path represents one independently processed specimen from its arm.")
# TruSeq PCR Primer Cocktail (PPC) components, inferred standard Illumina parts
# (2026-12-20 vendor-chemistry rule); Booth names only "Illumina Primer Mix".
PPC_P5 = Construct((Segment("P5 amplification primer", il.P5[:20], "p5", inferred=True),),
                   name="Inferred TruSeq PPC P5 primer")
PPC_P7 = Construct((Segment("P7 amplification primer", il.P7[:21], "p7", inferred=True),),
                   name="Inferred TruSeq PPC P7 primer")
PCR_PLACEMENT = (
    "Booth Supplementary Methods p. 5 adds 5 µL 'Illumina Primer Mix' without sequences; the "
    "inferred TruSeq PPC primers pair with the adapter P5 arm and P7 complement. The bisulfite "
    "eluate is drawn as a base-class view of one tracked molecule, so the footprints are not placed.")
INITIAL=('C','5mC','5hmC','5fC')
BASE_CLASSES = {
    'input': INITIAL, 'reduced': ('C', '5mC', '5hmC', '5hmC'),
    'red_bisulfite': ('U', '5mC', 'CMS', 'CMS'), 'bs_bisulfite': ('U', '5mC', 'CMS', 'U'),
    'red_pcr': ('T', 'C', 'C', 'C'), 'bs_pcr': ('T', 'C', 'C', 'T'),
}
REFERENCE_ADAPTER_DT = Segment('TruSeq adapter dT', 'T', inferred=True)
REFERENCE_INSERT_DA = Segment('Insert terminal dA', 'A', inferred=True)
P5_ARM = Segment("P5 extension", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5", inferred=True)
LEFT_HANDLE = Segment("Read 1 handle before terminal dT", il.TRUSEQ_READ1[:-1], "r1", inferred=True)
RIGHT_HANDLE = Segment("Read 2 arm after junction dA", revcomp(il.TRUSEQ_READ2)[1:], "r2", inferred=True)
I7 = Segment("i7", "N" * 6, "cbc", inferred=True, feature=feature(
    "redbs.truseq.i7", "sample_index", "whitelist", whitelist=TRUSEQ_OLIGOS))
P7_ARM = Segment("P7 complement", revcomp(il.P7), "p7", inferred=True)
LEFT = (P5_ARM, LEFT_HANDLE, REFERENCE_ADAPTER_DT)
RIGHT = (REFERENCE_INSERT_DA, RIGHT_HANDLE, I7, P7_ARM)


def truseq_y_adapter():
    tail = il.TRUSEQ_READ1[-13:-1]
    core = Segment("Paired core", tail, inferred=True)
    universal = Segment("Universal fork arm", il.TRUSEQ_P5_FULL[:-13], "r1", inferred=True)
    indexed_core = Segment("Indexed paired core", RIGHT_HANDLE.top[:len(tail)], inferred=True)
    indexed_fork = Segment("Indexed fork arm", RIGHT_HANDLE.top[len(tail):], "r2", inferred=True)
    scene = Scene()
    scene.strand("universal", [universal, core, REFERENCE_ADAPTER_DT], mod3="OH",
                 label="Inferred TruSeq universal adapter strand")
    scene.anneal(
        "indexed", [indexed_core, indexed_fork, I7, P7_ARM],
        to="universal", pair=("Indexed paired core", core.name),
        label="Inferred TruSeq indexed adapter strand",
        unpaired=(indexed_fork.name, I7.name, P7_ARM.name),
    )
    scene.ligation_end("universal", REFERENCE_ADAPTER_DT.name, kind="cohesive",
                       polarity="3-prime", owner="adapter")
    return scene


def library_construct(arm):
    return Construct((*LEFT, role("Bisulfite-derived DNA insert"), *RIGHT),
                     name=f"{arm} inferred TruSeq library")


@dataclass(frozen=True)
class RedState:
 stage:str
 carryover:str=''
 def __post_init__(self):
  if self.stage not in BASE_CLASSES:
   raise ValueError(f'Unknown redBS chemical stage: {self.stage}')
 def rows(self):
  base = BASE_CLASSES[self.stage][INITIAL.index("5fC")]
  scene = Scene()
  scene.strand("tracked molecule", (
      *LEFT, role("left genomic flank"),
      Segment("Physical base " + base, base if base in {"U", "T"} else "C",
              inferred=self.stage.endswith("_pcr")),
      role("right genomic flank"), *RIGHT,
  ), label="Inferred TruSeq end geometry · initially 5fC")
  scene.junction("tracked molecule", REFERENCE_ADAPTER_DT.name, "left genomic flank",
                 "Compatible adapter–insert junction")
  read_call = f" · reported {'T' if base == 'U' else 'C'}" if "bisulfite" in self.stage else ""
  scene.note("tracked molecule", f"Physical base class {base}{read_call}.")
  if self.carryover:
   scene.note("tracked molecule", "Separate preparation components: " + self.carryover + ".")
  return scene.rows()
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"])
SEQUENCING_LIMIT = ("The TruSeq single-index example supplies inferred primer contacts. "
                    "The study does not report which TruSeq adapter index each library carried "
                    "or whether an index read was acquired.")
def digest_views():
    """Represent a local cut through one MspI site without assigning a genomic coordinate."""
    restriction = Digest(MSPI, 'N', 'N')
    intact = Scene.duplex([Segment('Left flank', 'N', placeholder=True),
                           Segment('MspI recognition site', restriction.enzyme.site),
                           Segment('Right flank', 'N', placeholder=True)],
                          on='MspI recognition site')
    left = Scene()
    left.strand('left top', [Segment('Left flank', 'N', placeholder=True),
                             Segment('Left paired end', restriction.left_top[-1])])
    left.anneal('left bottom',
                [Segment('5′ overhang', MSPI.overhang), Segment('Paired base', restriction.left_bottom_drawn[1]),
                 Segment('Left flank complement', 'N', placeholder=True)],
                to='left top', pair=('Paired base', 'Left paired end'), mod5='P')
    right = Scene()
    right.strand('right top',
                 [Segment('5′ overhang', MSPI.overhang),
                  Segment('Right paired end', restriction.right_top[-2]),
                  Segment('Right flank', 'N', placeholder=True)], mod5='P')
    right.anneal('right bottom',
                 [Segment('Right flank complement', 'N', placeholder=True),
                  Segment('Paired base', restriction.right_bottom_drawn[0])],
                 to='right top', pair=('Paired base', 'Right paired end'))
    return intact, Drawing(tuple(left.rows()) + tuple(right.rows()))


def spike_in_view():
    """Draw a printed interval of one member of the six-control stock."""
    control = Scene()
    control.strand('DNA-1', [
        role('rest of DNA-1'),
        Segment('DNA-1 Table 3 interval', 'GATGTGATGGGT'),
        role('rest of DNA-1'),
    ], label='DNA-1 control strand window')
    return control


def reference_end_view(*, tailed=False):
    """Show one two-MspI-end fragment after the guide's fill and tail steps."""
    scene = Scene()
    cut = Digest(MSPI, 'N', 'N')
    left = Segment('Retained MspI end', cut.right_top[:-1], inferred=True)
    right = Segment('Filled MspI end', revcomp(left.top), inferred=True)
    body = Segment('Unassigned duplex body', 'XXX...XXX', placeholder=True)
    opposite = Segment('Opposite duplex strand', 'xxx...xxx', placeholder=True)
    tail = [REFERENCE_INSERT_DA] if tailed else []
    scene.strand('top', [left, body, right, *tail], mod3='OH')
    scene.anneal('bottom', [left, opposite, right, *tail], to='top',
                 pair=(opposite.name, body.name), mod3='OH')
    if tailed:
        for strand in ('top', 'bottom'):
            scene.ligation_end(strand, REFERENCE_INSERT_DA.name, kind='cohesive',
                               polarity='3-prime', owner='substrate')
    return scene


def protocol_graph():
    g = ProtocolGraph(TITLE, authority='Booth 2014 published Methods and Supplementary Methods, genomic RRBS arms')
    intact, cut_view = digest_views()
    enzyme = g.input('mspi', 'MspI reagent stock, sampled independently for each library', K.CATALYST)
    independent_preparation = (
        'dna', 'cut', 'digest', 'edta', 'stopped', 'stop_digest',
        'digest_cleanup', 'digest_cleanup_condition', 'digest_cleanup_dna', 'digest_cleanup_waste',
        'controls', 'spike_in', 'spiked_digest', 'adapter', 'library_prep',
        'end_repair_mix', 'end_repaired', 'repair_ends', 'repair_beads', 'purify_repaired',
        'tailing_mix', 'tailed_dna', 'tail_ends', 'ligation_mix',
        'prepared', 'truseq_cleanup',
        'truseq_cleanup_condition', 'truseq_cleanup_dna', 'truseq_cleanup_waste',
        'bisulfite_mix', 'protect_buffer', 'thermal', 'converted', 'bisulfite', 'workup',
        'workup_condition', 'workup_dna', 'workup_waste', 'pcr_template', 'workup_stock',
        'pcr_allocate', 'kapa_mix', 'primer_mix', 'kapa_inventory', 'primer_inventory',
        'polymerase', 'dntps',
        'mix_buffer', 'forward', 'reverse', 'water', 'amplified', 'pcr',
        'final', 'final_condition', 'final_dna', 'final_waste', 'qc_allocate',
        'qubit', 'tapestation', 'sequencing_library',
    )

    for prefix, arm in (('red', 'redBS'), ('bs', 'Untreated BS')):
        def stock(key, label, kind=K.CONDITION, **kwargs):
            return g.input(f'{prefix}_{key}', label, kind, **kwargs)

        def product(key, label, kind=K.MOLECULAR, **kwargs):
            return g.product(f'{prefix}_{key}', label, kind, **kwargs)

        def react(key, label, kind, inputs, outputs, **kwargs):
            return g.react(f'{prefix}_{key}', label, kind, inputs, outputs, **kwargs)

        def clean(key, template, label, *, state=None, kind=K.MOLECULAR, selection_name=None):
            selection = stock(key + '_condition', selection_name or label, K.SELECTION)
            recovered = product(key + '_dna', f'{arm} recovered DNA', kind,
                                state=template.state if state is None else state,
                                chemical_state=template.chemical_state, inferred=template.inferred)
            waste = product(key + '_waste', 'Material removed during cleanup', K.WASTE)
            react(key, label, S.CLEANUP, ((template, R.TEMPLATE), (selection, R.SELECTION)),
                  (recovered, waste))
            g.discard(waste, 'Removed by the source cleanup operation.')
            return recovered

        dna = stock('dna', f'{arm} independent mouse ES-cell DNA preparation',
                    K.MOLECULAR, primary=True, state=intact)
        cut = product('cut', 'Restriction fragments with 5′ CG overhangs', state=cut_view)
        react('digest', f'{arm} MspI digest', S.DIGESTION,
              ((dna, R.TEMPLATE), (enzyme, R.CATALYST)), (cut,))
        edta = stock('edta', 'EDTA quench solution')
        stopped = product('stopped', 'Quenched digest mixture', state=cut_view)
        react('stop_digest', 'Quench the digest with EDTA', S.QUENCHING,
              ((cut, R.TEMPLATE), (edta, R.CONDITION)), (stopped,))
        current = clean('digest_cleanup', stopped, 'GeneJET purification and EB elution')
        control_view = spike_in_view()
        control = stock('controls', 'Synthetic control DNA spike-ins', K.MOLECULAR,
                        state=control_view)
        mixed = product('spiked_digest', 'Recovered genomic digest with separate control DNA',
                        state=Drawing(tuple(cut_view.rows()) + tuple(control_view.rows())))
        react('spike_in', 'Add the six-control DNA stock to the recovered digest',
              S.GENERIC, ((current, R.TEMPLATE), (control, R.SPIKE_IN)), (mixed,),
              changes_molecule=False)
        erp = stock('end_repair_mix', 'Reference TruSeq End Repair Mix', K.CATALYST,
                    inferred=True, source=TRUSEQ_GUIDE)
        blunt = product('end_repaired', 'Reference blunt-ended library substrates',
                        state=reference_end_view(), inferred=True, source=TRUSEQ_GUIDE)
        react('repair_ends', 'INFERRED — fill 5′ overhangs and blunt the ends', S.END_REPAIR,
              ((mixed, R.TEMPLATE), (erp, R.CATALYST)), (blunt,), source=TRUSEQ_GUIDE)
        repair_beads = stock('repair_beads', 'Reference AMPure XP end-repair cleanup',
                             K.SELECTION, inferred=True, source=TRUSEQ_GUIDE)
        pure_blunt = product('pure_blunt', 'Reference recovered blunt DNA',
                             state=blunt.state, inferred=True, source=TRUSEQ_GUIDE)
        repair_waste = product('repair_waste', 'Excluded end-repair fractions', K.WASTE)
        react('purify_repaired', 'INFERRED — recover blunt DNA after end repair', S.CLEANUP,
              ((blunt, R.TEMPLATE), (repair_beads, R.SELECTION)), (pure_blunt, repair_waste),
              changes_molecule=False, source=TRUSEQ_GUIDE)
        g.discard(repair_waste, 'Excluded by the reference end-repair cleanup.')
        atl = stock('tailing_mix', 'Reference TruSeq A-Tailing Mix', K.CATALYST,
                    inferred=True, source=TRUSEQ_GUIDE)
        tailed = product('tailed_dna', 'Reference duplex with one dA per 3′ end',
                         state=reference_end_view(tailed=True),
                         inferred=True, source=TRUSEQ_GUIDE)
        react('tail_ends', 'INFERRED — add a single dA to each 3′ end', S.TAILING,
              ((pure_blunt, R.TEMPLATE), (atl, R.CATALYST)), (tailed,), source=TRUSEQ_GUIDE)
        adapter = stock('adapter', 'Study TruSeq adapter stock diluted 1:10; reference end shown',
                        K.ADAPTER, state=truseq_y_adapter(), inferred=True, source=TRUSEQ_OLIGOS)
        ligase = stock('ligation_mix', 'Reference TruSeq adapter ligation mix', K.CATALYST,
                       inferred=True, source=TRUSEQ_GUIDE)
        prepared = product('prepared', f'{arm} independently prepared adapter-bearing DNA',
                           state=RedState('input'), inferred=True, source=TRUSEQ_OLIGOS)
        react('library_prep', 'INFERRED contact — ligate adapters to dA-tailed DNA', S.LIGATION,
              ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (prepared,),
              geometry=AdapterLigationGeometry.known(
                  'cohesive', tailed.state, adapter.state,
                  statement='Rev. C specifies paired 3′ dA/dT overhangs. The named TruSeq kit and reported post-bisulfite amplification support a compatible molecular model. Stock-specific oligo chemistry remains open.'),
              source=TRUSEQ_GUIDE)
        current = clean('truseq_cleanup', prepared, 'Final TruSeq AMPure purification and water elution')

        chemical = 'bs_bisulfite'
        if prefix == 'red':
            bh4 = stock('borohydride', 'Fresh sodium borohydride', K.MOLECULAR)
            reduction = stock('reduction_condition', 'Aqueous reduction at room temperature in the dark')
            reduced = product('reduced', '5fC reduced to 5hmC',
                              state=RedState('reduced', 'Reduction mixture'))
            react('reduce', 'Reduce 5fC to 5hmC with NaBH4', S.CHEMICAL_CONVERSION,
                  ((current, R.TEMPLATE), (bh4, R.STRUCTURAL), (reduction, R.CONDITION)), (reduced,))
            acetate = stock('acetate', 'Sodium acetate in the quench solution', K.MOLECULAR)
            quench = stock('quench_condition', 'Acetate quench at pH 5 with gas evolution')
            current = product('quenched', 'Reduced DNA in the quenched aqueous mixture',
                              state=RedState('reduced', 'Remaining aqueous components'))
            react('quench_reduction', 'Quench the reduction', S.QUENCHING,
                  ((reduced, R.TEMPLATE), (acetate, R.STRUCTURAL), (quench, R.CONDITION)), (current,))
            chemical = 'red_bisulfite'

        bisulfite = stock('bisulfite_mix', 'EpiTect bisulfite mix', K.MOLECULAR)
        protect = stock('protect_buffer', 'EpiTect DNA Protect Buffer')
        thermal = stock('thermal', 'Two FFPE thermal cycles')
        converted = product('converted', f'{arm} bisulfite-conversion products',
                            state=RedState(chemical, 'Bisulfite mix before FFPE workup'))
        react('bisulfite', f'{arm} bisulfite conversion', S.CHEMICAL_CONVERSION,
              ((current, R.TEMPLATE), (bisulfite, R.STRUCTURAL),
               (protect, R.CONDITION), (thermal, R.CONDITION)), (converted,))
        purified = clean('workup', converted, 'EpiTect FFPE workup', state=RedState(chemical))
        template = product('pcr_template', '10 µL bisulfite-treated DNA allocated to PCR',
                           state=purified.state)
        remainder = product('workup_stock', 'Unassigned remainder of recovered DNA, if any',
                            state=purified.state)
        react('pcr_allocate', 'Allocate purified DNA to library PCR', S.SPLIT,
              ((purified, R.TEMPLATE),), (template, remainder))
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The original does not assign remaining volume or fate.'))

        master_mix = stock('kapa_mix', '25 µL prepared 2× KAPA HiFi Uracil+ master mix', K.MOLECULAR)
        primer_mix = stock('primer_mix', '5 µL Illumina primer mix, 10 µM each', K.MOLECULAR)
        polymerase = product('polymerase', 'KAPA HiFi Uracil+ polymerase in master mix', K.CATALYST)
        dntps = product('dntps', 'Nucleotide contribution from master mix')
        buffer = product('mix_buffer', 'Master-mix buffer components', K.CONDITION)
        forward = product('forward', 'Inferred TruSeq PPC P5 primer in the mix', K.OLIGO,
                          state=PPC_P5, inferred=True, source=TRUSEQ_GUIDE)
        reverse = product('reverse', 'Inferred TruSeq PPC P7 primer in the mix', K.OLIGO,
                          state=PPC_P7, inferred=True, source=TRUSEQ_GUIDE)
        react('kapa_inventory', 'Identify the KAPA master-mix contributions', S.GENERIC,
              ((master_mix, R.TEMPLATE),), (polymerase, dntps, buffer),
              changes_molecule=False)
        react('primer_inventory', 'Identify the Illumina primer-mix contributions', S.GENERIC,
              ((primer_mix, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
        water = stock('water', '10 µL PCR water')
        finished = library_construct(arm)
        amplicons = product('amplified', f'{arm} library PCR preparation',
                            state=RedState(prefix + '_pcr',
                                           'Original converted strands and unused reaction components'),
                            chemical_state=finished, inferred=True)
        react('pcr', f'Amplify adapter-bearing {arm} copies', S.PCR,
              ((template, R.TEMPLATE), (polymerase, R.CATALYST), (dntps, R.STRUCTURAL),
               (buffer, R.CONDITION), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
               (water, R.CONDITION)), (amplicons,),
              geometry=PCRGeometry.unavailable(template.state,
                  reason=PCR_PLACEMENT))
        library = clean('final', amplicons, 'Recover the amplified library',
                        state=finished, kind=K.LIBRARY, selection_name='AMPure XP bead purification')
        qubit = product('qubit', 'Qubit concentration-measurement aliquot', K.QC, state=library.state)
        tape = product('tapestation', 'TapeStation size-measurement aliquot', K.QC, state=library.state)
        sequencing = product('sequencing_library', f'{arm} library for single-end sequencing',
                             K.LIBRARY, state=library.state, chemical_state=library.chemical_state,
                             inferred=True)
        react('qc_allocate', 'Allocate final library to QC and sequencing', S.SPLIT,
              ((library, R.TEMPLATE),), (qubit, tape, sequencing))
        qc_source = 'Published Supplementary Methods, final library QC, extracted lines 2275–2308'
        for aliquot, key, instrument, outcome in (
            (qubit, 'qubit', 'Qubit 2.0 with dsDNA HS assay', 'DNA concentration'),
            (tape, 'tapestation', 'Agilent TapeStation with D1K ScreenTape', 'Library size'),
        ):
            analyzer = stock(key + '_analyzer', instrument, source=qc_source)
            measured = product(key + '_measured', outcome + ' measured on an analytical aliquot', K.QC)
            react('measure_' + key, 'Measure ' + outcome.lower(), S.GENERIC,
                  ((aliquot, R.TEMPLATE), (analyzer, R.CONDITION)), (measured,),
                  changes_molecule=False, source=qc_source)
            g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical material.'))
            g.declare_reviewed_scope((analyzer.id, f'{prefix}_measure_{key}'), qc_source)
        g.sequence(sequencing, SequencingPlan(
            library=sequencing.chemical_state, primers=SEQ_PRIMERS,
            limitation=SEQUENCING_LIMIT, read_lengths={'Read 1': 100}, acquired_roles=('Read 1',),
            unassigned_roles=('Index 1 (i7)',), read_uses={'Read 1': 'include'}))
        g.declare_reviewed_scope(tuple(f'{prefix}_{key}' for key in independent_preparation), g.authority)

    g.declare_reviewed_scope(('mspi', 'red_borohydride', 'red_reduction_condition', 'red_reduced', 'red_reduce',
                              'red_acetate', 'red_quench_condition', 'red_quenched', 'red_quench_reduction'),
                             g.authority)
    return g.require_publishable()

def render_page():
    from chemdraw import panel, protocol_graph_panels
    from page import head, info, table
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    reads = (SourceRead("Read 1", 100, "Bisulfite-derived genomic sequence from the TruSeq "
                       "Read 1 end.", "include"),)
    readouts = [
        SequencingReadout(terminal, caption=f"Inferred TruSeq single-index library · {arm}",
                          reads=reads).render_library(graph)
        for terminal, arm in (("red_sequencing_library", "reduced redBS"),
                              ("bs_sequencing_library", "untreated BS"))
    ]
    return assemble_page(graph, (
        head(TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        '<h1>redBS-seq &mdash; genomic 5fC with a matched bisulfite comparator</h1>',
        info(SOURCE), f'<p class="research-notes"><a href="{NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>What changes in the reduced and untreated libraries</h2>',
        '<p>Both arms start from independent MspI digests and receive TruSeq adapters. '
        'Reduction converts 5fC to 5hmC only in redBS. Bisulfite converts 5hmC to CMS, '
        'which is read as C. In untreated BS, 5fC instead converts to U and is read as T. '
        'The adapter and PCR primers are inferred standard TruSeq parts; the study does not '
        'print them or state how the adapter cytosines were protected from conversion.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("red_sequencing_library", "red_dna"),
                        ("bs_sequencing_library", "bs_truseq_cleanup_dna")),
        ),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both preparations used 100-base single-end reads on HiSeq 2000. '
        'The difference in C fractions at matched positions estimates 5fC. The spike-ins '
        'measure background and conversion limits.</p>',
        table(("Starting base", "Reduced redBS call", "Untreated BS call"),
              zip(INITIAL, BASE_CLASSES["red_pcr"], BASE_CLASSES["bs_pcr"])),
        *readouts,
        '<p>The analysis used Trim Galore to trim adapters, filter low-quality reads and remove '
        'two bases introduced during MspI-based library preparation before mapping with Bismark. '
        f'<a href="{SUPPLEMENT}">Supplementary Methods, pp. 5–6</a></p>',
        '</section>',
        '<details><summary>TruSeq reference and study limits</summary>',
        info(CAVEAT),
        panel(truseq_y_adapter().rows(), caption="Compatible TruSeq adapter fork before ligation."),
        '</details></div>',
    ))


def selftest():
    from checks import Check
    graph = protocol_graph()
    check = Check()
    for prefix in ('red', 'bs'):
        upstream = f'{prefix}_sequencing_library'
        while (step := graph.producer_of(upstream)) is not None:
            upstream, = (port.material for port in step.inputs if port.role is R.TEMPLATE)
        check(f'{prefix} endpoint traces to its own DNA', upstream, f'{prefix}_dna')
        plan = graph.sequencing[f'{prefix}_sequencing_library']
        check(prefix + ' retains both guide-supported library ends',
              (plan.library.top().startswith(il.P5), plan.library.top().endswith(revcomp(il.P7))),
              (True, True))
        check(prefix + ' sends the same inferred library structure from PCR to sequencing',
              plan.library is graph.materials[f'{prefix}_amplified'].chemical_state, True)
        check(prefix + ' Read 1 enters beside the adapter dT',
              sp.locate(plan.library, SEQ_PRIMERS[0]).end, len(il.TRUSEQ_P5_FULL))
    render_page()
    check.report()
