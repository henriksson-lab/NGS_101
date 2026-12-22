"""SMiLE-seq (Isakova et al. 2017): Klenow-made Cy5 baits, on-chip capture and GA2seq PCR."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from dataclasses import dataclass
from chemdraw import Construct, Scene, Segment, feature, protocol_graph_panels, revcomp
from illumina import NEBNEXT_UNIVERSAL_PRIMER, TRUSEQ_READ1
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (AnnotationSlot, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SequencingPlan, SourceClaim, SourceCoverage,
                            SourceDiscrepancy, SourceItem)
from protocol_views import SequencingReadout, assemble_page
from page import head, info

PAGE_FILE = 'chem.html'
TITLE = 'SMiLE-seq — microfluidic transcription-factor binding'
SOURCE = ('Isakova et al. 2017 DOI 10.1038/nmeth.4143: published Online Methods (SMiLE-seq '
          'procedure, target DNA library preparation, SMiLE-seq, detailed protocol, read treatment); '
          'Supplementary Fig. 1, Fig. 5a and Supplementary Table 6 (MOESM206); companion Protocol '
          'Exchange v1 steps 1.2, 3.5–4.3.')
METHODS = 'Published Online Methods, target DNA library preparation and SMiLE-seq procedure step 2'
CAPTURE = 'Published Online Methods, SMiLE-seq and SMiLE sections; Supplementary Fig. 5a'
LIBRARY = 'Published Online Methods, library amplification and sequencing; detailed protocol step 3'
ADAPTOR_RV = 'GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG'
CY5_PRIMER = 'CAAGCAGAAGACGGCATACG'
# Illumina PCR Primer 1.1 is the P5 tail followed by the Adaptor FW (Read 1) arm.
P5_TAIL = NEBNEXT_UNIVERSAL_PRIMER[:-len(TRUSEQ_READ1)]
ENDPOINT = 'library'
PCR_PRIMER_NOTE = (
    'The Methods name GA2seq FW and RV without printing them. INFERRED: GA2seq FW is drawn as '
    'Illumina PCR Primer 1.1 (P5 tail plus the Adaptor FW arm), because the bait carries the '
    'Illumina genomic Adaptor FW without P5 and the libraries were sequenced as spike-ins among '
    'standard Illumina libraries. GA2seq RV is drawn as the 20-nt Adaptor RV contact, the bases '
    'of the printed Cy5 primer without its dye; any 3′ continuation of the actual order is open.')

READ1 = sp.SeqPrimer(
    'Read 1', 'Illumina genomic DNA Read 1 sequencing primer (inferred)', TRUSEQ_READ1,
    'Standard Illumina Read 1 primer on the Adaptor FW arm; the spike-in lanes carried '
    'standard Illumina libraries. Drawn as inferred standard vendor chemistry.')


def bait_segments():
    return [
        Segment('Adaptor FW', TRUSEQ_READ1),
        Segment('R30_B1 barcode FW', 'CATGCTC',
                feature=feature('smile.bait_fw', 'inline_barcode', 'fixed')),
        Segment('30-base randomized binding interval', 'N' * 30, placeholder=True),
        Segment('R30_B1 barcode RV', 'GAGCATG',
                feature=feature('smile.bait_rv', 'inline_barcode', 'fixed')),
        Segment('Adaptor RV', ADAPTOR_RV),
    ]


def library_oligo():
    return Construct(bait_segments(), name='Table 6 R30_B1 single-stranded library oligo')


def cy5_primer():
    return Construct([Segment('Cy5 labeling primer', CY5_PRIMER)], name='Cy5 labeling primer')


def second_strand():
    return PrimerExtension(
        library_oligo(), cy5_primer(), len(CY5_PRIMER),
        'Published Methods: the 5′-Cy5 primer primes complementary-strand synthesis by '
        'Klenow 3′–5′ exo– on the single-stranded library oligo.', primer_mod5='Cy5')


def published_bait():
    return Scene.duplex(bait_segments(), label='Cy5-labelled R30_B1 bait duplex', mod5='Cy5')


def single_oligo_scene():
    scene = Scene()
    scene.strand('library oligo', bait_segments(), label='R30_B1 library oligo')
    return scene


def final_library():
    return Construct([Segment('P5 tail (inferred PCR Primer 1.1)', P5_TAIL, inferred=True),
                      *bait_segments()], name='Inferred SMiLE-seq GA2seq library')


@dataclass(frozen=True)
class ReporterInventory:
    body: str
    reporter: str
    attachment: str = 'unreviewed'

    def __post_init__(self):
        if (self.body, self.reporter) not in {('dsDNA', 'Cy5'), ('TF1', 'eGFP'), ('TF2', 'mCherry'),
                                              ('anti-GFP antibody', 'biotin')}:
            raise ValueError('Selected source reporter/body pair required')

    @property
    def dna_bases(self):
        return None


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    bait_scene = published_bait()
    # Bait synthesis.
    oligo = g.input('library_oligo', 'Table 6 R30_B1 single-stranded library oligo', K.OLIGO,
                    primary=True, state=single_oligo_scene(), chemical_state=library_oligo(),
                    source=METHODS)
    primer_scene = Scene()
    primer_scene.strand('Cy5 primer', list(cy5_primer()), label='Cy5 labeling primer', mod5='Cy5')
    primer = g.input('cy5_primer', 'Cy5 labeling primer, 5′ Cy5', K.OLIGO, source=METHODS,
                     state=primer_scene, chemical_state=cy5_primer())
    klenow = g.input('klenow', 'Klenow fragment 3′–5′ exo–', K.CATALYST, source=METHODS)
    dntps = g.input('bait_dntps', 'Bait-synthesis dNTPs', K.MOLECULAR, source=METHODS)
    neb2 = g.input('bait_buffer', 'NEBuffer 2, denaturation and primer annealing', K.CONDITION,
                   source=METHODS)
    extension = second_strand()
    duplex = g.product('bait_duplex', 'Cy5-labelled double-stranded bait', K.MOLECULAR,
                       state=bait_scene, chemical_state=extension.product('Cy5-primed strand'))
    g.react('second_strand', 'Extend the Cy5 primer across the library oligo', S.EXTENSION,
            ((oligo, R.TEMPLATE), (primer, R.STRUCTURAL), (klenow, R.CATALYST),
             (dntps, R.NUCLEOTIDES), (neb2, R.CONDITION)), (duplex,), geometry=extension,
            source=METHODS)
    column = g.input('bait_minelute', 'MinElute column', K.SELECTION, source=METHODS)
    bait = g.product('bait_clean', 'Purified Cy5 bait duplex', K.MOLECULAR, state=bait_scene)
    removed = g.product('bait_removed', 'Column flow-through: unincorporated primer and nucleotides',
                        K.WASTE)
    g.react('bait_cleanup', 'Purify the double-stranded bait', S.CLEANUP,
            ((duplex, R.TEMPLATE), (column, R.SELECTION)), (bait, removed), source=METHODS)
    g.discard(removed, 'Column flow-through is discarded; removal is not assumed complete.')
    competitor = g.input('poly_didc', 'Poly-dIdC nonspecific competitor and water dilution',
                         K.MOLECULAR, source=METHODS)
    diluted = g.product('bait_diluted', 'Diluted bait with poly-dIdC competitor', K.MOLECULAR,
                        state=bait_scene)
    g.react('bait_dilute', 'Dilute the bait and add nonspecific competitor DNA', S.GENERIC,
            ((bait, R.TEMPLATE), (competitor, R.STRUCTURAL)), (diluted,), changes_molecule=False,
            source=METHODS)
    # Binding and on-chip capture.
    tf1 = g.input('tf1', 'In vitro expressed eGFP-tagged transcription factor', K.MOLECULAR,
                  chemical_state=ReporterInventory('TF1', 'eGFP'), source=CAPTURE)
    tf2 = g.input('tf2', 'Optional mCherry-tagged partner factor', K.MOLECULAR,
                  chemical_state=ReporterInventory('TF2', 'mCherry'), source=CAPTURE)
    binding = g.input('binding_incubation', 'Bait–factor incubation before loading', K.CONDITION,
                      source=CAPTURE)
    mixed = g.product('binding_mix', 'Bait with factor; bound and unbound DNA coexist',
                      K.MOLECULAR, state=bait_scene)
    g.react('bind', 'Let the tagged factor bind the bait', S.BINDING,
            ((diluted, R.TEMPLATE), (tf1, R.STRUCTURAL), (tf2, R.STRUCTURAL),
             (binding, R.CONDITION)), (mixed,), changes_molecule=False, source=CAPTURE)
    surface = g.input('surface', 'On-chip capture surface under the button valves: BSA–biotin, '
                      'neutravidin and biotinylated anti-GFP antibody', K.MOLECULAR,
                      chemical_state=ReporterInventory('anti-GFP antibody', 'biotin'), source=CAPTURE)
    loaded = g.product('loaded', 'Factor–bait complexes captured on the antibody surface',
                       K.MOLECULAR, state=bait_scene)
    g.react('load', 'Capture factor–DNA complexes through the eGFP tag', S.BINDING,
            ((mixed, R.TEMPLATE), (surface, R.STRUCTURAL)), (loaded,), changes_molecule=False,
            source=CAPTURE)
    trap = g.input('button_valves', 'Closed button valves over the capture area', K.CONDITION,
                   source=CAPTURE)
    trapped = g.product('trap_product', 'Membrane-trapped complexes and bait', K.MOLECULAR,
                        state=bait_scene)
    g.react('trap', 'Trap the captured complexes under the PDMS membrane', S.GENERIC,
            ((loaded, R.TEMPLATE), (trap, R.CONDITION)), (trapped,), changes_molecule=False,
            source=CAPTURE)
    wash = g.input('wash_selection', 'Flow wash outside the closed buttons', K.SELECTION,
                   source=CAPTURE)
    kept = g.product('wash_kept', 'Bait protected under the buttons', K.MOLECULAR,
                     state=bait_scene)
    unbound = g.product('wash_removed', 'Unbound DNA, factors and complexes outside the buttons',
                        K.WASTE)
    g.react('wash', 'Wash away unprotected material', S.SELECTION,
            ((trapped, R.TEMPLATE), (wash, R.SELECTION)), (kept, unbound), source=CAPTURE)
    g.discard(unbound, 'Washed out of the chip; trapping specificity is not assumed perfect.')
    release = g.input('proteinase_k', 'Proteinase K in TE', K.CATALYST, source=CAPTURE)
    eluate = g.product('released_dna', 'Bait DNA collected from Outlet 2', K.MOLECULAR,
                       state=bait_scene)
    g.react('release', 'Release the protected bait from the factor complexes', S.DEPROTEINIZATION,
            ((kept, R.TEMPLATE), (release, R.CATALYST)), (eluate,), source=CAPTURE)
    g.annotate(SourceDiscrepancy(
        'release', 'Elution timing in the published Methods',
        (SourceClaim('Online Methods, SMiLE-seq procedure, SMiLE steps 5–6',
                     'Elute about 40 min after loading; wait 30 min'),
         SourceClaim('Online Methods, SMiLE-seq procedure (detailed protocol) step 2',
                     'Elute about 30 min after loading; collect about 20 min later')),
        'The graph keeps the release step and its order; neither timing is used.',
        'Both sections describe the same Proteinase K elution into the Outlet 2 tube.',
        'The applied incubation and elution times of the sequenced runs remain open.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    # Library PCR.
    forward = g.input('ga2_forward', 'GA2seq FW (inferred Illumina PCR Primer 1.1)', K.OLIGO,
                      inferred=True, source=LIBRARY)
    reverse = g.input('ga2_reverse', 'GA2seq RV (inferred Adaptor RV contact)', K.OLIGO,
                      inferred=True, source=LIBRARY)
    polymerase = g.input('kapa_hifi', 'KAPA HiFi polymerase', K.CATALYST, source=LIBRARY)
    nucleotides = g.input('pcr_dntps', 'KAPA kit dNTPs', K.MOLECULAR, source=LIBRARY)
    buffer = g.input('pcr_buffer', 'KAPA HF buffer, water and 17-cycle program', K.CONDITION,
                     source=LIBRARY)
    library_state = Scene.duplex(list(final_library()), label='GA2seq PCR product')
    amplified = g.product('amplified_dna', 'INFERRED — P5-extended bait amplicon', K.MOLECULAR,
                          state=library_state, inferred=True)
    template = Construct(bait_segments(), name='Recovered bait duplex')
    g.react('amplify', 'Add the P5 end and amplify the recovered bait', S.PCR,
            ((eluate, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (nucleotides, R.NUCLEOTIDES), (buffer, R.CONDITION)),
            (amplified,), source=LIBRARY, geometry=PCRGeometry.exact(
                template,
                PCRPrimer('GA2seq FW (inferred PCR Primer 1.1)', NEBNEXT_UNIVERSAL_PRIMER,
                          len(TRUSEQ_READ1), inferred=True),
                PCRPrimer('GA2seq RV (inferred Adaptor RV contact)', CY5_PRIMER,
                          len(CY5_PRIMER), inferred=True),
                statement=PCR_PRIMER_NOTE))
    g.annotate(SourceDiscrepancy(
        'amplify', 'PCR extension time in the published Methods',
        (SourceClaim('Online Methods, library amplification and sequencing step 1', '72 °C for 60 s'),
         SourceClaim('Online Methods, detailed protocol step 3', '72 °C for 90 s')),
        'The condition is recorded with the reaction; the molecular product does not depend on it.',
        'Both sections otherwise give the same 17-cycle KAPA HiFi program.',
        'Which extension time the sequenced libraries used remains open.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    column2 = g.input('minelute_selection', 'MinElute column', K.SELECTION, source=LIBRARY)
    library = g.product(ENDPOINT, 'INFERRED — purified SMiLE-seq library for spike-in sequencing',
                        K.LIBRARY, state=library_state, inferred=True)
    leftovers = g.product('minelute_removed', 'Column flow-through: primers and nucleotides', K.WASTE)
    g.react('minelute', 'Purify the amplified library', S.CLEANUP,
            ((amplified, R.TEMPLATE), (column2, R.SELECTION)), (library, leftovers), source=LIBRARY)
    g.discard(leftovers, 'Column flow-through is discarded; removal is not assumed complete.')
    g.sequence(library, SequencingPlan(
        library=final_library(), primers=(READ1,), acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        limitation='The libraries were sequenced as 2–4% spike-ins on HiSeq 2000 or NextSeq 500 '
                   'lanes. Reads were demultiplexed by the reciprocal 7-base barcodes and trimmed '
                   'to the 30-base randomized interval. The MAX deposits (SRP073361) are single-end; '
                   'replicate 1 stores 101 bases. Instrument cycles, index reads and the exact '
                   'GA2seq primer orders are not reported.'))
    g.declare_reviewed_scope(tuple(sorted(set(g.steps) | set(g.materials))), SOURCE)
    g.add_source_item(SourceItem('unassembled', 'Unreviewed linked originals and full molecular geometry',
                                 'Exact surface chemistry, bait synthesis, GA2seq primer orders and '
                                 'acquisition.'))
    g.cover_source_item(SourceCoverage(
        'unassembled', 'modelled', ENDPOINT,
        'Reviewed 2026-12-21 against the version-of-record Nature Methods article (user-supplied '
        'publisher PDF), Online Methods. The bait is made by Klenow exo– extension of the 5′-Cy5 '
        'primer on the single-stranded Table 6 library oligo; the capture surface is BSA–biotin, '
        'neutravidin and biotinylated anti-GFP antibody; Proteinase K releases the bait; KAPA '
        'HiFi PCR with GA2seq FW/RV, MinElute and spike-in sequencing follow. GA2seq primer '
        'orders are not printed in the article, its supplements or the companion protocol; they '
        'are drawn as inferred standard Illumina genomic PCR chemistry (see the PCR statement). '
        'Cited device references (refs 17, 18, 43, 44) concern chip fabrication and valve '
        'operation and do not supply library chemistry.'))
    return g


def render_page():
    graph = protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(TITLE), '<div class="wrap" data-protocol-complete="true"><h1>SMiLE-seq</h1>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('<a href="https://doi.org/10.1038/nmeth.4143">Isakova et al. (2017)</a>. '
             'A Cy5-labelled double-stranded bait with a 30-base randomized interval is bound by '
             'a tagged transcription factor, captured on a microfluidic antibody surface, released '
             'and amplified for sequencing. The diagram follows the R30_B1 bait.'),
        info('INFERRED — the GA2seq primer orders and the Read 1 primer are not printed. '
             'They are drawn as standard Illumina genomic PCR and sequencing chemistry: the bait '
             'carries the Illumina genomic adaptor arms, and the libraries were sequenced as '
             'spike-ins with standard Illumina libraries.'),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        '<h2>From the library oligo to the sequenced library</h2>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '<details><summary>Published condition discrepancies</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            ENDPOINT, caption='Inferred final library with the Read 1 primer',
            note='Read 1 starts in barcode FW, then reads the 30-base binding interval and '
                 'barcode RV. Analysis demultiplexes by the barcode pair and keeps the 30 bases.'),
        AnnotationSlot.SEQUENCING,
        '</div>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    c = Check(); g = protocol_graph()
    c('Cy5 reporter is not converted into DNA bases', ReporterInventory('dsDNA', 'Cy5').dna_bases, None)
    try:
        ReporterInventory('DNA', 'eGFP'); bad = False
    except ValueError:
        bad = True
    c('Reject source-incompatible DNA/protein reporter pair', bad, True)
    c('Klenow extension copies the whole oligo from the Cy5 primer',
      second_strand().product().top(), revcomp(library_oligo().top()))
    c('Cy5 sits on the 5′ end of the primed strand', published_bait().strands['bottom'].mod5, 'Cy5')
    c('Release consumes the button-protected fraction', g.steps['release'].inputs[0].material, 'wash_kept')
    c('Final library keeps the P5 tail plus the bait', final_library().top(),
      P5_TAIL + library_oligo().top())
    c('Read 1 starts at barcode FW', sp.locate(final_library(), READ1).end, len(P5_TAIL + TRUSEQ_READ1))
    c('Graph is publishable', g.publishable, True)
    for name in ('nmeth.4143_41592_2017_BFnmeth4143_MOESM206_ESM.pdf.txt', 'user_smile_nmeth.4143.pdf.txt'):
        original = Source(sources_root() / Path(__file__).resolve().parents[1].name / name, name)
        if not have(c, original):
            continue
        text = original.path.read_text()
        if name.startswith('nmeth'):
            table = text.split('Supplementary Table 6.', 1)[1].split('References', 1)[0]
            c('Table 6 has the fixed bait components and Cy5 primer',
              all(p.top in table for p in bait_segments() if not p.placeholder)
              and CY5_PRIMER in ''.join(table.split()), True)
        else:
            c('Published Methods print the 5′-Cy5 primer', '/5Cy5/CAA GCA GAA GAC GGC ATA CG' in text, True)
            c('Published Methods name the GA2seq pair without sequences',
              'primer GA2seq FW (10 µM), 0.5 µl of primer GA2seq RV' in ' '.join(text.split()), True)
    c.report()
