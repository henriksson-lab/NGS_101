"""PhIP-Seq assay branch from the published Online Methods.

The published Detailed PhIP-Seq protocol agrees with the author supplement. The module
does not reconstruct the upstream T7 library cloning (held pending a user decision).
"""
from dataclasses import dataclass
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from page import head
from pcr import PCRGeometry
from protocol_graph import (ProtocolGraph, InputRole as R, MaterialKind as K,
                            StepKind as S, SequencingPlan, SourceCoverage, SourceItem)
from protocol_model import role

PAGE_FILE = 'phip-seq.html'
SOURCE = ('Larman et al., Nat. Biotechnol. 29:535–541 (2011), DOI 10.1038/nbt.1856, published Online Methods '
          '(Detailed PhIP-Seq protocol); agrees with NIHMS284271 author supplement pp. 14–15')
READ_PRIMER = 'AGGTGTGATGCTCGGGGATCCAGGAATTCC'
BARCODES = ('ACT', 'GCC', 'CCT', 'TCT', 'GAT', 'GGT', 'GTT', 'GCG')
FIXED_AFTER_BARCODE = 'GCGC'
P5_PREFIX = il.P5[:20]
# This source oligo is not the complete canonical modern P7 primer.
REVERSE_PRIMER = il.P7[:20] + 'ACACTGAACCCCTCAAGACCCGTTTA'
INDEX = feature('phip_inline_sample', 'sample_index', 'whitelist',
                whitelist='NIHMS284271 author supplementp14 HsORF-FL-mmBC1–8-F',
                note='Eight printed three-base members; actual sample assignment unassigned')
GENOME = Construct((role('T7FNS2 phage DNA carrying a peptide-coding insert'),), name='clone-dependent phage genome')


def genome_scene():
    sc = Scene()
    sc.strand('top', list(GENOME), label='duplex phage DNA; exact strands unassembled')
    return sc


def forward_primer(barcode):
    if barcode not in BARCODES:
        raise ValueError('Select one of the eight printed author-supplement barcodes')
    return P5_PREFIX + READ_PRIMER + barcode + FIXED_AFTER_BARCODE


@dataclass(frozen=True)
class DisplayParticle:
    """A source-declared genotype/display association, not a binding predictor."""
    phase: str

    def __post_init__(self):
        if self.phase not in {'input pool', 'antibody incubation', 'bead-selected pool'}:
            raise ValueError('Unknown source-assay phase')

    def scene(self):
        sc = genome_scene()
        sc.note('top', 'Cognate peptide displayed as a T7 10B capsid fusion; protein is not covalently joined to this DNA strand')
        sc.note('top', self.phase + '; clone identities, binding affinities and background carryover are unassigned')
        return sc


def library():
    """Inferred primer-derived order, with no assigned study barcode member."""
    return Construct((
        Segment('printed P5 prefix', P5_PREFIX, 'p5', inferred=True),
        Segment('custom sequencing-primer site', READ_PRIMER, 'r1', inferred=True),
        Segment('three variable sample bases', 'N' * 3, 'cbc', placeholder=True, feature=INDEX, inferred=True),
        Segment('four fixed bases in seven-cycle parsing window', FIXED_AFTER_BARCODE, inferred=True),
        role('peptide-library insert and unassembled phage flanks', inferred=True),
        Segment('reverse-primer reverse complement', revcomp(REVERSE_PRIMER), 'p7', inferred=True),
    ), name='INFERRED — author-supplement PhIP PCR endpoint')


PRIMERS = (sp.custom('Read 1', 'mmBC-FL_seq_prim', READ_PRIMER, SOURCE),)


def replicate_ip(g, n, particles, antibodies, forward, reverse, polymerase, cycling):
    """One of the two independent IP reactions per sample (published Online Methods note)."""
    sfx = '' if n == 1 else '_rep2'
    incubation = g.input('incubation' + sfx, 'BSA-blocked tube; M9LB to 1 ml; 24 h at 4 °C', K.CONDITION)
    incubated = g.product('incubated' + sfx, f'IP reaction {n}: phage/antibody mixture; binding is not assumed universal',
                          K.MOLECULAR, state=DisplayParticle('antibody incubation').scene())
    g.react('incubate' + sfx, f'Set up independent IP reaction {n} with the antibody sample', S.BINDING,
            ((particles, R.TEMPLATE), (antibodies, R.ANALYTE), (incubation, R.CONDITION)), (incubated,))
    beads = g.input('beads' + sfx, '1:1 Protein A/Protein G magnetic beads; 4 h at 4 °C; six IP-buffer washes',
                    K.SELECTION)
    retained = g.product('retained' + sfx, f'IP reaction {n}: bead-selected phage, including possible nonspecific background',
                         K.MOLECULAR, state=DisplayParticle('bead-selected pool').scene())
    washes = g.product('washes' + sfx, 'Unretained particles and soluble material in the IP washes', K.WASTE)
    g.react('capture' + sfx, f'Capture antibody-associated phage from IP reaction {n}', S.AFFINITY_CAPTURE,
            ((incubated, R.TEMPLATE), (beads, R.SELECTION)), (retained, washes))
    g.discard(washes, 'Physically removed supernatants/washes; no perfect specificity or yield asserted')
    heat = g.input('heat' + sfx, 'Beads in 30 µl water; 90 °C 10 min; entire 30 µl used as PCR template', K.CONDITION)
    released = g.product('released' + sfx, f'IP reaction {n}: released phage DNA in the aqueous template',
                         K.MOLECULAR, state=genome_scene())
    g.react('release' + sfx, 'Heat-disrupt phage and release DNA', S.DEPROTEINIZATION,
            ((retained, R.TEMPLATE), (heat, R.CONDITION)), (released,))
    amplified = g.product('amplified' + sfx, 'INFERRED — inline-barcoded primer-derived PCR product', K.MOLECULAR,
                          state=library(), inferred=True)
    g.react('pcr' + sfx, 'INFERRED — PCR with inline sample barcode', S.PCR,
            ((released, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (cycling, R.CONDITION)), (amplified,),
            geometry=PCRGeometry.unavailable(GENOME, reason='Exact phage template flanks and mismatch-introducing primer geometry are not reconstructed; the primer-derived endpoint is conditional.'))
    gel = g.input('gel' + sfx, 'Individual gel purification of PCR products', K.SELECTION)
    purified = g.product('purified' + sfx, f'Purified barcoded library from IP reaction {n}', K.LIBRARY,
                         state=library(), inferred=True)
    rejected = g.product('gel_rejected' + sfx, 'Unselected gel bands and unrecovered material', K.WASTE)
    g.react('gel_cleanup' + sfx, 'Gel-purify the PCR product individually', S.CLEANUP,
            ((amplified, R.TEMPLATE), (gel, R.SELECTION)), (purified, rejected))
    g.discard(rejected, 'Removed during gel purification; exact band limits unassigned')
    g.declare_reviewed_scope(tuple(x + sfx for x in (
        'incubation', 'incubated', 'incubate', 'beads', 'retained', 'washes', 'capture', 'heat', 'released',
        'release', 'amplified', 'pcr', 'gel', 'purified', 'gel_rejected', 'gel_cleanup')), SOURCE)
    return purified


def protocol_graph():
    g = ProtocolGraph('PhIP-Seq — published assay branch', authority=SOURCE)
    particles = g.input('particles', 'Prebuilt T7-Pep display library', K.BIOLOGICAL,
                        state=DisplayParticle('input pool').scene(), primary=True)
    antibodies = g.input('antibodies', 'Patient antibodies with SAPK4 C-19 positive-control antibody', K.BIOLOGICAL)
    forward = g.input('forward', 'One HsORF-FL-mmBC1–8-F barcode primer per IP library; assignment unreported', K.OLIGO,
                      state=Construct((Segment('P5 prefix', P5_PREFIX), Segment('read site', READ_PRIMER),
                                       Segment('sample bases', 'N'*3, placeholder=True, feature=INDEX),
                                       Segment('fixed tail', FIXED_AFTER_BARCODE))))
    reverse = g.input('reverse', 'P7-T7Down exactly as printed', K.OLIGO,
                      state=Construct((Segment('P7-T7Down', REVERSE_PRIMER),)))
    polymerase = g.input('polymerase', 'TaKaRa HS Ex polymerase', K.CATALYST)
    cycling = g.input('cycling', '98 °C 10 s, 56 °C 15 s, 72 °C 25 s × 40 (optionally 45); 72 °C 7 min', K.CONDITION)
    libraries = [replicate_ip(g, n, particles, antibodies, forward, reverse, polymerase, cycling) for n in (1, 2)]
    other = g.input('other_libraries', 'Barcoded libraries from other samples, prepared the same way', K.LIBRARY)
    pool_condition = g.input('pool_mass', '500 ng of each barcoded sample', K.CONDITION)
    pooled = g.product('pooled', 'Multiplexed PhIP libraries', K.LIBRARY, state=library(), inferred=True)
    g.react('pool', 'Pool individually purified barcoded libraries by mass', S.POOL,
            (*((lib, R.TEMPLATE) for lib in libraries), (other, R.TEMPLATE), (pool_condition, R.CONDITION)),
            (pooled,))
    g.sequence(pooled, SequencingPlan(library=library(), primers=PRIMERS, acquired_roles=('Read 1',),
        limitation='The published Online Methods name the custom forward sequencing primer and use the first seven calls to parse samples; they report no total read length or index read. Three variable bases plus four fixed GCGC bases are represented.'))
    g.declare_reviewed_scope(('particles', 'antibodies', 'forward', 'reverse', 'polymerase', 'cycling',
                              'other_libraries', 'pool_mass', 'pooled', 'pool'), SOURCE)
    g.add_source_item(SourceItem('upstream_display_library', 'Synthetic oligo pools, T7FNS2 cloning, packaging and propagation',
                                'Published Online Methods, Cloning of T7-Pep: 23 independent oligo-pool PCRs cloned into '
                                'EcoRI/SalI of T7FNS2 (T7Select 10-3b with a NotI/XhoI FLAG insert). Vector and pool '
                                'sequences are not printed.'))
    g.cover_source_item(SourceCoverage('upstream_display_library', 'excluded', reason=(
        'User decision 2026-12-22 ("fair enough for now"): the prebuilt T7-Pep phage display library is a '
        'declared upstream starting input of this assay. Its cloning, packaging and propagation are '
        'described in the published Online Methods but the T7FNS2 vector and oligo-pool sequences are not '
        'printed; they stay outside the drawn route and are stated on the page.')))
    return g


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    g = protocol_graph().require_publishable()
    terminal = 'pooled'
    return assemble_page(g, [
        head('PhIP-Seq'), '<main class="wrap" data-protocol-complete="true"><h1>PhIP-Seq</h1>',
        '<p>Each T7 phage in the T7-Pep library displays a 36-residue human peptide and carries the DNA '
        'that encodes it. Patient antibodies pull down the phage that bind them. PCR then copies the '
        'encoding DNA into a barcoded Illumina library, and read counts show which peptides were enriched. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/nbt.1856">Larman et al., Nat. Biotechnol. (2011)</a> · '
        '<a href="01_phip-seq.html">Research notes</a></p>',
        info('The prebuilt T7-Pep library is the declared starting material. Its cloning into T7FNS2 is '
             'described in the Online Methods, but the vector and oligo-pool sequences are not printed, so '
             'the phage DNA flanking the peptide insert is not drawn. The barcode primers, reverse primer and '
             'sequencing primer are printed in the Online Methods. The library ends are derived from those '
             'primers, so the PCR product is marked inferred. Each sample is processed in two independent IP '
             'reactions, and each reaction receives its own barcode.'),
        '<h2>From the displayed peptide to the barcoded library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, terminal, stop_steps={'gel_cleanup_rep2'}),
                       caption='Representative IP reaction 1 through pooling'),
        '<details><summary>Second independent IP reaction of the same sample</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'purified_rep2'),
                       caption='IP reaction 2 follows the same route and joins the pool above'),
        '</details>',
        SequencingReadout(
            terminal,
            caption='INFERRED — primer-derived PhIP library with the custom Read 1 site',
            reads=(SourceRead('Read 1', 'not reported',
                              'The first seven calls (three barcode bases and fixed GCGC) identify the sample; '
                              'the rest is aligned to the peptide library reference', 'extract_then_include'),)),
        '</main>',
    ])


def selftest():
    import re
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    source = Source(sources_root()/HERE.parent.name/'user_larman_nbt.1856.pdf.txt', 'published Online Methods, Detailed PhIP-Seq protocol')
    if have(c,source,label='PhIP published Online Methods transcription'):
        text = re.sub(r'\s+', '', source.path.read_text())
        for i,bc in enumerate(BARCODES):c('printed forward barcode '+str(i+1), forward_primer(bc) in text, True)
        c('printed reverse primer', REVERSE_PRIMER in text, True)
        c('printed custom sequencing primer', READ_PRIMER in text, True)
    c('custom sequencing primer lands on conditional endpoint', sp.verify(library(), PRIMERS, required_roles=('Read 1',)), [])
    g = protocol_graph()
    c('Two independent IP reactions each reach their own gel-purified library',
      tuple(g.steps['pool'].inputs[i].material for i in range(2)), ('purified', 'purified_rep2'))
    c('Every authoritative source item is accounted for', g.publication_problems(), [])
    c('Publishable page carries the graph-complete marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()
