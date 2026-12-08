"""Published LM-Seq, selected 100 ng, overnight ligation, single-end branch.

Known physical oligos do not establish occupied cDNA or full PCR/read geometry.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'lib'))
from chemdraw import Construct, Scene, Segment, revcomp, feature
from illumina import TRUSEQ_SMALL_RNA_RA3, INDEX2_PRIMER_RC, NEBNEXT_UNIVERSAL_PRIMER, P7
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem,
                            SourceCoverage, SourceClaim, SourceDiscrepancy, DetailView)

PAGE_FILE = 'lm-seq.html'
TITLE = 'LM-Seq'
NOTES = '01_lm-seq.html'
AUTHORITY = 'Hou et al. 2015 published Methods, Figure 1 and Supplementary Methods steps 1–8 and Table 2.'
POLYA_PROTOCOL = 'https://de.scribd.com/document/136989962/NEB-mRNA-Lisolation-Manual'
POLYA_AUTHORITY = 'NEB E7490S/L instruction manual v1.1 (August 2012), protocol steps 2–9.'
REVIEWED_SCOPE = (
    'total_rna', 'polya_bind', 'polya_beads', 'polya_binding_conditions', 'polya_wash', 'polya_wash_buffer',
    'polya_wash_first', 'polya_wash_first_buffer',
    'polya_elute_intermediate', 'polya_intermediate_buffer', 'polya_rebind',
    'polya_rebinding_buffer', 'polya_wash_second', 'polya_wash_second_buffer',
    'hzg883', 'fragment_elute', 'epf_buffer', 'epf_magnet', 'epf_transfer',
    'rt_carryover', 'carried_hzg883', 'reverse_transcribe', 'smartscribe', 'rt_nts', 'rt_additives', 'remove_rna',
    'rnases', 'rnase_conditions', 'cdna_clean', 'cdna_clean_buffer', 'cdna_transfer',
    'hzg885', 'ligate', 'rna_ligase1', 'ligation_atp', 'ligation_conditions',
    'stop_ligation', 'stop_buffer', 'ligation_clean1', 'ligation_clean1_buffer',
    'ligation_transfer1', 'ligation_clean2', 'ligation_clean2_buffer', 'ligation_transfer2',
    'lc056', 'index_primer', 'failsafe_premix', 'premix_components', 'pcr',
    'failsafe', 'pcr_water', 'pcr_clean', 'pcr_clean_buffer', 'pcr_transfer',
    'single_qc', 'other_indexed_libraries', 'pool', 'pool_clean', 'pool_clean_buffer',
    'pool_transfer', 'pool_qc', 'library', 'hiseq2500', 'load',
)
RT_TAIL = revcomp(TRUSEQ_SMALL_RNA_RA3)
INDEX_EXTENSION = 'GTGACTGGAGTT'
ADAPTER_LENGTH = len(INDEX2_PRIMER_RC) + 1
EXAMPLE_INDEX = 'TTGGTTAGGT'  # Published Table2 ZH001; not selected study sample.
SOURCE_OLIGO_EXCEPTIONS = {
    'hzg885': 'Published main Methods91 prints full /5phos/AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTddC. The shared scraper strips terminalddC entirely and reports only33nt body; physical donor retains appendedC as34th nucleotide. Local selftest checks the complete modified source ordering and physical terminalTC/length/blocker relation. Narrow text-parser exception only, not a source correction or chemistry exemption.'
}

@dataclass(frozen=True)
class PhysicalDonor:
    body: str = INDEX2_PRIMER_RC
    terminal_base: str = 'C'
    five_prime: str = 'P'
    three_prime: str = 'ddC'

    def __post_init__(self):
        if (self.body != INDEX2_PRIMER_RC or self.terminal_base != 'C'
                or self.five_prime != 'P' or self.three_prime != 'ddC'):
            raise ValueError('This constructor represents only source HZG885 with appended terminal ddC')

    @property
    def sequence(self):
        return self.body + self.terminal_base

    def accept_at_three_oh(self):
        raise ValueError('Physical HZG885 terminal ddC has no 3primeOH; it cannot be this ligation acceptor')

def rt_primer_scene():
    sc = Scene()
    sc.strand('HZG883', [Segment('RT tail', RT_TAIL),
                         Segment('random priming hexamer', 'NNNNNN',
                                 note='Priming population, not a molecule identifier or UMI')])
    return sc

def adapter_scene():
    donor = PhysicalDonor()
    sc = Scene()
    sc.strand('HZG885', [Segment('donor body', donor.body),
                         Segment('appended terminal ddC', donor.terminal_base,
                                 note='Additional nucleotide with dideoxyribose; not copied as a sugar modification')],
              mod5='P', mod3='ddC; no 3primeOH')
    sc.ligation_end('HZG885', 'donor body', kind='single-strand', polarity='5-prime', owner='adapter', text='Source donor 5prime phosphate')
    return sc

def intended_acceptor_scene():
    """Inferred end interpretation by default; never a source-known occupied cDNA."""
    sc = Scene()
    sc.strand('intended cDNA', [replace(part, inferred=True) for part in cdna_body()],
              mod3='INFERRED 3primeOH')
    sc.ligation_end('intended cDNA', 'copied transcript', kind='single-strand',
                    polarity='3-prime', owner='substrate', text='INFERRED intended cDNA 3primeOH acceptor')
    return sc

def index_primer_scene(index='NNNNNNNNNN'):
    index = index.upper()
    if len(index) != 10 or set(index) - set('ACGTN'):
        raise ValueError('LM-Seq sample index must have ten DNA positions')
    sc = Scene()
    sc.strand('index primer', [Segment('P7', P7),
        Segment('sample index', index, placeholder='N' in index, feature=feature('lmseq.sample_index', 'sample_index',
                'unknown' if 'N' in index else 'fixed', note='Primer ordering; acquired index orientation unassembled')),
        Segment('source extension', INDEX_EXTENSION), Segment('RT tail', RT_TAIL)])
    return sc

def lc056_scene():
    sc = Scene(); sc.strand('LC056', [Segment('source LC056', NEBNEXT_UNIVERSAL_PRIMER)]); return sc

def cdna_body():
    return [
        Segment('RT-primer tail', RT_TAIL),
        Segment('random priming hexamer', 'NNNNNN', placeholder=True),
        Segment('copied transcript', 'X' * 20, placeholder=True),
    ]

def ligation_reference(acceptor, donor):
    retained = acceptor.strands['intended cDNA']
    supplied = donor.strands['HZG885']
    body, terminal = supplied.segs
    return Construct((
        *retained.segs,
        replace(body, name='ligated donor body', inferred=True),
        replace(terminal, name='terminal ddC base', inferred=True),
    ), name='Inferred ligated cDNA')


def representative_copies(precursor=None):
    if precursor is None:
        precursor = ligation_reference(intended_acceptor_scene(), adapter_scene())
    lc056 = Construct(list(lc056_scene().strands['LC056'].segs), name='LC056')
    index = Construct(list(index_primer_scene().strands['index primer'].segs),
                      name='Sample-index primer')
    first = PrimerExtension(precursor, lc056, len(INDEX2_PRIMER_RC),
                            'LC056 pairs to the donor body. The terminal ddC stays on the original donor.',
                            template_mod3='ddC')
    second = PrimerExtension(first.product(), index, len(RT_TAIL),
                             'The index primer pairs to the copied HZG883 tail.')
    return first, second


def sequence_of(sc):
    return ''.join(s.top for strand in sc.strands.values() for s in strand.segs)

def protocol_graph():
    g = ProtocolGraph('LM-Seq selected 100ng overnight ligation and SE51 library', authority=AUTHORITY,
                      representation='published_instance')
    x = g.input('total_rna', 'Source100ng purified totalRNA; actual transcripts/sequence population unassigned', K.MOLECULAR, primary=True)

    def reagent(key, label, kind=K.CONDITION, role=R.CONDITION, **kw):
        return g.input(key, label, kind, **kw), role

    def op(key, label, kind, inputs=(), product='Source reaction mixture; whole molecules/off-products/occupancy and recovery unassembled', *, state=None, inferred=False, **kw):
        nonlocal x
        y = g.product(key + '_product', product, K.MOLECULAR, state=state, inferred=inferred)
        if kind == S.GENERIC: kw['changes_molecule'] = False
        g.react(key, label, kind, ((x, R.TEMPLATE),) + tuple(inputs), (y,), **kw); x = y

    def cleanup(key, label):
        nonlocal x
        kept = g.product(key + '_kept', 'Source physically retained fraction; copresent/off-product recovery unassigned', K.MOLECULAR, state=x.state, inferred=x.inferred)
        waste = g.product(key + '_waste', 'Actual discarded workup fractions; imperfect recovery and molecular carryover unassigned', K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), reagent(key + '_buffer', label)), (kept, waste))
        g.discard(waste, 'Physical workup, not ideal class-specific removal'); x = kept

    def transfer(key, label):
        nonlocal x
        used = g.product(key + '_used', label, K.MOLECULAR, state=x.state, inferred=x.inferred)
        remainder = g.product(key + '_remainder', 'Actual untransferred eluate/reaction stock; subsequent fate unassigned', K.MOLECULAR)
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (used, remainder))
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'Untransferred remainder not automatically discarded')); x = used

    def qc(key, label, assays):
        nonlocal x
        stock = g.product(key + '_stock', 'Retained production stock after QC allocation',
                          K.MOLECULAR, state=x.state, inferred=x.inferred)
        aliquots = [
            (g.product(key + '_' + assay + '_aliquot', 'Analytical material for ' + method, K.QC,
                       state=x.state, inferred=x.inferred),
             assay, method, result)
            for assay, method, result in assays
        ]
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),),
                (stock, *(material for material, _, _, _ in aliquots)))
        for material, assay, method, result in aliquots:
            step = key + '_' + assay
            measurement = g.product(step + '_measurement', result, K.QC)
            g.react(step, 'Measure ' + result.lower() + ' using ' + method, S.GENERIC,
                    ((material, R.TEMPLATE), reagent(step + '_conditions', method)),
                    (measurement,), changes_molecule=False, source=AUTHORITY)
            g.mark_terminal(Terminal(measurement.id, Disposition.QC,
                                     'The measurement does not enter the production library.'))
            g.declare_reviewed_scope((step, step + '_conditions'), AUTHORITY)
        x = stock

    op('polya_bind', 'Bind polyadenylated RNA to the prepared oligo(dT) beads', S.BINDING,
       (reagent('polya_beads', 'Prepared 15 µL NEBNext oligo(dT) bead aliquot, prewashed twice '
                'in binding buffer and resuspended in 50 µL binding buffer',
                K.MOLECULAR, R.STRUCTURAL),
        reagent('polya_binding_conditions', '65 °C for 5 min, hold at 4 °C, then 5 min at room temperature')),
       product='Bead-associated poly(A) RNA and unbound material before magnetic separation',
       source=POLYA_AUTHORITY)
    cleanup('polya_wash', 'Initial magnetic separation (NEB E7490 v1.1): 2 min at room temperature; bead-bound material retained')
    cleanup('polya_wash_first', 'INFERRED — first post-binding wash series; count unassigned')
    op('polya_elute_intermediate', 'INFERRED — elute RNA from the beads in the same tube',
       S.EXTRACTION, (reagent('polya_intermediate_buffer', 'Guide intermediate elution conditions'),),
       product='Eluted RNA and original capture beads remain together', inferred=True)
    op('polya_rebind', 'INFERRED — rebind RNA to the retained oligo(dT) beads',
       S.GENERIC, (reagent('polya_rebinding_buffer', 'Guide rebinding conditions'),),
       product='RNA associated with the original beads, with unbound material still present',
       inferred=True)
    cleanup('polya_wash_second',
            'INFERRED — magnetically separate after rebinding and wash; count unassigned')
    primer = g.input('hzg883', 'Source0.75ul20uMHZG883 in8.25ulEPF stock', K.OLIGO, state=rt_primer_scene())
    op('fragment_elute', 'SourceEPF5ulwater/2.5ul5xbuffer/.75ulprimer;85C7min/coolice', S.FRAGMENTATION,
       ((primer, R.STRUCTURAL), reagent('epf_buffer', 'Source8.25ulEPF stock conditions')),
       product='Fragmented RNA, added HZG883 and original beads; exact cleavage sites and priming unresolved')
    # Remove magnetic beads, preserving actual remaining supernatant separately.
    sup = g.product('epf_supernatant', 'Actual fragmentedRNA/previously added HZG883 in supernatant; amounts unassigned', K.MOLECULAR)
    bead = g.product('epf_beads', 'Magnet-retained beads and possible residual bound molecules; fate unassigned', K.MOLECULAR)
    g.react('epf_magnet', 'Source magnet separation after cooling', S.SPLIT, ((x, R.TEMPLATE),), (sup, bead))
    g.mark_terminal(Terminal(bead.id, Disposition.UNRESOLVED, 'Beads physically excluded from RT; molecular loss/fate unassigned')); x = sup
    transfer('epf_transfer', 'Source actual6.5ul supernatant transfer from8.25ulEPF')
    carried_primer = g.product('carried_hzg883', 'HZG883 carried in the transferred EPF aliquot',
                               K.OLIGO, state=primer.state)
    fragmented_rna = g.product('carried_rna', 'RNA fragments in the same transferred EPF aliquot',
                               K.MOLECULAR)
    g.react('rt_carryover', 'Identify RNA and HZG883 in the same transferred aliquot',
            S.GENERIC, ((x, R.TEMPLATE),), (fragmented_rna, carried_primer), changes_molecule=False)
    x = fragmented_rna
    op('reverse_transcribe', 'Copy RNA fragments with the carried HZG883 primer', S.REVERSE_TRANSCRIPTION,
       ((carried_primer, R.STRUCTURAL), reagent('smartscribe', 'Source1ul SmartScribe RT100U', K.CATALYST, R.CATALYST),
        reagent('rt_nts', 'Source1ul10mM-each dNTP', K.MOLECULAR, R.STRUCTURAL),
        reagent('rt_additives', 'Source water/DTT/RNase inhibitor; no fresh primer addition')),
       product='RT mixture: cDNA/RNA hybrids, free RNA, retained HZG883 and unreacted/copied classes, not pure cDNA')
    ss_cdna = intended_acceptor_scene()
    ss_cdna.note('intended cDNA', 'Transcript sequence, occupied hexamer and cDNA length remain unassigned.')
    op('remove_rna', 'Digest the RNA to expose single-stranded cDNA', S.DIGESTION,
       (reagent('rnases', 'Source RNaseA/H catalysts', K.CATALYST, R.CATALYST),
        reagent('rnase_conditions', 'Source11ulRNA digestion/heating conditions')),
       state=ss_cdna, product='Single-stranded cDNA with RNA digestion products and residual reagents')
    cleanup('cdna_clean', 'Source20ulAMPure on11ul;15minRT/wash twice200ul80percentEtOH/dry/elute12ulEB')
    transfer('cdna_transfer', 'Source10ul transfer from12ul eluate')
    donor = g.input('hzg885', 'Source1.5ul20uM physical HZG885 with appendedddC', K.ADAPTER,
        state=adapter_scene(), chemical_state={'five_prime': 'P', 'three_prime': 'ddC',
           'additional_terminal_modified_base': (len(INDEX2_PRIMER_RC), 'ddC'),
           'source_ordering': '/5phos/' + INDEX2_PRIMER_RC + 'ddC'})
    ligated_reference = ligation_reference(x.state, donor.state)
    ligated_view = Scene()
    ligated_view.strand(
        'candidate ligated cDNA',
        ligated_reference.segments, mod3=donor.state.strands['HZG885'].mod3,
    )
    ligated_view.junction('candidate ligated cDNA', 'copied transcript',
                          'ligated donor body', 'Conditional donor attachment')
    op('ligate', 'INFERRED direction — join the blocked HZG885 adapter to cDNA', S.LIGATION,
       ((donor, R.STRUCTURAL), reagent('rna_ligase1', 'Source3ul T4RNA ligase1 stock10000Uml', K.CATALYST, R.CATALYST),
        reagent('ligation_atp', 'Source3ul10mM ATP', K.MOLECULAR, R.STRUCTURAL),
        reagent('ligation_conditions', 'Source3ul10xbuffer/9.5ul50percentPEG8000')),
       geometry=AdapterLigationGeometry.known(
           'single-strand', donor.state, x.state,
           statement='HZG885 supplies the 5′ phosphate. The retained cDNA 3′ acceptor is inferred; Fig. 1 uses conflicting end wording.'),
       state=ligated_view, inferred=True, product='Intended cDNA3OH-to-donor5P ligation population (derived direction), unligated cDNA/donor/free primers/off-products remain; whole junction unassembled')
    op('stop_ligation', 'Stop ligation with the source Tris/EDTA buffer', S.QUENCHING,
       (reagent('stop_buffer', 'Source20ulTris/EDTA stop'),), state=x.state, inferred=x.inferred)
    cleanup('ligation_clean1', 'Source90ulAMPure on50ul;15minRT/twoEtOH washes/elute22ul')
    transfer('ligation_transfer1', 'Source20ul transfer from22ul eluate')
    cleanup('ligation_clean2', 'Source36ulAMPure on20ul;15minRT/twoEtOH washes/elute22ul')
    transfer('ligation_transfer2', 'Source20ul transfer from22ul eluate')
    recovered_strand = x.state.strands['candidate ligated cDNA']
    first, second = representative_copies(
        Construct(recovered_strand.segs, name='Recovered ligated cDNA before PCR'))
    f = g.input('lc056', 'Source.5ul20uMLC056', K.OLIGO,
                state=lc056_scene(), chemical_state=first.primer)
    r = g.input('index_primer', 'Source.5ul20uM10nt sample-index primer; actualTable2choice unassigned', K.OLIGO, state=index_primer_scene())
    premix = g.input('failsafe_premix', 'Actual source30ul FailSafePCR PremixE prepared stock', K.MOLECULAR)
    premix_nts = g.product('pcr_nts', 'Nucleotide component of the same actual30ulPremixE; separate dose unassigned', K.MOLECULAR)
    premix_buffer = g.product('pcr_premix_buffer', 'Buffer/condition component of the same actual30ulPremixE', K.CONDITION)
    g.react('premix_components', 'Represent components of source30ulPremixE, not fresh independent additions', S.GENERIC,
            ((premix, R.TEMPLATE),), (premix_nts, premix_buffer), changes_molecule=False)
    duplex = second.product('Representative duplex with both primer sites')
    reference_geometry = PCRGeometry.exact(
        duplex, PCRPrimer('index-primer 3′ arm', RT_TAIL),
        PCRPrimer('LC056', NEBNEXT_UNIVERSAL_PRIMER),
        statement='Both primers face inward on the derived reference. '
                  'The sample index is outside the checked index-primer footprint.')
    for title, copying in (
        ('LC056 on the ligated donor body', first),
        ('Index primer on the copied HZG883 tail', second),
    ):
        g.annotate(DetailView(x.id, 'INFERRED — ' + title, copying.statement,
                              state=copying.rows()))
    g.annotate(DetailView(x.id, 'INFERRED — paired PCR primer sites',
                          reference_geometry.statement, state=reference_geometry.rows()))
    daughter = Scene()
    daughter.strand('indexed daughter', list(duplex),
                    label='INFERRED — indexed daughter from LC056 first copy')
    g.annotate(DetailView(x.id, 'INFERRED — new indexed strand',
                          'The second copy carries the sample index. The blocked donor belongs '
                          'to the earlier template lineage and is not the new strand’s terminus.',
                          state=daughter))
    selected_library = Scene.duplex(
        list(duplex), label='INFERRED — representative amplifiable duplex class',
        unpaired=tuple(part.name + "'" for part in duplex if part.is_role_token()))
    selected_library.note('top', 'Tracked compatible class only. Actual sample index, '
                                 'occupied founders and full mixture remain unresolved.')
    op('pcr', 'Amplify with LC056 and add a 10-base sample index', S.PCR,
       ((f, R.STRUCTURAL), (r, R.STRUCTURAL),
        reagent('failsafe', 'Source.6ulFailSafePCR enzyme', K.CATALYST, R.CATALYST),
        (premix_nts, R.STRUCTURAL), (premix_buffer, R.CONDITION),
        reagent('pcr_water', 'Actual source8.5ulwater addition;20ul transferred material already supplies template')),
       geometry=StrandPCRGeometry(
           x.state, (PCRStrandContact('candidate ligated cDNA', f.id, first.primer, first.anneal_nt),),
           'On the selected ligated class, LC056 pairs to the donor body. The terminal ddC '
           'remains on the original donor. The index-primer site is formed on the first copy, '
           'and the full reaction population remains unresolved.'),
       state=selected_library, inferred=True,
       product='PCR copiedDNA plus remaining native donor/cDNA/primers/off-products; physical3ddC applies only to source original donor, not newly made DNA')
    cleanup('pcr_clean', 'Source60ulAMPure on60.1ulPCR (nominal1x);elute22ul')
    transfer('pcr_transfer', 'Source20ul transfer from22ul eluate')
    qc('single_qc', 'Allocate an aliquot for individual library concentration QC', (
        ('concentration', 'the source Qubit dsDNA HS or PicoGreen assay', 'Individual library concentration'),
    ))
    other = g.input('other_indexed_libraries', 'Other actually prepared indexed library contributions; chosen samples/molecules/amounts unassigned', K.MOLECULAR)
    op('pool', 'Source physically pool indexed libraries; selectedless-than48 branch', S.POOL,
       ((other, R.TEMPLATE),), state=x.state, inferred=x.inferred,
       product='Mixed indexed pool; representative tracked library class and other samples')
    cleanup('pool_clean', 'Source nominal1xAMPure pool cleanup; selectedless-than48:elute14ul')
    transfer('pool_transfer', 'Source12ul transfer from14ul eluate;48/96 alternative27/25 outside branch')
    qc('pool_qc', 'Allocate separate aliquots for pooled-library QC', (
        ('concentration', 'Qubit dsDNA HS', 'Pooled DNA concentration'),
        ('size_profile', 'an Agilent BioAnalyzer High Sensitivity DNA chip', 'Pooled library size profile'),
    ))
    lib = g.product('library', 'Selected LM-Seq pooled indexed Illumina library; whole molecules unassembled',
                    K.LIBRARY, state=x.state)
    sequencer = g.input('hiseq2500', 'Illumina HiSeq 2500', K.CONDITION)
    g.react('load', 'Submit the indexed pool for single-end acquisition', S.GENERIC,
            ((x,R.TEMPLATE),(sequencer,R.CONDITION)), (lib,), changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Index 1'),
        read_lengths={'Read 1': 51, 'Index 1': 10},
        limitation='HiSeq 2500. The loading amount, exact sequencing-primer landings and acquired index orientation remain open.',
    ))
    g.declare_reviewed_scope(REVIEWED_SCOPE, AUTHORITY)
    g.add_source_item(SourceItem('ligation_direction', 'Published ligation-direction discrepancy', AUTHORITY))
    g.cover_source_item(SourceCoverage('ligation_direction', 'modelled', 'ligate'))
    g.annotate(SourceDiscrepancy(
        'ligate', 'Published cDNA ligation ends disagree',
        (SourceClaim('Published Figure 1 caption', 'Adapter ligation at the cDNA 5′ end.'),
         SourceClaim('Results and Methods, HZG885 ordering',
                     'Adapter has a 5′ phosphate and a blocked 3′ ddC end.')),
        'The intended reaction pairs the cDNA 3′ hydroxyl with the adapter 5′ phosphate.',
        'The donor chemistry and T4 RNA ligase 1 support this interpretation.',
        'The original occupied cDNA and ligated product remain open.'))
    g.add_source_item(SourceItem('historical_polya', 'Historical manufacturer binding instructions',
                                 POLYA_AUTHORITY))
    g.cover_source_item(SourceCoverage('historical_polya', 'modelled', 'polya_bind'))
    g.add_source_item(SourceItem('polya_wash_scope', 'Wash and rebinding path before final elution',
                                 'Supplementary Methods step 1b–c and NEB E7490S/L v1.1 steps 11–27.'))
    g.cover_source_item(SourceCoverage('polya_wash_scope', 'modelled', 'polya_rebind'))
    return g

def render_page():
    import seqprimers as sp
    from chemdraw import panel, protocol_graph_panels
    from page import head, info
    from protocol_views import assemble_page
    from protocol_graph import AnnotationSlot

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
        head(TITLE), '<div class="wrap" data-protocol-complete="true"><h1>LM-Seq</h1>',
        info('Single-end transcript sequencing from randomly primed poly(A) RNA. '
             'Shown here is the published overnight ligation branch.'),
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                         'Transcript-derived insert', 'include'),
            sp.read_spec('Index 1 (i7)', plan.read_lengths['Index 1'],
                         'Sample index', 'demultiplex'),
        ), plan.limitation),
        panel(graph.materials["library"].state.rows(), cls="long",
              caption="INFERRED — representative indexed duplex; occupied sequencer contacts are open"),
        '<h2>From random priming to an indexed library</h2>',
        '<p>HZG883 adds a handle during reverse transcription. The HZG885 donor makes '
        'the opposite end available to LC056. Copying that strand exposes the site '
        'for the index primer. The donor’s terminal ddC remains on the original donor.</p>',
        AnnotationSlot.INTRO,
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("remove_rna_product", "carried_rna"),
                        ("ligate_product", "cdna_transfer_used"),
                        ("pcr_product", "ligation_transfer2_used")),
        ),
        '<details><summary>Historical poly(A) capture and inferred primer contacts</summary>',
        info(f'The <a href="{POLYA_PROTOCOL}">August 2012 NEB E7490 v1.1 manual</a> '
             'supports the two capture rounds shown. LM-Seq specifies one wash '
             'without identifying which wash series it changes.'),
        info('The modeled branch uses 100 ng total RNA; the full conditions are in the research notes.'),
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check(); g = protocol_graph()
    root = sources_root() / HERE.parent.name
    main = root / 'srep09570_PMC4381617.xml.txt'
    si = root / 'srep09570_supp_srep09570-s1.pdf.txt'
    if have(c, Source(main, 'https://doi.org/10.1038/srep09570')):
        t = ''.join(main.read_text().split()).upper()
        for name, ordering in [('HZG883', sequence_of(rt_primer_scene())),
                               ('HZG885-modified', '/5phos/' + INDEX2_PRIMER_RC + 'ddC'),
                               ('LC056', sequence_of(lc056_scene())),
                               ('Index-template', sequence_of(index_primer_scene()))]:
            c('Published whole source ordering ' + name, ordering.upper() in t, True)
    if have(c, Source(si, 'https://doi.org/10.1038/srep09570')):
        t = ''.join(si.read_text().split()).upper()
        c('PublishedTable2 ZH001 ordering', sequence_of(index_primer_scene(EXAMPLE_INDEX)) in t, True)
    donor = PhysicalDonor()
    c('AppendedddC adds physical nucleotide', donor.sequence[-2:], 'TC')
    c('Whole physical donor length', len(sequence_of(adapter_scene())), 34)
    try: donor.accept_at_three_oh(); rejected = False
    except ValueError: rejected = True
    c('Source blocked donor cannot be selected3OH acceptor', rejected, True)
    c('IntendedcDNA constructor inferred by default', intended_acceptor_scene().strands['intended cDNA'].segs[0].inferred, True)
    c('Random hexamer has no identifier feature', rt_primer_scene().strands['HZG883'].segs[-1].feature, None)
    c('Sample index has structured meaning', index_primer_scene().strands['index primer'].segs[1].feature.role, 'sample_index')
    try: index_primer_scene('ACGT'); rejected = False
    except ValueError: rejected = True
    c('Reject malformed sampleindex', rejected, True)
    c('Carried RT inputs are from the actual EPF transfer',
      g.steps['rt_carryover'].inputs[0].material, 'epf_transfer_used')
    c('RT receives the carried RNA and HZG883 from that same aliquot',
      tuple(port.material for port in g.steps['reverse_transcribe'].inputs[:2]),
      ('carried_rna', 'carried_hzg883'))
    c('No fresh RT primer addition', any(p.material == 'hzg883' for p in g.steps['reverse_transcribe'].inputs), False)
    c('Ligation follows actual10ul transfer', g.steps['ligate'].inputs[0].material, 'cdna_transfer_used')
    c('Ligation known narrow donorend', g.steps['ligate'].geometry.availability, 'known')
    c('PCR consumes secondcleanup transfer', g.steps['pcr'].inputs[0].material, 'ligation_transfer2_used')
    c('Pool uses postQC stock', g.steps['pool'].inputs[0].material, 'single_qc_stock')
    c('Pooled concentration and size profile terminate as QC',
      [g.terminals[key].disposition for key in ('pool_qc_concentration_measurement',
                                                'pool_qc_size_profile_measurement')],
      [Disposition.QC, Disposition.QC])
    c('Only the documented retained pool feeds sequencing',
      g.steps['load'].inputs[0].material, 'pool_qc_stock')
    first, second = representative_copies()
    c('LC056 footprint excludes the appended donor ddC',
      first.site(), (len(first.template) - len(donor.sequence), len(first.template) - 1))
    c('Index primer matches the copied HZG883 tail',
      second.anneal_nt, len(RT_TAIL))
    c('Incoming PCR species is the conditional single strand, not its derived duplex',
      g.steps['pcr'].geometry.template, g.materials['ligation_transfer2_used'].state)
    c('Retained pool keeps the inferred indexed PCR class across the analytical split',
      g.materials['pool_qc_stock'].state is g.materials['pcr_product'].state, True)
    c('Final recovery follows the post-rebinding wash',
      g.steps['fragment_elute'].inputs[0].material, 'polya_wash_second_kept')
    c.report()

if __name__ == '__main__': selftest()
