"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, complement_segments, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import (ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S,
                            Terminal, Disposition, SourceItem, SourceCoverage, SequencingPlan, DepositedReadLayout,
                            AnnotationSlot, SourceClaim, SourceDiscrepancy)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', template.kind, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    g = protocol_graph()
    plan = g.sequencing['submitted_library']
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>',
             '<h2>Sequencing readout</h2>',
             '<p><strong>Read 1 and Read 2</strong> map fragments copied from the DNA strand '
             'released during enrichment of oxidized guanines in wild-type mouse fibroblasts. '
             'The analysis compares regional coverage with the matched input. The paper '
             'reports paired 125-base acquisition. Both deposited mates are also 125 bases.</p>',
             panel(g.materials['submitted_library'].state.rows(),
                   caption='INFERRED — representative complementary-strand library with an observed telomere repeat. '
                           'Exact adapter ends, primer contacts and index cycles remain open.'),
             '<p>The Swift guide puts the Adaptase tail at the start of Read 2. A checked '
             'subset of the deposit instead shows low complexity at the start of mate 1. '
             'The physical orientation of the tail in this study remains unresolved.</p>']
    parts.extend((
        '<h2>From released complementary DNA to the indexed library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'submitted_library',
                                                    stop_steps={'transfer_to_core'},
                                                    omit_unchanged={'extension_cleanup_step',
                                                                    'ligation_cleanup_step'})),
        '<details><summary>Mate lengths and Adaptase tail orientation</summary>',
        read_spec_table(
            (read_spec(role, plan.read_lengths[role], 'Complement-derived mouse genomic insert',
                       plan.read_uses[role]) for role in plan.acquired_roles),
            'The supplement reports paired 125-base acquisition. Index cycles remain open.',
        ),
        deposited_read_layouts(plan),
        info(plan.limitation),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<details><summary>Full OG enrichment and complementary-strand route</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'submitted_library')),
        info(SOURCE), info(CAVEAT),
        '</details>',
    ))
    parts.append('</main>')
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c.report()

PAGE_FILE='og-seq.html'
TITLE='OG-seq — oxidative biotin tagging and complementary-strand readout'
NOTES='01_og-seq.html'
SOURCE='<a href="https://doi.org/10.1021/jacs.6b12604">Ding et al. (2017)</a>; associated accepted manuscriptPMC5440228 main24–36 and ACS Supporting Information DOI 10.1021/jacs.6b12604.s001, pp. S2–S3.'
CAVEAT='Selected WT-MEF enrichment route. OG-containing and complementary DNA are separate molecules. Tagging creates an oxidized-OG/amine-biotin conjugate, not unchanged OG; the ACS Supporting Information specifies the WT-MEF genomic labeling and sample workup. No quantitative tagging/capture or perfect purity is predicted. Source sequencing uses complementary DNA released from captured molecules. A historical Swift 1S Plus manual supplies the library reaction order. The extension panel depicts an inferred regional primer contact with symbolic bases and lengths. Complete adapter/primer sequences and the study’s index and read layout remain unassigned.'
RUNINFO = 'https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRR5140161'
SRA_RUN = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR5140161&rettype=full&retmode=xml'
READOUT = ('The supplement specifies paired-end 125-cycle HiSeq v4 acquisition. '
           'Both deposited mates in the selected WT-MEF OG-enriched run SRR5140161 contain '
           '125 bases across 42,908,708 spots. Reads reflect the '
           'complementary strand. The historical Swift guide predicts an untrimmed '
           'Adaptase tail at the start of Read 2 and potentially near the end of Read 1 if it reaches '
           'the far end of the insert. The study maps reads to NCBI37/mm9 and compares '
           'the enrichment to matched input with MACS; trimming and index cycles remain open. '
           '<a href="' + RUNINFO + '">Selected WT-MEF run metadata</a>.')
SI_SOURCE = 'ACS Supporting Information 10.1021/jacs.6b12604.s001, pp. S2–S3'
KIT_SOURCE = 'Swift Accel-NGS 1S Plus DNA Library Kit for Illumina, DL-IL1SP-12/48 manual pp. 5–11'
INSERT = role('complement-derived mouse genomic interval')
TAIL = role('variable Adaptase tail')
FIRST_STUB = role('3′ truncated adapter')
SECOND_STUB = role('5′ truncated adapter')
EXTENSION_CONTACT = Segment("3′ truncated adapter contact window", "XXXXXXXX", placeholder=True)
EXTENSION_PRIMER = complement_segments((EXTENSION_CONTACT,))[0]
KIT_SCOPE = (
    'denaturation', 'denature', 'adaptase_mix', 'adaptase', 'extension_mix',
    'extension_buffer', 'extension_y1', 'extension_w2', 'extension_te', 'extension',
    'extension_cleanup_condition', 'extension_cleanup_step', 'ligation_mix', 'ligation_enzyme', 'ligation_buffer', 'ligation_te', 'ligate_second',
    'ligation_cleanup_condition', 'ligation_cleanup_step', 'index_reagents', 'index_components',
    'index_forward', 'index_reverse', 'index_pcr_stock', 'index_pcr_stock_components', 'index_pcr',
    'polish_condition', 'polish_step', 'polish',
)



def _extension_duplex(*, ligated=False, incoming=None):
    """Regional geometry, with symbolic lengths for the insert, tail and primer contact."""
    window = Segment("representative paired mouse genomic interval", "X" * 18, placeholder=True)
    tail_window = Segment("Adaptase tail window", "XXXX", placeholder=True)
    genomic_end = role("genomic 5′ boundary; exact end unassigned")
    if incoming is not None:
        genomic_end, window, tail_window, _ = incoming.strands['recovered genomic strand'].segs
    prefix = (SECOND_STUB, genomic_end) if ligated else (genomic_end,)
    scene = Scene()
    scene.strand("recovered genomic strand", (*prefix, window, tail_window, EXTENSION_CONTACT),
                 label="Adaptase-tagged strand representing released mouse DNA")
    genomic_copy, tail_copy, _ = complement_segments((window, tail_window, EXTENSION_CONTACT))
    scene.anneal("extension copy", (EXTENSION_PRIMER, tail_copy, genomic_copy),
                 to="recovered genomic strand", pair=(EXTENSION_PRIMER.name, EXTENSION_CONTACT.name),
                 label="Primer-derived strand copying the tail and genomic interval")
    scene.note("extension copy", "Lengths and sequences are symbolic. The modeled primer belongs to the "
               "guide's extension mixture and pairs locally "
               "at the truncated 3′ adapter. The genomic 5′ register remains unassigned.")
    if ligated:
        scene.junction("recovered genomic strand", SECOND_STUB.name, genomic_end.name,
                       "guide-supported attachment to the recovered strand’s 5′ boundary; junction bases unassigned")
    return scene

def swift_library(g, template):
    def stage(key, title, kind, prior, reagent_key, reagent_label, reagent_kind, reagent_role,
              molecular_parts):
        reagent = g.input(reagent_key, reagent_label, reagent_kind)
        out = g.product(key + '_product', title, K.MOLECULAR,
                        state=mixture((title, molecular_parts)))
        g.react(key, title, kind, ((prior, R.TEMPLATE), (reagent, reagent_role)), (out,),
                source=KIT_SOURCE)
        return out

    ready = stage('denature', 'Maintain single strands for Adaptase', S.THERMAL_TREATMENT,
                  template, 'denaturation', 'Swift guide denaturation for fragmented DNA', K.CONDITION,
                  R.CONDITION, (INSERT,))
    ready = stage('adaptase', 'Repair, tail and install the first truncated adapter at the 3′ end',
                  S.TAILING, ready, 'adaptase_mix', 'Proprietary Adaptase enzymes and reagents', K.CATALYST,
                  R.CATALYST, (INSERT, TAIL, FIRST_STUB))
    adapted_strand, = ready.state.strands.values()
    retained_insert, retained_tail, _ = adapted_strand.segs
    extension_template = Scene()
    extension_template.strand('recovered genomic strand', (
        role(retained_insert.name + '; 5′ boundary and sequence unassigned'),
        Segment('representative paired mouse genomic interval', 'X' * 18, placeholder=True),
        Segment(retained_tail.name + ' window', 'XXXX', placeholder=True),
        EXTENSION_CONTACT,
    ))
    extended_state = _extension_duplex(incoming=extension_template)
    extension = g.input('extension_mix', 'Swift Extension Enzyme W4', K.CATALYST)
    reagent_y1 = g.input('extension_y1', 'Swift Reagent Y1; formulation and primer assignment open',
                         K.MOLECULAR, source=KIT_SOURCE)
    reagent_w2 = g.input('extension_w2', 'Swift Reagent W2; formulation unassigned',
                         K.MOLECULAR, source=KIT_SOURCE)
    dilution = g.input('extension_te', 'Low-EDTA TE for the Swift extension mix',
                       K.CONDITION, source=KIT_SOURCE)
    buffer = g.input('extension_buffer', 'Swift Buffer W3 and Extension reaction conditions',
                     K.CONDITION, source=KIT_SOURCE)
    extended = g.product('extension_product', 'source extension mixture', K.MOLECULAR,
                         state=extended_state)
    g.react('extension', 'INFERRED contact — extend from the truncated 3′ adapter',
            S.EXTENSION, ((ready, R.TEMPLATE),
                          (extension, R.CATALYST), (reagent_y1, R.STRUCTURAL),
                          (reagent_w2, R.STRUCTURAL), (dilution, R.CONDITION),
                          (buffer, R.CONDITION)), (extended,),
            source=KIT_SOURCE)
    ready = cleanup(g, 'extension_cleanup', 'Post-extension SPRI cleanup', extended, extended.state)

    adapter_view = mixture(('Swift second adapter stock', (role('adapter strands and ends unassigned'),)))
    adapter = g.input('ligation_mix', 'Swift Reagent B2, candidate second-adapter contribution in the reference ligation',
                      K.ADAPTER, state=adapter_view, source=KIT_SOURCE)
    ligase = g.input('ligation_enzyme', 'Swift Ligation Enzyme B3', K.CATALYST, source=KIT_SOURCE)
    buffer = g.input('ligation_buffer', 'Swift Buffer B1 in the ligation mix',
                     K.CONDITION, source=KIT_SOURCE)
    diluent = g.input('ligation_te', 'Low-EDTA TE in the ligation mix',
                      K.CONDITION, source=KIT_SOURCE)
    ligation_program = g.input('ligation_program', '25 °C for 15 minutes, then hold at 4 °C',
                               K.CONDITION, source=KIT_SOURCE)
    g.declare_reviewed_scope((ligation_program.id,), KIT_SOURCE + '; Ligation, p. 8')
    ligated = g.product('ligate_second_product', 'DNA bearing both truncated adapter regions',
                        K.MOLECULAR, state=_extension_duplex(ligated=True, incoming=ready.state))
    g.react('ligate_second', 'Guide reference — add the ligation mix to the retained extension eluate',
            S.LIGATION, ((ready, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
                         (buffer, R.CONDITION), (diluent, R.CONDITION),
                         (ligation_program, R.CONDITION)), (ligated,),
            geometry=AdapterLigationGeometry.unavailable(
                'Swift Protocol Overview places the second truncated adapter at the recovered '
                'strand’s 5′ end. The extension daughter facilitates ligation and remains '
                'separate from the sequenced strand. The copied strand is shown paired '
                'internally. The adapter termini, copy register and exact seal remain open.',
                ready.state, adapter.state), source=KIT_SOURCE)
    ready = cleanup(g, 'ligation_cleanup', 'Post-ligation SPRI cleanup', ligated, ligated.state)

    index_reagents = g.input('index_reagents',
        'Swift indexing reagents; allocation between single-index R1 and dual-index D50X/D7XX unassigned',
        K.MOLECULAR, source=KIT_SOURCE)
    forward = g.product('index_forward', 'Forward primer function of the selected indexing reagents', K.OLIGO)
    reverse = g.product('index_reverse', 'Reverse primer function of the selected indexing reagents', K.OLIGO)
    g.react('index_components', 'Identify the two indexing PCR primer functions',
            S.GENERIC, ((index_reagents, R.TEMPLATE),), (forward, reverse), changes_molecule=False,
            source=KIT_SOURCE)
    loaded_for_pcr = g.product('indexed_eluate_mix', 'Cleaned eluate with sample-specific indexing reagents',
                               K.MOLECULAR, state=ready.state)
    indexed_primers = tuple(
        g.product(primer.id + '_added', primer.label + ' carried in the same tube', K.OLIGO)
        for primer in (forward, reverse))
    g.react('add_index_reagents', 'INFERRED — add the chosen indexing reagents to the purified eluate',
            S.GENERIC, ((ready, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL)),
            (loaded_for_pcr, *indexed_primers), changes_molecule=False,
            source=KIT_SOURCE + ', Indexing PCR steps 1–3')
    g.declare_reviewed_scope(('add_index_reagents',), KIT_SOURCE + ', Indexing PCR steps 1–3')
    pcr_stock = g.input('index_pcr_stock', 'Swift W4, W2, W3 and low-EDTA TE PCR reaction mix',
                        K.MOLECULAR, source=KIT_SOURCE)
    pcr_enzyme = g.product('pcr_enzyme', 'Enzyme W4 in the prepared reaction mix', K.CATALYST)
    pcr_w2 = g.product('pcr_w2', 'Reagent W2 in the same reaction mix; composition unassigned',
                       K.CONDITION)
    pcr_buffer = g.product('pcr_buffer', 'Buffer W3 and low-EDTA TE in the same reaction mix',
                           K.CONDITION)
    g.react('index_pcr_stock_components', 'Identify the co-present Swift PCR mix components',
            S.GENERIC, ((pcr_stock, R.TEMPLATE),), (pcr_enzyme, pcr_w2, pcr_buffer),
            changes_molecule=False, source=KIT_SOURCE)
    # Main Results line 36 reports telomere repeat reads in the experiment.
    # This is an observed library motif, with length and fragment ends left unspecified.
    sequenced_motif = Segment('observed telomere repeat unit', 'TTAGGG')
    genomic_original = ready.state.strands['recovered genomic strand']
    copy_original = ready.state.strands['extension copy']
    retained_tail = genomic_original.segs[-2]
    product_parts = (
        role('full 5′ kit end'), role('insert context'), sequenced_motif,
        role('insert context beyond motif'), retained_tail, role('full 3′ kit end'),
    )
    unpaired_roles = tuple(part.name + "'" for part in product_parts if part.is_role_token())
    indexed_state = Scene.duplex(
        product_parts,
        label='Representative PCR duplex containing an observed telomere repeat unit',
        unpaired=unpaired_roles,
    )
    indexed_state.note('top', 'The tail window is carried from the adapter-bearing genomic strand. '
                       'The guide excludes the extension scaffold as a sequenced strand. '
                       'The motif illustrates the observed telomeric class, and its distance '
                       'from the tail is unknown.')
    indexed_state.strand('possible original genomic strand', genomic_original.segs,
                         label='Possible original pre-PCR ligation-eluate strand')
    indexed_state.anneal('possible original extension copy', copy_original.segs,
                          to='possible original genomic strand',
                          pair=(EXTENSION_PRIMER.name, EXTENSION_CONTACT.name),
                          label='Possible original extension scaffold; not the guide’s sequenced strand')
    indexed_state.strand("other products", [role("Unquantified residual and background molecules")],
                         label="Possible co-carried products before post-PCR purification")
    indexed = g.product('index_pcr_product', 'Indexed library representing the recovered genomic complement',
                        K.LIBRARY, state=indexed_state)
    g.react('index_pcr', 'Amplify and complete the library adapter ends', S.PCR,
            ((loaded_for_pcr, R.TEMPLATE), *((primer, R.STRUCTURAL) for primer in indexed_primers),
             (pcr_enzyme, R.CATALYST), (pcr_w2, R.CONDITION), (pcr_buffer, R.CONDITION)),
            (indexed,), geometry=PCRGeometry.unavailable(
                loaded_for_pcr.state, reason='The manual specifies PCR on DNA carrying both truncated adapters. '
                'Its appendix lists index motifs; the primer annealing tracts and their contacts on the '
                'cleaned precursor are unresolved, as is the study’s selection of indexing reagents.'),
            source=KIT_SOURCE)
    retained_state = Scene.duplex(
        indexed.state.strands["top"].segs,
        label='Representative recovered PCR duplex; other retained species unassigned',
        unpaired=unpaired_roles,
    )
    return cleanup(g, 'polish', 'Post-PCR SPRI cleanup', indexed, retained_state)

@dataclass(frozen=True)
class OGState:
    stage:str
    def __post_init__(self):
        if self.stage not in {'input','tagged','captured','released','bead_retained'}:
            raise ValueError('unknown OG-seq molecular stage')
    def rows(self):
        sc=Scene()
        if self.stage in {'input','tagged','captured','bead_retained'}:
            name='original genomic DNA with8-oxoG class; positions unknown' if self.stage=='input' else 'original genomic strand with oxidized-OG/amine-BTN conjugate; exact structure unassembled'
            sc.strand('lesion',[role(name)],label='original lesion-associated strand')
        if self.stage in {'input','tagged','captured','released'}:
            sc.strand('complement',[role('complementary genomic DNA; no covalent BTN tag assigned')],label='complementary strand; sequence unassigned')
        if self.stage=='released':
            sc.strand('carryover',[role('possible other nonbiotin DNA in released fraction; partition unquantified')],label='possible physical carryover, not assumed absent')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority='Associated PMC5440228 main chemical/genomic route24–36 and ACS SI pp. S2–S3')
    cells = g.input('cells', 'Cultured wild-type mouse embryonic fibroblasts',
                    K.BIOLOGICAL, primary=True)
    spin = g.input('harvest_centrifugation', 'Centrifugation to pellet cultured cells', K.CONDITION)
    pellet = g.product('cell_pellet', 'WT-MEF cell pellet', K.BIOLOGICAL)
    supernatant = g.product('harvest_supernatant', 'Nonretained culture supernatant', K.WASTE)
    g.react('harvest', 'Pellet the cultured cells', S.CLEANUP,
            ((cells, R.TEMPLATE), (spin, R.CONDITION)), (pellet, supernatant), source=SI_SOURCE)
    g.discard(supernatant, 'The cell pellet supplies the genomic preparation.')
    desferal = g.input('desferal', 'Desferal added to reduce oxidation during preparation',
                       K.MOLECULAR)
    bht = g.input('bht', 'Butylated hydroxytoluene added to reduce oxidation during preparation',
                  K.MOLECULAR)
    treated = g.product('protected_pellet', 'Cell preparation with both oxidation-suppressing additives',
                        K.BIOLOGICAL)
    g.react('add_extraction_additives', 'Add Desferal and butylated hydroxytoluene before extraction',
            S.GENERIC, ((pellet, R.TEMPLATE), (desferal, R.STRUCTURAL), (bht, R.STRUCTURAL)),
            (treated,), changes_molecule=False, source=SI_SOURCE)
    guide = 'QIAGEN DNeasy Blood & Tissue Handbook 07/2006 pp. 25–27, cultured cells'
    extraction_kit = g.input('extraction_kit', 'QIAGEN DNeasy Blood & Tissue Kit', K.CONDITION)
    protease = g.input('extraction_proteinase_k', 'Proteinase K for the cultured-cell lysate',
                       K.CATALYST, source=guide, inferred=True)
    lysate = g.product('mef_lysate', 'Cultured-cell lysate containing genomic DNA',
                       K.MOLECULAR, state=OGState('input'), inferred=True)
    g.react('lyse_mefs', 'INFERRED — lyse treated cells with Proteinase K and kit lysis buffer',
            S.EXTRACTION, ((treated, R.TEMPLATE), (extraction_kit, R.CONDITION),
                           (protease, R.CATALYST)), (lysate,), source=guide)
    column = g.input('extraction_column', 'DNeasy spin column with ethanol-adjusted loading',
                     K.SELECTION, source=guide, inferred=True)
    bound = g.product('bound_genomic_dna', 'Genomic DNA retained on the DNeasy membrane',
                      K.MOLECULAR, state=lysate.state, inferred=True)
    flow = g.product('extraction_flow', 'Discarded membrane flow-through', K.WASTE)
    g.react('bind_genomic_dna', 'INFERRED — retain genomic DNA on silica',
            S.CLEANUP, ((lysate, R.TEMPLATE), (column, R.SELECTION)), (bound, flow), source=guide)
    g.discard(flow, 'The membrane retains DNA for washing and elution.')
    buffers = g.input('extraction_buffers', 'AW1 and AW2 washes followed by AE elution',
                      K.CONDITION, source=guide, inferred=True)
    dna = g.product('dna', 'Extracted WT-MEF genomic DNA for Covaris shearing',
                    K.MOLECULAR, state=bound.state)
    washes = g.product('extraction_washes', 'Removed membrane wash fractions', K.WASTE)
    g.react('extract_dna', 'INFERRED — wash the membrane and elute genomic DNA',
            S.CLEANUP, ((bound, R.TEMPLATE), (buffers, R.CONDITION)), (dna, washes), source=guide)
    g.discard(washes, 'Only the eluted genomic DNA feeds Covaris fragmentation.')
    g.declare_reviewed_scope(('extraction_proteinase_k', 'lyse_mefs', 'extraction_column',
                              'bind_genomic_dna', 'extraction_buffers', 'extract_dna'), guide)
    shear=g.input('sonication','Covaris S2 sonication near 150 bp per SI',K.CONDITION)
    fragmented=g.product('fragmented','fragmented DNA before labeling',K.MOLECULAR,state=dna.state)
    g.react('shear','Fragment genomicDNA before chemical tagging',S.FRAGMENTATION,((dna,R.TEMPLATE),(shear,R.CONDITION)),(fragmented,))
    concentrated = cleanup(g, 'prelabel_concentrate', 'Concentrate fragmented DNA with Centricon-10',
                           fragmented, fragmented.state)
    fragmented = cleanup(g, 'prelabel', 'Exchange the concentrated DNA buffer on Bio-Spin P-6',
                         concentrated, concentrated.state)
    oxidant = g.input('oxidant', 'SI K₂IrBr₆ oxidant', K.CONDITION)
    btn = g.input('btn', 'SI amine-terminated biotin–PEG', K.MOLECULAR)
    reaction = g.input('reaction', 'SI genomic route uses the preceding AP labeling conditions',
                       K.CONDITION)
    tagged=g.product('tagged','tagged genomic strands and their complements; reagents/workup unassigned',K.MOLECULAR,state=OGState('tagged'))
    g.react('tag','Oxidize OG and trap with amine-BTN',S.CHEMICAL_CONVERSION,((fragmented, R.TEMPLATE), (oxidant, R.CONDITION), (btn, R.STRUCTURAL),
             (reaction, R.CONDITION)), (tagged,), source=SI_SOURCE)
    tagged = cleanup(g, 'tag_cleanup', 'AP PCR cleanup removes excess free BTN from tagged-DNA preparation',
                     tagged, tagged.state)
    beads=g.input('beads','Dynabeads MyOne Streptavidin C1',K.SELECTION)
    captured=g.product('captured','captured labeled DNA with associated complementary strands',K.MOLECULAR,state=OGState('captured'))
    other=g.product('capture_other','nonretained capture material; exact fraction fate unassembled',K.MOLECULAR,state=molecule('other capture fraction',(role('other DNA/reagents; no perfect partition asserted'),)))
    g.react('capture','Affinity-isolate chemically biotinylated DNA',S.AFFINITY_CAPTURE,((tagged,R.TEMPLATE),(beads,R.SELECTION)),(captured,other))
    g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Other capture fraction; recovery and later fate are unassigned.'))
    naoh=g.input('naoh','150mMNaOH20C10min',K.CONDITION)
    released=g.product('released','released complementary DNA for source library preparation',K.MOLECULAR,state=OGState('released'))
    retained=g.product('bead_retained','biotin-adduct strand remains bead-associated',K.MOLECULAR,state=OGState('bead_retained'))
    g.react('release','Release complementary DNA without copying/removing the covalent tagged strand into that fraction',S.STRAND_SEPARATION,((captured,R.TEMPLATE),(naoh,R.CONDITION)),(released,retained))
    g.mark_terminal(Terminal(retained.id,Disposition.UNRESOLVED,'Labeled adduct stable to release conditions; this is not the complementary-strand sequencing substrate. Final disposal is unassigned.'))
    exchanged = cleanup(g, 'release_exchange', 'Exchange the released complement buffer on Bio-Spin P-6',
                        released, released.state)
    ready = cleanup(g, 'release_cleanup', 'Concentrate the exchanged complement with Zymo ssDNA/RNA cleanup',
                    exchanged, exchanged.state)
    qubit = g.product('qubit_aliquot', 'Qubit concentration measurement aliquot', K.QC,
                      state=ready.state)
    stock = g.product('qubit_stock', 'Complementary DNA stock after the Qubit assay allocation',
                      K.MOLECULAR, state=ready.state)
    g.react('allocate_qubit', 'Reserve a Qubit concentration measurement aliquot',
            S.SPLIT, ((ready, R.TEMPLATE),), (qubit, stock))
    qubit_instrument = g.input('qubit_instrument', 'Qubit fluorometric concentration assay',
                               K.CONDITION, source=SI_SOURCE)
    assayed = g.product('qubit_result', 'Analytical complementary DNA aliquot after concentration assay',
                        K.QC, state=qubit.state)
    concentration = g.product('measured_concentration', 'Measured DNA concentration for library allocation',
                              K.CONDITION)
    g.react('measure_qubit', 'Measure the concentration of the separate DNA aliquot', S.GENERIC,
            ((qubit, R.TEMPLATE), (qubit_instrument, R.CONDITION)), (assayed, concentration),
            changes_molecule=False, source=SI_SOURCE)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Analyzed material stays outside library preparation.'))
    g.declare_reviewed_scope((qubit_instrument.id, 'measure_qubit'), SI_SOURCE)
    library_input = g.product('library_input', 'Approximately 10 ng of complementary DNA for Swift preparation',
                              K.MOLECULAR, state=ready.state)
    remainder = g.product('library_input_remainder', 'Any stock remaining after the library allocation',
                          K.MOLECULAR, state=ready.state)
    g.react('allocate_library_input', 'Use the measured concentration to allocate approximately 10 ng',
            S.SPLIT, ((stock, R.TEMPLATE), (concentration, R.CONDITION)),
            (library_input, remainder), changes_molecule=False, source=SI_SOURCE)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Amount and subsequent fate of any remaining stock are unassigned.'))
    core_input = g.product('core_library_input', 'Complementary DNA received for kit preparation',
                           K.MOLECULAR, state=library_input.state, source=SI_SOURCE)
    g.react('transfer_to_core', 'Send the selected DNA to the core facility for library preparation',
            S.GENERIC, ((library_input, R.TEMPLATE),), (core_input,),
            changes_molecule=False, source=SI_SOURCE)
    g.declare_reviewed_scope(('transfer_to_core', core_input.id), SI_SOURCE)
    library = swift_library(g, core_input)
    run_source = SI_SOURCE + '; matched WT-MEF OG-enriched sample SRR5140161'
    hiseq = g.input('hiseq', 'Illumina HiSeq 2500', K.CONDITION, source=run_source)
    submitted = g.product('submitted_library', 'Indexed WT-MEF library submitted for paired acquisition',
                          K.LIBRARY, state=library.state)
    g.react('submit_library', 'Transfer the retained indexed preparation to HiSeq',
            S.GENERIC, ((library,R.TEMPLATE),(hiseq,R.CONDITION)), (submitted,),
            changes_molecule=False,source=run_source)
    g.declare_reviewed_scope((hiseq.id, 'submit_library', submitted.id), run_source)
    g.annotate(SourceDiscrepancy(
        'submit_library', 'Kit-reference tail orientation and deposited mate labels',
        (SourceClaim('Swift 16-0853 (04/16), Introduction, 1S Plus reference',
                     'The low-complexity Adaptase tail normally appears at the start of Read 2.'),
         SourceClaim('ENA SRR5140161, first 1,500 complete paired WT-MEF spots',
                     'Low complexity is concentrated at the start of deposited mate 1.')),
        'Keep the deposited mate labels and the separate Swift reference orientation.',
        'The deposit has a reproducible-position composition bias within this bounded sample, '
        'consistent with a terminal low-complexity tract.',
        'The physical read-primer assignment, exact tail length and study trimming remain unverified.'))
    g.sequence(submitted, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                     read_lengths={'Read 1': 125, 'Read 2': 125},
                                     read_uses={'Read 1': 'include', 'Read 2': 'include'},
                                     deposited_reads=(DepositedReadLayout(
                                         'SRR5140161', (('Read 1', 125), ('Read 2', 125)), SRA_RUN),),
                                     limitation=READOUT))
    g.declare_reviewed_scope((
        'cells', 'harvest_centrifugation', 'harvest', 'desferal', 'bht',
        'add_extraction_additives', 'extraction_kit', 'sonication', 'shear', 'prelabel_concentrate_condition', 'prelabel_concentrate_step',
        'prelabel_condition', 'prelabel_step', 'oxidant', 'btn', 'reaction', 'tag',
        'tag_cleanup_condition', 'tag_cleanup_step', 'beads', 'capture', 'naoh', 'release',
        'release_exchange_condition', 'release_exchange_step',
        'release_cleanup_condition', 'release_cleanup_step', 'allocate_qubit', 'allocate_library_input',
    ), g.authority)
    g.declare_reviewed_scope(KIT_SCOPE, KIT_SOURCE)
    g.add_source_item(SourceItem('supporting_information', 'Defining chemical/genomic recipe', SI_SOURCE))
    g.cover_source_item(SourceCoverage('supporting_information', 'modelled', 'tag'))
    g.add_source_item(SourceItem(
        'study_swift_indexing_format', 'Study-specific Swift indexing stock',
        SI_SOURCE + ' names the 1S Plus kit. ' + KIT_SOURCE + ' lists alternate '
        'indexing formats without establishing the actual study member.'))
    g.add_source_item(SourceItem(
        'study_primer_occupancy', 'Occupied amplification and read-primer contacts',
        'The ACS Supporting Information establishes paired 125-base acquisition and '
        'the selected DNA library route. Neither original supplies both occupied '
        'native amplification sites and the complete read-primer placement.'))
    return g
