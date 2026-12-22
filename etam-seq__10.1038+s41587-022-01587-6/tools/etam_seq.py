"""eTAM-seq selected chemical/copying paths with independent RNA and reported-base identity."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
import illumina as il
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind, SequencingPlan, SourceClaim, SourceDiscrepancy, SourceCoverage, SourceItem, Terminal, Disposition
SOURCE=('Xiao et al. 2023 doi:10.1038/s41587-022-01587-6, version-of-record Methods '
        '"Library preparation for eTAM-seq" and "Data preprocessing of eTAM-seq" '
        '(compared with accepted manuscript PMC10625715 Methods 203–211) and published SI Note 1')
VOR_METHODS = ('Published Nat. Biotechnol. article, Methods "Library preparation for eTAM-seq" '
               '(user_etam_s41587-022-01587-6.pdf, text lines 2667–2719)')
REPORTING_SUMMARY = (
    'https://media.springernature.com/original/springer-static/esm/'
    'art%3A10.1038%2Fs41587-022-01587-6/MediaObjects/41587_2022_1587_MOESM2_ESM.pdf'
)
RNA_ADAPTER_BASES = il.INDEX2_PRIMER_RC[:19]
RNA_ADAPTER = '/5rApp/' + RNA_ADAPTER_BASES + '/3Bio/'
RT_PRIMER=il.TRUSEQ_READ1[-20:]
DEPOSIT_RT_PRIMER = "AGACGTGTGCTCTTCCGATCT"
CDNA_ADAPTER_BASES = il.TRIM_SEEN_IN_READ1[:22]
CDNA_ADAPTER = '/5Phos/' + 'N' * 6 + CDNA_ADAPTER_BASES + '/3SpC3/'

Q5_SOURCE = 'NEB catalog p. 171, M0544 master mix'
PAGE_FILE = 'etam-seq.html'
TITLE = 'eTAM-seq — transcriptome-wide m6A by enzymatic adenosine deamination'
RNA_BODY = role('target RNA fragment')
RNA_ADAPTER_SITE = Segment('ligated RNA-adapter binding region', RNA_ADAPTER_BASES)
PRIMER_OVERHANG = Segment('primer 5′ overhang', RT_PRIMER[:1])
PRIMER_SITE = Segment('RT primer pairing region', RT_PRIMER[1:])
CDNA_BODY = role('complementary cDNA extension')
CDNA_FIRST_STRAND = (PRIMER_OVERHANG, PRIMER_SITE, CDNA_BODY)
CDNA_ADAPTER_SEGMENTS = (
    Segment('random adapter UMI', 'NNNNNN', placeholder=True,
            feature=feature('etam_random_identifier', 'umi', 'random',
                            note='Manuscript data preprocessing extracts the six 5′ Read 2 bases '
                                 'with UMI-tools and deduplicates mapped reads.')),
    Segment('fixed cDNA adapter DNA', CDNA_ADAPTER_BASES),
)

@dataclass(frozen=True)
class SitePath:
    original: str
    rna_residue: str
    first_strand_dna: str | None=None
    fto_erased: bool=False
    def __post_init__(self):
        allowed={('m6A','A'),('m6A','I')} if self.fto_erased else {('A','A'),('A','I'),('m6A','m6A')}
        if (self.original,self.rna_residue) not in allowed:
            raise ValueError('only declared A-to-I or protected m6A paths supported')
        if self.first_strand_dna is not None and self.first_strand_dna!={'A':'T','I':'C','m6A':'T'}[self.rna_residue]:
            raise ValueError('this selected complementary-copy path cannot assert a different DNA base')
    def erase_selected(self):
        if self.rna_residue!='m6A' or self.first_strand_dna is not None:raise ValueError('FTO acts on the selected native RNA m6A site')
        return replace(self,rna_residue='A',fto_erased=True)
    def deaminate_selected_site(self):
        if self.first_strand_dna is not None:raise ValueError('deamination operates on RNA before copying')
        return replace(self,rna_residue='I' if self.rna_residue in {'A','I'} else 'm6A')
    def copy(self):
        return replace(self,first_strand_dna={'A':'T','I':'C','m6A':'T'}[self.rna_residue])
    def reported_reference_base(self):
        if self.first_strand_dna is None:raise ValueError('reported DNA base requires copying first')
        return {'A':'T','C':'G','G':'C','T':'A'}[self.first_strand_dna]

@dataclass(frozen=True)
class SampleState:
    control: str
    selected_site_paths: tuple[SitePath,...]
    residual_conversion_and_fto: str='unassigned fractions; residual A is not by itself proof of m6A'
    rna_retained: bool=True
    stage: str='RNA adapter ligated / bead bound'


def cdna_adapter_inventory():
    scene = Scene()
    scene.strand('adapter', CDNA_ADAPTER_SEGMENTS, label='5′-phosphorylated cDNA adapter',
                 mod5='phosphate', mod3='C3 block')
    return scene


def rt_duplex(extended=False):
    scene = Scene()
    scene.strand('template', (RNA_BODY, RNA_ADAPTER_SITE), label='RNA and ligated DNA adapter',
                 mod3='biotin')
    primer_parts = CDNA_FIRST_STRAND if extended else CDNA_FIRST_STRAND[:-1]
    scene.anneal('primer', primer_parts, to='template', pair=(PRIMER_SITE.name, RNA_ADAPTER_SITE.name),
                 label='first-strand cDNA' if extended else 'annealed RT primer',
                 unpaired=(PRIMER_OVERHANG.name, CDNA_BODY.name))
    return scene


def released_cdna():
    scene = Scene()
    scene.strand('cDNA', CDNA_FIRST_STRAND, label='Recovered first-strand cDNA', mod3='OH')
    scene.ligation_end('cDNA', CDNA_BODY.name, kind='single-strand',
                       polarity='3-prime', owner='substrate', text='3′ hydroxyl acceptor')
    return scene


def deamination_rounds(graph, bound_rna, sample, scope):
    """Track fresh reagent batches and physical drains on the host RNA beads."""
    selected = replace(
        sample,
        selected_site_paths=tuple(site.deaminate_selected_site()
                                  for site in sample.selected_site_paths),
        stage='selected deamination outcomes after the three rounds',
    )
    prior = bound_rna
    for number, temperature in enumerate((53, 44, 44), start=1):
        reaction = f'deaminate_{number}'
        catalyst = graph.input(f'tada_{number}', f'TadA contribution for round {number}',
                               MaterialKind.CATALYST)
        conditions = graph.input(f'deamination_conditions_{number}',
                                 f'Fresh deamination buffer with RNase inhibitor, {temperature} °C for 1 h (round {number})',
                                 MaterialKind.CONDITION)
        result = graph.product(f'deamination_mixture_{number}' if number < 3 else 'deaminated',
                               f'Bead-bound RNA and soluble reaction companions after round {number}',
                               MaterialKind.MOLECULAR,
                               chemical_state=selected if number == 3 else None)
        graph.react(reaction,f'Deaminate bead-bound RNA (round {number})',
                    StepKind.CHEMICAL_CONVERSION,
                    ((prior,InputRole.TEMPLATE),(catalyst,InputRole.CATALYST),
                     (conditions,InputRole.CONDITION)),(result,))
        scope.extend((reaction, catalyst.id, conditions.id))
        if number == 3:
            continue
        retained = graph.product(f'deamination_beads_{number}',
                                 f'Bead-bound RNA retained after round {number}',
                                 MaterialKind.MOLECULAR)
        drained = graph.product(f'deamination_supernatant_{number}',
                                f'Drained reaction supernatant from round {number}',
                                MaterialKind.WASTE)
        drain = f'deamination_drain_{number}'
        graph.react(drain,'Collect the beads on a magnet and drain the supernatant',
                    StepKind.CLEANUP,((result,InputRole.TEMPLATE),),(retained,drained))
        graph.discard(drained,'Source physical drain before resuspension in fresh reagents.')
        scope.append(drain)
        prior = retained
    return result, selected


def render_page():
    from page import head, info
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, SourceRead, assemble_page, deposited_read_layouts
    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['submitted_library']
    readout = SequencingReadout(
        'submitted_library',
        caption='INFERRED — HeLa FTO− library with E6440S dual-index arms; index pair unassigned',
        note='The drawn library is the HeLa FTO− preparation. Its RNA-linked adapter, RT primer and '
             'cDNA adapter are printed in the Methods; the P5/P7 index arms follow the standard '
             'E6440S architecture and are inferred. Read 2 starts in the six-base adapter UMI, as '
             'the Methods state. Read cycles and index reads are not reported.',
        reads=(
            SourceRead('Read 1', '60 stored', 'Deposited mate (cDNA orientation); not used by the published analysis.',
                       'not_used'),
            SourceRead('Read 2', '160 stored', 'Six-base UMI, then the RNA-sense insert. After adapter trimming '
                       'the UMI is extracted and inserts longer than 39 bases are mapped; converted '
                       'adenosine reads G and retained adenosine (including m6A) reads A.',
                       'extract_then_include'),
        ),
        after_html=deposited_read_layouts(plan),
    )
    return assemble_page(graph, (
        head(TITLE),
        '<main class="wrap" data-protocol-complete="true">'
        '<h1>' + TITLE + '</h1>',
        info('<a href="https://doi.org/10.1038/s41587-022-01587-6">Xiao et al. (2023)</a>. '
             'TadA8.20 deaminates unmethylated adenosine to inosine in bead-bound, adapter-ligated '
             'RNA; m6A resists. Reverse transcription copies inosine as G in RNA orientation, so a '
             'retained A marks a candidate m6A. The route shows the HeLa FTO− sample; FTO+ and IVT '
             'are controls prepared the same way.'),
        '<p class="research-notes"><a href="01_etam_seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From deaminated RNA to the indexed library</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True),
        readout,
        '<details><summary>RT primer orders, primer contacts and acquisition evidence</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        info(plan.limitation),
        info('Transcriptome-wide libraries were sequenced on Illumina NovaSeq. '
             f'<a href="{REPORTING_SUMMARY}">Published Reporting Summary</a>.'),
        info('Source: ' + SOURCE + '.'),
        '</details></main>',
    ), collapse_detail_views=True)


def graph_for_control(control):
    if control not in {'FTO-','FTO+','IVT'}:raise ValueError('source controls are FTO-,FTO+,IVT')
    g=ProtocolGraph('eTAM-seq — '+control,authority=SOURCE,representation='published_instance')
    state=SampleState(control,(SitePath('A','A'),) if control=='IVT' else (SitePath('A','A'),SitePath('m6A','m6A')))
    prior=g.input('bound_rna','Poly(A)-depleted, fragmented RNA with the biotinylated 3′ adapter, bound to C1 beads ('+control+'; spike-in probes separate)',MaterialKind.MOLECULAR,primary=True,chemical_state=state)
    scope=['bound_rna']
    if control=='FTO+':
        fto=g.input('fto','FTO in the specified demethylation buffer, 37 °C for 1 h',MaterialKind.CATALYST)
        state=replace(state,selected_site_paths=(*state.selected_site_paths,SitePath('m6A','m6A').erase_selected()))
        treated=g.product('fto_treated','FTO-treated target RNA; residual modification fractions unassigned',MaterialKind.MOLECULAR,chemical_state=state)
        g.react('demethylate','Demethylate m6A with FTO (control arm)',StepKind.CHEMICAL_CONVERSION,
                ((prior,InputRole.TEMPLATE),(fto,InputRole.CATALYST)),(treated,));prior=treated;scope+=['fto','demethylate']
        washed_fto=g.product('fto_washed','RNA after source FTO bead washing',MaterialKind.MOLECULAR,chemical_state=state)
        fto_waste=g.product('fto_waste','FTO wash fractions',MaterialKind.WASTE)
        g.react('wash_fto','Source FTO wash before TadA treatment',StepKind.CLEANUP,((prior,InputRole.TEMPLATE),),(washed_fto,fto_waste));g.discard(fto_waste,'Physical FTO wash reject');prior=washed_fto;scope+=['wash_fto']
    changed,state=deamination_rounds(g,prior,state,scope)
    washed=g.product('washed','washed bead-bound RNA after deamination',MaterialKind.MOLECULAR,chemical_state=state)
    reject=g.product('wash_waste','deamination supernatants and washes',MaterialKind.WASTE)
    g.react('wash','Wash the beads after deamination',StepKind.CLEANUP,
            ((changed,InputRole.TEMPLATE),),(washed,reject));g.discard(reject,'Physical wash fractions');scope+=['wash']
    primer=g.input('rt_primer','RT primer (accepted-manuscript order)',MaterialKind.OLIGO,state=Construct([Segment('RT primer',RT_PRIMER)]))
    anneal_heat = g.input('rt_anneal_heat', 'Source annealing at 70 °C for 2 minutes', MaterialKind.CONDITION)
    primed = g.product('primed_rna', 'RNA with annealed RT primer', MaterialKind.MOLECULAR,
                       state=rt_duplex(), chemical_state=state)
    g.react('anneal_rt_primer', 'Anneal primer to the RNA-linked DNA adapter',
            StepKind.HYBRIDIZATION,
            ((washed, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (anneal_heat, InputRole.CONDITION)), (primed,))
    rt = g.input('rt', 'Maxima H− reverse transcriptase', MaterialKind.CATALYST)
    dntp = g.input('rt_dntp', 'Reverse transcription dNTP substrate; source dose unassigned',
                   MaterialKind.MOLECULAR)
    rt_buffer = g.input('rt_buffer', 'Maxima H− RT buffer with Tris, KCl, MgCl₂ and DTT; 50 °C for 1 h',
                        MaterialKind.CONDITION)
    rnaseout = g.input('rt_rnaseout', 'RNaseOUT inhibitor', MaterialKind.MOLECULAR)
    copied = replace(state, selected_site_paths=tuple(site.copy() for site in state.selected_site_paths),
                     stage='RNA–cDNA hybrid; sequence and background fractions unassigned')
    hybrid = g.product('hybrid', 'RNA–cDNA hybrid after primed reverse transcription',
                       MaterialKind.MOLECULAR, state=rt_duplex(extended=True),
                       chemical_state=copied, inferred=True)
    g.react('reverse_transcribe', 'Extend the primer into complementary first-strand cDNA',
            StepKind.REVERSE_TRANSCRIPTION,
            ((primed, InputRole.TEMPLATE), (rt, InputRole.CATALYST), (dntp, InputRole.STRUCTURAL),
             (rt_buffer, InputRole.CONDITION), (rnaseout, InputRole.STRUCTURAL)),
            (hybrid,))
    sds = g.input('sds_elution', 'Source 0.5% SDS solution', MaterialKind.MOLECULAR)
    boil = g.input('sds_heat', 'Boil for 10 minutes', MaterialKind.CONDITION)
    eluate = g.product('cdna_eluate', 'Released cDNA in SDS eluate',
                       MaterialKind.MOLECULAR, state=released_cdna())
    bead_state = Scene()
    bead_template = hybrid.state.strands['template']
    bead_state.strand('template', bead_template.segs,
                      label='RNA–adapter template class on the residual beads')
    beads = g.product('retained_beads', 'Residual beads and bead-associated materials',
                      MaterialKind.MOLECULAR, state=bead_state, inferred=True)
    g.react('release_cdna', 'Release first-strand cDNA from the bead-bound preparation',
            StepKind.STRAND_SEPARATION,
            ((hybrid, InputRole.TEMPLATE), (sds, InputRole.STRUCTURAL), (boil, InputRole.CONDITION)),
            (eluate, beads))
    g.mark_terminal(Terminal(beads.id, Disposition.UNRESOLVED,
                             'Residual bead fraction; RNA recovery and chemical fate unassigned.'))

    cleanup = g.input('dna_cleanup', 'DNA Clean & Concentrator', MaterialKind.SELECTION)
    purified = g.product('purified_cdna', 'Purified released first-strand cDNA',
                         MaterialKind.MOLECULAR, state=eluate.state)
    wash_waste = g.product('preligation_waste', 'DNA cleanup fractions', MaterialKind.WASTE)
    g.react('clean_cdna', 'Purify released cDNA', StepKind.CLEANUP,
            ((eluate, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)), (purified, wash_waste))
    g.discard(wash_waste, 'Source physical column cleanup before adapter ligation.')

    adapter_scene = cdna_adapter_inventory()
    adapter_scene.ligation_end('adapter', CDNA_ADAPTER_SEGMENTS[0].name, kind='single-strand',
                              polarity='5-prime', text='5′ phosphate donor')
    adapter = g.input('cdna_adapter', '5′-phosphorylated, 3′-C3-blocked cDNA adapter',
                      MaterialKind.ADAPTER, state=adapter_scene)
    ligation_reference = ('eTAM-seq PMC10625715 Methods line 211; cited Hu et al. 2022, '
                          'PMC9378555, cDNA 3′-adapter ligation')
    ligase = g.input('cdna_ligase', 'T4 RNA ligase 1 as identified by the cited procedure',
                     MaterialKind.CATALYST, source=ligation_reference)
    ligation_buffer = g.input('cdna_ligation_buffer', 'T4 RNA ligase buffer',
                              MaterialKind.CONDITION, source=ligation_reference)
    ligation_peg = g.input('cdna_ligation_peg', 'PEG8000 for the cited cDNA ligation',
                           MaterialKind.CONDITION, source=ligation_reference)
    ligation_atp = g.input('cdna_ligation_atp', 'ATP for the cited cDNA ligation',
                           MaterialKind.MOLECULAR, source=ligation_reference)
    ligation_incubation = g.input('cdna_ligation_incubation', 'Source 25 °C overnight',
                                  MaterialKind.CONDITION)
    retained_cdna = purified.state.strands['cDNA']
    supplied_adapter = adapter.state.strands['adapter']
    ligated_scene = Scene()
    ligated_scene.strand('cDNA', (*retained_cdna.segs, *supplied_adapter.segs),
                         label='Adapter-ligated first-strand cDNA',
                         mod5=retained_cdna.mod5, mod3=supplied_adapter.mod3)
    ligated_scene.junction('cDNA', retained_cdna.segs[-1].name, supplied_adapter.segs[0].name,
                           'cDNA 3′ end to adapter 5′ end')
    ligation_mixture = deepcopy(ligated_scene)
    ligation_mixture.strand(
        'possible ligation companions',
        (Segment('Possible unligated cDNA and adapter', '[unligated reaction material]',
                 placeholder=True),),
        label='Separate molecules with unresolved amounts and cleanup recovery',
    )
    ligated = g.product('adapted_cdna', 'C3-blocked adapter-bearing cDNA in the ligation mixture',
                        MaterialKind.MOLECULAR, state=ligation_mixture)
    geometry = AdapterLigationGeometry.known(
        'single-strand', purified.state, adapter_scene,
        statement='First-strand cDNA supplies the 3′ hydroxyl. The adapter supplies the 5′ phosphate.')
    g.react('ligate_cdna_adapter', 'Ligate the cDNA 3′ end to the phosphorylated adapter',
            StepKind.LIGATION,
            ((purified, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST), (ligation_incubation, InputRole.CONDITION),
             (ligation_buffer, InputRole.CONDITION), (ligation_peg, InputRole.CONDITION),
             (ligation_atp, InputRole.STRUCTURAL)),
            (ligated,), geometry=geometry, source=ligation_reference)
    g.declare_reviewed_scope((ligase.id, ligation_buffer.id, ligation_peg.id, ligation_atp.id, 'ligate_cdna_adapter'),
                             ligation_reference)
    cleaned = g.product('clean_adapted_cdna', 'Selected adapter-ligated cDNA after Zymo cleanup',
                        MaterialKind.MOLECULAR, state=ligated_scene)
    post_cleanup = g.input('postligation_cleanup', 'DNA Clean & Concentrator for ligation products',
                           MaterialKind.SELECTION)
    post_waste = g.product('postligation_waste', 'Post-ligation cleanup fractions', MaterialKind.WASTE)
    g.react('clean_adapted_cdna_step', 'Purify adapter-ligated cDNA', StepKind.CLEANUP,
            ((ligated, InputRole.TEMPLATE), (post_cleanup, InputRole.SELECTION)), (cleaned, post_waste))
    g.discard(post_waste, 'Source physical column cleanup after adapter ligation.')
    index_source = ('Library preparation names NEBNext Unique Dual Index Primer Pairs (E6440S). '
                    'INFERRED standard NEBNext dual-index architecture (P5–i5–TruSeq Read 1 and '
                    'P7–i7–TruSeq Read 2; lib/illumina.py, NEB index-primer manuals), drawn under the '
                    '2026-12-20 standard-vendor-chemistry rule. The study does not report its index pair.')
    index_mix = g.input('pcr_index_mix', 'One E6440S premixed unique dual-index primer pair',
                        MaterialKind.MOLECULAR, source=index_source)
    i5_feature = feature('etam.i5', 'sample_index', 'unknown',
                         note='E6440S i5 index; the study does not report its pair.')
    i7_feature = feature('etam.i7', 'sample_index', 'unknown',
                         note='E6440S i7 index; the study does not report its pair.')
    i5_primer = Construct([Segment('P5 arm', il.P5, inferred=True),
                           Segment('i5 index', 'N' * 8, placeholder=True, inferred=True,
                                   feature=i5_feature),
                           Segment('TruSeq Read 1 arm', il.TRUSEQ_READ1, inferred=True)],
                          name='INFERRED E6440S i5 primer')
    i7_primer = Construct([Segment('P7 arm', il.P7, inferred=True),
                           Segment('i7 index', 'N' * 8, placeholder=True, inferred=True,
                                   feature=i7_feature),
                           Segment('TruSeq Read 2 arm', il.TRUSEQ_READ2, inferred=True)],
                          name='INFERRED E6440S i7 primer')
    forward = g.product('pcr_forward', 'INFERRED E6440S i5 primer (P5–i5–Read 1)',
                        MaterialKind.OLIGO, state=i5_primer, inferred=True)
    reverse = g.product('pcr_reverse', 'INFERRED E6440S i7 primer (P7–i7–Read 2)',
                        MaterialKind.OLIGO, state=i7_primer, inferred=True)
    g.react('pcr_index_components', 'Identify the two primers in the same index pair',
            StepKind.GENERIC, ((index_mix, InputRole.TEMPLATE),), (forward, reverse),
            changes_molecule=False, source=index_source)
    premix = g.input('pcr_master_mix', 'One NEBNext Ultra II Q5 M0544 master mix',
                     MaterialKind.MOLECULAR)
    q5 = g.product('pcr_q5', 'Polymerase in the M0544 mix', MaterialKind.CATALYST)
    nucleotide = g.product('pcr_nucleotides', 'Nucleotides in the M0544 mix',
                          MaterialKind.MOLECULAR)
    buffer = g.product('pcr_master_buffer', 'Magnesium-containing proprietary buffer in the M0544 mix',
                       MaterialKind.CONDITION)
    g.react('pcr_master_mix_components', 'Identify the supplied Q5 master mix components',
            StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (q5, nucleotide, buffer),
            changes_molecule=False, source=Q5_SOURCE)
    g.declare_reviewed_scope((premix.id, 'pcr_master_mix_components', buffer.id), Q5_SOURCE)
    parent = cleaned.state.strands['cDNA']
    r2_tail = revcomp(il.TRUSEQ_READ2)
    if not r2_tail.startswith(CDNA_ADAPTER_BASES):
        raise ValueError('the printed cDNA adapter must be the 5′ part of the Read 2 complement')
    body = (
        Segment('P5 arm', il.P5, inferred=True),
        Segment('i5 index', 'N' * 8, placeholder=True, inferred=True, feature=i5_feature),
        Segment('TruSeq Read 1 5′ arm', il.TRUSEQ_READ1[:-len(RT_PRIMER)], inferred=True),
        *(Segment('Copied cDNA interval', 'N' * 24, placeholder=True, inferred=True)
          if segment.placeholder and segment.feature is None else segment
          for segment in parent.segs),
        Segment('TruSeq Read 2 arm completion', r2_tail[len(CDNA_ADAPTER_BASES):], inferred=True),
        Segment('i7 index', 'N' * 8, placeholder=True, inferred=True, feature=i7_feature),
        Segment('P7 arm', il.P7_RC, inferred=True),
    )
    if Construct(body).top().find(il.TRUSEQ_READ1) < 0:
        raise ValueError('the RT primer copy must complete the TruSeq Read 1 arm')
    product = Scene.duplex(body, label='INFERRED — indexed eTAM-seq library (E6440S architecture)')
    product.junction('top', 'Copied cDNA interval', supplied_adapter.segs[0].name,
                     'Copied cDNA–adapter boundary')
    pcr_preparation = deepcopy(product)
    pcr_preparation.strand(
        'retained first strand', parent.segs, mod3=parent.mod3,
        label='Original cDNA with C3 block, separate from the amplified duplex',
    )
    amplified = g.product('amplified', 'Indexed PCR preparation',
                          MaterialKind.MOLECULAR, state=pcr_preparation, inferred=True)
    cycle_program = g.input('library_cycle_program', 'Typically 10–11 cycles',
                            MaterialKind.CONDITION)
    g.react('library_pcr', 'Amplify the adapter-ligated cDNA with the dual-index primers',
            StepKind.PCR, ((cleaned, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                           (reverse, InputRole.STRUCTURAL), (q5, InputRole.CATALYST),
                           (nucleotide, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION),
                           (cycle_program, InputRole.CONDITION)),
            (amplified,),
            geometry=StrandPCRGeometry(cleaned.state, (
                PCRStrandContact('cDNA', reverse.id, i7_primer, len(CDNA_ADAPTER_BASES)),),
                statement='INFERRED — the 3′ end of the E6440S i7 primer (TruSeq Read 2) pairs with the '
                          'printed 22-base cDNA adapter. The i5 primer’s Read 1 3′ end repeats the RT '
                          'primer and therefore acts on the first copy.'),
            source=VOR_METHODS)
    finishing_source = VOR_METHODS
    beads = g.input('library_beads', 'AMPure XP A63882', MaterialKind.SELECTION,
                    source=finishing_source)
    library = g.product('clean_library', 'Purified indexed library preparation',
                        MaterialKind.LIBRARY, state=product, inferred=True)
    library_waste = g.product('library_waste', 'Separated AMPure cleanup fractions', MaterialKind.WASTE)
    g.react('library_cleanup', 'Purify library PCR products with AMPure XP', StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (library, library_waste),
            source=finishing_source)
    g.discard(library_waste, 'Source physical AMPure cleanup; recovery of the old C3-blocked strand is unassigned.')
    matched_sample = control == 'FTO-'
    paired_layout = ('Read 1', 'Read 2') if matched_sample else ()
    acquisition_source = (
        'NCBI SRA SRX17085463 identifies paired NovaSeq 6000 acquisition for GSM6463599. '
        if matched_sample else
        'The published Reporting Summary identifies Illumina NovaSeq for this route. '
    )
    submitted = g.product('submitted_library', 'Purified eTAM-seq library submitted for sequencing',
                          MaterialKind.LIBRARY, state=library.state, inferred=True)
    instrument_source = 'Published eTAM-seq Reporting Summary, Data collection (MOESM2)'
    if matched_sample:
        instrument_source += ' and matched SRX17085463 metadata'
    platform = 'Illumina NovaSeq 6000' if matched_sample else 'Illumina NovaSeq platform; model unassigned'
    instrument = g.input('novaseq_acquisition', platform,
                         MaterialKind.CONDITION, source=instrument_source)
    g.react('submit_library', 'Submit the purified library for NovaSeq sequencing', StepKind.GENERIC,
            ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (submitted,), changes_molecule=False, source=instrument_source)
    g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), instrument_source)
    g.declare_reviewed_scope((beads.id, 'library_cleanup', library.id), finishing_source)
    from seqprimers import TRUSEQ, feature_spans
    final_library = Construct(body, name='INFERRED eTAM-seq library')
    identifier, = feature_spans(final_library, (TRUSEQ['R2'],), {'Read 2': 6})
    if (identifier.feature.id, identifier.cycle_start, identifier.cycle_end) != ('etam_random_identifier', 1, 6):
        raise ValueError('Read 2 must start in the six-base adapter identifier')
    deposited_reads = tuple(
        DepositedReadLayout(
            run, (('Read 1', 60), ('Read 2', 160)),
            'https://www.ncbi.nlm.nih.gov/sra/' + run,
        )
        for run in ('SRR21070405', 'SRR21070406')
    ) if matched_sample else ()
    primers = (TRUSEQ['R1'], TRUSEQ['I1'], TRUSEQ['I2'], TRUSEQ['R2'])
    limitation = (acquisition_source + 'The Reporting Summary assigns MiSeq to the separate '
                  'amplicon deep-sequencing assay. Read cycles, index reads and the run primers are '
                  'not reported; the standard TruSeq sites are inferred from the E6440S architecture.')
    if matched_sample:
        plan = SequencingPlan(
            library=final_library, primers=primers, acquired_roles=paired_layout,
            unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
            deposited_reads=deposited_reads,
            read_uses={'Read 1': 'not_used', 'Read 2': 'extract_then_include'},
            limitation=limitation)
    else:
        plan = SequencingPlan(library=final_library, primers=primers, acquisition='unspecified',
                              limitation=limitation)
    g.sequence(submitted, plan)
    if matched_sample:
        footprint = next(n for n in range(len(RNA_ADAPTER_BASES), 0, -1)
                         if RNA_ADAPTER_BASES.startswith(revcomp(DEPOSIT_RT_PRIMER[-n:])))
        local_adapter = Segment("Printed RNA-linked DNA adapter contact",
                                RNA_ADAPTER_BASES[:footprint])
        outer_adapter = Segment("Remaining printed DNA adapter", RNA_ADAPTER_BASES[footprint:])
        overhang = Segment("Deposit primer 5′ tail", DEPOSIT_RT_PRIMER[:-footprint], inferred=True)
        binding = Segment("Deposit primer 3′ contact", DEPOSIT_RT_PRIMER[-footprint:], inferred=True)
        deposit_contact = Scene()
        deposit_contact.strand("template", (RNA_BODY, local_adapter, outer_adapter),
                               label="Manuscript RNA and ligated DNA adapter", mod3="biotin")
        deposit_contact.anneal("primer", (overhang, binding), to="template",
                               pair=(binding.name, local_adapter.name),
                               unpaired=(overhang.name,), label="Published Methods and GSM6463599 printed primer")
        g.annotate(DetailView(
            'anneal_rt_primer', 'Local contact of the RT primer printed in the published Methods and GEO record',
            f"The published-version primer has a {footprint}-base 3′ match to the printed RNA adapter. "
            "Its 5′ tail is the Read 2 family, so its copy could not supply the Read 1 end of the library.",
            state=deposit_contact,
        ))
        g.annotate(SourceDiscrepancy(
            'rt_primer', 'HeLa RT primer orders in manuscript and deposit',
            (SourceClaim('Accepted manuscript PMC10625715, Methods line 211', RT_PRIMER),
             SourceClaim('Published article (version of record), Methods "Library preparation for eTAM-seq"',
                         DEPOSIT_RT_PRIMER),
             SourceClaim('Author deposit GSM6463599 / SRX17085463, Construction protocol',
                         DEPOSIT_RT_PRIMER)),
            'Use the accepted-manuscript order ' + RT_PRIMER + ' for reverse transcription.',
            'The published-version order is the 3′ end of TruSeq Read 2, the same arm family as the '
            'printed cDNA adapter. With it, both library ends would carry Read 2 sequence, the E6440S '
            'i5 (Read 1) primer would have no site, and the adapter UMI could not be the only Read 2 '
            'start the Methods describe. The accepted-manuscript order is the 3′ end of TruSeq Read 1 '
            'and pairs over 19 bases with the printed RNA adapter.',
            'The physical primer ordered for the deposited libraries is not independently established; '
            'no reads were analysed for this comparison.',
            slot=AnnotationSlot.AFTER_WORKFLOW,
        ))
    g.add_source_item(SourceItem(
        'published_library_methods', 'Version-of-record production-library methods',
        'The accepted manuscript specifies 10–11 typical cycles using E6440S, separate '
        'M0544 mix and AMPure recovery. The matching GSM6463599 construction record independently names the same stock families and typical cycle range. The version-of-record production text remains '
        'unverified. Published Reporting Summary acquisition context is independently available.'))
    g.cover_source_item(SourceCoverage('published_library_methods', 'modelled', 'library_pcr'))
    g.add_source_item(SourceItem(
        'historical_index_primer_orders', 'Historical E6440S ordered primers and actual well',
        'Native PCR contacts require version-matched historical primer orders and study well assignment. '
        'The locally paired references do not establish either. NEB instruction manual '
        'v11.0 (June 2026) covers the E6440S family and a plate format transition. '
        'A 2018 certificate (lot 10014398, specification v1.0) identifies the primer '
        'component as E6441AVIAL, with no ordered individual primer bodies or study well.'))
    g.cover_source_item(SourceCoverage(
        'historical_index_primer_orders', 'not applicable',
        reason='Reviewed 2026-12-20 under the standard-vendor-chemistry rule: E6440S primers are '
               'unmodified NEBNext dual-index primers (P5–i5–TruSeq Read 1, P7–i7–TruSeq Read 2). '
               'They are drawn as inferred standard architecture with an unassigned 8-base index; '
               'the published Methods and SI do not report the study index pair.'))
    g.add_source_item(SourceItem(
        'native_acquisition_mask', 'Native sequencing and index acquisition',
        'The selected HeLa FTO-minus replicate matches GSM6463599 and SRX17085463. '
        'Its released 60/160 base mates do not specify the programmed run mask, '
        'index acquisition, loading primer or other sample-specific settings.'))
    g.cover_source_item(SourceCoverage(
        'native_acquisition_mask', 'not applicable',
        reason='Reviewed 2026-12-20: the published Methods (library preparation, data preprocessing), '
               'SI Notes and Supplementary Tables 2 and 10, and the Reporting Summary give no run '
               'mask or index-read settings. The page shows the deposited 60/160 base mates, the '
               'Read 2 UMI start from the Methods, and leaves index reads unassigned; no absence '
               'claim is made.'))
    scope += ['rt_primer', 'rt_anneal_heat', 'anneal_rt_primer', 'rt', 'rt_dntp',
              'rt_buffer', 'rt_rnaseout', 'reverse_transcribe', 'sds_elution', 'sds_heat', 'release_cdna', 'dna_cleanup', 'clean_cdna',
              'cdna_adapter', 'cdna_ligation_incubation', 'postligation_cleanup', 'clean_adapted_cdna_step',
              'pcr_index_mix', 'pcr_index_components', 'pcr_forward', 'pcr_reverse',
              'library_cycle_program',
              'pcr_q5', 'pcr_nucleotides', 'library_pcr']
    g.declare_reviewed_scope(scope,SOURCE)
    return g

def protocol_graph():return graph_for_control('FTO-')

def selftest():
    from checks import Check
    c=Check();p=SitePath('A','A').deaminate_selected_site().copy()
    c('RNA chemistry, complementary first strand and reference-oriented report remain distinct',
      (p.rna_residue,p.first_strand_dna,p.reported_reference_base()),('I','C','G'))
    q=SitePath('m6A','m6A').deaminate_selected_site().copy()
    c('protected m6A path remains chemically methylated after copying',(q.rna_residue,q.reported_reference_base()),('m6A','A'))
    erased=SitePath('m6A','m6A').erase_selected().deaminate_selected_site().copy()
    c('FTO-erased selected m6A is deaminatable while retaining source identity',(erased.original,erased.rna_residue,erased.reported_reference_base()),('m6A','I','G'))
    controlled=graph_for_control('FTO+').materials['deaminated'].chemical_state.selected_site_paths
    c('FTO control distinguishes resistant and erased/deaminated m6A-origin paths',sorted((x.rna_residue,x.fto_erased) for x in controlled if x.original=='m6A'),[('I',True),('m6A',False)])
    c('IVT target control does not invent endogenous methylation',
      [x.original for x in graph_for_control('IVT').materials['bound_rna'].chemical_state.selected_site_paths],['A'])
    c('RNA template is retained in nascent cDNA hybrid',protocol_graph().materials['hybrid'].chemical_state.rna_retained,True)
    from checks import Source, have
    from storage import sources_root
    original=Source(sources_root()/'etam-seq__10.1038+s41587-022-01587-6'/'s41587-022-01587-6_PMC10625715.xml.txt',
                    'accepted-manuscript Methods205/211, doi:10.1038/s41587-022-01587-6')
    if have(c,original,label='accepted-manuscript oligo transcription'):
        text=''.join(original.path.read_text().split())
        for label,sequence in [('RNA adapter',RNA_ADAPTER),('RT primer',RT_PRIMER),('cDNA adapter',CDNA_ADAPTER)]:
            c('source '+label+' sequence/modifications match',sequence in text,True)
    c.report()
if __name__=='__main__':selftest()
