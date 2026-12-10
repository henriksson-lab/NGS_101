"""eTAM-seq selected chemical/copying paths with independent RNA and reported-base identity."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role
import illumina as il
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind, SequencingPlan, SourceClaim, SourceDiscrepancy, SourceItem, Terminal, Disposition
SOURCE='Xiao et al.2023 doi:10.1038/s41587-022-01587-6, accepted manuscript Methods203–211 and publisher SI Note1; final VOR procedure unverified'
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
TITLE = 'eTAM-seq — reverse transcription and cDNA preparation'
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


def pcr_arm_references(retained_ligation=None):
    if retained_ligation is None:
        parts = (*CDNA_FIRST_STRAND, *CDNA_ADAPTER_SEGMENTS)
        block = 'C3 block'
    else:
        strand = retained_ligation.strands['cDNA']
        parts, block = strand.segs, strand.mod3
    template = Construct(parts, name='Selected eTAM-seq adapter-ligated cDNA')
    r2_arm = Construct([Segment('Standard TruSeq R2 region', il.TRUSEQ_READ2)])
    first = PrimerExtension(template, r2_arm, len(CDNA_ADAPTER_BASES),
                            'The standard R2 region pairs to the fixed second-adapter body.',
                            template_mod3=block)
    r1_arm = Construct([Segment('Standard TruSeq R1 region', il.TRUSEQ_READ1)])
    second = PrimerExtension(first.product('Conditional first copy'), r1_arm, len(RT_PRIMER),
                             'The standard R1 region pairs to the copy of the complete RT primer.')
    return first, second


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
                                 f'Fresh deamination buffer with RNase inhibitor for round {number}',
                                 MaterialKind.CONDITION)
        result = graph.product(f'deamination_mixture_{number}' if number < 3 else 'deaminated',
                               f'Bead-bound RNA and soluble reaction companions after round {number}',
                               MaterialKind.MOLECULAR,
                               chemical_state=selected if number == 3 else None)
        graph.react(reaction,f'Deaminate bead-bound RNA in round {number} at {temperature} °C for 1 h',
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
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table
    graph = protocol_graph()
    plan = graph.sequencing['submitted_library']
    states = graph.materials
    precursor = states['primed_rna']
    retained = Workflow(MolecularState(precursor.label, tuple(precursor.state.rows())),
                        track_graph=False)
    for key, action, note in (
        ('hybrid', 'Copy the treated RNA into cDNA',
         'Converted inosine enters the complementary first copy as C. A retained '
         'adenosine can give the RNA-oriented A call.'),
        ('purified_cdna', 'Release and recover the first-strand DNA',
         'The released DNA is separated from the bead-associated template population.'),
        ('adapted_cdna', 'Attach the cDNA adapter carrying the random identifier',
         'Its physical 3′ block stays on the donor strand.'),
        ('submitted_library', 'Copy the adapter-bearing DNA into the sequencing library',
         'The pictured interval is conditional. The native index contacts and run mask remain open.'),
    ):
        material = states[key]
        retained.react(action, material.state.rows(), name=material.label, note=note)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p class="research-notes"><a href="01_etam_seq.html">Research notes and remaining source review</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '60 stored', plan.read_uses['Read 1'], 'not_used'),
            read_spec('Read 2', '160 stored', plan.read_uses['Read 2'], 'extract_then_include'),
        ), 'Stored lengths for the selected HeLa FTO-minus sample. Programmed cycles '
           'and acquired indexes remain open.'),
        '<p>After adapter trimming, the analysis extracts the first six Read 2 bases '
        'as a UMI and uses remaining inserts longer than 39 bases. In RNA orientation, '
        'converted adenosine reads G and retained adenosine reads A.</p>',
        panel(states['submitted_library'].state.rows(), cls='long',
              caption='INFERRED — retained cDNA interval with adapter-derived UMI and unresolved ends'),
        '<h2>From the treated RNA to the retained cDNA library</h2>',
        workflow_panel(retained, cls='long'),
        '<details><summary>Dataset extent and acquisition evidence</summary>',
        info(plan.limitation),
        info('Transcriptome-wide libraries were sequenced on Illumina NovaSeq. '
             f'<a href="{REPORTING_SUMMARY}">Published Reporting Summary</a>.'),
        info('Source: ' + SOURCE + '.'),
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>Full selected preparation and conditional primer contacts</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details></main>',
    ))


def graph_for_control(control):
    if control not in {'FTO-','FTO+','IVT'}:raise ValueError('source controls are FTO-,FTO+,IVT')
    g=ProtocolGraph('eTAM-seq — '+control,authority=SOURCE,representation='published_instance')
    state=SampleState(control,(SitePath('A','A'),) if control=='IVT' else (SitePath('A','A'),SitePath('m6A','m6A')))
    prior=g.input('bound_rna','RNA3′adapter-ligated/biotin-C1 population; '+control+' target (calibration probes separate)',MaterialKind.MOLECULAR,primary=True,chemical_state=state)
    scope=['bound_rna']
    if control=='FTO+':
        fto=g.input('fto','FTO in specified demethylation buffer37°C1h',MaterialKind.CATALYST)
        state=replace(state,selected_site_paths=(*state.selected_site_paths,SitePath('m6A','m6A').erase_selected()))
        treated=g.product('fto_treated','FTO-treated target RNA; residual modification fractions unassigned',MaterialKind.MOLECULAR,chemical_state=state)
        g.react('demethylate','Source FTO control; no complete demethylation asserted',StepKind.CHEMICAL_CONVERSION,
                ((prior,InputRole.TEMPLATE),(fto,InputRole.CATALYST)),(treated,));prior=treated;scope+=['fto','demethylate']
        washed_fto=g.product('fto_washed','RNA after source FTO bead washing',MaterialKind.MOLECULAR,chemical_state=state)
        fto_waste=g.product('fto_waste','FTO wash fractions',MaterialKind.WASTE)
        g.react('wash_fto','Source FTO wash before TadA treatment',StepKind.CLEANUP,((prior,InputRole.TEMPLATE),),(washed_fto,fto_waste));g.discard(fto_waste,'Physical FTO wash reject');prior=washed_fto;scope+=['wash_fto']
    changed,state=deamination_rounds(g,prior,state,scope)
    washed=g.product('washed','washed bead-bound RNA after deamination',MaterialKind.MOLECULAR,chemical_state=state)
    reject=g.product('wash_waste','deamination supernatants and washes',MaterialKind.WASTE)
    g.react('wash','Actual source bead washing; soluble material not automatically waste before separation',StepKind.CLEANUP,
            ((changed,InputRole.TEMPLATE),),(washed,reject));g.discard(reject,'Physical wash fractions');scope+=['wash']
    primer=g.input('rt_primer','source RT primer',MaterialKind.OLIGO,state=Construct([Segment('RT primer',RT_PRIMER)]))
    anneal_heat = g.input('rt_anneal_heat', 'Source annealing at 70 °C for 2 minutes', MaterialKind.CONDITION)
    primed = g.product('primed_rna', 'RNA with annealed RT primer', MaterialKind.MOLECULAR,
                       state=rt_duplex(), chemical_state=state)
    g.react('anneal_rt_primer', 'Anneal primer to the RNA-linked DNA adapter',
            StepKind.HYBRIDIZATION,
            ((washed, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
             (anneal_heat, InputRole.CONDITION)), (primed,))
    rt = g.input('rt', 'Maxima H− RT50°C1h', MaterialKind.CATALYST)
    dntp = g.input('rt_dntp', 'Reverse transcription dNTP substrate; source dose unassigned',
                   MaterialKind.MOLECULAR)
    rt_buffer = g.input('rt_buffer', 'Maxima H− RT buffer with Tris, KCl, MgCl₂ and DTT',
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
    index_source = ('eTAM-seq library preparation names E6440S. NEB instruction manual '
                    'v11.0_6/26 identifies E6441A as the primer-pair plate in this kit. '
                    'The historical version and study well assignment remain open.')
    index_mix = g.input('pcr_index_mix', 'One E6440S premixed dual-index primer pair',
                        MaterialKind.MOLECULAR, source=index_source)
    index_views = []
    for side in ('i5', 'i7'):
        view = Scene()
        identifier = feature('etam.' + side, 'sample_index', 'unknown',
                             note='E6440S dual-index pair; study well unassigned')
        view.strand(side, [role(side + ' index interval', molecular_feature=identifier)],
                    label='E6440S ' + side + ' primer; full order unassigned')
        index_views.append(view)
    forward = g.product('pcr_forward', 'E6440S i5 primer; study order unassigned',
                        MaterialKind.OLIGO, state=index_views[0])
    reverse = g.product('pcr_reverse', 'E6440S i7 primer; study order unassigned',
                        MaterialKind.OLIGO, state=index_views[1])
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
    references = pcr_arm_references(cleaned.state)
    copied = references[-1].product('Conditional copied interval')
    body = tuple(
        Segment('Unknown cDNA interval', 'N' * 24, placeholder=True, inferred=True)
        if segment.placeholder and segment.feature is None else replace(segment, inferred=True)
        for segment in copied
    )
    product = Scene.duplex(body, label='INFERRED — copied reference interval; index ends unassigned')
    umi_id = supplied_adapter.segs[0].feature.id
    umi_index = next(i for i, segment in enumerate(body)
                     if segment.feature and segment.feature.id == umi_id)
    product.junction('top', body[umi_index - 1].name, body[umi_index].name,
                     'Copied cDNA–adapter boundary')
    for side, primer in (('i5', forward), ('i7', reverse)):
        product.strand(side, primer.state.strands[side].segs,
                       label='Source ' + side + ' library identifier; exact member and position open')
    pcr_preparation = deepcopy(product)
    parent = cleaned.state.strands['cDNA']
    pcr_preparation.strand(
        'retained first strand', parent.segs, mod3=parent.mod3,
        label='Original cDNA with C3 block, separate from the newly copied duplex',
    )
    pcr_preparation.junction('retained first strand', retained_cdna.segs[-1].name,
                             supplied_adapter.segs[0].name, 'Original cDNA–adapter seal')
    amplified = g.product('amplified', 'Indexed PCR preparation with one conditional copied interval',
                          MaterialKind.MOLECULAR, state=pcr_preparation, inferred=True)
    cycle_program = g.input('library_cycle_program', 'Typically 10–11 cycles in the accepted manuscript',
                            MaterialKind.CONDITION)
    g.react('library_pcr', 'Amplify the cleaned adapter-ligated cDNA',
            StepKind.PCR, ((cleaned, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                           (reverse, InputRole.STRUCTURAL), (q5, InputRole.CATALYST),
                           (nucleotide, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION),
                           (cycle_program, InputRole.CONDITION)),
            (amplified,),
            geometry=PCRGeometry.unavailable(
                cleaned.state, reason='The cleaned adapter-ligated molecules contain candidate retained arms. '
                'The first reference uses the recovered strand; the other requires its daughter. '
                'Historical E6440S primer orders and native occupancy remain open.'),
            source='eTAM-seq PMC10625715, Methods, library preparation, line 211')
    first_contact, later_contact = references
    primer_limit = ' The historical E6440S primer orders and study well assignment remain open.'
    g.annotate(DetailView(cleaned.id, 'INFERRED — reference contact on the retained first strand',
                          first_contact.statement + primer_limit, state=first_contact.rows()))
    g.annotate(DetailView('library_pcr', 'INFERRED — reference contact after the first copy',
                          later_contact.statement + primer_limit, state=later_contact.rows()))
    finishing_source = 'eTAM-seq PMC10625715, Methods, library preparation, line 211'
    beads = g.input('library_beads', 'AMPure XP A63882', MaterialKind.SELECTION,
                    source=finishing_source)
    library = g.product('clean_library', 'Purified indexed library preparation',
                        MaterialKind.LIBRARY, state=product)
    library_waste = g.product('library_waste', 'Separated AMPure cleanup fractions', MaterialKind.WASTE)
    g.react('library_cleanup', 'Purify library PCR products with AMPure XP', StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (library, library_waste),
            source=finishing_source)
    g.discard(library_waste, 'Source physical AMPure cleanup.')
    g.annotate(DetailView(
        'library_cleanup', 'INFERRED — copied library interval after bead cleanup',
        'The copied duplex remains the selected library view. Recovery of the old '
        'C3-blocked strand and other PCR companions is unassigned.',
        state=product,
    ))
    matched_sample = control == 'FTO-'
    paired_layout = ('Read 1', 'Read 2') if matched_sample else ()
    acquisition_source = (
        'NCBI SRA SRX17085463 identifies paired NovaSeq 6000 acquisition for GSM6463599. '
        if matched_sample else
        'The published Reporting Summary identifies Illumina NovaSeq for this route. '
    )
    submitted = g.product('submitted_library', 'Purified eTAM-seq library submitted for sequencing',
                          MaterialKind.LIBRARY, state=library.state)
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
    from seqprimers import TRUSEQ, feature_spans, locate
    regional_library = Construct(submitted.state.strands['top'].segs,
                                 name='Submitted representative eTAM-seq library interval')
    read1, read2 = TRUSEQ['R1'], TRUSEQ['R2']
    r1_hit = locate(regional_library, read1)
    if r1_hit is None or r1_hit.free5 or r1_hit.reads_from != 'Unknown cDNA interval':
        raise ValueError('The canonical Read 1 reference must face the represented insert')
    local_hit = locate(regional_library, read2)
    if local_hit is None or local_hit.free5:
        raise ValueError('The canonical Read 2 reference should match the retained arm')
    identifier, = feature_spans(regional_library, (read2,), {read2.role: 6})
    if (identifier.feature.id, identifier.cycle_start, identifier.cycle_end) != ('etam_random_identifier', 1, 6):
        raise ValueError('The conditional Read 2 start must match the six-base identifier')
    g.annotate(DetailView(
        submitted.id, 'INFERRED — conditional paired-end entry on the retained library interval',
        'The canonical Read 1 and Read 2 reference primers match the represented library. '
        'Read 1 faces the copied insert. '
        'The computed first six bases are the adapter UMI, consistent with the paper’s '
        'processing. This interval does not assign the actual run primer or cycle mask.',
        state=regional_library,
    ))
    deposited_reads = tuple(
        DepositedReadLayout(
            run, (('Read 1', 60), ('Read 2', 160)),
            'https://www.ncbi.nlm.nih.gov/sra/' + run,
        )
        for run in ('SRR21070405', 'SRR21070406')
    ) if matched_sample else ()
    g.sequence(submitted, SequencingPlan(
        acquired_roles=paired_layout, acquisition='declared' if matched_sample else 'unspecified',
        deposited_reads=deposited_reads,
        read_uses={**({'Read 1': 'Deposited mate. The manuscript analysis uses Read 2.'}
                      if matched_sample else {}),
                   'Read 2': 'Trim adapters, extract the first six bases as a UMI, and analyze '
                             'remaining sequences longer than 39 bases.'},
        limitation=acquisition_source + 'The Reporting Summary assigns MiSeq to the separate '
                   'amplicon deep-sequencing assay. The analysis uses the processed insert length. '
                   'Exact NovaSeq cycles, index acquisitions, historical primer orders and binding sites remain unresolved.'))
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
                               unpaired=(overhang.name,), label="GSM6463599 reported primer")
        g.annotate(DetailView(
            'anneal_rt_primer', 'INFERRED — local contact for the GEO RT-primer order',
            f"The reported alternate primer has a {footprint}-base 3′ match to the printed adapter. "
            "This is a candidate contact for the matched sample. Its native use and copied junction remain open.",
            state=deposit_contact,
        ))
        g.annotate(SourceDiscrepancy(
            'rt_primer', 'HeLa RT primer orders in manuscript and deposit',
            (SourceClaim('Associated manuscript PMC10625715, Methods line 211', RT_PRIMER),
             SourceClaim('Author deposit GSM6463599 / SRX17085463, Construction protocol',
                         DEPOSIT_RT_PRIMER)),
            'Keep the manuscript order in the representative RNA-adapter contact.',
            'The manuscript order provides the modeled 19-base terminal match to the printed ligated adapter.',
            'The exact ordered primer in the deposited replicate and the applicability of the '
            'depositor protocol text remain unresolved.',
            slot=AnnotationSlot.AFTER_WORKFLOW,
        ))
    g.add_source_item(SourceItem(
        'published_library_methods', 'Version-of-record production-library methods',
        'The accepted manuscript specifies 10–11 typical cycles using E6440S, separate '
        'M0544 mix and AMPure recovery. The matching GSM6463599 construction record independently names the same stock families and typical cycle range. The version-of-record production text remains '
        'unverified. Published Reporting Summary acquisition context is independently available.'))
    g.add_source_item(SourceItem(
        'historical_index_primer_orders', 'Historical E6440S ordered primers and actual well',
        'Native PCR contacts require version-matched historical primer orders and study well assignment. '
        'The locally paired references do not establish either. NEB instruction manual '
        'v11.0 (June 2026) covers the E6440S family and a plate format transition. '
        'A 2018 certificate (lot 10014398, specification v1.0) identifies the primer '
        'component as E6441AVIAL, with no ordered individual primer bodies or study well.'))
    g.add_source_item(SourceItem(
        'native_acquisition_mask', 'Native sequencing and index acquisition',
        'The selected HeLa FTO-minus replicate matches GSM6463599 and SRX17085463. '
        'Its released 60/160 base mates do not specify the programmed run mask, '
        'index acquisition, loading primer or other sample-specific settings.'))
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
