"""Published m6A-REF-seq matched FTO/MazF chemistry before historical NR801 kit.

This owner does not inherit MAZTER-seq's adapters, RT or library chemistry.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, oligo, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
import seqprimers as sp
from illumina import P5, P7_RC, TRUSEQ_READ2, TRUSEQ_SMALL_RNA_RA5
from page import head, info
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from protocol_model import molecule, role
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan, DepositedReadLayout)

PAGE_FILE = 'm6a-ref-seq.html'
SOURCE = ('Zhang et al.2019, DOI10.1126/sciadv.aax0250; published Methods '
          'RNA materials and m6A-REF-seq library construction, PMC6609220 JATS139–169')
CONTROL_RNA = 'UUGGUUUUUUUUGGACAUGUAUAUAGU'
PCR_CYCLES = 15
# Reference strip in the published Figure 2B, printed page 3, at 18S A1832.
UPSTREAM_18S = 'AGUCGUA'
DOWNSTREAM_18S = 'ACAAGGUUUCC'
MAZF_ENDS_SOURCE = 'https://takara.co.kr/file/manual/pdf/2415A_DS.v1901Da.pdf'
PNK_SHEET = 'https://cellagentech.com/content/product_files/Vazyme/N102_T4_Polynucleotide_Kinase.pdf'
PNK_MECHANISM = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC3592404/'
HEK293T_REPLICATE_1 = {
    'minus': ('GSM3566973', 'SRR8450805'),
    'plus': ('GSM3566974', 'SRR8450806'),
}
NR801_INDEX_GUIDE = 'https://shop.helicon.ru/upload/iblock/3cc/yzz0oickbhevovv2n0o4urzsms0edfh0/N813.pdf'
SMALL_RNA_PRIMER_SOURCE = 'https://dnatech.ucdavis.edu/faqs/can-i-use-custom-sequencing-primers'
N813_INDEX_1 = 'ATCACG'
NR801_CANDIDATE = 'https://www.lifesct.com/download/Manuals/NR801-VAHTS-Small-RNA-Library-Prep.pdf'


@dataclass(frozen=True)
class RNAHistory:
    """History of a population, not conversion, cleavage or methylation efficiency."""
    fto_exposed: bool = False
    mazf_exposed: bool = False
    end_repaired: bool = False

    def __post_init__(self):
        if self.end_repaired and not self.mazf_exposed:
            raise ValueError('End-repaired endpoint belongs after MazF in this represented route')

    def demethylation_treatment(self):
        if self.mazf_exposed or self.fto_exposed:
            raise ValueError('The represented FTO pretreatment precedes MazF, once')
        return replace(self, fto_exposed=True)

    def mazf_treatment(self):
        if self.mazf_exposed:
            raise ValueError('The represented route has one MazF treatment')
        return replace(self, mazf_exposed=True)

    def repair(self):
        if not self.mazf_exposed or self.end_repaired:
            raise ValueError('The represented end repair follows MazF, once')
        return replace(self, end_repaired=True)

    def scene(self):
        sc = Scene()
        if self.mazf_exposed:
            sc.strand('uncut', [Segment('retained uncut RNA', '[uncut RNA]', placeholder=True)],
                      label='uncut/protected molecules remain')
            sc.strand('left', [Segment('upstream 18S reference window', UPSTREAM_18S)],
                      label='Selected 18S upstream fragment window',
                      mod3='' if self.end_repaired else '2′,3′ cyclic phosphate')
            sc.strand('right', [Segment('downstream 18S reference window', DOWNSTREAM_18S)],
                      label='Selected 18S downstream fragment window',
                      mod5='' if self.end_repaired else 'OH')
            sc.note('right', 'Local window at the first ACA A in published Figure 2B.')
        else:
            sc.strand('rna', [Segment('RNA population', '[RNA population]', placeholder=True)],
                      label='RNA modification states and fractions unassigned')
        first = 'uncut' if self.mazf_exposed else 'rna'
        if self.fto_exposed:
            sc.note(first, 'FTO-treated population; residual m6A/intermediates and conversion fractions unassigned, not assumed fully erased.')
        if self.end_repaired:
            sc.note(first, 'Source T4PNK treatment recorded; exact phosphate/hydroxyl state remains unassembled.')
        return sc

    def rows(self):
        return tuple(self.scene().rows())


def control_oligo():
    """Verbatim unmodified validation control; not inserted into the NGS branch."""
    return oligo('RNA-ACA validation substrate', [Segment('source RNA-ACA', CONTROL_RNA)])


def protocol_graph():
    g = ProtocolGraph('m6A-REF-seq — matched FTO and buffer-control prefixes', authority=SOURCE,
                      representation='published_instance')
    original = RNAHistory()
    mrna = g.input('mrna', 'Source poly(A) RNA; HEK293T Dynabeads purification or purchased tissue mRNA',
                   K.MOLECULAR, primary=True, state=original.rows(), chemical_state=original)
    preheat = g.input('initial_heat', '85°C for 5 min, then ice for 2 min, before FTO pretreatment', K.CONDITION)
    initial = g.product('initial_denatured', 'Initially heat-treated mRNA; post-cooling structure unassigned', K.MOLECULAR,
                        state=original.rows(), chemical_state=original)
    g.react('initial_denature', 'First source heat treatment, before FTO or matched-buffer preparation', S.THERMAL_TREATMENT,
            ((mrna, R.TEMPLATE), (preheat, R.CONDITION)), (initial,))
    control = g.product('control', 'Matched minus-FTO aliquot', K.MOLECULAR, state=original.rows(), chemical_state=original)
    treatment = g.product('treatment', 'Matched plus-FTO aliquot', K.MOLECULAR, state=original.rows(), chemical_state=original)
    g.react('split', 'Allocate source matched FTO and minus-enzyme controls', S.SPLIT,
            ((initial, R.TEMPLATE),), (control, treatment))
    reviewed = ['mrna', 'initial_heat', 'initial_denature', 'split']
    for name, template, exposed in [('minus', control, False), ('plus', treatment, True)]:
        buffer = g.input(name + '_buffer', 'Source Fe(II), alpha-ketoglutarate, ascorbate, RNase inhibitor and Tris reaction buffer', K.CONDITION)
        inputs = [(template, R.TEMPLATE), (buffer, R.CONDITION)]
        history = original
        if exposed:
            enzyme = g.input(name + '_fto', '2.5 µg FTO demethylase; source 100–200 ng mRNA in 20 µL', K.CATALYST)
            inputs.append((enzyme, R.CATALYST))
            history = history.demethylation_treatment()
        treated = g.product(name + '_treated', 'FTO-treated RNA' if exposed else 'Minus-FTO matched-buffer RNA',
                            K.MOLECULAR, state=history.rows(), chemical_state=history)
        g.react(name + '_pretreat', 'Source 3 h at room temperature' if exposed else 'Source matched reaction mixture without FTO protein',
                S.CHEMICAL_CONVERSION if exposed else S.THERMAL_TREATMENT, inputs, (treated,))
        if exposed:
            edta = g.input('plus_fto_edta', 'EDTA for the source FTO reaction stop', K.CONDITION)
            stopped = g.product('plus_fto_stopped', 'EDTA-quenched FTO reaction mixture',
                                K.MOLECULAR, state=treated.state, chemical_state=history)
            g.react('plus_stop_fto', 'Stop the FTO incubation before the second heating',
                    S.QUENCHING, ((treated, R.TEMPLATE), (edta, R.CONDITION)),
                    (stopped,), changes_molecule=False)
            treated = stopped
            reviewed.extend((edta.id, 'plus_stop_fto'))
        heat = g.input(name + '_heat', '85°C for 5 min, ice for 2 min', K.CONDITION)
        heated = g.product(name + '_heated', 'Heat-treated RNA and carried pretreatment mixture', K.MOLECULAR,
                           state=history.rows(), chemical_state=history)
        g.react(name + '_denature', 'Heat both matched samples before MazF', S.THERMAL_TREATMENT,
                ((treated, R.TEMPLATE), (heat, R.CONDITION)), (heated,))
        mazf = g.input(name + '_mazf', '10 U MazF in source buffer, 37°C for 30 min', K.CATALYST)
        history = history.mazf_treatment()
        digested = g.product(name + '_digested', 'RNA fragments plus uncut/protected RNA; no computational filtering yet',
                             K.MOLECULAR, state=history.rows(), chemical_state=history)
        g.react(name + '_digest', 'MazF digest; selected ACA products and uncut molecules represented', S.DIGESTION,
                ((heated, R.TEMPLATE), (mazf, R.CATALYST)), (digested,))

        def clean(identifier, material, state, label, procedure):
            column = g.input(identifier + '_column', 'Zymo RNA Clean & Concentrator-5',
                             K.SELECTION, source=SOURCE)
            purified = g.product(identifier, label, K.MOLECULAR, state=state.rows(), chemical_state=state)
            waste = g.product(identifier + '_waste', 'Physical RNA Clean & Concentrator-5 flowthrough/washes', K.WASTE)
            g.react(identifier + '_cleanup', procedure, S.CLEANUP,
                    ((material, R.TEMPLATE), (column, R.SELECTION)), (purified, waste), source=SOURCE)
            reviewed.append(column.id)
            g.discard(waste, 'Physical purification; exact population partition and quantitative recovery not asserted')
            return purified

        purified = clean(name + '_clean', digested, history, 'Purified fragmented and uncut RNA in the first eluate',
                         'Purify MazF-treated RNA and retain the 20 µL water eluate')
        pnk = g.input(name + '_pnk', 'Vazyme T4 polynucleotide kinase', K.CATALYST)
        pnk_buffer = g.input(name + '_pnk_buffer', 'Source 1× T4 PNK buffer',
                            K.CONDITION, source=SOURCE)
        repair_hold = g.input(name + '_pnk_incubation', '37 °C for 30 min',
                              K.CONDITION, source=SOURCE)
        history = history.repair()
        repaired = g.product(name + '_repaired', 'Source end-repaired RNA; precise termini unassigned', K.MOLECULAR,
                             state=history.rows(), chemical_state=history)
        g.react(name + '_repair', 'Source T4PNK end repair', S.END_REPAIR,
                ((purified, R.TEMPLATE), (pnk, R.CATALYST), (pnk_buffer, R.CONDITION),
                 (repair_hold, R.CONDITION)), (repaired,))
        ready = clean(name + '_ready', repaired, history, 'Purified source RNA ready for historical VAHTS NR801 kit',
                      'Purify the end-treated RNA for concentration measurement')
        add_library_boundary(g, name, ready)
        reviewed.extend(name + suffix for suffix in ['_buffer', '_pretreat', '_heat', '_denature', '_mazf', '_digest', '_clean_cleanup', '_pnk', '_pnk_buffer', '_pnk_incubation', '_repair', '_ready_cleanup'])
        if exposed:
            reviewed.append(name + '_fto')
    g.declare_reviewed_scope(reviewed, SOURCE)
    g.add_source_item(SourceItem(
        'nr801_study_revision', 'Study-specific NR801 revision and indexing stock',
        'The manufacturer overview and v7.1 candidate manual name small-RNA index families N813–N816. '
        'The study specifies fragmented host mRNA with its own urea PAGE workup, '
        'leaving the selected historical kit revision, worked branch and index member unresolved.'))
    g.add_source_item(SourceItem(
        'native_library_occupancy', 'Actual occupied adapters and primer geometry',
        'The named vendor family supports the order of local library operations. It does '
        'not establish native ordered adapter strands, occupied primer sites or read geometry.'))
    return g


def add_library_boundary(graph, arm, recovered):
    qc = replace(recovered, id=arm + '_qubit', label='RNA aliquot for Qubit RNA HS measurement', kind=K.QC)
    measured = replace(recovered, id=arm + '_measured_stock', label='Quantified recovered RNA stock')
    graph.react(arm + '_qubit_allocation', 'Allocate RNA for Qubit measurement',
                S.SPLIT, ((recovered, R.TEMPLATE),), (qc, measured), changes_molecule=False)
    qubit = graph.input(arm + '_qubit_assay', 'Qubit RNA HS Assay Kit', K.CONDITION,
                        source=SOURCE)
    concentration = graph.product(arm + '_rna_concentration', 'Measured RNA concentration', K.CONDITION)
    assayed = graph.product(arm + '_qubit_assayed', 'RNA aliquot after concentration measurement',
                            K.QC, state=qc.state, chemical_state=qc.chemical_state)
    graph.react(arm + '_qubit_measure', 'Measure the concentration of the analytical RNA aliquot',
                S.GENERIC, ((qc, R.TEMPLATE), (qubit, R.CONDITION)), (concentration, assayed),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Assayed material remains outside the library input.'))
    graph.declare_reviewed_scope((qubit.id, arm + '_qubit_measure'), SOURCE)

    kit_input_source = 'Published PMC6609220, Materials and Methods, m6A-REF-seq library preparation'
    kit_rna = replace(measured, id=arm + '_kit_rna',
                      label='10 ng of fragmented mRNA for the study VAHTS NR801 kit',
                      state=measured.chemical_state.scene(), source=kit_input_source)
    remainder = replace(measured, id=arm + '_rna_remainder', label='Untransferred quantified RNA')
    graph.react(arm + '_kit_allocation', 'Select 10 ng for NR801',
                S.SPLIT, ((measured, R.TEMPLATE), (concentration, R.CONDITION)),
                (kit_rna, remainder), changes_molecule=False, source=kit_input_source)
    graph.declare_reviewed_scope((arm + '_kit_allocation', kit_rna.id), kit_input_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'Amount and fate unassigned.'))

    guide = 'Vazyme NR801 Version 7.1 §§8-1–8-5; historical comparator'
    current = kit_rna
    inventory = []
    for end, name in (('3′', 'rl3'), ('5′', 'rl5')):
        adapter_region = role(name.upper() + ' order unresolved', inferred=True)
        adapter_view = Scene()
        adapter_view.strand(name, [adapter_region], mod5='App' if name == 'rl3' else '')
        adapter = graph.input(arm + '_' + name, 'Guide ' + name.upper() + ' adapter',
                              K.ADAPTER, state=adapter_view, inferred=True, source=guide)
        if name == 'rl3':
            heat = graph.input(arm + '_rl3_heat', 'Guide 70 °C heating and immediate chilling',
                               K.CONDITION, inferred=True, source=guide)
            heated = graph.product(arm + '_heated_rl3_rna', 'RNA in the co-heated RL3 preparation',
                                   K.MOLECULAR, state=current.state, inferred=True)
            carried = graph.product(arm + '_heated_rl3_adapter', 'Same RL3 donor after co-heating',
                                    K.ADAPTER, state=adapter.state, inferred=True, source=guide)
            operation = arm + '_heat_rl3_rna'
            graph.react(operation, 'INFERRED — heat RL3 with the RNA before adding ligation reagents',
                        S.THERMAL_TREATMENT,
                        ((current, R.TEMPLATE), (adapter, R.STRUCTURAL), (heat, R.CONDITION)),
                        (heated, carried), source=guide)
            inventory.extend((adapter.id, heat.id, operation))
            current, adapter = heated, carried
        if name == 'rl5':
            heat = graph.input(arm + '_rl5_heat', 'Separate RL5 heat and immediate cooling',
                               K.CONDITION, source=guide)
            denatured_adapter = graph.product(arm + '_denatured_rl5', 'Guide RL5 after denaturation',
                                             K.ADAPTER, state=adapter.state, inferred=True)
            operation = arm + '_denature_rl5'
            graph.react(operation, 'INFERRED — heat and chill RL5 separately before ligation',
                        S.THERMAL_TREATMENT, ((adapter, R.TEMPLATE), (heat, R.CONDITION)),
                        (denatured_adapter,), source=guide)
            inventory.extend((adapter.id, heat.id, operation))
            adapter = denatured_adapter
        ligase = graph.input(arm + '_' + name + '_ligase', 'Guide ' + name.upper() + ' enzyme mix',
                             K.CATALYST, inferred=True, source=guide)
        buffer = graph.input(arm + '_' + name + '_buffer', 'Guide ' + name.upper() + ' buffer',
                             K.CONDITION, inferred=True, source=guide)
        regions = [role('selected RNA fragment'), role('3′ adapter region', inferred=True)]
        junctions = [(regions[0].name, regions[1].name, 'inferred 3′ adapter junction')]
        if name == 'rl5':
            regions.insert(0, role('5′ adapter region', inferred=True))
            junctions.insert(0, (regions[0].name, regions[1].name, 'inferred 5′ adapter junction'))
        product = graph.product(arm + '_' + name + '_joined', end + '-adapted RNA preparation',
                                K.MOLECULAR, state=molecule(end + '-adapted RNA', regions,
                                                           junctions=tuple(junctions)),
                                inferred=True)
        operation = arm + '_ligate_' + name
        limitation = 'Exact study adapter chemistry and occupied junction remain open.'
        if name == 'rl3':
            limitation += (' Version 7.1 uses preadenylated RL3 at an eligible RNA 3′ hydroxyl. '
                           'The actual post-PNK population does not establish an eligible terminus.')
        inputs = ((current, R.TEMPLATE), (adapter, R.STRUCTURAL),
                  (ligase, R.CATALYST), (buffer, R.CONDITION))
        outputs = (product,)
        if name == 'rl5':
            carried_primer = graph.product(arm + '_carried_rt_primer',
                                           'RT primer retained through 5′ adapter ligation',
                                           K.OLIGO, inferred=True, source=guide)
            inputs += ((retained_primer, R.STRUCTURAL),)
            outputs += (carried_primer,)
        graph.react(operation, 'INFERRED — attach the ' + end + ' RNA adapter', S.LIGATION,
                    inputs, outputs, geometry=AdapterLigationGeometry.unavailable(
                        limitation, current.state, adapter.state), source=guide)
        inventory.extend((adapter.id, ligase.id, buffer.id, operation))
        current = product
        if name == 'rl3':
            rt_primer = graph.input(arm + '_rt_primer', 'Guide RT primer',
                                    K.OLIGO, inferred=True, source=guide)
            primed = graph.product(arm + '_primed_rna', 'RNA and the retained RT primer',
                                   K.MOLECULAR, state=current.state, inferred=True)
            retained_primer = graph.product(arm + '_retained_rt_primer',
                                            'Previously added RT primer in the same tube',
                                            K.OLIGO, inferred=True)
            operation = arm + '_add_rt_primer'
            graph.react(operation, 'INFERRED — add RT primer before 5′ adapter ligation',
                        S.GENERIC, ((current, R.TEMPLATE), (rt_primer, R.STRUCTURAL)),
                        (primed, retained_primer), changes_molecule=False, source=guide)
            inventory.extend((rt_primer.id, operation))
            current = primed
    rt = graph.input(arm + '_rt_mix', 'Guide reverse transcription enzyme mix',
                     K.CATALYST, inferred=True, source=guide)
    rt_buffer = graph.input(arm + '_rt_buffer', 'Separate guide RT buffer',
                            K.CONDITION, inferred=True, source=guide)
    retained_insert = Segment('RNA-derived DNA interval', 'X' * 24, placeholder=True,
                              inferred=True, note='Representative interval; actual length unassigned.')
    cdna_view = molecule('Selected first-strand cDNA', (role('RT-derived region'),
                          retained_insert, role('opposite adapter-derived region')))
    cdna = graph.product(arm + '_cdna', 'cDNA with companion RNA and reagents',
                         K.MOLECULAR, state=cdna_view, inferred=True)
    graph.react(arm + '_rt', 'INFERRED — copy adapter-bearing RNA from its retained primer',
                S.REVERSE_TRANSCRIPTION, ((current, R.TEMPLATE), (carried_primer, R.STRUCTURAL), (rt, R.CATALYST),
                                           (rt_buffer, R.CONDITION)),
                (cdna,), source=guide)
    forward = graph.input(arm + '_pcr_forward', 'Guide universal PCR primer', K.OLIGO,
                          inferred=True, source=guide)
    reverse = graph.input(arm + '_pcr_index', 'Guide indexed PCR primer', K.OLIGO,
                          inferred=True, source=guide)
    mix = graph.input(arm + '_pcr_mix', 'Guide amplification mix', K.CATALYST,
                      inferred=True, source=guide)
    left = role('unassigned indexed library end A')
    right = role('unassigned indexed library end B')
    amplified_duplex = Scene.duplex(
        [left, retained_insert, right],
        label='Selected PCR library duplex with retained RNA-derived interval',
        unpaired=(left.name + "'", right.name + "'"),
    )
    pcr_mixture = MolecularState(
        'Amplified duplex and possible co-carried first-strand preparation',
        tuple(amplified_duplex.rows()) + tuple(cdna.state.rows()),
    )
    library = graph.product(arm + '_amplified', 'Source amplified DNA library', K.LIBRARY,
                            state=pcr_mixture)
    graph.react(arm + '_library_prep', f'Amplify the library for {PCR_CYCLES} cycles', S.PCR,
                ((cdna, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (mix, R.CATALYST)), (library,), geometry=PCRGeometry.unavailable(
                    cdna.state, reason='The library PCR starts from cDNA copied from the adapted RNA by the retained RT primer. '
                                      'The reviewed guide identifies primer roles, but the study-selected '
                                      'kit orders and founding contacts remain open.'), source=guide)
    graph.declare_reviewed_scope(
        [*inventory, rt.id, rt_buffer.id, arm + '_rt', forward.id, reverse.id, mix.id, arm + '_library_prep'],
        guide)

    denatured_view = Scene()
    denatured_view.strand('selected library strand', amplified_duplex.strands['top'].segs,
                          label='Selected library strand, sequence and pairing after recovery unassigned')
    retained = graph.product(arm + '_library', 'Gel-purified DNA library', K.LIBRARY,
                             state=denatured_view)
    rejected = graph.product(arm + '_excluded', 'Material excluded by gel purification', K.WASTE)
    gel = graph.input(arm + '_gel', '8% urea PAGE in 0.5× TBE', K.SELECTION)
    band = graph.product(arm + '_selected_gel', 'Selected DNA-bearing region of the urea PAGE gel',
                         K.MOLECULAR,state=denatured_view)
    graph.react(arm + '_select_library_gel', 'Separate the retained library band on urea PAGE',
                S.SELECTION, ((library, R.TEMPLATE), (gel, R.SELECTION)), (band, rejected),
                changes_molecule=False, source=SOURCE)
    spent_gel = graph.product(arm + '_spent_gel', 'Gel matrix remaining after library recovery', K.WASTE)
    graph.react(arm + '_purify_library', 'Recover the sequencing library DNA from the selected gel',
                S.CLEANUP, ((band, R.TEMPLATE),), (retained, spent_gel),
                source=SOURCE)
    graph.discard(spent_gel, 'Separated gel matrix. The study range and recovery workup remain open.')
    graph.discard(rejected, 'Excluded by gel purification; recovery and size range unassigned.')
    loading = graph.product(arm + '_loading', 'HiSeq X10 loading contribution', K.LIBRARY,
                            state=retained.state)
    sample, run = HEK293T_REPLICATE_1[arm]
    run_source = f'Study HEK293T replicate 1 deposit {sample}, run {run}'
    device = graph.input(arm + '_hiseq', 'Illumina HiSeq X Ten', K.CONDITION,
                         source=run_source)
    graph.react(arm + '_submit_library', 'Submit the gel-recovered library for paired acquisition',
                S.GENERIC, ((retained, R.TEMPLATE), (device, R.CONDITION)), (loading,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((device.id, arm + '_submit_library', loading.id), run_source)
    graph.sequence(loading, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=(DepositedReadLayout(
            run, (('Read 1', 150), ('Read 2', 150)), f'https://www.ncbi.nlm.nih.gov/sra/{run}'
        ),),
        read_uses={mate: 'Locate cut ends and intact internal ACA sites in the aligned RNA interval.'
                   for mate in ('Read 1', 'Read 2')},
        limitation=f'HEK293T replicate 1 ({sample}, {run}) has two 150-base deposited mates '
                   'on HiSeq X Ten. Run-cycle settings, loaded primer contacts and index '
                   'acquisition remain open.',
    ))
    graph.declare_reviewed_scope(
        [arm + '_' + suffix for suffix in (
            'qubit_allocation', 'gel', 'select_library_gel',
            'purify_library',
        )], SOURCE,
    )


def pnk_reference_panel():
    """Compare terminal changes for selected fragments under stated conditions."""
    before = Scene()
    after = Scene()
    upstream = [Segment('Published upstream 18S window', UPSTREAM_18S)]
    downstream = [Segment('Published downstream 18S window', DOWNSTREAM_18S)]
    before.strand('upstream', upstream, mod3='2′,3′ cyclic phosphate')
    before.strand('downstream', downstream, mod5='OH')
    after.strand('upstream', upstream, mod3='OH')
    after.note('upstream', '3′ OH if cyclic phosphate hydrolysis and dephosphorylation proceed.')
    after.strand('downstream', downstream, mod5='phosphate')
    after.note('downstream', '5′ phosphate if a phosphate donor such as ATP is available and kinase acts.')
    workflow = Workflow(MolecularState('Reference fragments immediately after selected cleavage',
                                       tuple(before.rows())), track_graph=False)
    workflow.react('INFERRED — conditional T4 PNK end healing', after.rows(),
                   name='Possible healed ends on selected reference fragments',
                   note='The 18S windows illustrate local chemistry. The study reaction’s ATP '
                        'supply and exact enzyme stock are unresolved.')
    return workflow_panel(workflow, caption='Conditional T4 PNK reference')

def nr801_rl3_reference_panel():
    """Local positive end chemistry in the candidate guide's section 7."""
    insert = role('Guide RNA with an eligible 3′ hydroxyl')
    adapter = Segment('RL3 pairing region', 'XXXXXXXX', placeholder=True, inferred=True,
                      note='Schematic span; ordered bases and length remain unassigned.')
    before = Scene()
    before.strand('RNA', [insert], mod3='OH')
    before.strand('RL3', [adapter], mod5='App')
    before.ligation_end('RNA', insert.name, kind='single-strand', polarity='3-prime',
                        owner='substrate', text='Eligible RNA 3′ hydroxyl')
    before.ligation_end('RL3', adapter.name, kind='single-strand', polarity='5-prime',
                        owner='adapter', text='Preadenylated RL3 5′ end')
    after = Scene()
    after.strand('3′ adapted RNA', [insert, adapter])
    after.junction('3′ adapted RNA', insert.name, adapter.name, 'sealed RNA–RL3 junction')
    workflow = Workflow(MolecularState('Candidate guide’s ligation-ready strands',
                                       tuple(before.rows())), track_graph=False)
    workflow.react('INFERRED — conditional ligation to preadenylated RL3', after.rows(),
                   name='Candidate guide’s 3′ adapted RNA',
                   note='Section 7 depicts App on RL3. The study kit revision, actual post-PNK '
                        'ends, occupied junction and complete RL3 order remain unresolved.')
    primer_bound = Scene()
    primer_bound.strand('3′ adapted RNA', [insert, adapter])
    primer_side = Segment('Guide RT-primer contact', 'XXXXXXXX', placeholder=True, inferred=True)
    primer_bound.anneal('RT primer', [primer_side], to='3′ adapted RNA',
                        pair=(primer_side.name, adapter.name),
                        label='INFERRED — RT primer facing the RNA insert')
    workflow.react('INFERRED — add the RT primer at the RL3 end', primer_bound.rows(),
                   name='Candidate guide’s primed RNA',
                   note='FAQ 3 locates the RT-primer contact on RL3 and places primer '
                        'addition before RL5 ligation. Pairing span and actual study stock remain open.')
    return workflow_panel(workflow, caption='NR801 Version 7.1 RL3 ligation and RT-primer reference')


def nr801_library_reference(insert=None):
    """Library reference cross-checked against the NR801 FAQ and N813 guide."""
    parts = [
        Segment('P5', P5),
        Segment('5′ small RNA adapter-derived region', TRUSEQ_SMALL_RNA_RA5),
        insert or Segment('variable insert', 'N' * 24, placeholder=True,
                          note='Schematic insert width'),
        Segment('3′ adapter-derived region', revcomp(TRUSEQ_READ2)),
        Segment('N813 example index 1', N813_INDEX_1,
                feature=feature('nr801_n813_example_index', 'sample_index', 'fixed')),
        Segment('P7 complement', P7_RC),
    ]
    return Construct(parts, name='NR801 reference library with N813 example index 1')


def render_page():
    from protocol_views import deposited_read_layouts

    g = protocol_graph()
    reference = nr801_library_reference()
    r1 = P5[-8:] + TRUSEQ_SMALL_RNA_RA5
    primers = (
        sp.custom('Read 1', 'TruSeq Small RNA Read 1 reference', r1,
                  SMALL_RNA_PRIMER_SOURCE, min_anneal=len(r1)),
        *(replace(sp.TRUSEQ[role], min_anneal=len(sp.TRUSEQ[role].seq)) for role in ('I1', 'R2')),
    )
    primer_reference = sp.section(
        reference, primers, heading='INFERRED — candidate NR801 primer contacts',
        intro='These reference primers pair across their full lengths on the manufacturer’s '
              'library architecture. The study’s loaded primers and index acquisition remain open.',
        required_roles=tuple(primer.role for primer in primers), show_read_content=False,
    )
    minus = g.sequencing['minus_loading']
    retained = Workflow(MolecularState('Matched minus-FTO RNA',
                                       g.materials['minus_heated'].state), track_graph=False)
    for key, title, caption in (
        ('minus_digested', 'Split RNA at susceptible ACA sites',
         'Figure 2B gives a reference cleavage window. The selected RNA pool can also contain uncut intervals.'),
        ('minus_repaired', 'Prepare the recovered RNA ends for ligation',
         'End treatment precedes the library preparation. The post-treatment termini remain open.'),
        ('minus_rl5_joined', 'INFERRED — attach RNA library adapters',
         'The guide supports the order of the adapter additions. Occupied study junctions remain open.'),
        ('minus_cdna', 'INFERRED — copy the adapter-bearing RNA',
         'The first strand retains the RNA-derived interval. Its exact adapter-derived ends remain open.'),
        ('minus_amplified', 'Amplify the cDNA library',
         'The study reports amplification. Primer binding and complete library ends remain open.'),
        ('minus_loading', 'Recover the sequencing library from the selected gel band',
         'The represented strand retains its RNA-derived interval. The study library index remains open.'),
    ):
        output = g.materials[key]
        rows = output.state
        if isinstance(rows, (Scene, MolecularState)):
            rows = rows.rows() if isinstance(rows, Scene) else rows.rows
        retained.react(title, rows, name=output.label, note=caption)
    return ('<!doctype html><html lang="en">' + head('m6A-REF-seq — source-limited prefixes') +
            '<main class="wrap"><h1>m6A-REF-seq</h1>' +
            '<p><a href="01_m6a-ref-seq.html">Research notes</a></p>' +
            '<h2 id="sequencing-readout">Sequencing readout</h2>' +
            '<p>MazF cleavage creates RNA fragments that begin at susceptible ACA sites. '
            'The aligned reads distinguish a terminal ACA from an intact internal ACA. '
            'The study compares these observations in matched samples with and without FTO. '
            'A protected internal ACA supplies candidate evidence of m6A.</p>' +
            sp.read_spec_table(
                (sp.read_spec(read, f'{length} stored', minus.read_uses[read], 'include')
                 for read, length in minus.deposited_reads[0].reads),
                'Both matched HEK293T replicate 1 archives store fixed paired 150-base reads. '
                'Instrument cycles, primer contacts and index acquisition remain open.') +
            info('The study starts with purified mRNA. The 18S rRNA sequence in the cleavage '
                 'view comes from the Figure 2B reference window. The study-selected NR801 '
                 'revision, oligos and read geometry remain unresolved.') +
            '<h2>Minus-FTO library preparation</h2>' +
            workflow_panel(retained) +
            '<details><summary>Full minus-FTO library preparation</summary>' +
            workflow_panel(workflow_from_protocol_graph(g, 'minus_loading')) +
            '</details><details><summary>Matched plus-FTO library preparation</summary>' +
            workflow_panel(workflow_from_protocol_graph(g, 'plus_loading')) +
            '</details><details><summary>Matched HEK293T run records</summary>' +
            deposited_read_layouts(g.sequencing['minus_loading'], 'Minus FTO') +
            deposited_read_layouts(g.sequencing['plus_loading'], 'Plus FTO') +
            '</details><details><summary>Historical kit and enzyme references</summary>' +
            f'<p><a href="{MAZF_ENDS_SOURCE}">MazF terminal chemistry</a> · '
            f'<a href="{NR801_CANDIDATE}">NR801 candidate manual</a></p>' +
            '<h2>Conditional T4 PNK reference</h2>' + pnk_reference_panel() +
            f'<p><a href="{PNK_SHEET}">Vazyme N102 v21.1 sheet</a> · '
            f'<a href="{PNK_MECHANISM}">T4 PNK cyclic phosphate mechanism</a></p>' +
            '<h2>NR801 Version 7.1 reference ligation</h2>' + nr801_rl3_reference_panel() +
            '<h2>NR801 Version 7.1 reference library</h2>' +
            panel(Scene.duplex(list(reference), label=reference.name).rows(),
                  caption='Manufacturer FAQ 1 and a representative N813 guide index. The '
                          'study index and kit revision remain open.') +
            f'<p><a href="{NR801_INDEX_GUIDE}">Vazyme N813 index guide v8.1</a></p>' +
            primer_reference + '</details></main></html>')


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    source = Source(sources_root() / HERE.parent.name / 'sciadv.aax0250_PMC6609220.xml.txt',
                    'Published RNA materials, RNA-ACA control')
    if have(c, source, label='m6A-REF source control'):
        c('validation RNA-ACA is transcribed from its own original', CONTROL_RNA in source.path.read_text(), True)
    treated = RNAHistory().demethylation_treatment().mazf_treatment().repair()
    c('FTO history remains attached through digestion/repair', treated.fto_exposed, True)
    c('matched minus-enzyme route is not silently demethylated', RNAHistory().mazf_treatment().repair().fto_exposed, False)
    for label, operation in [('repair before digest', lambda: RNAHistory().repair()),
                             ('FTO after MazF', lambda: RNAHistory().mazf_treatment().demethylation_treatment()),
                             ('repeat MazF', lambda: RNAHistory().mazf_treatment().mazf_treatment())]:
        try:
            operation()
        except ValueError:
            rejected = True
        else:
            rejected = False
        c('represented route rejects ' + label, rejected, True)
    graph = protocol_graph()
    c('unreviewed historical kit blocks finished publication', graph.publishable, False)
    c('The example vendor index is absent from both native loading states',
      tuple(tuple(graph.materials[arm + '_loading'].state.strands) for arm in ('minus', 'plus')),
      (('selected library strand',), ('selected library strand',)))
    c.report()


if __name__ == '__main__':
    selftest()
