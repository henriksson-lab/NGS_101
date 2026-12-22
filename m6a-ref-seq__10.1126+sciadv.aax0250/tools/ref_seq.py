"""Published m6A-REF-seq matched FTO/MazF chemistry before historical NR801 kit.

This owner does not inherit MAZTER-seq's adapters, RT or library chemistry.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, oligo, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
import seqprimers as sp
from illumina import P5, P7, P7_RC, TRUSEQ_READ2, TRUSEQ_SMALL_RNA_RA5
from page import head, info
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import molecule, role
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SourceItem, SourceCoverage,
                            SequencingPlan, DepositedReadLayout, DetailView, AnnotationSlot)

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
        'nr801_study_revision', 'Study-named VAHTS Small RNA Library Prep Kit (NR801) chemistry',
        'The study names NR801 without a revision or index member. Version 7.1 §7, §§8-1–8-5 and '
        'FAQs 1 and 3 give the adapter order, RT-primer placement and final library; the N813 '
        'Version 8.1 guide prints the same library map and the 48 six-base indices.'))
    g.cover_source_item(SourceCoverage('nr801_study_revision', 'modelled', 'minus_rt'))
    g.add_source_item(SourceItem(
        'native_library_occupancy', 'Adapter-derived library ends and primer contacts',
        'Both vendor documents print P5, the 5′ small-RNA adapter interval, the insert, the '
        'Read 2 interval, a six-base index and P7. Exact RL3/RL5/primer orders and the study '
        'index member are not printed; the drawn orders are inferred from that library map.'))
    g.cover_source_item(SourceCoverage('native_library_occupancy', 'modelled', 'minus_loading'))
    return g.require_publishable()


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

    guide = KIT_SOURCE
    kit_view = selected_fragment_scene()
    current = kit_rna
    inventory = []

    # 3′ adapter: preadenylated RL3 joins the healed RNA 3′ hydroxyl (§7, §8-1).
    rl3_view = Scene()
    rl3_view.strand('RL3', [rl3_segment()], mod5='App')
    rl3_view.ligation_end('RL3', RL3_NAME, kind='single-strand', polarity='5-prime',
                          owner='adapter', text='Preadenylated RL3 5′ end')
    rl3 = graph.input(arm + '_rl3', 'Kit RL3 3′ adapter (preadenylated)', K.ADAPTER,
                      state=rl3_view, inferred=True, source=guide)
    rl3_heat = graph.input(arm + '_rl3_heat', '70 °C for 2 min, then ice', K.CONDITION,
                           inferred=True, source=guide)
    heated = graph.product(arm + '_heated_rl3_rna', 'RNA in the co-heated RL3 preparation',
                           K.MOLECULAR, state=current.state, inferred=True)
    carried = graph.product(arm + '_heated_rl3_adapter', 'Same RL3 donor after co-heating',
                            K.ADAPTER, state=rl3_view, inferred=True, source=guide)
    graph.react(arm + '_heat_rl3_rna', 'INFERRED — heat RL3 with the RNA before ligation',
                S.THERMAL_TREATMENT,
                ((current, R.TEMPLATE), (rl3, R.STRUCTURAL), (rl3_heat, R.CONDITION)),
                (heated, carried), source=guide)
    rl3_ligase = graph.input(arm + '_rl3_ligase', 'Kit RL3 enzyme mix', K.CATALYST,
                             inferred=True, source=guide)
    rl3_buffer = graph.input(arm + '_rl3_buffer', 'Kit RL3 buffer', K.CONDITION,
                             inferred=True, source=guide)
    rl3_joined = graph.product(arm + '_rl3_joined', '3′-adapted RNA fragment', K.MOLECULAR,
                               state=adapted_scene(rl5=False), inferred=True, source=guide)
    graph.react(arm + '_ligate_rl3', 'INFERRED — attach RL3 to the RNA 3′ end', S.LIGATION,
                ((heated, R.TEMPLATE), (carried, R.STRUCTURAL), (rl3_ligase, R.CATALYST),
                 (rl3_buffer, R.CONDITION)), (rl3_joined,),
                geometry=AdapterLigationGeometry.known(
                    'single-strand', rl3_view, kit_view,
                    statement='Kit §7 draws App on RL3 joining the RNA 3′ end. Only fragments '
                              'whose 3′ end was healed to a hydroxyl can ligate; the RL3 bases '
                              'are the vendor library-map interval next to the insert.'),
                source=guide)
    inventory += [rl3.id, rl3_heat.id, arm + '_heat_rl3_rna', rl3_ligase.id, rl3_buffer.id,
                  arm + '_ligate_rl3']

    # RT primer is added before RL5 ligation and pairs with RL3 (FAQ 3).
    primer_view = Scene()
    primer_view.strand('RT primer', [rt_primer_segment()])
    rt_primer = graph.input(arm + '_rt_primer', 'Kit RT primer (pairs with RL3)', K.OLIGO,
                            state=primer_view, inferred=True, source=guide)
    primed = graph.product(arm + '_primed_rna', 'RL3-adapted RNA with the RT primer bound',
                           K.MOLECULAR, state=adapted_scene(rl5=False, primer=True),
                           inferred=True, source=guide)
    retained_primer = graph.product(arm + '_retained_rt_primer',
                                    'RT primer carried in the same tube', K.OLIGO,
                                    state=primer_view, inferred=True)
    graph.react(arm + '_add_rt_primer', 'INFERRED — pair the RT primer with RL3', S.HYBRIDIZATION,
                ((rl3_joined, R.TEMPLATE), (rt_primer, R.STRUCTURAL)),
                (primed, retained_primer), source=guide)
    inventory += [rt_primer.id, arm + '_add_rt_primer']

    # 5′ adapter: denatured RNA RL5 joins the RNA 5′ phosphate (§8-3).
    rl5_view = Scene()
    rl5_view.strand('RL5', [rl5_segment()], mod3='OH')
    rl5_view.ligation_end('RL5', RL5_NAME, kind='single-strand', polarity='3-prime',
                          owner='adapter', text='RL5 3′ hydroxyl')
    rl5 = graph.input(arm + '_rl5', 'Kit RL5 5′ RNA adapter', K.ADAPTER, state=rl5_view,
                      inferred=True, source=guide)
    rl5_heat = graph.input(arm + '_rl5_heat', '70 °C for 2 min, then ice', K.CONDITION,
                           source=guide)
    denatured_rl5 = graph.product(arm + '_denatured_rl5', 'RL5 after separate denaturation',
                                  K.ADAPTER, state=rl5_view, inferred=True)
    graph.react(arm + '_denature_rl5', 'INFERRED — denature RL5 separately before ligation',
                S.THERMAL_TREATMENT, ((rl5, R.TEMPLATE), (rl5_heat, R.CONDITION)),
                (denatured_rl5,), source=guide)
    rl5_ligase = graph.input(arm + '_rl5_ligase', 'Kit RL5 enzyme mix', K.CATALYST,
                             inferred=True, source=guide)
    rl5_buffer = graph.input(arm + '_rl5_buffer', 'Kit RL5 buffer', K.CONDITION,
                             inferred=True, source=guide)
    rl5_joined = graph.product(arm + '_rl5_joined', 'RNA with both adapters and bound RT primer',
                               K.MOLECULAR, state=adapted_scene(rl5=True, primer=True),
                               inferred=True, source=guide)
    carried_primer = graph.product(arm + '_carried_rt_primer',
                                   'RT primer retained through 5′ adapter ligation',
                                   K.OLIGO, state=primer_view, inferred=True, source=guide)
    substrate_end = adapted_scene(rl5=False)
    substrate_end.ligation_end('RNA', WINDOW_NAME, kind='single-strand', polarity='5-prime',
                               owner='substrate', text='Kinase-phosphorylated RNA 5′ end')
    graph.react(arm + '_ligate_rl5', 'INFERRED — attach RL5 to the RNA 5′ end', S.LIGATION,
                ((primed, R.TEMPLATE), (denatured_rl5, R.STRUCTURAL), (rl5_ligase, R.CATALYST),
                 (rl5_buffer, R.CONDITION), (retained_primer, R.STRUCTURAL)),
                (rl5_joined, carried_primer),
                geometry=AdapterLigationGeometry.known(
                    'single-strand', rl5_view, substrate_end,
                    statement='Kit §7 joins the RNA RL5 adapter to the RNA 5′ end after RL3 '
                              'ligation. The 5′ phosphate is the T4 PNK product the study '
                              'treatment supplies; RL5 bases are the library-map interval.'),
                source=guide)
    inventory += [rl5.id, rl5_heat.id, arm + '_denature_rl5', rl5_ligase.id, rl5_buffer.id,
                  arm + '_ligate_rl5']

    rt = graph.input(arm + '_rt_mix', 'Kit reverse transcription enzyme mix',
                     K.CATALYST, inferred=True, source=guide)
    rt_buffer = graph.input(arm + '_rt_buffer', 'Kit RT buffer', K.CONDITION,
                            inferred=True, source=guide)
    cdna = graph.product(arm + '_cdna', 'First-strand cDNA on the adapted RNA', K.MOLECULAR,
                         state=cdna_scene(), inferred=True, source=guide)
    graph.react(arm + '_rt', 'INFERRED — copy the adapted RNA from the RT primer',
                S.REVERSE_TRANSCRIPTION, ((rl5_joined, R.TEMPLATE), (carried_primer, R.STRUCTURAL),
                                          (rt, R.CATALYST), (rt_buffer, R.CONDITION)),
                (cdna,), source=guide)

    first, second = primer_extensions()
    mix = graph.input(arm + '_pcr_mix', 'Kit amplification mix', K.CATALYST,
                      inferred=True, source=guide)
    forward = graph.input(arm + '_pcr_forward', 'N813 universal primer (P5 tail on RL5)',
                          K.OLIGO, state=first.primer, inferred=True, source=INDEX_SOURCE)
    reverse = graph.input(arm + '_pcr_index', 'N813–N816 index primer family (P7 tail, six-base index)',
                          K.OLIGO, state=second.primer, inferred=True, source=INDEX_SOURCE)
    cycles = graph.input(arm + '_pcr_cycles', f'{PCR_CYCLES} PCR cycles', K.CONDITION, source=SOURCE)
    library = graph.product(arm + '_amplified', 'Indexed small-RNA library duplex', K.LIBRARY,
                            state=library_scene(), inferred=True, source=INDEX_SOURCE)
    graph.react(arm + '_library_prep', 'Amplify the cDNA into the indexed library', S.PCR,
                ((cdna, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (mix, R.CATALYST), (cycles, R.CONDITION)), (library,),
                geometry=StrandPCRGeometry(
                    cdna.state, (PCRStrandContact('cDNA', forward.id, first.primer,
                                                  first.anneal_nt),),
                    'The universal primer pairs with the RL5 complement at the cDNA 3′ end. '
                    'The index primer pairs with the copied RL3 interval on the universal '
                    'daughter. Primer orders follow the vendor library map; the study index '
                    'member is unreported.'),
                source=INDEX_SOURCE)
    graph.annotate(DetailView(arm + '_library_prep', 'Index-primer contact on the universal daughter',
                              second.statement, state=second.rows()))
    graph.declare_reviewed_scope(
        [*inventory, rt.id, rt_buffer.id, arm + '_rt', forward.id, reverse.id, mix.id,
         cycles.id, arm + '_library_prep'], guide)

    retained = graph.product(arm + '_library', 'Gel-purified indexed library', K.LIBRARY,
                             state=library_scene(), inferred=True, source=INDEX_SOURCE)
    rejected = graph.product(arm + '_excluded', 'Material excluded by gel purification', K.WASTE)
    gel = graph.input(arm + '_gel', '8% urea PAGE in 0.5× TBE', K.SELECTION)
    band = graph.product(arm + '_selected_gel', 'Selected library band in the urea PAGE gel',
                         K.MOLECULAR, state=library_scene(), inferred=True)
    graph.react(arm + '_select_library_gel', 'Select the library band on urea PAGE',
                S.SELECTION, ((library, R.TEMPLATE), (gel, R.SELECTION)), (band, rejected),
                changes_molecule=False, source=SOURCE)
    spent_gel = graph.product(arm + '_spent_gel', 'Gel matrix remaining after library recovery', K.WASTE)
    graph.react(arm + '_purify_library', 'Recover the sequencing library DNA from the selected gel',
                S.CLEANUP, ((band, R.TEMPLATE),), (retained, spent_gel),
                source=SOURCE)
    graph.discard(spent_gel, 'Separated gel matrix. The study range and recovery workup remain open.')
    graph.discard(rejected, 'Excluded by gel purification, including adapter dimers; size range unassigned.')
    loading = graph.product(arm + '_loading', 'HiSeq X10 loading contribution', K.LIBRARY,
                            state=retained.state, inferred=True)
    sample, run = HEK293T_REPLICATE_1[arm]
    run_source = f'Study HEK293T replicate 1 deposit {sample}, run {run}'
    device = graph.input(arm + '_hiseq', 'Illumina HiSeq X Ten', K.CONDITION,
                         source=run_source)
    graph.react(arm + '_submit_library', 'Submit the gel-recovered library for paired acquisition',
                S.GENERIC, ((retained, R.TEMPLATE), (device, R.CONDITION)), (loading,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((device.id, arm + '_submit_library', loading.id), run_source)
    graph.sequence(loading, SequencingPlan(
        library=library_construct(), primers=sequencing_primers(),
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=(DepositedReadLayout(
            run, (('Read 1', 150), ('Read 2', 150)), f'https://www.ncbi.nlm.nih.gov/sra/{run}'
        ),),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation=f'HEK293T replicate 1 ({sample}, {run}) has two 150-base deposited mates '
                   'on HiSeq X Ten. Instrument cycles and index-read acquisition are not reported; '
                   'primer contacts follow the vendor library map.',
    ))
    graph.declare_reviewed_scope(
        [arm + '_' + suffix for suffix in (
            'qubit_allocation', 'gel', 'select_library_gel',
            'purify_library',
        )], SOURCE,
    )


KIT_SOURCE = ('Vazyme NR801 Version 7.1 §7, §§8-1–8-5 and FAQs 1 and 3. The study names the kit; '
              'standard vendor small-RNA chemistry drawn as inferred without an exact revision.')
INDEX_SOURCE = ('Vazyme N813–N816 index guide Version 8.1 library map and NR801 Version 7.1 FAQ 1; '
                'primer orders inferred from the printed library.')
RL3_REGION = 'AGATCGGAAGAGCACACGTCT'
RL5_REGION = TRUSEQ_SMALL_RNA_RA5.replace('T', 'U')
RT_PRIMER = revcomp(RL3_REGION)
INDEX_SPACER = 'GAACTCCAGTCAC'
RL3_NAME = 'RL3 adapter region'
RL5_NAME = 'RL5 RNA adapter region'
WINDOW_NAME = 'MazF-cut 5′ ACA window'
FRAGMENT_REST = 'rest of the RNA fragment'
INDEX_FEATURE = feature('nr801_n813_index', 'sample_index', 'whitelist',
                        whitelist='Vazyme N813–N816 index table (48 six-base indices)')


def rl3_segment():
    return Segment(RL3_NAME, RL3_REGION, inferred=True,
                   note='Library-map bases next to the insert; RL3 3′ extent and polymer are not printed.')


def rl5_segment():
    return Segment(RL5_NAME, RL5_REGION, inferred=True,
                   note='Library-map bases before the insert; the manual stores RL5 as an RNA adapter.')


def rt_primer_segment():
    return Segment('RT primer', RT_PRIMER, inferred=True,
                   note='Complement of the RL3 interval (FAQ 3); exact primer order not printed.')


def fragment_segments():
    """Representative MazF product: the Figure 2B 18S window begins at the cut ACA."""
    return [Segment(WINDOW_NAME, DOWNSTREAM_18S,
                    note='Published Figure 2B 18S window; reads begin with ACA (fig. S3).'),
            role(FRAGMENT_REST)]


def selected_fragment_scene():
    sc = Scene()
    sc.strand('RNA', fragment_segments(), mod5='P', mod3='OH',
              label='INFERRED — ligatable fragment class after T4 PNK')
    sc.ligation_end('RNA', FRAGMENT_REST, kind='single-strand', polarity='3-prime',
                    owner='substrate', text='Healed RNA 3′ hydroxyl')
    return sc


def adapted_scene(*, rl5, primer=False):
    parts = ([rl5_segment()] if rl5 else []) + fragment_segments() + [rl3_segment()]
    sc = Scene()
    sc.strand('RNA', parts, mod5='' if rl5 else 'P', label='Adapted RNA fragment')
    sc.junction('RNA', FRAGMENT_REST, RL3_NAME, 'RNA–RL3 junction')
    if rl5:
        sc.junction('RNA', RL5_NAME, WINDOW_NAME, 'RL5–RNA junction')
    if primer:
        sc.anneal('RT primer', [rt_primer_segment()], to='RNA', pair=('RT primer', RL3_NAME),
                  label='INFERRED — RT primer on RL3')
    return sc


def cdna_segments():
    return [Segment('RT primer', RT_PRIMER, inferred=True),
            role('copied fragment interior'),
            Segment('copied ACA window', revcomp(DOWNSTREAM_18S.replace('U', 'T'))),
            Segment('RL5 complement', revcomp(TRUSEQ_SMALL_RNA_RA5), inferred=True)]


def cdna_scene():
    sc = Scene()
    sc.strand('RNA', [rl5_segment(), *fragment_segments(), rl3_segment()],
              label='Adapted RNA template')
    sc.anneal('cDNA', cdna_segments(), to='RNA', pair=('RT primer', RL3_NAME),
              unpaired=('copied fragment interior',), label='INFERRED — first-strand cDNA')
    return sc


def primer_extensions():
    """Universal primer on the cDNA, then index primer on the universal daughter."""
    template = Construct(cdna_segments(), name='First-strand cDNA')
    universal = Construct((Segment('P5', P5, inferred=True),
                           Segment('RL5 sequence', TRUSEQ_SMALL_RNA_RA5, inferred=True)),
                          name='N813 universal primer')
    first = PrimerExtension(template, universal, len(TRUSEQ_SMALL_RNA_RA5),
                            'The universal primer pairs with the RL5 complement at the cDNA 3′ end.')
    index = Construct((Segment('P7', P7, inferred=True),
                       Segment('N813 index', 'N' * 6, placeholder=True, inferred=True,
                               feature=INDEX_FEATURE),
                       Segment('Read 2 arm', TRUSEQ_READ2, inferred=True)),
                      name='N813–N816 index primer')
    second = PrimerExtension(first.product('Universal-primer daughter'), index, len(RT_PRIMER),
                             'The index primer pairs with the copied RL3 interval and adds the '
                             'index and P7.')
    return first, second


def library_construct():
    parts = (Segment('P5', P5, inferred=True),
             Segment('RL5-derived Read 1 site', TRUSEQ_SMALL_RNA_RA5, inferred=True),
             Segment('copied ACA window', DOWNSTREAM_18S.replace('U', 'T')),
             role('copied fragment interior'),
             Segment('RL3-derived Read 2 site', RL3_REGION + INDEX_SPACER, inferred=True),
             Segment('i7 index', 'N' * 6, placeholder=True, inferred=True, feature=INDEX_FEATURE),
             Segment('P7 complement', P7_RC, inferred=True))
    return Construct(parts, name='Inferred NR801 indexed library')


def library_scene():
    parts = tuple(library_construct())
    sc = Scene()
    sc.strand('library', parts, label='INFERRED — NR801 indexed library')
    other = complement_segments(parts)
    sc.anneal('library complement', other, to='library', pair=(other[-1].name, parts[0].name),
              unpaired=tuple(part.name for part in other if part.is_role_token()),
              label='Complementary library strand')
    return sc


def sequencing_primers():
    r1 = P5[-8:] + TRUSEQ_SMALL_RNA_RA5
    return (
        sp.custom('Read 1', 'Small RNA Read 1 primer (RL5 site)', r1,
                  SMALL_RNA_PRIMER_SOURCE, min_anneal=len(r1)),
        *(replace(sp.TRUSEQ[role_], min_anneal=len(sp.TRUSEQ[role_].seq)) for role_ in ('I1', 'R2')),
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

def library_walkthrough(g, arm='minus'):
    """Compact view of the graph states from the healed RNA to the indexed library."""
    start = Workflow(MolecularState(g.materials[arm + '_heated'].label,
                                    g.materials[arm + '_heated'].state), track_graph=False)
    for key, title, caption in (
        ('_digested', 'Split RNA at susceptible ACA sites',
         'MazF cuts 5′ of unmethylated ACA. The Figure 2B 18S window shows one cut; '
         'uncut and m6A-protected intervals remain.'),
        ('_repaired', 'Heal the fragment ends for ligation',
         'T4 PNK treatment precedes the kit. Fragments that reach the library carry a 3′ '
         'hydroxyl and a 5′ phosphate.'),
        ('_rl3_joined', 'INFERRED — attach the preadenylated 3′ adapter',
         'RL3 joins the fragment 3′ end. Its bases are the library-map interval next to the insert.'),
        ('_primed_rna', 'INFERRED — pair the RT primer with RL3',
         'The kit adds the RT primer before 5′ ligation; it also blocks free RL3 from forming dimers.'),
        ('_rl5_joined', 'INFERRED — attach the 5′ RNA adapter',
         'RL5 joins the phosphorylated 5′ end, so the cut ACA follows the Read 1 site.'),
        ('_cdna', 'INFERRED — copy the adapted RNA',
         'The bound RT primer copies through the fragment and the RL5 interval.'),
        ('_amplified', 'Amplify with the universal and index primers',
         'The universal primer adds P5; the index primer adds the six-base index and P7.'),
        ('_library', 'Recover the library band from the urea gel',
         'Gel selection removes adapter dimers and free primers before sequencing.'),
    ):
        output = g.materials[arm + key]
        state = output.state
        rows = state.rows() if isinstance(state, Scene) else getattr(state, 'rows', state)
        start.react(title, rows, name=output.label, note=caption)
    return start


def render_page():
    from protocol_views import (assemble_page, deposited_read_layouts, SequencingReadout,
                                SourceRead, WorkflowSection)

    g = protocol_graph()
    minus = g.sequencing['minus_loading']
    reads = tuple(SourceRead(read, f'{length} stored', content, 'include')
                  for (read, length), content in zip(
                      minus.deposited_reads[0].reads,
                      ('RNA fragment from its 5′ end: a MazF cut leaves ACA at the read start',
                       'Same fragment from its 3′ end, through the RL3-derived site')))
    return assemble_page(g, (
        head('m6A-REF-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>m6A-REF-seq</h1>'
        '<p>MazF cuts RNA 5′ of unmethylated ACA motifs but not of (m6A)CA. Reads that start '
        'at ACA mark cuts; an intact internal ACA marks a protected, candidate m6A site. A '
        'matched sample demethylated by FTO beforehand serves as the negative control. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>'
        '<p><a href="https://doi.org/10.1126/sciadv.aax0250">Zhang et al. 2019</a></p>',
        info('The study names the VAHTS Small RNA Library Prep Kit (Vazyme NR801) without its '
             'revision, oligo orders or index. Adapter, RT-primer and PCR-primer bases are '
             'INFERRED from the vendor’s printed library map (NR801 Version 7.1 FAQ 1, N813 '
             'guide Version 8.1). The 18S bases are the published Figure 2B window.'),
        '<h2>Minus-FTO library preparation</h2>',
        '<p>The open route follows the minus-FTO sample. The plus-FTO sample receives FTO '
        'before MazF and otherwise follows the same route.</p>',
        workflow_panel(library_walkthrough(g)),
        SequencingReadout(
            'minus_loading',
            caption='INFERRED — NR801 library map with the representative 18S fragment.',
            note='Both matched HEK293T replicate 1 deposits store paired 150-base reads. '
                 'The study does not report an index read or instrument cycles; the analysis '
                 'trims adapters and keeps reads of at least 15 nucleotides.',
            reads=reads),
        '<details><summary>Matched HEK293T run records</summary>',
        deposited_read_layouts(g.sequencing['minus_loading'], 'Minus FTO'),
        deposited_read_layouts(g.sequencing['plus_loading'], 'Plus FTO'),
        '</details>',
        '<details><summary>T4 PNK end chemistry</summary>', pnk_reference_panel(),
        f'<p><a href="{MAZF_ENDS_SOURCE}">MazF terminal chemistry</a> · '
        f'<a href="{PNK_SHEET}">Vazyme N102 v21.1 sheet</a> · '
        f'<a href="{PNK_MECHANISM}">T4 PNK cyclic phosphate mechanism</a></p></details>',
        '<details><summary>Kit oligos and primer contacts</summary>',
        f'<p><a href="{NR801_CANDIDATE}">NR801 Version 7.1 manual</a> · '
        f'<a href="{NR801_INDEX_GUIDE}">N813 index guide Version 8.1</a></p>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Full minus- and plus-FTO preparations and material outcomes</summary>',
        WorkflowSection('Minus- and plus-FTO preparations'),
        '</details><p class="research-notes"><a href="01_m6a-ref-seq.html">Research notes</a></p></main>',
    ))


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
    library = graph.sequencing['minus_loading'].library.top()
    kit = Source(sources_root() / HERE.parent.name / 'source_pdf_dcde08550ec18cdebdcb.pdf.txt',
                 'Vazyme NR801 Version 7.1 FAQ 1 library structure')
    index_guide = Source(sources_root() / HERE.parent.name / 'N813.pdf.txt',
                         'Vazyme N813 Version 8.1 library structure and index table')
    for doc in (kit, index_guide):
        if have(c, doc, label=doc.path.name):
            text = ''.join(doc.path.read_text().split())
            c(doc.path.name + ': 5′ library end up to the insert',
              (P5 + TRUSEQ_SMALL_RNA_RA5) in text, True)
            c(doc.path.name + ': Read 2 interval before the index',
              (RL3_REGION + INDEX_SPACER + 'IIIIII' + P7_RC) in text, True)
    c('drawn library starts with P5 and the RL5 interval, then the cut ACA',
      library.startswith(P5 + TRUSEQ_SMALL_RNA_RA5 + 'ACA'), True)
    c('drawn library ends with the RL3 interval, index window and P7 complement',
      library.endswith(RL3_REGION + INDEX_SPACER + 'NNNNNN' + P7_RC), True)
    first, second = primer_extensions()
    final = PrimerExtension(second.product('Index daughter'), first.primer, first.anneal_nt,
                            'Universal primer on the index daughter.').product()
    c('two primer extensions rebuild the library ends',
      (final.top()[:len(P5) + 29], final.top()[-(len(P7_RC) + 6):]),
      (library[:len(P5) + 29], library[-(len(P7_RC) + 6):]))
    c('both matched arms reach the same sequenced library',
      graph.materials['plus_loading'].state.strands['library'].segs[0].top, P5)
    c('FTO pretreatment only on the plus arm',
      ('plus_fto' in graph.materials, 'minus_fto' in graph.materials), (True, False))
    c.report()


if __name__ == '__main__':
    selftest()
