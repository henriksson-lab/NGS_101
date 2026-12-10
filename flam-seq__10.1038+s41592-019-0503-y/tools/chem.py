"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp
from protocol_model import role
from protocol_graph import DetailView, Highlight, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), state=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.PCR}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.PCR:
        kwargs['geometry'] = PCRGeometry.unavailable(
            x.state,
            reason="The source specifies first-strand cDNA as input. The copied "
                   "template-switch end and both occupied primer sites remain unresolved.",
        )
        if len(structural) < 2:
            for arm in ('f', 'r'):
                inputs.append((g.input(key + '_' + arm, 'Source PCR primer; exact identity/landing unassembled', K.OLIGO, state=scene(key + '_' + arm, '[source primer]')), R.STRUCTURAL))
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR, state=state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR, state=x.state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR,
                     state=x.state)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept



SOURCE_OLIGO_EXCEPTIONS = {'iso_tso': 'Independent DNA implementation reader verified published MOESM3 original p2 literal iCiGiCAAGCAGTGGTATCAACGCAGAGTACATrGrGrG on2026-10-29. Guard macro-normalization cannot match physical noncanonical iC/iG/iC placeholders; exact DNA body ACAT and terminal RNA retained. Narrow input-only text-match exception, no ordinary CGC substitution.'}
SOURCE = 'Published2019 supplementary protocol MOESM3 all preparative/setup sections; published SI MOESM1 pp1–2 selected tail-anchoring limits. Main final text inaccessible; no preprint recipe.'
RT1 = 'GGTAATACGACTCACTATAGCGAGA' + 'N'*10 + 'C'*9 + 'TTT'
PCR1 = 'GGTAATACGACTCACTATAGCGAG'
RT2 = 'TGAGTCGGCAGAGAACTGGCGAA' + 'N'*10 + 'C'*9 + 'TTT'
from rt import SMART_HANDLE
TSO_BODY = SMART_HANDLE + 'ACAT'
TSO_WRITTEN = 'iCiGiC' + TSO_BODY + 'rGrGrG'

@dataclass(frozen=True)
class AnchoredCopy:
    body: str
    tail_length: int
    def __post_init__(self):
        if not self.body or set(self.body)-set('ACGU') or type(self.tail_length) is not int or self.tail_length < 3:
            raise ValueError('Explicit selected RNA body and at least three terminal adenosines required')
    def first_strand(self, primer):
        if not primer or set(primer)-set('ACGT') or not primer.endswith('C'*9+'TTT'):
            raise ValueError('Supply an actual resolved source-pattern DNA primer register')
        return primer + 'T'*(self.tail_length-3) + revcomp(self.body.replace('U','T'))

def rt1_segments():
    return [
        Segment('RT primer 1 outer handle', RT1[:-22]),
        Segment('RT primer 1 N10', RT1[-22:-12], placeholder=True,
                feature=feature('flam-seq.rt1-umi', 'umi', 'degenerate'),
                note='UMI interpretation from the authors’ CCS analysis register.'),
        Segment('G/I-targeting dC tract', RT1[-12:-3]),
        Segment('Terminal dT anchor', RT1[-3:]),
    ]


def terminal_rna(*, tailed):
    """Track one RNA class with a terminal AAA before tailing."""
    scene = Scene()
    parts = [
        role('RNA body and preceding poly(A)'),
        Segment('Terminal native RNA adenosines', 'AAA'),
    ]
    if tailed:
        parts.append(role('Added G/I tail; individual bases and length unassigned'))
    label = ('Selected G/I-tailed RNA with native AAA at the boundary' if tailed
             else 'Representative poly(A) RNA with a terminal AAA')
    scene.strand('rna', parts, label=label)
    return scene


def primed_rna_reference(tailed_rna, primer):
    """Draw the local dT anchor on the retained tailing product."""
    reference = deepcopy(tailed_rna)
    reference.anneal('rt1', primer, to='rna',
                     pair=(primer[-1].name, 'Terminal native RNA adenosines'),
                     unpaired=tuple(part.name for part in primer[:-1]),
                     label='RT primer 1, showing only the resolved dT anchor contact')
    return reference


def first_strand_reference():
    reference = Scene()
    reference.strand('cdna', rt1_segments() + [
        role('Copied RNA toward its 5′ end'),
        role('Template switch incorporation unresolved'),
    ], label='Selected first-strand cDNA retaining RT primer 1')
    return reference


def tso_scene():
    sc=Scene();sc.strand('tso',[Segment('5prime iso-dC iso-dG iso-dC','[iso-dC][iso-dG][iso-dC]',placeholder=True,note='Physical noncanonical bases, not ordinary CGC'),Segment('TSO DNA body',TSO_BODY),Segment('terminal RNA GGG','GGG',note='Physical riboguanosines rGrGrG')]);return sc

def blunt_reference(*, insert_parts=(), adapter=False, ligated=False, show_companions=True):
    """Regional paired interval at a source-supported blunt junction."""
    insert_end = Segment('End-repaired cDNA terminus', 'N' * 8, placeholder=True,
                         note='Schematic span. Native length and sequence are unassigned.')
    stem = Segment('Adapter duplex stem', 'N' * 8, placeholder=True,
                   note='Schematic span. Native length and sequence are unassigned.')
    parts = [stem] if adapter else [*insert_parts, insert_end]
    if ligated:
        parts.append(stem)
    label = ('ligation-ready adapter stem view' if adapter else
             'one sealed insert–adapter junction' if ligated else
             'end-repaired cDNA with a blunt end')
    scene = Scene.duplex(parts, label=label)
    if adapter:
        scene.ligation_end('top',stem.name,kind='blunt',polarity='5-prime',owner='adapter',
                           text='flush adapter end; base and terminal chemistry unassigned')
    elif ligated:
        scene.junction('top',insert_end.name,stem.name,'sealed local blunt junction')
        if show_companions:
            scene.strand('other',[role('unligated and partly ligated molecules may coexist')])
    else:
        scene.ligation_end('top',insert_end.name,kind='blunt',polarity='3-prime',owner='substrate',
                           text='flush repaired cDNA end')
    return scene


def protocol_graph():
    g=ProtocolGraph('FLAM-seq — published2019 supplementary preparation',authority=SOURCE,representation='published_instance')
    x=g.input('total_rna','Source totalRNA2–10ug; extraction/application branch unassembled',K.MOLECULAR,primary=True)
    beads=g.input('purification_beads','SourceTruSeqRNApurificationbeads',K.SELECTION)
    y=g.product('first_bound','Source bead-bound RNA fraction with carryover',K.MOLECULAR);w=g.product('first_supernatant','Physically discarded first capture supernatant',K.WASTE)
    g.react('capture1','Source65C/ice/roomtemperature then magnetic capture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(y,w));g.discard(w,'Protocolexplicitdiscard')
    x=clean(g,'wash1',y,'Sourcebeadwash and supernatantdiscard')
    x = op(g, 'elute1', x, 'Heat the retained beads in elution buffer', S.THERMAL_TREATMENT,
           reagent='80 °C elution followed by cooling',
           product='RNA, elution buffer and the same beads before rebinding')
    eluted_rna = g.product('first_eluted_rna', 'RNA eluted within the same tube', K.MOLECULAR)
    carried_beads = g.product('first_elution_beads', 'Purification beads carried from the first wash',
                              K.MOLECULAR)
    g.react('rebind_inventory', 'Identify RNA and carried beads in the same eluate',
            S.GENERIC, ((x, R.TEMPLATE),), (eluted_rna, carried_beads), changes_molecule=False)
    binding = g.input('rebind_buffer', 'Bead Binding Buffer added to the existing preparation',
                      K.CONDITION)
    rebound = g.product('rebind_product', 'Rebound RNA and carried beads with residual unbound RNA',
                        K.MOLECULAR)
    g.react('rebind', 'Rebind RNA to the carried beads', S.BINDING,
            ((eluted_rna, R.TEMPLATE), (carried_beads, R.STRUCTURAL), (binding, R.CONDITION)),
            (rebound,),
            source='Published Supplementary Protocol, Poly(A)+ RNA preparation, steps 7–10')
    x = clean(g, 'capture2', rebound, 'Magnetically collect the beads and remove the supernatant')
    x = clean(g, 'capture2wash', x, 'Wash the retained beads and remove the wash fraction')
    x = op(g, 'elute2', x, 'Heat the washed beads in water and cool before collection',
           S.THERMAL_TREATMENT, reagent='Water elution, 70 °C heat treatment and cooling on ice',
           product='Eluted RNA and beads before magnetic collection',
           state=terminal_rna(tailed=False))
    x=clean(g,'rna_elute',x,'Source magnetically collect16ul RNA supernatant; bead fraction separated')
    x=qc(g,'rna_qc',x,'Source optional1ul Bioanalyzer aliquot; allocated RNA scope')
    x=op(g,'gi_tail',x,'Extend poly(A) RNA with a terminal G/I tract',S.TAILING,
         reagent='USB poly(A) tail-length assay tailing mix; MOESM3 GI tailing step 1',
         product='G/I-tailed RNA classes with possible unreacted RNA and reagent carryover',
         state=terminal_rna(tailed=True))
    stop_source = 'Published Supplementary Protocol MOESM3, GI tailing step 2'
    stop = g.input('tail_stop_solution', '1.5 µL source tail stop solution', K.MOLECULAR,
                   source=stop_source)
    ice = g.input('tail_stop_ice', '2 minutes on ice', K.CONDITION, source=stop_source)
    stopped_tail = g.product('gi_tail_stopped', 'Quenched GI-tailed RNA preparation',
                             K.MOLECULAR, state=x.state)
    g.react('stop_gi_tail', 'Quench the tailing reaction and hold it on ice',
            S.QUENCHING, ((x,R.TEMPLATE),(stop,R.STRUCTURAL),(ice,R.CONDITION)),
            (stopped_tail,), source=stop_source)
    g.declare_reviewed_scope((stop.id, ice.id, 'stop_gi_tail'), stop_source)
    x=clean(g,'gi_clean',stopped_tail,'Source1.8xRNAbeads/80percentEtOHtwice/elutesupernatant')
    g.declare_reviewed_scope((
        'total_rna', 'purification_beads', 'capture1', 'wash1_condition', 'wash1',
        'elute1_reagent', 'elute1', 'rebind_inventory', 'rebind_buffer', 'rebind',
        'capture2_condition', 'capture2', 'capture2wash_condition', 'capture2wash',
        'elute2_reagent', 'elute2', 'rna_elute_condition', 'rna_elute', 'rna_qc',
    ), 'Published Supplementary Protocol MOESM3, Poly(A)+ RNA preparation steps 1–16')
    g.declare_reviewed_scope(('gi_tail_reagent', 'gi_tail', 'gi_clean_condition', 'gi_clean'),
                             'Published Supplementary Protocol MOESM3, GI tailing steps 1–7')
    primer = Scene()
    primer.strand('rt1', rt1_segments())
    rt = g.input('rt1', 'Published RT primer 1 bearing the N10 UMI region', K.OLIGO, state=primer)
    tso=g.input('iso_tso','PublishedisoTSO with noncanonical5primebases and terminalRNA',K.OLIGO,state=tso_scene())
    heat = g.input('rna_primer_preheat_reagent', '72 °C heat and cooling to 42 °C',
                   K.CONDITION)
    primed = g.product('rna_primer_preheat_product',
                       'Cooled RNA and RT primer preparation with a selected anchor contact',
                       K.MOLECULAR, state=primed_rna_reference(x.state, primer.strands['rt1'].segs),
                       inferred=True)
    g.react('rna_primer_preheat', 'Heat the RNA and RT primer, then cool for annealing',
            S.HYBRIDIZATION, ((x, R.TEMPLATE), (heat, R.CONDITION), (rt, R.STRUCTURAL)),
            (primed,), source='MOESM3, cDNA synthesis steps 2–4; MOESM1, terminal poly(A) discussion')
    rt_source = 'Published Supplementary Protocol MOESM3, cDNA synthesis steps 1–5'
    rt_enzyme = g.input('rt_reagent', 'SMARTScribe reverse transcriptase', K.CATALYST, source=rt_source)
    rt_dntps = g.input('rt_dntps', 'dNTP mix in the RT master mix', K.MOLECULAR, source=rt_source)
    rt_buffer = g.input('rt_buffer', 'First-strand buffer, DTT and water in the RT master mix',
                        K.CONDITION, source=rt_source)
    rt_protectant = g.input('rt_rnase_inhibitor', 'RNase inhibitor in the RT master mix',
                            K.MOLECULAR, source=rt_source)
    x = g.product('rt_product',
                  'Selected first-strand cDNA, with original RNA and free oligos in the preparation',
                  K.MOLECULAR, state=first_strand_reference())
    g.react('rt', 'Add the reverse transcription mixture and isoTSO at 42 °C',
            S.REVERSE_TRANSCRIPTION,
            ((primed, R.TEMPLATE), (rt_enzyme, R.CATALYST), (rt_dntps, R.NUCLEOTIDES),
             (rt_buffer, R.CONDITION), (rt_protectant, R.STRUCTURAL), (tso, R.STRUCTURAL)),
            (x,), source=rt_source)
    x=clean(g,'rt_clean',x,'Source0.6xDNAbeads/80percentEtOHtwice/elutesupernatant')
    x=qc(g,'cdna_qc',x,'Source optional1ul Bioanalyzer aliquot')
    g.declare_reviewed_scope((
        'rt1', 'iso_tso', 'rna_primer_preheat_reagent', 'rna_primer_preheat',
        rt_enzyme.id, rt_dntps.id, rt_buffer.id, rt_protectant.id,
        'rt', 'rt_clean_condition', 'rt_clean', 'cdna_qc',
    ), 'Published Supplementary Protocol MOESM3, cDNA synthesis steps 1–9 and oligo list')
    p = g.input('pcr_rv', 'Source Univ. RV Primer; identity relative to PCR primer 1 unresolved',
                K.OLIGO, state=scene('pcr_rv', '[named source PCR primer]'))
    primer_guide = 'Clontech SMART PCR cDNA Synthesis Kit PT3041-1 (PR752244), p. 8'
    iia_order = Construct([Segment('Clontech 5′ PCR Primer II A', SMART_HANDLE)])
    q = g.input('pcr_iia', 'Source 5′ PCR Primer II A', K.OLIGO, state=iia_order,
                source=primer_guide)
    pcr_source = 'Published Supplementary Protocol MOESM3, cDNA library amplification, step 1'
    buffer = g.input('pcr_buffer', 'Advantage 2SA PCR buffer', K.CONDITION, source=pcr_source)
    polymerase = g.input('pcr_polymerase', 'Advantage 2 Polymerase Mix', K.CATALYST, source=pcr_source)
    dntps = g.input('pcr_dntps', 'Separate dNTP mix', K.MOLECULAR, source=pcr_source)
    water = g.input('pcr_water', 'Water added to the study PCR mix', K.CONDITION, source=pcr_source)
    pcr_input_view = deepcopy(x.state)
    pcr_input_view.strand(
        'switch-complete cDNA',
        [*x.state.strands['cdna'].segs[:-1],
         Segment('Template-switch junction bases', '[junction]', placeholder=True),
         Segment('Conditional copied switch region', revcomp(TSO_BODY), inferred=True)],
        label='INFERRED — first strand in the class containing the copied isoTSO handle',
    )
    pcr_template = g.product('pcr_template', 'Diluted first-strand cDNA contribution',
                             K.MOLECULAR, state=pcr_input_view)
    reserve = g.product('cdna_outside_pcr', 'Any recovered cDNA outside this PCR contribution',
                        K.MOLECULAR, state=x.state)
    g.react('allocate_pcr', 'Select the study PCR contribution from recovered cDNA',
            S.SPLIT, ((x, R.TEMPLATE),), (pcr_template, reserve),
            changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             'The source does not assign remaining stock, a dilution factor, or its water allocation.'))
    first_geometry = StrandPCRGeometry(
        pcr_template.state,
        (PCRStrandContact('switch-complete cDNA', q.id, iia_order, len(iia_order)),),
        'The named vendor primer contacts the selected first-strand class if the '
        'printed isoTSO handle was copied. The Univ. RV alias and full product remain unresolved.',
        template_id=pcr_template.id)
    derived = first_geometry.bindings()[0].product('Selected Primer II A copy')
    copied = Scene()
    copied.strand('II A-derived copy',
                  [replace(segment, inferred=True) for segment in derived.segments],
                  label='INFERRED — sequence copied from the eligible switch-complete strand')
    copied.note('II A-derived copy',
                'The published isoTSO and the vendor Primer II A support this selected '
                'first copy if both the copied handle and that primer are present. '
                'The inferred product does not assign the other founding contact.')
    copied.strand('other PCR material', [
        role('Other amplicons, possible original template and co-present oligos'),
    ])
    amplified = g.product('pcr_product', 'Amplified dsDNA, original RNA and DNA, oligos and reagents',
                          K.MOLECULAR, state=copied, inferred=True)
    # The copied terminal dT, dC and N10 tracts are internal to the selected
    # complementary strand. The PCR-derived outer ends are not assigned here.
    retained_insert = (
        Segment('Remaining cDNA interval', 'N' * 12, placeholder=True,
                note='Schematic span. Native transcript sequence varies.'),
        *copied.strands['II A-derived copy'].segs[-4:-1],
    )
    g.react('pcr', 'Amplify cDNA using the Advantage 2 PCR enzyme system', S.PCR,
            ((pcr_template, R.TEMPLATE), (p, R.STRUCTURAL), (q, R.STRUCTURAL), (buffer, R.CONDITION),
             (polymerase, R.CATALYST), (dntps, R.NUCLEOTIDES),
             (water, R.CONDITION)), (amplified,),
            geometry=first_geometry,
            source=pcr_source)
    g.declare_reviewed_scope(('allocate_pcr', 'pcr', 'pcr_rv', 'pcr_iia', 'pcr_buffer',
                              'pcr_polymerase', 'pcr_dntps', water.id), pcr_source)
    g.annotate(Highlight(
        'pcr', 'Conditional PCR cycle-selection comparison',
        'Published MOESM3, cDNA amplification step 2, describes four separately '
        'amplified optimization aliquots for a previously unprocessed sample. Their '
        'yield and size profiles inform cycle selection. The selected graph follows '
        'production cDNA; the actual study cycle count and optimization allocation remain open.'))
    for title, primer_sequence, sequence, caption in (
        ('PCR primer 1 on a copied RT 1 handle', PCR1, RT1[:len(PCR1)],
         'INFERRED — the listed PCR primer 1 lands on a complementary copy of the RT 1 handle. '
         'The recipe names Univ. RV Primer separately, with the alias unresolved.'),
        ('Vendor Primer II A on a copied isoTSO handle', SMART_HANDLE, TSO_BODY[:len(SMART_HANDLE)],
         'INFERRED — the Primer II A sequence in Clontech PT3041-1, p. 8, '
         'pairs with a complement of the printed isoTSO handle. Full native occupancy remains open.'),
    ):
        primer = Segment('Reference PCR primer', primer_sequence)
        template = Segment('Conditional complementary copy', revcomp(sequence), inferred=True)
        reference = Scene()
        reference.strand('template', [template], label='Selected local handle copy')
        reference.anneal('primer', [primer], to='template', pair=(primer.name, template.name))
        g.annotate(DetailView('pcr', title, caption, state=reference))
    x = amplified
    x=clean(g,'pcr_clean',x,'Source0.6xDNAbeads/80percentEtOHtwice/elutesupernatant')
    g.declare_reviewed_scope(('pcr_clean', 'pcr_clean_condition'),
                             'Published FLAM-seq Supplementary Protocol MOESM3, cDNA amplification steps 3–6')
    qc_source = 'Published FLAM-seq Supplementary Protocol MOESM3, cDNA amplification step 7'
    sizing = g.product('fragment_analyzer_aliquot', '1 µL purified cDNA for Fragment Analyzer', K.QC)
    quant = g.product('cdna_qubit_aliquot', 'Analytical cDNA for Qubit quantitation', K.QC)
    kept = g.product('library_qc_kept', 'Purified cDNA retained for SMRTbell preparation',
                     K.MOLECULAR,state=x.state)
    g.react('library_qc', 'Allocate purified cDNA to sizing and concentration assays',
            S.SPLIT, ((x,R.TEMPLATE),), (sizing,quant,kept),
            source=qc_source, changes_molecule=False)
    for key, aliquot, assay, result in (
        ('fragment_analyzer',sizing,'Fragment Analyzer','cDNA fragment size profile'),
        ('cdna_qubit',quant,'Qubit fluorometer','Measured cDNA concentration'),
    ):
        instrument = g.input(key + '_instrument',assay,K.CONDITION,source=qc_source)
        measured = g.product(key + '_measured',result,K.QC)
        g.react(key + '_measure',result,S.GENERIC,((aliquot,R.TEMPLATE),(instrument,R.CONDITION)),
                (measured,),source=qc_source,changes_molecule=False)
        g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical material.'))
        g.declare_reviewed_scope((instrument.id,key + '_measure'),qc_source)
    g.declare_reviewed_scope(('library_qc',), qc_source)
    x = kept
    repair_source = 'Published Supplementary Protocol MOESM3, SMRTbell preparation steps 1–3'
    repair = g.input('damage_repair_reagent', 'DNA Damage Repair Mix', K.CATALYST)
    components = tuple(
        g.input(key, label, K.CONDITION) for key, label in (
            ('damage_repair_buffer', 'DNA Damage Repair Buffer'),
            ('damage_repair_nad', 'NAD+'),
            ('damage_repair_atp', 'ATP high'),
            ('damage_repair_dntp', 'dNTPs'),
            ('damage_repair_water', 'Water to adjust volume'),
        )
    )
    repaired = g.product('damage_repair_product', 'Damage-repair-treated cDNA in the same reaction mix',
                         K.MOLECULAR, state=x.state)
    g.react('damage_repair', 'Treat the retained cDNA with the SMRTbell damage-repair mix',
            S.END_REPAIR, ((x, R.TEMPLATE), (repair, R.CATALYST),
                           *((component, R.CONDITION) for component in components)),
            (repaired,), source=repair_source)
    end_mix = g.input('end_repair_reagent', 'Historical SMRTbell End Repair Mix', K.CATALYST)
    x = g.product('end_repair_product', 'End-repaired cDNA in the reaction mixture',
                  K.MOLECULAR, state=blunt_reference(insert_parts=retained_insert))
    g.react('end_repair', 'Add End Repair Mix directly to the damage-repair reaction',
            S.END_REPAIR, ((repaired, R.TEMPLATE), (end_mix, R.CATALYST)), (x,),
            source=repair_source)
    g.declare_reviewed_scope(('damage_repair', repair.id, *(item.id for item in components),
                              'end_repair', end_mix.id), repair_source)
    x = clean(g, 'repair_clean', x, 'Recover end-repaired cDNA in the cleared EB eluate')
    g.declare_reviewed_scope(('repair_clean', 'repair_clean_condition'),
                             'Published Supplementary Protocol MOESM3, SMRTbell preparation steps 4–8')
    x = qc(g, 'repair_size_qc', x,
           'Optional branch shown: withdraw a 1 µL Bioanalyzer aliquot after end-repair cleanup')
    g.declare_reviewed_scope(('repair_size_qc',), 'Published Supplementary Protocol, SMRTbell preparation step 9')
    adapter_scene = blunt_reference(adapter=True)
    adapter = g.input('smrtbell_ligation_adapter','Annealed Blunt Adapter, kit 1.0-SPv3',
                      K.ADAPTER,state=adapter_scene)
    ligation_source = 'Published Supplementary Protocol MOESM3, SMRTbell preparation steps 10–11'
    ligase = g.input('smrtbell_ligation_reagent', '1 µL kit Ligase', K.CATALYST, source=ligation_source)
    buffer = g.input('smrtbell_ligation_buffer', '4 µL Template Prep Buffer',
                     K.CONDITION, source=ligation_source)
    atp = g.input('smrtbell_ligation_atp', '2 µL ATP low',
                  K.CONDITION, source=ligation_source)
    water = g.input('smrtbell_ligation_water', '2 µL water',
                    K.CONDITION, source=ligation_source)
    ligated = g.product('smrtbell_ligation_product','SMRTbell ligation mixture; one sealed junction represented',
                        K.MOLECULAR,state=blunt_reference(insert_parts=retained_insert, ligated=True))
    g.react('smrtbell_ligation','Ligate the annealed blunt adapter to end-repaired cDNA',S.LIGATION,
            ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),
             (buffer,R.CONDITION),(atp,R.CONDITION),(water,R.CONDITION)),(ligated,),
            source=ligation_source, geometry=AdapterLigationGeometry.known(
                'blunt',x.state,adapter_scene,
                statement='Published Supplementary Protocol names end-repaired DNA and Annealed Blunt Adapter. '
                          'The diagram establishes flush local ends; adapter sequence and complete hairpin structure remain open.'))
    g.declare_reviewed_scope(('smrtbell_ligation', adapter.id, ligase.id, buffer.id, atp.id, water.id),
                             ligation_source)
    cleanup_source = 'Published Supplementary Protocol MOESM3, SMRTbell preparation steps 11–22'
    heat = g.input('smrt_ligase_inactivation', '65 °C ligase inactivation following ligation',
                   K.CONDITION, source=cleanup_source)
    cooled = g.product('smrt_heat_treated', 'Heat-treated SMRTbell ligation mixture',
                       K.MOLECULAR, state=ligated.state)
    g.react('inactivate_smrt_ligase', 'Heat-inactivate the ligase before exonuclease treatment',
            S.THERMAL_TREATMENT, ((ligated,R.TEMPLATE),(heat,R.CONDITION)), (cooled,),
            source=cleanup_source, changes_molecule=False)
    exo3 = g.input('smrt_exonuclease_iii', 'Exonuclease III', K.CATALYST, source=cleanup_source)
    exo7 = g.input('smrt_exonuclease_vii', 'Exonuclease VII', K.CATALYST, source=cleanup_source)
    x = g.product('exo_product', 'Selected treated SMRTbell class and remaining reaction companions',
                  K.MOLECULAR,
                  state=blunt_reference(insert_parts=retained_insert, ligated=True,
                                        show_companions=False))
    g.react('exo', 'Treat the ligation mixture with exonucleases III and VII',
            S.DIGESTION, ((cooled,R.TEMPLATE),(exo3,R.CATALYST),(exo7,R.CATALYST)), (x,),
            source=cleanup_source)
    g.declare_reviewed_scope((heat.id, 'inactivate_smrt_ligase', exo3.id, exo7.id, 'exo'),
                             cleanup_source)
    x = clean(g, 'smrt_clean1', x, 'Recover the first AMPure fraction in 30 µL EB')
    x = clean(g, 'smrt_clean2', x, 'Repeat AMPure cleanup on the first eluate and recover in 11 µL EB')
    g.declare_reviewed_scope(('smrt_clean1', 'smrt_clean1_condition'),
                             'Published Supplementary Protocol MOESM3, SMRTbell preparation steps 14–19')
    g.declare_reviewed_scope(('smrt_clean2', 'smrt_clean2_condition'),
                             'Published Supplementary Protocol MOESM3, SMRTbell preparation steps 20–22')
    smrt_qc_source = 'Published Supplementary Protocol MOESM3, SMRTbell preparation step 23'
    size = g.product('smrt_size_aliquot', 'Analytical size aliquot of the cleaned library', K.QC, state=x.state)
    concentration = g.product('smrt_concentration_aliquot', 'Analytical concentration aliquot', K.QC, state=x.state)
    smrt_stock = g.product('smrt_qc_kept', 'Cleaned library retained for primer annealing', K.MOLECULAR, state=x.state)
    g.react('smrt_qc', 'Withdraw independent samples from the cleaned library', S.SPLIT,
            ((x, R.TEMPLATE),), (size, concentration, smrt_stock),
            source=smrt_qc_source, changes_molecule=False)
    for key, sample, instrument in (
        ('smrt_bioanalyzer', size, 'Bioanalyzer fragment sizing'),
        ('smrt_qubit', concentration, 'Qubit DNA quantitation'),
    ):
        machine = g.input(key + '_instrument', instrument, K.CONDITION, source=smrt_qc_source)
        result = g.product(key + '_result', instrument + ' result', K.QC)
        g.react(key, instrument, S.GENERIC, ((sample, R.TEMPLATE), (machine, R.CONDITION)),
                (result,), source=smrt_qc_source, changes_molecule=False)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Separate analytical sample.'))
        g.declare_reviewed_scope((key, machine.id), smrt_qc_source)
    g.declare_reviewed_scope(('smrt_qc',), smrt_qc_source)
    x = smrt_stock
    primer_state = scene('seq_primer', '[Sequencing Primer v3; sequence unresolved]')
    seq_primer = g.input('sequencing_primer_stock', 'Historical Sequencing Primer v3', K.OLIGO,
                         state=primer_state)
    conditioned = g.product('conditioned_sequencing_primer', 'Conditioned Sequencing Primer v3 in elution buffer',
                            K.OLIGO, state=primer_state)
    primer_buffer = g.input('primer_condition_buffer', '1× Elution Buffer', K.CONDITION)
    setup_source = 'Published Supplementary Protocol MOESM3, Sample setup and sequencing'
    g.react('condition_sequencing_primer', 'Heat the separate primer stock at 80 °C, then hold at 4 °C',
            S.THERMAL_TREATMENT, ((seq_primer, R.TEMPLATE), (primer_buffer, R.CONDITION)),
            (conditioned,), source=f'{setup_source}, steps 2–3', changes_molecule=False)
    annealing_buffer = g.input('primer_bind_reagent', '10× Primer Buffer v2', K.CONDITION)
    annealing_water = g.input('primer_bind_water', 'Water for the primer annealing mix', K.CONDITION)
    annealed = g.product('primer_bind_product',
                         'Primer-annealed template mixture; primer footprint and occupancy unresolved',
                         K.MOLECULAR, state=x.state)
    g.react('primer_bind', 'Anneal conditioned sequencing primer to the cleaned library', S.HYBRIDIZATION,
            ((x, R.TEMPLATE), (conditioned, R.STRUCTURAL), (annealing_buffer, R.CONDITION),
             (annealing_water, R.CONDITION)),
            (annealed,), source=f'{setup_source}, steps 4–5')
    polymerase = g.input('polymerase_stock', 'Diluted Sequel Polymerase 3.0', K.MOLECULAR)
    binding_buffer = g.input('polymerase_bind_reagent', 'Sequel Binding Buffer', K.CONDITION)
    binding_dntp = g.input('polymerase_bind_dntp', 'Sequel dNTP stock', K.CONDITION)
    binding_dtt = g.input('polymerase_bind_dtt', 'DTT stock', K.CONDITION)
    binding_water = g.input('polymerase_bind_water', 'Water for the polymerase binding mix',
                            K.CONDITION)
    x = g.product('polymerase_bind_product',
                  'Polymerase-bound templates with unbound material pending Magbead cleanup', K.MOLECULAR, state=annealed.state)
    g.react('polymerase_bind', 'Bind Sequel Polymerase 3.0 to the annealed preparation', S.BINDING,
            ((annealed, R.TEMPLATE), (polymerase, R.STRUCTURAL), (binding_buffer, R.CONDITION),
             (binding_dntp, R.CONDITION), (binding_dtt, R.CONDITION), (binding_water, R.CONDITION)),
            (x,), source=f'{setup_source}, steps 6–7')
    g.declare_reviewed_scope(
        (seq_primer.id, primer_buffer.id, 'condition_sequencing_primer', annealing_buffer.id, annealing_water.id,
         'primer_bind', polymerase.id, binding_buffer.id, binding_dntp.id, binding_dtt.id,
         binding_water.id, 'polymerase_bind'), setup_source)
    beads_source = f'{setup_source}, steps 8–11'
    magbead_buffer = g.input('complex_magbead_buffer', 'Magbead Binding Buffer v2',
                             K.CONDITION, source=beads_source)
    ampure = g.input('complex_ampure', 'AMPure beads for the bound-complex workup',
                     K.SELECTION, source=beads_source)
    pellet = g.product('complex_bead_pellet', 'Template complex retained with the first bead pellet',
                       K.MOLECULAR, state=x.state)
    initial_liquid = g.product('complex_initial_supernatant', 'First supernatant pipetted off',
                               K.WASTE)
    g.react('complex_clean', 'Capture the diluted preparation and remove the first supernatant',
            S.CLEANUP, ((x, R.TEMPLATE), (magbead_buffer, R.CONDITION), (ampure, R.SELECTION)),
            (pellet, initial_liquid), source=beads_source, changes_molecule=False)
    g.discard(initial_liquid, 'Removed before resuspension of the retained beads.')
    resuspension_buffer = g.input('complex_resuspension_buffer', 'Fresh Magbead Binding Buffer v2 for resuspension',
                                  K.CONDITION, source=beads_source)
    suspension = g.product('complex_resuspended', 'Resuspended beads and sequencing-complex preparation',
                           K.MOLECULAR, state=pellet.state)
    g.react('resuspend_complex', 'Resuspend the retained pellet without an ethanol wash',
            S.GENERIC, ((pellet, R.TEMPLATE), (resuspension_buffer, R.CONDITION)),
            (suspension,), source=beads_source, changes_molecule=False)
    x = g.product('complex_clean_kept', 'Cleared supernatant recovered after resuspension',
                  K.MOLECULAR, state=suspension.state)
    spent_beads = g.product('complex_spent_beads', 'Beads outside the recovered supernatant', K.WASTE)
    g.react('recover_complex_supernatant', 'Collect the cleared supernatant after remagnetizing',
            S.CLEANUP, ((suspension, R.TEMPLATE),), (x, spent_beads),
            source=beads_source, changes_molecule=False)
    g.discard(spent_beads, 'The recovered supernatant supplies the subsequent Qubit aliquot and library.')
    g.declare_reviewed_scope(
        (magbead_buffer.id, ampure.id, 'complex_clean', resuspension_buffer.id,
         'resuspend_complex', 'recover_complex_supernatant'), beads_source)
    recovery_source = f'{setup_source}, steps 11–13'
    aliquot = g.product('recovered_qc_aliquot', 'Analytical aliquot of the recovered DNA',
                        K.QC, state=x.state)
    retained = g.product('recovered_qc_retained', 'Recovered production stock for the loading mix',
                         K.MOLECULAR,state=x.state)
    g.react('recovered_qc', 'Withdraw a Qubit sample from the recovered stock',
            S.SPLIT, ((x,R.TEMPLATE),), (aliquot,retained),
            source=recovery_source,changes_molecule=False)
    qubit = g.input('recovered_qubit', 'Qubit fluorometer', K.CONDITION, source=recovery_source)
    measured = g.product('recovered_qc_measurement', 'Measured DNA aliquot',
                         K.QC, state=aliquot.state)
    estimate = g.product('recovered_dna_concentration', 'Recovered DNA concentration for Sample Setup',
                         K.CONDITION)
    g.react('measure_recovered_dna', 'Measure DNA concentration for the Sample Setup Module',
            S.GENERIC, ((aliquot,R.TEMPLATE),(qubit,R.CONDITION)), (measured,estimate),
            source=recovery_source,changes_molecule=False)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical aliquot.'))
    g.declare_reviewed_scope(('recovered_qc', qubit.id, 'measure_recovered_dna'), recovery_source)
    prepared = g.product('selected_loading_template', 'Template volume selected for the SMRT cell',
                         K.MOLECULAR, state=retained.state)
    remainder = g.product('untransferred_loading_stock', 'Untransferred template',
                          K.MOLECULAR, state=retained.state)
    g.react('allocate_loading_template', 'Select template with the Sample Setup estimate', S.SPLIT,
            ((retained, R.TEMPLATE), (estimate, R.CONDITION)), (prepared, remainder),
            changes_molecule=False, source=recovery_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred stock quantity and fate remain open.'))
    x = prepared
    control_view = Scene()
    control_view.strand("internal control", [role("Diluted internal control; molecular identity unresolved")])
    control = g.input('internal_control', 'Diluted internal control stock',
                      K.MOLECULAR, state=control_view, source=recovery_source)
    loading_view = deepcopy(x.state)
    control_strand = control.state.strands["internal control"]
    loading_view.strand("internal control", control_strand.segs,
                        label="Separate control mixed with the prepared FLAM-seq library")
    load_mix=g.input('load_mix','SourceDTT/SequelAdditive/SequelComplexDilutionBuffer',K.CONDITION)
    loaded = g.product('loaded_preparation', 'Prepared template and internal control mixed for the SMRT cell',
                       K.MOLECULAR, state=loading_view)
    g.react('loading_pool', 'Make an 85 µL template and control mix per SMRT cell', S.POOL,
            ((x, R.TEMPLATE), (control, R.TEMPLATE), (load_mix, R.CONDITION)),
            (loaded,), source=recovery_source)
    cell = g.input('smrt_cell_loading', 'Sequel SMRT Cell 1M v3; one 85 µL prepared mixture',
                   K.CONDITION)
    run_source = f'{setup_source}, steps 13–17'
    sequencer = g.input('sequel', 'PacBio Sequel with diffusion loading',
                         K.CONDITION, source=run_source)
    run_design = g.input('smrt_link_run_design', 'SMRT Link run design for diffusion loading',
                          K.CONDITION, source=run_source)
    library = g.product('library', 'Prepared SMRTbell and polymerase mixture loaded into the SMRT cell',
                        K.LIBRARY, state=loaded.state)
    g.react('load_smrt_cell', 'Load the 85 µL prepared mixture into the SMRT cell',
            S.GENERIC, ((loaded, R.TEMPLATE), (cell, R.CONDITION), (sequencer, R.CONDITION),
                        (run_design, R.CONDITION)),
            (library,), changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((control.id, load_mix.id, 'allocate_loading_template', 'loading_pool'),
                             recovery_source)
    g.declare_reviewed_scope((cell.id, sequencer.id, run_design.id, 'load_smrt_cell', library.id),
                             run_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=("Polymerase read",),
        read_uses={"Polymerase read": "Derive CCS reads, extract the UMI and poly(A) tail, and map the transcript"},
        limitation='Sequel Sequencing Kit 3.0 with diffusion loading and a 360–600 min movie. '
                   'CCS applies a minimum of three passes. Exact SMRTbell and priming geometry '
                   'remain open. Run Design uses insert-size-specific '
                   'loading and pre-extension guidance. Exact cited card and selected values remain open.'))
    g.add_source_item(SourceItem(
        'pending', 'Historical exact kit, substrate and sequencing geometry',
        'The authors identify detailed Protocol Exchange revision pex-398/v1 '
        '(DOI 10.21203/rs.2.10045/v1). The original body remains a source obligation '
             'for the PCR and SMRTbell handoffs. The DOI and cited Research Square '
             'article route did not return the original body. The Figure 1D workbook (MOESM4) tabulates '
        'raw, processed and mapped read-length distributions. Those distributions do not specify '
        'the preparation or SMRTbell primer stock. GEO GSE126465 identifies candidate '
        'HeLa S3 runs; read analysis awaits the cited library procedure review.'))
    return g


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p='ACGT'+'C'*9+'TTT';a=AnchoredCopy('ACGU',9)
    c('Anchored RT copies remaining tail and upstream RNA without artificialGI',a.first_strand(p),p+'T'*6+'ACGT')
    try:a.first_strand('ACGT'); rejected=False
    except ValueError:rejected=True
    c('Selected extension requires actual anchored register',rejected,True)
    g=protocol_graph();c('Tailing stop/cleanup precedes RT',g.steps['rna_primer_preheat'].inputs[0].material,'gi_clean_kept')
    recovered_rna = g.materials['gi_clean_kept'].state.strands['rna']
    primed = g.materials['rna_primer_preheat_product'].state.strands
    c('RT anchoring retains the recovered G/I-tailed template',
      (primed['rna'].segs, primed['rt1'].partner), (recovered_rna.segs, 'rna'))
    c('Released RT master mix distinguishes the nucleotide supply from SMARTScribe',
      {port.material: port.role for port in g.steps['rt'].inputs}['rt_dntps'], R.NUCLEOTIDES)
    c('PCR retains source RNA remnant scope', 'original RNA' in g.materials['pcr_product'].label,True)
    c('Exonuclease digestion precedes actual separation',g.steps['smrt_clean1'].inputs[0].material,'exo_product')
    c('TwoSMRTbellcleanupsarephysical',g.steps['smrt_clean2'].inputs[0].material,'smrt_clean1_kept')
    c('Sequencingprimerconditioningexcludeslibrary',tuple(i.material for i in g.steps['condition_sequencing_primer'].inputs),('sequencing_primer_stock','primer_condition_buffer'))
    c('Conditioned stock supplies the annealing reaction',
      g.steps['primer_bind'].inputs[1].material, 'conditioned_sequencing_primer')
    c('Annealed preparation supplies the polymerase complex',
      g.steps['polymerase_bind'].inputs[0].material, 'primer_bind_product')
    c('Bound complex proceeds to physical cleanup',
      g.steps['complex_clean'].inputs[0].material, 'polymerase_bind_product')
    c('Independentcontroladdedaftercomplexcleanup',g.steps['loading_pool'].inputs[1].material,'internal_control')
    c('Partial graph cannot publish',bool(g.publication_problems()),True)
    src=Source(sources_root()/'flam-seq__10.1038+s41592-019-0503-y'/'s41592-019-0503-y_41592_2019_503_MOESM3_ESM.pdf.txt','get_sources --slugs flam-seq__10.1038+s41592-019-0503-y')
    if have(c,src,label='published FLAM protocol'):
        t=src.path.read_text();c('Published RT and PCR primer 1 transcriptions', all(order in t for order in (RT1, PCR1)), True);c('Source says noethanol complex wash','do not wash with ethanol' in t,True)
    c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'flam-seq.html'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    from chemdraw import (
        MolecularState, Workflow, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel,
    )
    from page import head, info
    from seqprimers import ReadContent, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['rna_qc_kept']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, caption in (
        ('gi_tail_product', 'Mark the end of the poly(A) RNA',
         'The added G/I tract marks the end of the native A tract.'),
        ('rt_product', 'Copy the RNA from its tail boundary',
         'The anchored primer carries the ten-base identifier next to the G/I-derived interval.'),
        ('pcr_product', 'Amplify the selected cDNA',
         'The amplicon carries the tail and identifier together. The complete native primer contacts remain open.'),
        ('end_repair_product', 'Prepare flush cDNA ends',
         'End repair creates the local blunt face used for SMRTbell ligation.'),
        ('smrtbell_ligation_product', 'Attach the blunt SMRTbell adapter',
         'The drawing shows one representative junction. The intact hairpin and primer contact remain open.'),
        ('smrt_clean2_kept', 'Recover the adapter-bearing library',
         'Exonuclease treatment and successive purifications select the retained SMRTbell preparation.'),
    ):
        output = graph.materials[endpoint]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return "\n".join((
        head('FLAM-seq'), '<main class="wrap"><h1>FLAM-seq</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>A Sequel polymerase movie supplies repeated passes of the same SMRTbell '
        'insert. From the circular consensus sequence, the analysis extracts a ten-base '
        'molecular identifier, the poly(A) tail and the transcript. The UMI lies beside '
        'the G/I-derived interval. Exact SMRTbell primer contacts remain open.</p>',
        panel(graph.materials['smrt_qc_kept'].state.rows(),
              caption='INFERRED — retained cDNA interval and a local SMRTbell junction'),
        read_spec_table((ReadContent('Polymerase read', 'variable', 'Repeated passes of the same insert',
                                    plan.read_uses['Polymerase read']),),
                        'This local view leaves the SMRTbell sequencing primer contact open.'),
        '<h2>From the recovered poly(A) RNA to the retained library</h2>',
        workflow_panel(retained),
        '<details><summary>Full preparation and material outcomes</summary>',
        protocol_graph_panels(graph, private_preview=True, annotations=False),
        '</details>',
        '<details><summary>Sequel acquisition and deposited HeLa CCS records</summary>',
        info(plan.limitation),
        '<p>GEO identifies GSM3602165 and GSM3602166 as HeLa S3 and describes CCS before '
        'reorientation, tail extraction and transcript alignment. Their SRA records '
        'SRR8568871 and SRR8568872 contain variable-length stored reads from Sequel.</p>',
        '</details>',
        '<details><summary>Independent checks of the cleaned SMRTbell library</summary>',
        *(workflow_panel(workflow_from_protocol_graph(graph, endpoint,
                                                      stop_steps={'smrt_qc'}), reference=True)
          for endpoint in ('smrt_bioanalyzer_result', 'smrt_qubit_result')),
        '</details>',
        '<details><summary>Reference primer contacts and PCR cycle selection</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '</main>',
    ))
