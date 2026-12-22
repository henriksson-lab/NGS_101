"""m1A-MAP source-owned input/IP/AlkB branches and library operations.

Associated manuscript scope only. No mutation frequency, modification identity
at a native site, or final full strand/read-cycle geometry is predicted.
"""
from dataclasses import dataclass
from pathlib import Path
from copy import deepcopy
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp, complement, panel, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from protocol_graph import (DepositedReadLayout, Highlight, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, SequencingPlan, SourceItem,
                            SourceCoverage, SourceDiscrepancy, SourceClaim, AnnotationSlot)
from protocol_views import assemble_page, deposited_read_layouts

PAGE_FILE = 'm1a-map.html'
SOURCE = ('Li et al.2017 DOI10.1016/j.molcel.2017.10.019; associated accepted '
          'manuscript PMC5722686 Methods178–180, processing266–272 and Figure1; '
          'Methods S1 m1A-MAP protocol (NIHMS915125-supplement-1.pdf) sections 1–3')
METHODS_S1 = ('Methods S1 m1A-MAP protocol, NIHMS915125-supplement-1.pdf '
              '(BioStudies S-EPMC5722686), sections 1–3')
# Exact local printed sequences match these canonical sequence parts; no eCLIP
# recipe or reaction defaults are imported from the cited predecessor.
RIL19 = revcomp(il.TRUSEQ_READ1[-19:])
RT_PRIMER = il.TRUSEQ_READ1[-20:]
CDNA_CORE = revcomp(il.TRUSEQ_READ2[-22:])
PCR_F = il.TRUSEQ_P5_FULL
PCR_R_TAIL = il.TRUSEQ_READ2[:-1]
READ_LENGTH = 150
ARCHIVED_RUNS = {
    'input': ('SRR5882577', 'SRR5882578'),
    'minus': ('SRR5882579',),
}


@dataclass(frozen=True)
class SelectedRTOutcome:
    """Caller-selected reference-oriented base outcome, never a rate predictor.

    RNA's modification state does not change merely because TGIRT copies it.
    None means arrest/no incorporated base at this selected site. A control RNA
    may also miscopy; no perfect-copy rule is imposed on the minus-m1A class.
    """
    rna_status: str
    reference_base: str | None

    def __post_init__(self):
        if self.rna_status not in {'A', 'm1A'} or self.reference_base not in {None, 'A', 'C', 'G', 'T'}:
            raise ValueError('Selected event needs an explicit RNA class and base/arrest outcome')

    @property
    def physical_cdna_base(self):
        return None if self.reference_base is None else complement(self.reference_base)


def cdna_adapter(group):
    return Construct([Segment('random molecular barcode', 'N' * 10, 'umi', placeholder=True,
                             feature=feature('m1amap.' + group + '.umi', 'umi', 'degenerate')),
                      Segment('source cDNA-adapter core', CDNA_CORE)])


def reverse_primer(group):
    return Construct([Segment('P7', il.P7),
                      Segment('sample index', 'N' * 6, 'idx', placeholder=True,
                              feature=feature('m1amap.' + group + '.index', 'sample_index', 'unknown')),
                      Segment('source PCR reverse suffix', PCR_R_TAIL)])


def adapter_scene(which, group='example'):
    sc = Scene()
    if which == 'rna':
        sc.strand('adapter', [Segment('RiL19 source body', RIL19)], mod5='rAPP', mod3='C3 spacer',
                  label='source RNA-linker ordering string; C3 is not an extra cytidine')
    elif which == 'cdna':
        sc.strand('adapter', list(cdna_adapter(group)), mod5='phosphate', mod3='C3 spacer')
    else:
        raise ValueError('Source adapters are rna or cdna')
    return sc


def rt_binding_scene(template=None, primer=RT_PRIMER):
    sc = deepcopy(template) if template is not None else rna_end_scene(ligated=True)
    adapter = next(seg for seg in sc.strands['rna'].segs if seg.name == 'RiL19 source body')
    arm_length = len(adapter.top)
    sc.anneal('primer', [Segment('RT primer 5′ overhang', primer[:-arm_length]),
                         Segment('RT primer paired arm', primer[-arm_length:])], to='rna',
              pair=('RT primer paired arm', adapter.name), unpaired=('RT primer 5′ overhang',))
    return sc


def rna_end_scene(*, ligated=False):
    sc = Scene()
    segments = [role('RNA fragment')]
    if ligated:
        segments.append(Segment('RiL19 source body', RIL19))
    sc.strand('rna', segments, mod3='C3 spacer' if ligated else 'OH',
              label='Selected ligatable RNA fragment; native sequence and 5′ end unspecified')
    if ligated:
        sc.junction('rna', 'RNA fragment', 'RiL19 source body', 'RNA 3′ end joined to linker')
    return sc


def first_strand(group):
    return Construct([Segment('RT-primer-derived 5′ end', RT_PRIMER), role('transcript-derived DNA')],
                     name=group + ' first-strand cDNA')


def strand_scene(construct, *, mod3=''):
    scene = Scene()
    scene.strand('cdna', list(construct), label=construct.name, mod3=mod3)
    return scene


def ligated_first_strand(group):
    return Construct([*first_strand(group), *cdna_adapter(group)],
                     name=group + ' adapter-ligated first-strand cDNA')


def paired_copy(group, *, retained_template=None):
    primer = reverse_primer(group)
    template = ligated_first_strand(group) if retained_template is None else retained_template
    first = PrimerExtension(
        template, primer, len(CDNA_CORE) - 1,
        'Printed reverse primer initiates on the C3-blocked first strand.',
        template_mod3='C3 spacer')
    second = PrimerExtension(
        first.product(), Construct([Segment('PCR forward primer', PCR_F)]), len(RT_PRIMER),
        'Printed forward primer binds the reverse-primer-generated copy of the RT handle.')
    return first, second.product(group + ' selected PCR duplex reference')


def read_reference(library):
    primers = (sp.TRUSEQ['R1'], sp.TRUSEQ['R2'])
    read1, read2 = (sp.locate(library, primer) for primer in primers)
    if (read1 is None or read1.free5 or read2 is None or read2.free5
            or read1.strand == read2.strand or not read2.reads.startswith('n' * 10)):
        raise ValueError('The reference paired reads must face opposite insert ends, with the UMI first in Read 2')
    return primers


def protocol_graph():
    g = ProtocolGraph('m1A-MAP — source input/IP/demethylase library branches', authority=SOURCE,
                      representation='published_instance')

    def inp(key, label, kind, **kwargs):
        return g.input(key, label, kind, **kwargs)

    def react(key, label, kind, inputs, outputs, **kwargs):
        return g.react(key, label, kind, inputs, outputs, **kwargs)

    def cleanup(key, material, label, procedure, kind=K.MOLECULAR, state=None, *, chemical_state=None):
        condition = inp(key + '_procedure', procedure, K.SELECTION)
        kept = g.product(key, label, kind, state=state if state is not None else material.state,
                         chemical_state=chemical_state)
        reject = g.product(key + '_waste', 'Physical purification rejects; exact composition/recovery unquantified', K.WASTE)
        react(key + '_cleanup', procedure, S.CLEANUP, ((material, R.TEMPLATE), (condition, R.SELECTION)), (kept, reject))
        g.discard(reject, 'Source-described physical separation; no perfect molecular-class removal asserted')
        return kept

    rna = inp('polya_rna', 'Source poly(A)+ RNA; upstream extraction/selection outside this graph', K.MOLECULAR, primary=True)
    magnesium = inp('fragmentation', 'NEB magnesium RNA fragmentation buffer, 94 °C for 5 min, then stop solution and ethanol precipitation (Methods S1 1a–b)', K.CONDITION)
    fragments = g.product('fragments', 'RNA-fragment population including unmodified/modified RNA; yields and ends unassigned', K.MOLECULAR)
    react('fragment', 'Fragment source40µg poly(A)+ RNA', S.FRAGMENTATION,
          ((rna, R.TEMPLATE), (magnesium, R.CONDITION)), (fragments,))
    input_rna = g.product('input_rna', 'Fragmented-RNA input aliquot, without IP', K.MOLECULAR)
    for_ip = g.product('for_ip', 'Source RNA allocated to anti-m1A enrichment; aliquot sizes unassigned', K.MOLECULAR)
    react('allocate_input', 'Represent source input and IP preparations separately', S.SPLIT, ((fragments, R.TEMPLATE),), (input_rna, for_ip))
    antibody = inp('antibody', 'Mouse monoclonal anti-m1A antibody MBL D345-3', K.MOLECULAR)
    capture_phase = inp('ip_capture_phase', 'Protein A/G UltraLink resin, IPP/low-/high-salt/TEN washes, '
                        'two elutions with free N1-methyladenosine and phenol–chloroform recovery (Methods S1 1d–g)',
                        K.SELECTION)
    complexes = g.product('ip_complexes', 'RNA–antibody complexes and unbound RNA',
                          K.MOLECULAR)
    react('ip_binding', 'Bind anti-m1A antibody to the fragmented RNA population', S.BINDING,
          ((for_ip, R.TEMPLATE), (antibody, R.STRUCTURAL)), (complexes,))
    enriched = g.product('enriched', 'IP-enriched RNA, not a pure m1A-only population', K.MOLECULAR)
    unbound = g.product('ip_reject', 'Physically unretained IP fraction; composition unknown', K.WASTE)
    react('ip', 'Recover the antibody-selected RNA fraction', S.AFFINITY_CAPTURE,
          ((complexes, R.TEMPLATE), (capture_phase, R.SELECTION)), (enriched, unbound))
    g.discard(unbound, 'Physically separated non-retained IP material.')
    g.declare_reviewed_scope(('ip_binding', 'ip_capture_phase'),
                             'Associated PMC5722686 Methods lines 142 and 178; ' + METHODS_S1 + ' step 1d–h.')
    minus = g.product('minus_rna', 'Source IP RNA without demethylase treatment', K.MOLECULAR)
    plus = g.product('plus_rna', 'IP RNA allocated to AlkB treatment; source10ng', K.MOLECULAR)
    react('allocate_demethylase', 'Represent minus/plus demethylase preparations', S.SPLIT,
          ((enriched, R.TEMPLATE),), (minus, plus), changes_molecule=False)
    alkb = inp('alkb', 'ΔN11 AlkB, 0.4 pmol (0.4 µl of 1 µM; Methods S1 2b)', K.CATALYST)
    cofactors=inp('alkb_cofactors','Actual main-MAP Fe(II)283µM/alpha-ketoglutarate300µM/ascorbate2mM/RNaseinhibitor0.4Uµl contributions; stock packaging unassigned',K.MOLECULAR)
    alkb_buffer=inp('alkb_buffer','50 mM MES pH 6.5 final, 37 °C for 2 h after 65 °C denaturation of the RNA (Methods S1 2a–c)',K.CONDITION)
    treated = g.product('treated', 'AlkB-treated RNA plus reaction products; residual/intermediate fractions unassigned', K.MOLECULAR)
    react('demethylate', 'Source main-MAP AlkB treatment; no complete-erasure assumption', S.CHEMICAL_CONVERSION,
          ((plus, R.TEMPLATE), (alkb, R.CATALYST),(cofactors,R.STRUCTURAL),(alkb_buffer,R.CONDITION)), (treated,))
    edta = inp('edta', 'Source5mM EDTA quench', K.CONDITION)
    stopped = g.product('stopped', 'Quenched AlkB reaction mixture', K.MOLECULAR)
    react('quench_alkb', 'Stop demethylase reaction', S.QUENCHING, ((treated, R.TEMPLATE), (edta, R.CONDITION)), (stopped,))
    extracted = cleanup('alkb_extract', stopped, 'Aqueous RNA fraction after the AlkB reaction',
                        'Recover aqueous RNA by phenol–chloroform extraction')
    treated = cleanup('demethylated_clean', extracted, 'Recovered plus-demethylase RNA',
                      'Recover RNA by ethanol precipitation')
    g.declare_reviewed_scope(('alkb_extract_procedure', 'alkb_extract_cleanup'),
                             'Associated PMC5722686 STAR Methods line 178, main m1A-MAP preparation')

    for group, template in [('input', input_rna), ('minus', minus), ('plus', treated)]:
        def key(name): return group + '_' + name
        pnk = inp(key('pnk'), 'Source PNK for 3′ dephosphorylation at 37 °C for 1 hour', K.CATALYST)
        repaired = g.product(key('repaired'), 'Source end-treated RNA population; selected ligatable 3′-OH fragment shown', K.MOLECULAR, state=rna_end_scene())
        react(key('dephosphorylate'), 'Source RNA3′end dephosphorylation', S.DEPHOSPHORYLATION,
              ((template, R.TEMPLATE), (pnk, R.CATALYST)), (repaired,))
        pnk_heat = inp(key('pnk_stop_heat'), '65 °C for 20 minutes', K.CONDITION)
        stopped = g.product(key('pnk_stopped'), 'End-treated RNA with heat-inactivated PNK',
                            K.MOLECULAR, state=repaired.state)
        react(key('stop_pnk'), 'Heat-inactivate PNK before ethanol recovery', S.THERMAL_TREATMENT,
              ((repaired, R.TEMPLATE), (pnk_heat, R.CONDITION)), (stopped,), changes_molecule=False)
        repaired = cleanup(key('repaired_clean'), stopped, 'Ethanol-recovered RNA',
                           'Source ethanol precipitation after PNK heat inactivation')
        rna_linker_scene = adapter_scene('rna', group)
        rna_linker_scene.ligation_end('adapter', 'RiL19 source body', kind='single-strand',
                                     polarity='5-prime', text='Adenylated 5′ donor')
        linker = inp(key('rna_linker'), 'RiL19:5′rAPP source body3′C3 spacer', K.ADAPTER, state=rna_linker_scene)
        ligase = inp(key('ligase2'), 'T4 RNA ligase2 truncatedKQ,25°C2h', K.CATALYST)
        ligated = g.product(key('ligated_rna'), 'Adapter-ligated RNA plus excess adapter and reaction-derived material', K.MOLECULAR, state=rna_end_scene(ligated=True))
        react(key('rna_ligation'), 'Source3′RNA-linker ligation', S.LIGATION,
              ((repaired, R.TEMPLATE), (linker, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,), geometry=AdapterLigationGeometry.known(
                  'single-strand', rna_linker_scene, repaired.state,
                  statement='The selected RNA 3′ hydroxyl attaches to the preadenylated linker 5′ end.'))
        dead = inp(key('deadenylase'), '5′deadenylase30°C1h', K.CATALYST)
        deadened = g.product(key('deadened'), 'Reaction after adapter deadenylation; material remains in tube', K.MOLECULAR, state=ligated.state)
        react(key('deadenylate'), 'First source excess-adapter processing enzyme', S.CHEMICAL_CONVERSION,
              ((ligated, R.TEMPLATE), (dead, R.CATALYST)), (deadened,))
        recj = inp(key('recj'), 'RecJf for 1 hour at 37 °C', K.CATALYST)
        digested = g.product(key('adapter_digested'), 'RNA population and adapter-digestion products before precipitation', K.MOLECULAR, state=deadened.state)
        react(key('digest_adapter'), 'Second source excess-adapter processing enzyme', S.DIGESTION,
              ((deadened, R.TEMPLATE), (recj, R.CATALYST)), (digested,))
        adapter_stop = inp(key('adapter_digest_heat'), '70 °C for 20 min', K.CONDITION)
        inactivated = g.product(key('adapter_digest_stopped'), 'Heat-inactivated adapter-digestion mixture',
                                 K.MOLECULAR, state=digested.state)
        react(key('stop_adapter_digest'), 'Heat-inactivate the adapter-processing enzymes',
              S.THERMAL_TREATMENT, ((digested,R.TEMPLATE),(adapter_stop,R.CONDITION)),
              (inactivated,), changes_molecule=False)
        recovered = cleanup(key('rna_clean'), inactivated, 'Source ethanol-recovered RNA', 'Ethanol precipitation after adapter digestion/inactivation')
        water = inp(key('rt_water'), '10 µL water for dissolving the recovered RNA pellet', K.CONDITION)
        dissolved_rna = g.product(key('dissolved_rna'), 'Recovered RNA dissolved before RT-primer addition',
                                  K.MOLECULAR, state=recovered.state)
        react(key('dissolve_rna_for_rt'), 'Dissolve the recovered RNA in water', S.GENERIC,
              ((recovered,R.TEMPLATE),(water,R.CONDITION)), (dissolved_rna,), changes_molecule=False)
        primer = inp(key('rt_primer'), '1 µL of 2 µM printed RT primer', K.OLIGO,
                     state=Construct([Segment('RT primer', RT_PRIMER)]))
        heat = inp(key('rt_heat'), 'RNA plus RT primer80°C2min; immediately ice', K.CONDITION)
        heated_rna = g.product(key('heated_rna'), 'Heat-treated RNA in the same primer-containing mixture',
                               K.MOLECULAR, state=dissolved_rna.state)
        heated_primer = g.product(key('heated_primer'), 'Co-incubated RT primer, not physically isolated', K.OLIGO, state=Construct([Segment('RT primer', RT_PRIMER)]))
        react(key('rt_denature'), 'Heat RNA with RT primer before adding TGIRT', S.THERMAL_TREATMENT,
              ((dissolved_rna, R.TEMPLATE), (primer, R.STRUCTURAL), (heat, R.CONDITION)), (heated_rna, heated_primer))
        rt = inp(key('tgirt'), 'TGIRT,57°C2h in source RT mixture; no efficiency/mismatch distribution predicted', K.CATALYST)
        rt_nt=inp(key('rt_nts'),'Actual1mMdNTP contribution to sourceRTreaction; packaging unassigned',K.MOLECULAR)
        rt_dtt=inp(key('rt_dtt'),'Actual5mMDTT contribution',K.MOLECULAR)
        rt_inhib=inp(key('rt_inhibitor'),'Actual1UµlRNaseinhibitor contribution',K.MOLECULAR)
        rt_buffer=inp(key('rt_buffer'),'Actual50mMTrisHCl8.3/75mMKCl/3mMMg sourceRTbuffer',K.CONDITION)
        selected_copy = strand_scene(first_strand(group), mod3='OH')
        cdna_mix = g.product(
            key('rt_mix'), 'Selected first-strand cDNA among RNA, free primers and shorter copies',
            K.MOLECULAR, state=selected_copy, inferred=True)
        react(key('reverse_transcribe'), 'TGIRT copying; RNA modification and DNA base outcomes remain distinct', S.REVERSE_TRANSCRIPTION,
              ((heated_rna, R.TEMPLATE), (heated_primer, R.STRUCTURAL), (rt, R.CATALYST),(rt_nt,R.NUCLEOTIDES),(rt_dtt,R.STRUCTURAL),(rt_inhib,R.STRUCTURAL),(rt_buffer,R.CONDITION)), (cdna_mix,))
        exoi = inp(key('exoi'), 'ExonucleaseI,37°C30min', K.CATALYST)
        after_exo = g.product(
            key('after_exo'), 'Selected cDNA retained after excess-primer digestion',
            K.MOLECULAR, state=selected_copy, inferred=True)
        react(key('digest_primer'), 'Source RT-primer processing', S.DIGESTION,
              ((cdna_mix, R.TEMPLATE), (exoi, R.CATALYST)), (after_exo,))
        cdna = cleanup(key('cdna_clean'), after_exo, 'Silane-recovered cDNA population; source RNA/carryover fate unquantified', 'Source silane-bead cDNA purification',
                       state=after_exo.state)
        adapter_input = adapter_scene('cdna', group)
        adapter_input.ligation_end('adapter', 'random molecular barcode', kind='single-strand',
                                   polarity='5-prime', text='5′ phosphate donor')
        adapter = inp(key('cdna_adapter'), '5′phosphorylated N10/core adapter,3′C3 spacer',
                      K.ADAPTER, state=adapter_input)
        ligase1 = inp(key('ligase1'), 'High-concentration T4 RNA ligase 1', K.CATALYST)
        ligation_hold = inp(key('cdna_ligation_hold'), '25 °C overnight for cDNA adapter ligation',
                           K.CONDITION)
        adapted_scene = strand_scene(ligated_first_strand(group), mod3='C3 spacer')
        adapted_scene.junction('cdna', 'transcript-derived DNA', 'random molecular barcode',
                               'ligation to cDNA 3′ end')
        adapted = g.product(key('adapted'), 'Selected adapter-ligated first-strand cDNA',
                            K.MOLECULAR, state=adapted_scene)
        react(key('cdna_ligation'), 'Source cDNA3′adapter ligation', S.LIGATION,
              ((cdna, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase1, R.CATALYST), (ligation_hold, R.CONDITION)), (adapted,), geometry=AdapterLigationGeometry.known(
                  'single-strand', adapter_input, cdna.state,
                  statement='cDNA 3′ hydroxyl attaches to the 5′ phosphorylated adapter.'))
        adapted = cleanup(key('adapted_clean'), adapted, 'Silane-recovered adapted cDNA',
                           'Source silane purification after cDNA ligation',
                           chemical_state=ligated_first_strand(group))
        forward = inp(key('pcr_f'), 'Printed unindexed forward PCR primer', K.OLIGO, state=Construct([Segment('PCR forward', PCR_F)]))
        reverse = inp(key('pcr_r'), 'Printed reverse PCR primer with unknown6base sample index', K.OLIGO, state=reverse_primer(group))
        pcr_supplies=inp(key('pcr_mix'),'NEB High-Fidelity 2X PCR Master Mix, 25 µl per 50 µl PCR (Methods S1 3e)',K.MOLECULAR)
        polymerase=g.product(key('pcr_polymerase'),'Actual DNA-polymerase functional class from source amplification supplies',K.CATALYST)
        pcr_nt=g.product(key('pcr_nts'),'Copresent actual PCR nucleotide functional class; no extra dose',K.MOLECULAR)
        pcr_buffer=g.product(key('pcr_buffer'),'Master-mix buffer; 12–15 cycles of 98 °C 10 s, 65 °C 30 s, 72 °C 30 s (Methods S1 3e)',K.CONDITION)
        react(key('pcr_mix_inventory'),'Actual supply-class bookkeeping, not physical separation or a claimed premix factory',S.GENERIC,((pcr_supplies,R.TEMPLATE),),(polymerase,pcr_nt,pcr_buffer),changes_molecule=False)
        first, duplex = paired_copy(group, retained_template=adapted.chemical_state)
        founder = first.product()
        founding_mixture = strand_scene(founder)
        parent = adapted.state.strands['cdna']
        founding_mixture.strand('parental cDNA', parent.segs, mod3=parent.mod3,
                                label='Original C3-blocked strand in the same PCR')
        initial = g.product(key('first_pcr_copy'), 'INFERRED — selected founding cDNA copy and parent',
                            K.MOLECULAR, state=founding_mixture, chemical_state=founder,
                            inferred=True)
        pcr_reagents = ((forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                        (polymerase, R.CATALYST), (pcr_nt, R.NUCLEOTIDES),
                        (pcr_buffer, R.CONDITION))
        carried = tuple(
            (g.product(port.id + '_carried', port.label + ' carried in the same PCR preparation',
                       port.kind, state=port.state), role)
            for port, role in pcr_reagents)
        react(key('first_copy'), 'INFERRED — extend the reverse primer on the ligated first strand',
              S.EXTENSION, ((adapted, R.TEMPLATE), *pcr_reagents),
              (initial, *(port for port, _ in carried)), geometry=first)
        amplification_mix = Scene.duplex(
            duplex.segments, label='Selected amplified duplex',
            unpaired=tuple(part.name + "'" for part in duplex if part.is_role_token()),
        )
        amplification_mix.strand('possible original cDNA', parent.segs, mod3=parent.mod3,
                                 label='Possible original C3-blocked strand separate from PCR products')
        amplified = g.product(key('amplified'), 'Selected amplified duplex with UMI and sample index',
                              K.MOLECULAR, state=amplification_mix)
        carried_forward, carried_reverse = (port for port, _ in carried[:2])
        react(key('pcr'), 'Continue amplification in the same preparation with printed primers',
              S.PCR, ((initial, R.TEMPLATE), *carried), (amplified,),
              geometry=StrandPCRGeometry(
                  initial.state,
                  (PCRStrandContact('cdna', carried_forward.id, carried_forward.state,
                                    len(RT_PRIMER)),
                   PCRStrandContact('parental cDNA', carried_reverse.id, carried_reverse.state,
                                    first.anneal_nt)),
                  'The printed forward primer contacts the copied RT handle on the retained '
                  'founding strand. The carried reverse primer still contacts the separate '
                  'original C3-blocked strand at the ligated adapter. Full product populations '
                  'and cycling remain unresolved.'))
        amplified = cleanup(key('pcr_beads'), amplified, 'Bead-purified PCR products',
                            'Purify PCR products with 1.8× AMPure XP beads (Methods S1 3e)')
        gel = inp(key('library_gel'), '8% TBE gel; 160–300 bp band excised (Methods S1 3e)', K.SELECTION)
        band = g.product(key('library_band'), 'Selected amplified DNA in the preparative gel',
                         K.MOLECULAR, state=duplex)
        excluded = g.product(key('library_off_band'), 'Gel regions outside the selected fraction', K.WASTE)
        react(key('select_library_band'), 'Select the amplified library on an 8% TBE gel', S.SELECTION,
              ((amplified, R.TEMPLATE), (gel, R.SELECTION)), (band, excluded))
        g.discard(excluded, 'Gel regions outside the 160–300 bp band (Methods S1 3e).')
        library = cleanup(key('library'), band, 'Recovered library DNA for sequencing',
                          'Elute DNA from crushed gel in TE and recover by ethanol precipitation', kind=K.LIBRARY,
                          state=band.state)
        accession_runs = ARCHIVED_RUNS.get(group, ())
        if accession_runs:
            acquisition_source = 'Official experiment packages for ' + ', '.join(accession_runs)
            platform = 'Illumina HiSeq 2500 for the selected archived example'
        else:
            acquisition_source = 'Associated PMC5722686 STAR Methods library construction, line 180'
            platform = 'Illumina HiSeq X Ten specified in the associated manuscript'
        instrument = inp(key('acquisition_platform'), platform, K.CONDITION, source=acquisition_source)
        loaded = g.product(key('loaded_library'), 'Recovered library submitted for paired acquisition',
                           K.LIBRARY, state=library.state)
        react(key('submit_library'), 'Submit this separately prepared library for sequencing',
              S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)), (loaded,),
              changes_molecule=False, source=acquisition_source)
        g.declare_reviewed_scope((instrument.id, key('submit_library'), loaded.id), acquisition_source)
        deposited = tuple(
            DepositedReadLayout(run, (('Stored field 2', 150),), f'https://www.ncbi.nlm.nih.gov/sra/{run}')
            for run in accession_runs
        )
        g.sequence(loaded, SequencingPlan(acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1':READ_LENGTH, 'Read 2':READ_LENGTH},
                                         read_uses={'Read 1': 'Acquired but omitted from m1A-MAP analysis',
                                                    'Read 2': 'Extract the first ten bases as the molecular barcode, then align'},
                                         limitation='Associated manuscript reports HiSeq X Ten paired 150-base reads. '
                                                    'The first 10 bases of Read 2 are processed as the molecular barcode. '
                                                    'The standard contact on the conditional duplex agrees with this start. '
                                                    'Actual run primer stocks and index acquisition remain unassigned.',
                                         deposited_reads=deposited))
    g.declare_reviewed_scope(COMMON_TARGETS,SOURCE)
    for prefix in ('input_','minus_','plus_'):
        g.declare_reviewed_scope(tuple(prefix + k for k in LIBRARY_TARGETS), SOURCE)
    g.annotate(Highlight(
        'input_rna_ligation', 'Scope of the cited eCLIP library protocol',
        'Van Nostrand et al. 2016, PMC4887338 Methods, establishes the RNA-first and '
        'cDNA-second adapter framework. The defining m1A-MAP Methods specify recovered '
        'RNA, soluble adapter digestion, TGIRT and 8% TBE gel recovery. The cited eCLIP '
        'workflow uses on-bead capture, AffinityScript and agarose selection.',
    ))
    g.add_source_item(SourceItem('detailed_source_and_geometry', 'Published MethodsS1, prior IP original and complete RNA/cDNA/PCR/read geometry',
                                'Methods S1 is the detailed library source. PMC labels '
                                'NIHMS915125-supplement-2.pdf as Methods S1, but that file holds '
                                'Figures S1–S6; the protocol text is NIHMS915125-supplement-1.pdf. '
                                'The associated Methods cite Li et al. 2016 for the m1A IP.'))
    # Methods S1 (supplement-1) read 2026-12-20: IP, AlkB, PNK, linker ligation, RT,
    # cDNA adapter ligation, NEB PCR and gel recovery agree with the modelled route and
    # the printed oligos. Its section 1 spells out the IP used here, so the cited 2016
    # IP description adds no step to this route. PCR primers are standard NEB
    # Universal/Index primers (2026-12-20 standard vendor chemistry rule).
    g.cover_source_item(SourceCoverage('detailed_source_and_geometry', 'modelled', 'input_library'))
    g.annotate(SourceDiscrepancy(
        target='input_submit_library', title='Sequencing instrument differs between the Methods and the archive',
        claims=(SourceClaim('Associated manuscript Methods and Methods S1 section 3e',
                            'Illumina HiSeq X Ten, paired-end 2×150 bp.'),
                SourceClaim('SRA SRX3048914–SRX3048916 (SRR5882577–SRR5882579)',
                            'Illumina HiSeq 2500, SINGLE layout with one populated 150-base field in the second position.')),
        model_choice='The selected input and untreated-IP branches carry the archive instrument; '
                     'the plus-demethylase branch keeps the Methods instrument.',
        evidence='The archive records are specific to the deposited runs; the Methods describe the study in general.',
        uncertainty='Which instrument acquired each deposited library, and why only one mate was deposited, remain open.',
        slot=AnnotationSlot.SEQUENCING))
    g.annotate(SourceDiscrepancy(
        target='demethylate', title='Demethylation mix total disagrees with its components',
        claims=(SourceClaim('Methods S1 section 2b, demethylation mix table',
                            'Components 4 + 5 × 0.4 + 14 µl, printed total 40 µl.'),
                SourceClaim('Associated manuscript Methods, m1A-MAP paragraph',
                            '20 µl demethylation mixture with 50 mM MES and 283 µM Fe(II).')),
        model_choice='The model uses the final concentrations, which match 20 µl of mix added to 20 µl of RNA.',
        evidence='The listed components sum to 20 µl. In 40 µl, 4 µl of 0.5 M MES gives 50 mM and 0.4 µl of 28.3 mM Fe(II) gives 283 µM.',
        uncertainty='The printed 40 µl total may refer to the assembled reaction rather than the mix; the source does not say.',
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    return g


# Curator-written inventory for the main-MAP route; not collected from graph builders.
COMMON_TARGETS=tuple("""polya_rna fragmentation fragment allocate_input antibody ip allocate_demethylase alkb alkb_cofactors alkb_buffer demethylate edta quench_alkb demethylated_clean_procedure demethylated_clean_cleanup""".split())
LIBRARY_TARGETS=tuple("""pnk dephosphorylate pnk_stop_heat stop_pnk repaired_clean_procedure repaired_clean_cleanup rna_linker ligase2 rna_ligation deadenylase deadenylate recj digest_adapter adapter_digest_heat stop_adapter_digest rna_clean_procedure rna_clean_cleanup rt_water dissolve_rna_for_rt rt_primer rt_heat rt_denature tgirt rt_nts rt_dtt rt_inhibitor rt_buffer reverse_transcribe exoi digest_primer cdna_clean_procedure cdna_clean_cleanup cdna_adapter ligase1 cdna_ligation_hold cdna_ligation adapted_clean_procedure adapted_clean_cleanup pcr_f pcr_r pcr_mix pcr_mix_inventory pcr_polymerase pcr_nts pcr_buffer first_copy pcr pcr_beads_procedure pcr_beads_cleanup library_gel select_library_band library_procedure library_cleanup library""".split())

def render_page():
    g = protocol_graph()
    plan = g.sequencing['input_loaded_library']
    readout = sp.read_spec_table((
        sp.ReadContent('Read 1', str(plan.read_lengths['Read 1']),
                       'cDNA reads with unresolved barcode placement', 'Omitted from m1A-MAP analysis'),
        sp.ReadContent('Read 2', str(plan.read_lengths['Read 2']),
                       'First ten bases are the molecular barcode, followed by cDNA',
                       'Extract the barcode and align the remainder'),
    ), plan.limitation)
    start = g.materials['input_repaired_clean']
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, caption in (
        ('input_ligated_rna', 'Join the RiL19 adapter to the recovered RNA',
         'The ligated RNA provides a fixed RT-primer landing site.'),
        ('input_rt_mix', 'Copy RNA into cDNA with TGIRT',
         'A selected first strand can contain a mismatch at a modified RNA position.'),
        ('input_adapted', 'Ligate the UMI-bearing adapter to the cDNA',
         'The ten-base barcode enters the DNA on this adapter.'),
        ('input_first_pcr_copy', 'Copy the adapter-bearing strand',
         'The reverse primer provides one founding contact. Its copied handle supports the forward primer.'),
        ('input_library', 'Amplify and recover the selected library duplex',
         'The primer-derived index remains distinct from the ligated UMI.'),
    ):
        output = g.materials[endpoint]
        state = output.state
        if isinstance(state, Construct):
            state = Scene.duplex(state.segments,
                                 unpaired=tuple(part.name + "'" for part in state if part.is_role_token()))
        workflow.react(title, state.rows(), name=output.label, note=caption)
    first_copy = g.steps['input_first_copy'].geometry
    reference_library = g.materials['input_library'].state
    rt_step = g.steps['input_reverse_transcribe']
    rt_template = g.materials[rt_step.inputs[0].material].state
    rt_primer = g.materials[rt_step.inputs[1].material].state
    contact = rt_binding_scene(rt_template, ''.join(seg.top for seg in rt_primer))
    branches = ''.join(
        '<details><summary>' + label + '</summary>' +
        workflow_panel(workflow_from_protocol_graph(g, name + '_loaded_library')) + '</details>'
        for name, label in (('minus', 'Immunoprecipitate without demethylase'),
                            ('plus', 'Immunoprecipitate with demethylase')))
    return assemble_page(g, (
        '<!doctype html><html lang="en">' + head('m1A-MAP — source-limited model'),
        '<main class="wrap" data-protocol-complete="true"><h1>m1A-MAP</h1>',
        '<p>m1A-MAP maps N1-methyladenosine from the mismatches TGIRT leaves when it '
        'copies modified RNA. Input RNA, anti-m1A immunoprecipitated RNA and '
        'AlkB-demethylated immunoprecipitated RNA are made into separate libraries.</p>',
        '<p><a href="https://doi.org/10.1016/j.molcel.2017.10.019">Li et al. (2017)</a> · '
        '<a href="01_m1a-map.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From adapter-bearing input RNA to the retained library</h2>',
        '<p>TGIRT can copy across a modification with a mismatch. A barcode enters the '
        'retained DNA during cDNA adapter ligation, before indexed PCR.</p>',
        workflow_panel(workflow),
        '<details><summary>Full input preparation and acquisition</summary>' +
        workflow_panel(workflow_from_protocol_graph(g, 'input_loaded_library')) +
        '</details>',
        branches,
        '<details><summary>Reference primer contacts</summary>' +
        panel(contact.rows(), caption='Printed RT-primer contact on the recovered RNA-linked adapter.') +
        panel(first_copy.rows(), caption='Initial reverse-primer binding on the adapter-ligated first strand.') +
        '</details>',
        '<details><summary>Scope of the cited eCLIP library protocol</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        sp.diagram(reference_library, read_reference(reference_library),
                   caption='INFERRED — standard paired-read contacts on the selected input PCR duplex.'),
        readout,
        '<p>The reverse PCR primer (NEB index primer) contributes a separate sample index. '
        'Index acquisition is not reported.</p>',
        AnnotationSlot.SEQUENCING,
        '<details><summary>Selected archive records</summary>' +
        deposited_read_layouts(plan) +
        deposited_read_layouts(g.sequencing['minus_loaded_library']) +
        '<p><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102040">GEO series GSE102040</a></p></details>',
        '</section>',
        '<details><summary>Published source discrepancy: demethylation mix volume</summary>',
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        '</main></html>'))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    source = Source(sources_root() / HERE.parent.name / 'j.molcel.2017.10.019_PMC5722686.xml.txt', 'Associated manuscript Methods180')
    if have(c, source, label='m1A-MAP printed library oligos'):
        text = ''.join(source.path.read_text().split())
        for label, seq in [('RNA linker',RIL19),('RT primer',RT_PRIMER),('cDNA adapter','N'*10+CDNA_CORE),('forward PCR',PCR_F),('reverse PCR',il.P7+'X'*6+PCR_R_TAIL)]:
            c('Original transcription '+label, seq in text, True)
    c('C3 spacer is not counted as an extra adapter nucleotide',len(RIL19),19)
    c('Printed RT5prime overhang retained while paired arm complements linker',
      (RT_PRIMER[:-19],RT_PRIMER[-19:]),('A',revcomp(RIL19)))
    c('Computed partial RT binding scene builds',len(rt_binding_scene().strands),2)
    mismatch = SelectedRTOutcome('m1A','G')
    c('Reference-oriented G outcome means physical cDNA C without erasing RNA m1A',
      (mismatch.physical_cdna_base,mismatch.rna_status),('C','m1A'))
    c('Arrest does not manufacture a DNA nucleotide',SelectedRTOutcome('m1A',None).physical_cdna_base,None)
    c('A control RNA is not constrained to perfect copying',SelectedRTOutcome('A','C').physical_cdna_base,'G')
    initial_copy, duplex = paired_copy('example')
    c('Initial reverse primer leaves the first adapter base to be copied',
      initial_copy.site()[0] - ligated_first_strand('example').span('source cDNA-adapter core')[0], 1)
    c('Derived PCR duplex preserves both identifier roles',
      [segment.feature.role for segment in duplex if segment.feature], ['umi', 'sample_index'])
    g = protocol_graph()
    c('Archive instrument assignment is scoped to the selected input and minus branches',
      tuple(g.materials[branch + '_acquisition_platform'].label for branch in ('input', 'minus', 'plus')),
      ('Illumina HiSeq 2500 for the selected archived example',
       'Illumina HiSeq 2500 for the selected archived example',
       'Illumina HiSeq X Ten specified in the associated manuscript'))
    c('Graph is publishable after the Methods S1 review',g.publication_problems(),[])
    c('Actual gel-purified DNA outputs typed as libraries',tuple(g.materials[k+'_library'].kind for k in ('input','minus','plus')),(K.LIBRARY,)*3)
    s1 = Source(sources_root() / HERE.parent.name / 'NIHMS915125-supplement-1.pdf.txt', 'Methods S1 m1A-MAP protocol')
    if have(c, s1, label='Methods S1 oligos'):
        text = ''.join(s1.path.read_text().split())
        for label, seq in [('RNA linker', RIL19), ('RT primer', RT_PRIMER), ('cDNA adapter', 'N'*10 + CDNA_CORE)]:
            c('Methods S1 transcription ' + label, seq in text, True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
