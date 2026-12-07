"""Clark et al. 2018: selected EL16 scNMT-seq branch with native molecular roles."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'lib')]
from chemdraw import Construct, Scene, Segment, feature, revcomp
from protocol_model import role
import illumina as il
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind,
                            SequencingPlan, Terminal, Disposition)
import seqprimers as sp

TITLE = 'scNMT-seq — RNA, DNA methylation and accessibility'
NOTES = '01_scnmt-seq.html'
SOURCE = ('Clark et al., Nature Communications (2018), '
          '<a href="https://doi.org/10.1038/s41467-018-03149-4">doi:10.1038/s41467-018-03149-4</a>; '
          'published PMC5823944 Methods136–144 and interpretation Results.')
SUMMARY = ('The selected EL16 cohort uses paired-end 125-base reads for both branches. '
           'RNA reads report transcript sequence. Bisulfite-DNA reads report methylation '
           'and GpC accessibility. The branches retain matching plate-well identity.')
CAVEAT = ('The capture panel shows a representative paired oligo-dT/poly(A) interval. '
          'Native tail length and duplex occupancy remain variable. The source names 6NF for both DNA synthesis stages. Its native sequence, handle and '
          'tail width remain unassigned; the earlier borrowed N9 scBS-seq scaffold is removed. '
          'Smart-seq2 TSO identity also remains unassigned: Picelli2013 SupplementaryTable2 '
          '(rGrG+G row) prints AC, while Picelli2014 ReagentSetup prints ACAT. These are '
          'different published options; citing both does not choose '
          'the study oligo. The ISPCR diagrams check two contacts on consecutive representative copies. '
          'Native index members, cycle '
          'allocation and PCR geometry remain unassigned. GCG ambiguity and CCG off-target '
          'marking are computational interpretation exclusions, not DNA purification fractions.')

RNA_INDEX = feature('scnmt_rna_index', 'sample_index', 'unknown', group='plate_well',
                    note='Sample/plate-well identity; native index member, count and width unassigned.')
DNA_INDEX = feature('scnmt_dna_itag', 'sample_index', 'unknown', group='plate_well',
                    note='iTAG-associated sample/plate-well identity; member and width unassigned.')
ISPCR = 'AAGCAGTGGTATCAACGCAGAGT'
SMART_TSO_COMMON_REGION = 'AAGCAGTGGTATCAACGCAGAGTAC'
RNA_LIBRARY = Construct([role('native RNA end A'), role('transcript-derived DNA insert'),
                         role('native indexed RNA end region; geometry/count unassigned',
                              molecular_feature=RNA_INDEX)], name='scNMT EL16 RNA endpoint')
DNA_LIBRARY = Construct([role('native DNA end A; PE1.0-related strand unassigned'),
                         role('DNA insert; PCR-copied methylation/accessibility signal'),
                         role('native iTAG-associated end; geometry unassigned',
                              molecular_feature=DNA_INDEX)], name='scNMT EL16 DNA endpoint')
RNA_PRIMERS = DNA_PRIMERS = ()
FINAL_LIBRARIES = (
    ('RNA branch', RNA_LIBRARY, RNA_PRIMERS,
     'Native Nextera XT endpoint roles; selected EL16 RNA paired125.',
     'Native sequencing-primer landing and index acquisition unassigned.'),
    ('DNA branch', DNA_LIBRARY, DNA_PRIMERS,
     'Native 6NF/PE1.0/iTAG endpoint roles; selected EL16 DNA paired125.',
     'No historical scBS-seq adapter shell or index width is substituted.'),
)
EL16_READ_LENGTHS = {"Read 1": 125, "Read 2": 125}
EL16_READ_USES = {role: "include" for role in EL16_READ_LENGTHS}
READ_SPECS = {
    name: (*(
            sp.read_spec(role, length, content, EL16_READ_USES[role])
            for role, length in EL16_READ_LENGTHS.items()
           ),
           sp.read_spec('Index 1 (i7)', 'unassigned', 'Native index acquisition unassigned', 'undetermined'),
           sp.read_spec('Index 2 (i5)', 'unassigned', 'Native index acquisition unassigned', 'undetermined'))
    for name, content in (('RNA branch', 'EL16 transcript-derived sequence'),
                           ('DNA branch', 'EL16 bisulfite-DNA sequence; context-filtered computationally'))
}
READ_SPECS_NOTE = {
    'RNA branch': 'Selected EL16: HiSeq 2500 PE125. Separate E14 EB RNA cohort uses 75-base single-end reads. Index acquisition unassigned.',
    'DNA branch': 'Selected EL16: HiSeq 2500 PE125. The initial QC survey sequenced a 20-library subset, including three negative controls, on a 50-base single-end MiSeq run. E14 EB DNA uses NextSeq PE75. Index acquisition remains unassigned.',
}


def duplex(parts, label):
    return Scene.duplex(parts, label=label,
                        unpaired=tuple(p.name + "'" for p in parts if p.is_role_token()))


def cellular_state(marked=False):
    sc = Scene()
    sc.strand('RNA', [role('poly(A) RNA retained independently')], label='RNA population')
    description = ('DNA: accessible GpC can carry M.CviPI 5mC; endogenous CpG methylation retained'
                   if marked else 'chromatin DNA with endogenous CpG methylation')
    sc.strand('DNA', [role(description)], label='DNA population; no covalent RNA linkage')
    return sc


def rna_state(stage):
    sc = Scene()
    if stage in ('captured', 'washed'):
        # The paired interval is a regional example from the cited G&T-seq oligo-dT30VN designs.
        paired_bases = 12
        sc.strand('RNA', [role('mRNA body'),
                          Segment('representative poly(A) interval', 'A' * paired_bases,
                                  inferred=True)], label='RNA template')
        sc.anneal('bead oligo', [Segment('regional oligo-dT tract', 'T' * paired_bases,
                                        inferred=True)],
                  to='RNA', pair=('regional oligo-dT tract', 'representative poly(A) interval'),
                  label='bead-associated oligo-dT; only the paired interval is shown')
    else:
        sc.strand('RNA', [role('captured poly(A) RNA')], label='RNA template')
    if stage == 'captured':
        sc.strand('DNA carryover', [role('marked DNA carried with bead fraction before recovery washes')], label='independent DNA carryover; three washes transfer it to DNA fraction')
    if stage in ('copied', 'switched'):
        parts = [role('native oligo-dT-derived end'), role('first-strand transcript copy')]
        if stage == 'switched':
            parts.extend((
                role('native switch junction; exact linker and terminal modifications unassigned'),
                Segment('Copied shared Smart-seq2 TSO interval',
                        revcomp(SMART_TSO_COMMON_REGION[:len(ISPCR)]), inferred=True),
            ))
        sc.strand('cDNA', parts, label='single-strand cDNA; RNA is a separate molecule')
    return sc


def ispcr_extensions():
    shared_tso = SMART_TSO_COMMON_REGION[:len(ISPCR)]
    template = Construct([
        Segment('G&T-seq oligo-dT primer handle', ISPCR, inferred=True),
        role('Poly(T) and copied RNA; exact extent unassigned'),
        Segment('Copied shared TSO interval', revcomp(shared_tso), inferred=True),
    ], name='Conditional switched first strand')
    primer = Construct([Segment('ISPCR', ISPCR)])
    first = PrimerExtension(template, primer, len(ISPCR),
                            'ISPCR pairs to the copied shared TSO interval.')
    second = PrimerExtension(
        first.product('Conditional first ISPCR copy'), primer, len(ISPCR),
        'The first copy carries the complement of the oligo-dT primer handle, creating the '
        'second site for the same ISPCR stock.')
    return first, second


def converted_state():
    sc = Scene()
    for n in (1, 2):
        sc.strand('DNA' + str(n), [role('converted original strand' + str(n) +
                   ': unprotected C→U; methyl-C retained')], label='original converted DNA; U before copying')
    return sc


def post_exoi_state():
    sc = Scene()
    sc.strand('DNA population', [role('post-ExoI DNA; surviving original/copy assignments and strand topology unassigned')], label='retained DNA population; not a completed duplex library')
    return sc


def first_copy_state():
    sc = converted_state()
    sc.strand('copies', [role('native 6NF-derived first-copy end; handle/tail width unassigned'),
                        role('new DNA copies of converted originals; copied U can yield A')],
              label='independent first-stage DNA copies; not a completed library')
    return sc


def second_copy_state():
    sc = Scene()
    sc.strand('templates', [role('recovered first-stage DNA templates after ExoI/AMPure; original/copy identity unassigned')],
              label='DNA template population')
    sc.strand('second copies', [role('native second-stage 6NF-derived end; same named reagent'),
                               role('new complementary DNA copies'),
                               role('first-stage 6NF-related terminal boundary; topology unassigned')],
              label='actual copied PCR precursor; no completed PE1.0/iTAG shell')
    return sc


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    cell = g.input('cell', 'single cell assigned to a plate well', MaterialKind.BIOLOGICAL,
                   state=cellular_state(), primary=True)
    methylase = g.input('mcvi_pi', 'M.CviPI', MaterialKind.CATALYST)
    sam = g.input('sam', 'SAM-containing2.5µl marking reaction', MaterialKind.CONDITION)
    marked = g.product('marked', 'GpC-marked cell with RNA retained', MaterialKind.BIOLOGICAL,
                       state=cellular_state(True))
    g.react('mark_accessibility', 'M.CviPI marking:37°C15min', StepKind.CHEMICAL_CONVERSION,
            ((cell, InputRole.TEMPLATE), (methylase, InputRole.CATALYST),
             (sam, InputRole.CONDITION)), (marked,))
    stop = g.input('rlt_plus', '5µl RLTplus', MaterialKind.CONDITION)
    lysate = g.product('lysate', 'stopped lysate containing independent RNA and DNA',
                       MaterialKind.MOLECULAR, state=marked.state)
    g.react('stop_marking', 'Stop marking and lyse with RLTplus', StepKind.QUENCHING,
            ((marked, InputRole.TEMPLATE), (stop, InputRole.CONDITION)), (lysate,))
    beads = g.input('oligodt_beads', 'Smart-seq2 oligo-dT pre-annealed to magnetic beads', MaterialKind.SELECTION)
    rna = g.product('rna_bound', 'bead-bound poly(A) RNA', MaterialKind.MOLECULAR, state=rna_state('captured'))
    dna_initial = g.product('dna_lysate', 'transferred DNA-containing lysate', MaterialKind.MOLECULAR,
                            state=duplex([role('marked genomic DNA')], 'DNA fraction'))
    g.react('capture_rna', 'INFERRED — regional oligo-dT/poly(A) pairing during RNA capture; transfer DNA-containing lysate', StepKind.AFFINITY_CAPTURE,
            ((lysate, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (rna, dna_initial))
    wash_buffer = g.input('wash_buffer', 'three15µl bead washes', MaterialKind.CONDITION)
    washed_rna = g.product('washed_rna', 'washed bead-captured RNA', MaterialKind.MOLECULAR, state=rna_state('washed'))
    washes = g.product('dna_washes', 'three transferred DNA-recovery washes', MaterialKind.MOLECULAR,
                        state=dna_initial.state)
    g.react('wash_capture', 'INFERRED — retained regional pairing after three washes; transfer washes to DNA fraction', StepKind.PARTITION,
            ((rna, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)), (washed_rna, washes))
    dna = g.product('dna_fraction', 'combined DNA lysate plus three washes', MaterialKind.MOLECULAR,
                    state=dna_initial.state)
    g.react('combine_dna', 'Combine transferred DNA lysate and washes', StepKind.POOL,
            ((dna_initial, InputRole.TEMPLATE), (washes, InputRole.TEMPLATE)), (dna,))

    rt = g.input('rt', '100U SuperScript II', MaterialKind.CATALYST)
    rt_primer = g.input('rt_primer', 'bead-associated Smart-seq2 oligo-dT; native strand unassigned', MaterialKind.OLIGO)
    first = g.product('rna_first', 'first-strand RNA/cDNA reaction', MaterialKind.MOLECULAR, state=rna_state('copied'))
    g.react('reverse_transcribe', 'RT incubation:42°C60min,50°C30min,60°C10min', StepKind.REVERSE_TRANSCRIPTION,
            ((washed_rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST)), (first,))
    tso = g.input('tso', 'named Smart-seq2 TSO; ordered variant unassigned', MaterialKind.OLIGO)
    switched = g.product('rna_switched', 'switched single-strand cDNA reaction', MaterialKind.MOLECULAR,
                         state=rna_state('switched'))
    g.react('template_switch', 'INFERRED — copy the shared TSO interval during RT', StepKind.TEMPLATE_SWITCHING,
            ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (switched,))
    ispcr = g.input('ispcr', 'ISPCR primer from the cited Smart-seq2 methods',
                    MaterialKind.OLIGO, state=Construct([Segment('ISPCR', ISPCR)]),
                    source='Picelli 2013 Online Methods and Picelli 2014 Reagent Setup')
    rna_kapa = g.input('rna_kapa', '11 µL of 2× KAPA HiFi HotStart ReadyMix for cDNA preamplification',
                       MaterialKind.MOLECULAR, source=SOURCE)
    rna_polymerase = g.product('rna_kapa_polymerase', 'Polymerase in the RNA-branch ReadyMix',
                               MaterialKind.CATALYST)
    rna_mix_components = g.product('rna_kapa_components', 'Other components of the same ReadyMix',
                                   MaterialKind.MOLECULAR)
    g.react('rna_kapa_inventory', 'Identify co-present RNA preamplification ReadyMix contributions',
            StepKind.GENERIC, ((rna_kapa, InputRole.TEMPLATE),),
            (rna_polymerase, rna_mix_components), changes_molecule=False, source=SOURCE)
    cdna_state = duplex([role('native ISPCR end A'), role('transcript-derived cDNA'),
                        role('native ISPCR end B')], 'cDNA PCR product')
    amplified = g.product('rna_amplified', '18-cycle cDNA amplicons', MaterialKind.MOLECULAR, state=cdna_state)
    rna_residual = g.product('rna_residual', 'RNA and nonamplified reaction products; partition unassigned', MaterialKind.MOLECULAR)
    rna_program = g.input(
        'rna_preamp_program', '98 °C for 3 min, then 18 cycles of 98 °C for 15 s, 67 °C '
        'for 20 s and 72 °C for 6 min, then 72 °C for 5 min',
        MaterialKind.CONDITION, source=SOURCE,
    )
    g.declare_reviewed_scope((rna_program.id,), SOURCE)
    g.react('preamp_rna', 'Amplify switched cDNA:18cycles with ISPCR/KAPA', StepKind.PCR,
            ((switched, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
             (rna_polymerase, InputRole.CATALYST), (rna_mix_components, InputRole.STRUCTURAL),
             (rna_program, InputRole.CONDITION)),
            (amplified, rna_residual), geometry=StrandPCRGeometry(
                switched.state,
                (PCRStrandContact('cDNA', ispcr.id, ispcr.state, len(ISPCR)),),
                statement='The cited Smart-seq2 TSO variants share the interval copied into the '
                          'selected switched strand. ISPCR pairs here. The exact switch junction '
                          'and opposing site on the native daughter remain unassigned.',
                symmetric_species=True,
            ))
    _, second_contact = ispcr_extensions()
    g.annotate(DetailView(
        'preamp_rna', 'INFERRED — ISPCR contact on a reference first PCR copy',
        second_contact.statement + ' This uses the G&T-seq oligo-dT handle as a reference. '
        'The copied capture-primer interval in the study preparation remains open.',
        second_contact.rows(),
    ))
    g.mark_terminal(Terminal(rna_residual.id, Disposition.UNRESOLVED, reason='Nonamplification does not establish physical RNA removal.'))
    ampure = g.input('ampure', 'AMPure beads', MaterialKind.SELECTION)
    cdna_clean = g.product('cdna_clean', 'cDNA recovered in20µl water', MaterialKind.MOLECULAR, state=cdna_state)
    cdna_waste = g.product('cdna_waste', '1:1AMPure non-retained fraction', MaterialKind.WASTE)
    g.react('clean_cdna', 'Purify cDNA1:1AMPure; elute20µl water', StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (cdna_clean, cdna_waste))
    g.mark_terminal(Terminal(cdna_waste.id, Disposition.DISCARD, reason='Physical cDNA cleanup fraction; species composition unassigned.'))
    amount = g.input('cdna_amount', '100–400pg recovered cDNA', MaterialKind.CONDITION)
    aliquot = g.product('cdna_aliquot', 'selected100–400pg cDNA', MaterialKind.MOLECULAR, state=cdna_state)
    rest = g.product('cdna_rest', 'cDNA outside selected input', MaterialKind.MOLECULAR)
    g.react('sample_cdna', 'Select100–400pg cDNA for one-fifth-volume Nextera XT', StepKind.SAMPLING,
            ((cdna_clean, InputRole.TEMPLATE), (amount, InputRole.CONDITION)), (aliquot, rest))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, reason='Remaining aliquot handling is outside selected route.'))
    loaded = g.input('transposome', 'Nextera XT loaded adapters; native strands unassigned', MaterialKind.ADAPTER)
    tn5 = g.input('tn5', 'Nextera XT Tn5', MaterialKind.CATALYST)
    tagged_state = duplex([role('transferred native end A'), role('tagmented transcript-derived DNA'),
                           role('transferred native end B; gap topology unassigned')], 'tagmented precursor')
    tagged = g.product('rna_tagged', 'native tagged cDNA before indexing PCR', MaterialKind.MOLECULAR, state=tagged_state)
    g.react('tagment_rna', 'Tagment selected cDNA in one-fifth-volume Nextera XT prep', StepKind.TAGMENTATION,
            ((aliquot, InputRole.TEMPLATE), (loaded, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)), (tagged,))
    xt_source = 'Clark et al. Methods136; Illumina Nextera XT DNA Library Prep 15031942 v03, pp. 6–7 comparator'
    nt = g.input('rna_neutralization_condition', 'Nextera XT tagmentation neutralization buffer',
                 MaterialKind.CONDITION, source=xt_source, inferred=True)
    neutralized = g.product('rna_neutralized', 'INFERRED — neutralized tagged cDNA in the PCR well',
                            MaterialKind.MOLECULAR, state=tagged.state, inferred=True)
    g.react('neutralize_rna_tagmentation', 'INFERRED — neutralize the tagged cDNA in the same well',
            StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (nt, InputRole.CONDITION)),
            (neutralized,), source=xt_source,
            reason='The study delegates to Nextera XT with one-fifth volumes. This period guide '
                   'establishes the retained reaction class; the exact study kit revision is open.')
    g.declare_reviewed_scope((nt.id, 'neutralize_rna_tagmentation'), xt_source)
    index_f = g.input('rna_index_f', 'native RNA indexed PCR primer A; member unassigned', MaterialKind.OLIGO)
    index_r = g.input('rna_index_r', 'native RNA indexed PCR primer B; member unassigned', MaterialKind.OLIGO)
    nextera_pcr = g.input('nextera_pcr', 'native Nextera XT library PCR reagents; enzyme identity unassigned', MaterialKind.CATALYST)
    rna_library = g.product('rna_library', RNA_LIBRARY.name, MaterialKind.LIBRARY, state=RNA_LIBRARY)
    g.react('rna_index_pcr', 'Nextera XT library indexing; cycle count unassigned', StepKind.PCR,
            ((neutralized, InputRole.TEMPLATE), (index_f, InputRole.STRUCTURAL),
             (index_r, InputRole.STRUCTURAL), (nextera_pcr, InputRole.CATALYST)), (rna_library,),
            geometry=PCRGeometry.unavailable(neutralized.state, reason='Neutralized tagged cDNA; native adapter/gap/index primer geometry unassigned.'))

    dna_clean = g.product('dna_clean', 'DNA recovered in10µl water', MaterialKind.MOLECULAR, state=dna.state)
    dna_waste = g.product('dna_waste', '0.8×AMPure non-retained DNA fraction', MaterialKind.WASTE)
    g.react('clean_dna', 'Purify combined DNA0.8×AMPure; elute10µl water', StepKind.CLEANUP,
            ((dna, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (dna_clean, dna_waste))
    g.mark_terminal(Terminal(dna_waste.id, Disposition.DISCARD, reason='Physical DNA cleanup non-retained fraction.'))
    dna_copy_scope = SOURCE + '; Methods, Single-cell library preparation (PMC5823944 JATS 136)'
    bisulfite = g.input('bisulfite', 'EZ DNA Methylation-Direct MagBead kit, half-volume',
                        MaterialKind.CONDITION)
    converted = g.product('converted', 'Bisulfite-converted original DNA in the kit workup',
                          MaterialKind.MOLECULAR, state=converted_state())
    g.react('bisulfite_convert', 'Bisulfite-convert original marked DNA in half-volume kit',
            StepKind.CHEMICAL_CONVERSION, ((dna_clean, InputRole.TEMPLATE), (bisulfite, InputRole.CONDITION)),
            (converted,))
    first_mix = g.input('first_strand_mastermix', 'Source first-strand master mix for elution',
                        MaterialKind.MOLECULAR)
    six_nf_first = g.product('six_nf_first', '6NF contribution from the first-strand mix',
                             MaterialKind.OLIGO)
    first_nt = g.product('dna_first_dntp', 'dNTPs from the same first-strand mix',
                         MaterialKind.MOLECULAR)
    first_buffer = g.product('dna_first_buffer', 'Blue Buffer from the same first-strand mix',
                             MaterialKind.CONDITION)
    g.react('first_strand_mix_inventory', 'Identify the contributions of the first-strand master mix',
            StepKind.GENERIC, ((first_mix, InputRole.TEMPLATE),), (six_nf_first, first_nt, first_buffer),
            changes_molecule=False, source=dna_copy_scope)
    eluate = g.product('converted_eluted', 'DNA eluted directly into the 40 µL first-strand mix',
                       MaterialKind.MOLECULAR, state=converted.state)
    priming_stock = g.product('first_primer_in_eluate', '6NF primer carried in the DNA eluate',
                              MaterialKind.OLIGO)
    nt_stock = g.product('first_dntp_in_eluate', 'dNTPs carried in the DNA eluate',
                         MaterialKind.MOLECULAR)
    kit_residue = g.product('dna_conversion_residue', 'Kit workup material outside the transferred eluate',
                            MaterialKind.MOLECULAR)
    g.react('elute_converted_dna', 'Recover converted DNA directly into the first-strand reaction mix',
            StepKind.EXTRACTION, ((converted, InputRole.TEMPLATE), (six_nf_first, InputRole.STRUCTURAL),
                           (first_nt, InputRole.STRUCTURAL), (first_buffer, InputRole.CONDITION)),
            (eluate, priming_stock, nt_stock, kit_residue), source=dna_copy_scope)
    g.mark_terminal(Terminal(kit_residue.id, Disposition.UNRESOLVED,
                             'Material outside the transferred eluate; composition unassigned.'))
    first_heat = g.input('dna_first_heat', 'Source 65 °C incubation followed by chilling on ice',
                         MaterialKind.CONDITION)
    warmed = g.product('dna_first_prepared', 'Converted DNA and carried 6NF ready for Klenow',
                       MaterialKind.MOLECULAR, state=eluate.state)
    g.react('prepare_first_copy', 'Heat and chill the converted DNA in the priming mix',
            StepKind.THERMAL_TREATMENT, ((eluate, InputRole.TEMPLATE), (first_heat, InputRole.CONDITION)),
            (warmed,), source=dna_copy_scope)
    klenow_first = g.input('klenow_first', '50 U Klenow in the first synthesis',
                          MaterialKind.CATALYST)
    copied = g.product('dna_first_copy', 'First-stage copied DNA reaction',
                       MaterialKind.MOLECULAR, state=first_copy_state())
    g.react('first_synthesis', 'First synthesis: 37 °C for 30 min, repeated four more times',
            StepKind.EXTENSION, ((warmed, InputRole.TEMPLATE), (priming_stock, InputRole.STRUCTURAL),
                          (nt_stock, InputRole.STRUCTURAL), (klenow_first, InputRole.CATALYST)),
            (copied,), source=dna_copy_scope)
    g.declare_reviewed_scope((
        'first_strand_mastermix', 'first_strand_mix_inventory', 'elute_converted_dna',
        'dna_first_heat', 'prepare_first_copy',
    ), dna_copy_scope)
    exoi = g.input('exoi', '20U Exonuclease I', MaterialKind.CATALYST)
    digested = g.product('exoi_treated', 'ExoI-treated first-stage reaction; selected substrate spectrum unassigned',
                        MaterialKind.MOLECULAR, state=post_exoi_state())
    hydrolysate = g.product('exoi_products', 'ExoI hydrolysis products; physical partition unassigned', MaterialKind.MOLECULAR)
    g.react('digest_exoi', 'Exonuclease I treatment at37°C', StepKind.DIGESTION,
            ((copied, InputRole.TEMPLATE), (exoi, InputRole.CATALYST)), (digested, hydrolysate))
    g.mark_terminal(Terminal(hydrolysate.id, Disposition.UNRESOLVED, reason='Chemical digestion is distinct from subsequent physical cleanup.'))
    clean_first = g.product('clean_first', '0.75×AMPure-recovered first-stage copies', MaterialKind.MOLECULAR, state=digested.state)
    waste_first = g.product('waste_first', 'first0.75×AMPure non-retained fraction', MaterialKind.WASTE)
    g.react('purify_first', 'Purify ExoI-treated reaction0.75×AMPure', StepKind.CLEANUP,
            ((digested, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (clean_first, waste_first))
    g.mark_terminal(Terminal(waste_first.id, Disposition.DISCARD, reason='Physical first-stage cleanup fraction; species composition unassigned.'))
    six_nf_second = g.input('six_nf_second', '6NF again for second synthesis; full native sequence unassigned', MaterialKind.OLIGO)
    heat = g.input('second_heat', '98°C2min then ice', MaterialKind.CONDITION)
    denatured = g.product('denatured', 'second-stage template/6NF annealing mixture', MaterialKind.MOLECULAR,
                          state=clean_first.state)
    second_buffer = g.input('second_blue_buffer', 'Blue Buffer in the second-strand master mix',
                            MaterialKind.CONDITION)
    second_nt = g.input('second_dntps', 'dNTPs in the second-strand master mix',
                        MaterialKind.MOLECULAR)
    retained_primer = g.product('second_primed_6nf', '6NF already in the heated master mix',
                                MaterialKind.OLIGO, state=six_nf_second.state)
    retained_buffer = g.product('second_primed_buffer', 'Blue Buffer carried into extension',
                                 MaterialKind.CONDITION)
    retained_nt = g.product('second_primed_dntps', 'dNTPs carried into extension',
                             MaterialKind.MOLECULAR)
    g.react('second_anneal', 'Second-stage6NF setup:98°C2min then ice', StepKind.THERMAL_TREATMENT,
            ((clean_first, InputRole.TEMPLATE), (six_nf_second, InputRole.STRUCTURAL),
             (second_buffer, InputRole.CONDITION), (second_nt, InputRole.STRUCTURAL),
             (heat, InputRole.CONDITION)), (denatured, retained_primer, retained_buffer, retained_nt))
    klenow_second = g.input('klenow_second', 'second-stage Klenow', MaterialKind.CATALYST)
    second = g.product('second_copy', 'native second-stage copied DNA', MaterialKind.MOLECULAR, state=second_copy_state())
    g.react('second_synthesis', 'Second-stage Klenow synthesis:37°C90min', StepKind.EXTENSION,
            ((denatured, InputRole.TEMPLATE), (retained_primer, InputRole.STRUCTURAL),
             (retained_nt, InputRole.STRUCTURAL), (retained_buffer, InputRole.CONDITION),
             (klenow_second, InputRole.CATALYST)), (second,))
    g.declare_reviewed_scope((second_buffer.id, second_nt.id),
                             'Clark et al. Library preparation, PMC5823944 JATS 136')
    pre_pcr = g.product('dna_pre_pcr', '0.75×AMPure-recovered copied PCR precursor', MaterialKind.MOLECULAR, state=second.state)
    waste_second = g.product('waste_second', 'second0.75×AMPure non-retained fraction', MaterialKind.WASTE)
    g.react('clean_second', 'Purify second-stage copies0.75×AMPure', StepKind.CLEANUP,
            ((second, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (pre_pcr, waste_second))
    g.mark_terminal(Terminal(waste_second.id, Disposition.DISCARD, reason='Physical second-stage cleanup fraction.'))
    pe1 = g.input('pe1', 'PE1.0 primer named in scNMT; predecessor ordering shown',
                  MaterialKind.OLIGO,
                  state=Construct([Segment('Smallwood scBS-seq PE1.0 order', il.TRUSEQ_P5_FULL,
                                           inferred=True)]),
                  inferred=True,
                  source='Smallwood et al. 2014, Single-Cell Library Preparation, PMC4117646 p. 6')
    itag = g.input('itag', 'iTAG PCR primer; family/member/width unassigned', MaterialKind.OLIGO)
    dna_kapa = g.input('dna_kapa', 'KAPA HiFi ReadyMix for DNA indexing PCR',
                       MaterialKind.MOLECULAR, source=SOURCE)
    dna_premix = g.product('dna_pcr_premix', '50 µL PCR premix containing 1× ReadyMix and both primers',
                          MaterialKind.MOLECULAR)
    g.react('prepare_dna_premix', 'Combine ReadyMix with PE1.0 and iTAG primers',
            StepKind.GENERIC, ((dna_kapa, InputRole.TEMPLATE),
                               (pe1, InputRole.STRUCTURAL), (itag, InputRole.STRUCTURAL)),
            (dna_premix,), changes_molecule=False, source=SOURCE)
    premix_pe1 = g.product('premix_pe1', 'PE1.0 in the prepared DNA premix',
                           MaterialKind.OLIGO, state=pe1.state, inferred=pe1.inferred)
    premix_itag = g.product('premix_itag', 'iTAG in the prepared DNA premix',
                            MaterialKind.OLIGO)
    dna_polymerase = g.product('dna_kapa_polymerase', 'Polymerase in the DNA premix',
                               MaterialKind.CATALYST)
    dna_mix_components = g.product('dna_kapa_components', 'Other components of the DNA premix',
                                   MaterialKind.MOLECULAR)
    g.react('dna_premix_inventory', 'Identify co-present DNA PCR premix contributions',
            StepKind.GENERIC, ((dna_premix, InputRole.TEMPLATE),),
            (premix_pe1, premix_itag, dna_polymerase, dna_mix_components),
            changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope(('rna_kapa_inventory', 'prepare_dna_premix', 'dna_premix_inventory'),
                             SOURCE)
    amplified_dna = g.product('dna_amplified', '14-cycle native DNA library amplicons', MaterialKind.LIBRARY, state=DNA_LIBRARY)
    dna_program = g.input(
        'dna_index_program', '14 cycles on the PE1.0/iTAG DNA premix', MaterialKind.CONDITION, source=SOURCE,
    )
    g.declare_reviewed_scope((dna_program.id,), SOURCE)
    g.react('dna_pcr', 'Amplify native copied DNA:14cycles with PE1.0+iTAG/KAPA', StepKind.PCR,
            ((pre_pcr, InputRole.TEMPLATE), (premix_pe1, InputRole.STRUCTURAL),
             (premix_itag, InputRole.STRUCTURAL), (dna_polymerase, InputRole.CATALYST),
             (dna_mix_components, InputRole.STRUCTURAL), (dna_program, InputRole.CONDITION)), (amplified_dna,),
            geometry=PCRGeometry.unavailable(pre_pcr.state, reason='The earlier scBS-seq PE1.0 order supplies a reference. The scNMT 6NF-derived entry sites and iTAG contact on the recovered copies remain open.'))
    dna_library = g.product('dna_library', DNA_LIBRARY.name, MaterialKind.LIBRARY, state=DNA_LIBRARY)
    final_waste = g.product('final_waste', '0.7×AMPure non-retained library fraction', MaterialKind.WASTE)
    g.react('final_dna_cleanup', 'Purify DNA library0.7×AMPure', StepKind.CLEANUP,
            ((amplified_dna, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (dna_library, final_waste))
    g.mark_terminal(Terminal(final_waste.id, Disposition.DISCARD, reason='Physical final library cleanup fraction.'))
    pooled_dna = Scene()
    pooled_dna.strand('selected EL16 library', list(dna_library.state), label=dna_library.label)
    peer_class = role('independent purified scBS-seq libraries; well and index members unassigned')
    peer_state = Scene()
    peer_state.strand('peer library class', [peer_class])
    dna_peers = g.input('peer_dna_libraries', 'Other purified indexed scBS-seq libraries',
                        MaterialKind.LIBRARY, state=peer_state, source=SOURCE)
    pooled_dna.strand('peer library class', peer_state.strands['peer library class'].segs)
    dna_pool = g.product('dna_sequencing_pool', 'Multiplexed pool of purified scBS-seq libraries',
                         MaterialKind.LIBRARY, state=pooled_dna)
    g.react('pool_dna_libraries', 'Pool purified DNA libraries for sequencing', StepKind.POOL,
            ((dna_library, InputRole.TEMPLATE), (dna_peers, InputRole.TEMPLATE)),
            (dna_pool,), changes_molecule=False)
    g.sequence(rna_library, SequencingPlan(library=RNA_LIBRARY, acquired_roles=tuple(EL16_READ_LENGTHS),
               read_lengths=EL16_READ_LENGTHS, read_uses=EL16_READ_USES,
               limitation='Selected EL16 RNA PE125; native primer landing and index acquisition unassigned.'))
    g.sequence(dna_pool, SequencingPlan(library=DNA_LIBRARY, acquired_roles=tuple(EL16_READ_LENGTHS),
               read_lengths=EL16_READ_LENGTHS, read_uses=EL16_READ_USES,
               limitation='Selected EL16 DNA PE125; native primer landing and index acquisition unassigned. GCG and CCG interpretation exclusions are computational.'))
    g.declare_reviewed_scope((
        'cell','mcvi_pi','sam','mark_accessibility','marked','rlt_plus','stop_marking','lysate',
        'oligodt_beads','capture_rna','rna_bound','dna_lysate','wash_buffer','wash_capture',
        'washed_rna','dna_washes','combine_dna','dna_fraction','rt','rt_primer','reverse_transcribe',
        'rna_first','tso','template_switch','rna_switched','ispcr','rna_kapa','preamp_rna','rna_amplified',
        'ampure','clean_cdna','cdna_clean','cdna_amount','sample_cdna','cdna_aliquot','transposome',
        'tn5','tagment_rna','nextera_pcr','rna_tagged','rna_index_f','rna_index_r','rna_index_pcr','rna_library',
        'clean_dna','dna_clean','bisulfite','bisulfite_convert','converted','six_nf_first',
        'klenow_first','first_synthesis','dna_first_copy','exoi','digest_exoi','exoi_treated',
        'purify_first','clean_first','six_nf_second','second_heat','second_anneal','denatured','klenow_second',
        'second_synthesis','second_copy','clean_second','dna_pre_pcr','pe1','itag','dna_kapa','dna_pcr',
        'dna_amplified','final_dna_cleanup','dna_library','peer_dna_libraries',
        'pool_dna_libraries','dna_sequencing_pool'), SOURCE)
    return g.require_publishable()
