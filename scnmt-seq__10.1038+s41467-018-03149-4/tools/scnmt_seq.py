"""Clark et al. 2018: selected EL16 scNMT-seq branch with native molecular roles."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'lib')]
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
import illumina as il
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from assembly_geometry import pcr_product
from tagmentation import compact_gapped_duplex, loaded_tn5_adapter
import nextera as nx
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
CAVEAT = ("The 2018 Methods names 6NF at both DNA synthesis stages. Clark’s 2019 "
          "protocol prints different primers for the two stages, so its second-stage "
          "contact is a candidate for EL16. The oligo-dT contact is regional. The TSO is the "
          "Exiqon rGrG+G oligo printed in the cited G&T-seq protocol (and in Clark’s protocol); its "
          "copy at the switch junction is inferred. Exact index members and acquisition remain open.")
XT_SOURCE = ("Illumina Nextera XT Reference Guide 15031942 v03 pp. 6–8; "
             "Illumina Adapter Sequences #1000000002694, Nextera Transposase Adapters and PCR Primers")
CLARK_V1 = "Clark scNMT-seq protocols.io v1, 2019, 10.17504/protocols.io.wfgfbjw"
ISPCR = 'AAGCAGTGGTATCAACGCAGAGT'
SMART_TSO_COMMON_REGION = 'AAGCAGTGGTATCAACGCAGAGTAC'
# The Methods prepare RNA libraries "according to the published protocols for G&T-seq" (refs
# 24, 25) and buy the TSO from Exiqon.  Ref. 25 (Macaulay et al. 2016 G&T-seq protocol, Reagents)
# prints the Exiqon TSO 5'-AAGCAGTGGTATCAACGCAGAGTACATrGrG+G-3'; Clark's 2019 protocols.io v1
# prints the same.  DNA part below; the 3' rGrG+G is written GGG.
GT_TSO_DNA = SMART_TSO_COMMON_REGION + 'AT'
GT_TSO_AS_PRINTED = GT_TSO_DNA + 'rGrG+G'
GT_SOURCE = ('Macaulay et al. 2016 G&T-seq protocol (scNMT-seq ref. 25), Reagents; '
             'Clark scNMT-seq protocols.io v1 (2019), oligo table row 3')
FIRST_HANDLE = "CTACACGACGCTCTTCCGATCT"
SECOND_HANDLE = "TGCTGAACCGCTCTTCCGATCT"
ITAG_READ = "AAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTC"
DNA_FORWARD = Construct((
    Segment("P5 extension", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
    Segment("PE Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True),
), name="PE1.0")
DNA_REVERSE = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("i7", "N" * 8, "cbc", inferred=True, feature=feature(
        "scnmt_dna_itag", "sample_index", "whitelist", group="plate_well", whitelist=CLARK_V1)),
    Segment("iPCRTag PE Read 2 arm", "GAGAT" + il.PE_READ2_PRIMER, "r2", inferred=True),
), name="iPCRTag family")

RNA_FORWARD = Construct((
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("i5", "N" * 8, "cbc", inferred=True, feature=feature(
        "scnmt_rna_i5", "sample_index", "unknown", group="plate_well")),
    Segment("s5", nx.S5, "s5", inferred=True),
), name="Nextera XT i5 primer family")
RNA_REVERSE = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("i7", "N" * 8, "cbc", inferred=True, feature=feature(
        "scnmt_rna_i7", "sample_index", "unknown", group="plate_well")),
    Segment("s7", nx.S7, "s7", inferred=True),
), name="Nextera XT i7 primer family")
RNA_PRIMERS = tuple(sp.NEXTERA[key] for key in ("R1", "R2"))
DNA_PRIMERS = (
    sp.TRUSEQ["R1"],
    sp.custom("Read 2", "iPCRTag PE Read 2 footprint", il.PE_READ2_PRIMER, CLARK_V1),
    sp.custom("Index 1 (i7)", "Candidate custom iPCRTag index primer", ITAG_READ, CLARK_V1),
)
DNA_PRECURSOR = Construct((
    Segment("First-strand N6 primer handle", FIRST_HANDLE, inferred=True),
    Segment("First priming N6", "N" * 6, placeholder=True, inferred=True),
    role("Bisulfite-derived DNA insert"),
    Segment("Second priming N6 copy", "N" * 6, placeholder=True, inferred=True),
    Segment("Candidate second-strand N6 handle copy", revcomp(SECOND_HANDLE), inferred=True),
), name="Reference template with distinct Clark v1 synthesis handles")


def indexed_geometry(template, forward, reverse, footprints, statement, output):
    return PCRGeometry.exact(
        template, PCRPrimer(forward.name, forward.top(), footprints[0], inferred=True),
        PCRPrimer(reverse.name, reverse.top(), footprints[1], inferred=True),
        statement=statement, amplicon_id=output,
    )


DNA_GEOMETRY = indexed_geometry(
    DNA_PRECURSOR, DNA_FORWARD, DNA_REVERSE, (len(FIRST_HANDLE), len(SECOND_HANDLE)),
    "Clark v1 provides two compatible priming sites. The 2018 Methods repeats the reagent "
    "name 6NF for stage two, so this is a candidate duplex rather than an assigned EL16 precursor.",
    "dna_amplified",
)
DNA_LIBRARY = pcr_product(DNA_GEOMETRY, DNA_FORWARD, DNA_REVERSE,
                          name="Compatible PE1.0/iPCRTag EL16 DNA library", whole_placeholders=True)


def xt_gap_precursor():
    gap = nx.TAGMENTATION_GAP
    core = Segment("cDNA insert core", "X" * 22, placeholder=True)
    s5, s7 = Segment("s5", nx.S5, "s5", inferred=True), Segment("s7", nx.S7, "s7", inferred=True)
    me = Segment("Mosaic end", nx.ME, "me", inferred=True)
    view = Scene()
    view.strand("top", [s5, me, Segment("left stagger", "X" * gap, placeholder=True), core])
    view.anneal("bottom", [s7, me, Segment("right stagger", "X" * gap, placeholder=True),
                          *complement_segments([core])], to="top", pair=(core.name + "'", core.name))
    for key, parent in (("left short adapter", "top"), ("right short adapter", "bottom")):
        view.anneal(key, complement_segments([me], suffix=""), to=parent, pair=(me.name, me.name),
                     above=parent == "bottom")
    return compact_gapped_duplex(view, top="top", bottom="bottom", left_short="left short adapter",
                                 right_short="right short adapter", gap_nt=gap)


RNA_FILLED = Construct((
    Segment("s5", nx.S5, "s5", inferred=True), Segment("ME", nx.ME, "me", inferred=True),
    role("Transcript-derived insert"),
    Segment("ME copy", nx.ME_RC, "me", inferred=True),
    Segment("s7 copy", nx.S7_RC, "s7", inferred=True),
), name="Gap-filled s5/s7 Nextera XT fragment")
RNA_GEOMETRY = indexed_geometry(
    RNA_FILLED, RNA_FORWARD, RNA_REVERSE, (len(nx.S5), len(nx.S7)),
    "The named Nextera XT arm families face inward after gap filling. Exact historical "
    "kit revision and index words remain unassigned.", "rna_pcr_product",
)
RNA_LIBRARY = pcr_product(RNA_GEOMETRY, RNA_FORWARD, RNA_REVERSE,
                          name="Inferred Nextera XT EL16 RNA library", whole_placeholders=True)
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
        # bio-Smartseq2-dT as printed in the cited G&T-seq protocol (ref. 25) and Clark v1.
        parts = [Segment('G&T-seq oligo-dT primer handle', SMART_TSO_COMMON_REGION, inferred=True),
                 Segment('oligo-dT30', 'T' * 30, inferred=True),
                 Segment('VN anchor', 'VN', placeholder=True, inferred=True),
                 role('first-strand transcript copy')]
        if stage == 'switched':
            parts.extend((
                Segment('Copy of the TSO rGrG+G (untemplated C run)', 'CCC', inferred=True),
                Segment('Copied G&T-seq TSO linker', revcomp(GT_TSO_DNA[len(ISPCR):]), inferred=True),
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
    sc.strand('recovered example', [*DNA_PRECURSOR.segments[:2], role('First copy of converted DNA')],
              label='Inferred retained first-strand class; remaining species open', mod5='SpC3')
    return sc


def first_copy_state():
    sc = converted_state()
    sc.strand('copies', [*DNA_PRECURSOR.segments[:2],
                        role('First copy of converted DNA; copied U can yield A')], mod5="SpC3",
              label='First-stage reference from Clark v1')
    return sc


def second_copy_state():
    return duplex(tuple(DNA_PRECURSOR),
                  "Conditional Clark v1 precursor with two distinct synthesis handles")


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
    g.react('reverse_transcribe', 'Copy bead-bound transcripts from the oligo-dT primer', StepKind.REVERSE_TRANSCRIPTION,
            ((washed_rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST)), (first,))
    tso_state = Scene()
    tso_state.strand('TSO', [Segment('TSO DNA part', GT_TSO_DNA),
                             Segment('TSO 3′ riboguanosines', 'GGG', note='printed rGrG+G: two RNA G and a terminal LNA G')],
                     label='Exiqon TSO printed in the cited G&T-seq protocol')
    tso = g.input('tso', 'Exiqon Smart-seq2 TSO with rGrG+G, as printed in the cited G&T-seq protocol',
                  MaterialKind.OLIGO, state=tso_state, source=GT_SOURCE)
    switched = g.product('rna_switched', 'switched single-strand cDNA reaction', MaterialKind.MOLECULAR,
                         state=rna_state('switched'))
    g.react('template_switch', 'INFERRED — switch to the TSO and copy it during RT', StepKind.TEMPLATE_SWITCHING,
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
    _, second_contact = ispcr_extensions()
    cdna_state = duplex(tuple(second_contact.product()), 'Inferred cDNA with both ISPCR ends')
    amplified = g.product('rna_amplified', '18-cycle cDNA amplicons', MaterialKind.MOLECULAR, state=cdna_state)
    rna_residual = g.product('rna_residual', 'RNA and nonamplified reaction products; partition unassigned', MaterialKind.MOLECULAR)
    rna_program = g.input(
        'rna_preamp_program', '98 °C for 3 min, then 18 cycles of 98 °C for 15 s, 67 °C '
        'for 20 s and 72 °C for 6 min, then 72 °C for 5 min',
        MaterialKind.CONDITION, source=SOURCE,
    )
    g.declare_reviewed_scope((rna_program.id,), SOURCE)
    g.react('preamp_rna', 'Amplify both cDNA handles with ISPCR', StepKind.PCR,
            ((switched, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
             (rna_polymerase, InputRole.CATALYST), (rna_mix_components, InputRole.STRUCTURAL),
             (rna_program, InputRole.CONDITION)),
            (amplified, rna_residual), geometry=StrandPCRGeometry(
                switched.state,
                (PCRStrandContact('cDNA', ispcr.id, ispcr.state, len(ISPCR)),),
                statement='ISPCR pairs to the copied G&T-seq TSO in the selected switched strand. '
                          'The opposing site forms on the daughter strand.',
                symmetric_species=True,
            ))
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
    g.react('clean_cdna', 'Recover amplified cDNA', StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (cdna_clean, cdna_waste))
    g.mark_terminal(Terminal(cdna_waste.id, Disposition.DISCARD, reason='Physical cDNA cleanup fraction; species composition unassigned.'))
    amount = g.input('cdna_amount', '100–400pg recovered cDNA', MaterialKind.CONDITION)
    aliquot = g.product('cdna_aliquot', 'selected100–400pg cDNA', MaterialKind.MOLECULAR, state=cdna_state)
    rest = g.product('cdna_rest', 'cDNA outside selected input', MaterialKind.MOLECULAR)
    g.react('sample_cdna', 'Allocate recovered cDNA to Nextera XT', StepKind.SAMPLING,
            ((cdna_clean, InputRole.TEMPLATE), (amount, InputRole.CONDITION)), (aliquot, rest))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, reason='Remaining aliquot handling is outside selected route.'))
    loaded = g.input('transposome', 'Inferred Nextera XT s5/s7-loaded adapters',
                     MaterialKind.ADAPTER, source=XT_SOURCE, inferred=True,
                     state=tuple(loaded_tn5_adapter(
                         [Segment(name, sequence, name, inferred=True),
                          Segment("ME", nx.ME, "me", inferred=True)],
                         mosaic_end="ME", label=f"Inferred Nextera XT {name} transfer strand",
                     ) for name, sequence in (("s5", nx.S5), ("s7", nx.S7))))
    tn5 = g.input('tn5', 'Nextera XT transposase', MaterialKind.CATALYST)
    tagged = g.product('rna_tagged', 'Inferred s5/s7-tagged cDNA before gap fill',
                       MaterialKind.MOLECULAR, state=xt_gap_precursor(), inferred=True)
    others = g.product('rna_other_tagged', 'Other tagmentation end classes in the same well',
                       MaterialKind.MOLECULAR)
    g.react('tagment_rna', 'Tag opposite cDNA strands and leave two recessed 3′ ends',
            StepKind.TAGMENTATION, ((aliquot, InputRole.TEMPLATE), (loaded, InputRole.STRUCTURAL),
                                    (tn5, InputRole.CATALYST)), (tagged, others), source=XT_SOURCE)
    xt_source = XT_SOURCE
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
    index_f = g.input('rna_index_f', 'Inferred Nextera XT i5 primer family', MaterialKind.OLIGO,
                      state=RNA_FORWARD, inferred=True, source=XT_SOURCE)
    index_r = g.input('rna_index_r', 'Inferred Nextera XT i7 primer family', MaterialKind.OLIGO,
                      state=RNA_REVERSE, inferred=True, source=XT_SOURCE)
    nextera_pcr = g.input('nextera_pcr', 'Nextera PCR master mix polymerase',
                         MaterialKind.CATALYST, source=XT_SOURCE)
    filled = g.product('rna_gap_filled', 'Nextera XT cDNA fragment with both gaps filled',
                       MaterialKind.MOLECULAR, state=duplex(tuple(RNA_FILLED), RNA_FILLED.name),
                       chemical_state=RNA_FILLED, inferred=True)
    g.react('rna_fill_gaps', 'Fill the two nine-base gaps in the opening PCR extension',
            StepKind.EXTENSION, ((neutralized, InputRole.TEMPLATE), (nextera_pcr, InputRole.CATALYST)),
            (filled,), source=XT_SOURCE)
    rna_product = g.product('rna_pcr_product', 'Indexed Nextera XT PCR products',
                            MaterialKind.LIBRARY, state=RNA_LIBRARY,
                            chemical_state=RNA_LIBRARY, inferred=True)
    residual_xt = g.product('rna_xt_residual', 'Other products in the same Nextera XT PCR',
                            MaterialKind.MOLECULAR)
    g.react('rna_index_pcr', 'Extend opposite index primers to add P5 and P7', StepKind.PCR,
            ((filled, InputRole.TEMPLATE), (others, InputRole.TEMPLATE),
             (index_f, InputRole.STRUCTURAL), (index_r, InputRole.STRUCTURAL),
             (nextera_pcr, InputRole.CATALYST)), (rna_product, residual_xt),
            geometry=RNA_GEOMETRY, source=XT_SOURCE)
    g.mark_terminal(Terminal(residual_xt.id, Disposition.UNRESOLVED,
                             'Other end classes may remain in the reaction; no yield is assigned.'))
    rna_beads = g.input('rna_index_beads', 'Nextera XT post-PCR library cleanup beads',
                        MaterialKind.SELECTION, source=XT_SOURCE)
    rna_library = g.product('rna_library', RNA_LIBRARY.name, MaterialKind.LIBRARY,
                            state=rna_product.state, chemical_state=rna_product.chemical_state,
                            inferred=True)
    rna_waste = g.product('rna_index_waste', 'Unretained library cleanup fraction', MaterialKind.WASTE)
    g.react('rna_index_cleanup', 'Recover indexed transcriptome library',
            StepKind.CLEANUP, ((rna_product, InputRole.TEMPLATE), (rna_beads, InputRole.SELECTION)),
            (rna_library, rna_waste), source=XT_SOURCE)
    g.discard(rna_waste, 'The manufacturer workflow removes the unretained bead cleanup fraction.')
    g.declare_reviewed_scope(('rna_fill_gaps', 'rna_index_cleanup', 'rna_index_beads'), XT_SOURCE)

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
    first_oligo = Scene()
    first_oligo.strand("6NF", list(DNA_PRECURSOR.segments[:2]), mod5="SpC3",
                       label="Clark v1 first-strand order")
    six_nf_first = g.product('six_nf_first', '6NF contribution from the first-strand mix',
                             MaterialKind.OLIGO, state=first_oligo, inferred=True, source=CLARK_V1)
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
                              MaterialKind.OLIGO, state=six_nf_first.state, inferred=True)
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
    six_nf_second = g.input(
        'six_nf_second', 'Second-stage primer named 6NF in 2018; Clark v1 candidate shown',
        MaterialKind.OLIGO, state=Construct((
            Segment("Candidate second-strand handle", SECOND_HANDLE, inferred=True),
            Segment("Second priming N6", "N" * 6, placeholder=True, inferred=True),
        )), inferred=True, source=CLARK_V1,
    )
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
    second = g.product('second_copy', 'native second-stage copied DNA', MaterialKind.MOLECULAR, state=second_copy_state(),
                       chemical_state=DNA_PRECURSOR, inferred=True)
    g.react('second_synthesis', 'Second-stage Klenow synthesis:37°C90min', StepKind.EXTENSION,
            ((denatured, InputRole.TEMPLATE), (retained_primer, InputRole.STRUCTURAL),
             (retained_nt, InputRole.STRUCTURAL), (retained_buffer, InputRole.CONDITION),
             (klenow_second, InputRole.CATALYST)), (second,))
    g.declare_reviewed_scope((second_buffer.id, second_nt.id),
                             'Clark et al. Library preparation, PMC5823944 JATS 136')
    pre_pcr = g.product('dna_pre_pcr', '0.75×AMPure-recovered copied PCR precursor', MaterialKind.MOLECULAR, state=second.state,
                        chemical_state=second.chemical_state, inferred=True)
    waste_second = g.product('waste_second', 'second0.75×AMPure non-retained fraction', MaterialKind.WASTE)
    g.react('clean_second', 'Purify second-stage copies0.75×AMPure', StepKind.CLEANUP,
            ((second, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (pre_pcr, waste_second))
    g.mark_terminal(Terminal(waste_second.id, Disposition.DISCARD, reason='Physical second-stage cleanup fraction.'))
    pe1 = g.input('pe1', 'PE1.0 primer family', MaterialKind.OLIGO, state=DNA_FORWARD,
                  inferred=True, source=CLARK_V1)
    itag = g.input('itag', 'iPCRTag primer family; well-specific member open', MaterialKind.OLIGO,
                   state=DNA_REVERSE, inferred=True, source=CLARK_V1)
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
                            MaterialKind.OLIGO, state=itag.state, inferred=True)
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
    amplified_dna = g.product('dna_amplified', '14-cycle native DNA library amplicons', MaterialKind.LIBRARY, state=DNA_LIBRARY, inferred=True)
    dna_program = g.input(
        'dna_index_program', '14 cycles on the PE1.0/iTAG DNA premix', MaterialKind.CONDITION, source=SOURCE,
    )
    g.declare_reviewed_scope((dna_program.id,), SOURCE)
    g.react('dna_pcr', 'Amplify native copied DNA:14cycles with PE1.0+iTAG/KAPA', StepKind.PCR,
            ((pre_pcr, InputRole.TEMPLATE), (premix_pe1, InputRole.STRUCTURAL),
             (premix_itag, InputRole.STRUCTURAL), (dna_polymerase, InputRole.CATALYST),
             (dna_mix_components, InputRole.STRUCTURAL), (dna_program, InputRole.CONDITION)), (amplified_dna,),
            geometry=DNA_GEOMETRY, source=CLARK_V1)
    dna_library = g.product('dna_library', DNA_LIBRARY.name, MaterialKind.LIBRARY, state=DNA_LIBRARY, inferred=True)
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
    g.sequence(rna_library, SequencingPlan(library=RNA_LIBRARY, primers=RNA_PRIMERS,
               unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'), acquired_roles=tuple(EL16_READ_LENGTHS),
               read_lengths=EL16_READ_LENGTHS, read_uses=EL16_READ_USES,
               limitation='Nextera XT read footprints are inferred. Exact run-primer stocks, index members and acquired index cycles remain open.'))
    g.sequence(dna_pool, SequencingPlan(library=DNA_LIBRARY, primers=DNA_PRIMERS,
               unassigned_roles=('Index 1 (i7)',), acquired_roles=tuple(EL16_READ_LENGTHS),
               read_lengths=EL16_READ_LENGTHS, read_uses=EL16_READ_USES,
               limitation='Read contacts follow the candidate PE1.0/iPCRTag structure. The custom i7 primer is printed in Clark v1; its use and exact cycles for EL16 remain open.'))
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
