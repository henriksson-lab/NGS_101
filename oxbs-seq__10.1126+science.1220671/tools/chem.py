"""Protocol-owned oxBS declarations; historical and later implementations stay distinct."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry
import illumina as il
from base_conversion import BasePath
from protocol_model import role, molecule
from protocol_graph import (Disposition, Terminal, Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)
import seqprimers as sp


def oxbs_path(base: str) -> BasePath:
    """Chemical intermediates followed by PCR readout, not direct base detection."""
    if base == "5hmC":
        return BasePath(("5hmC", "5fC", "U", "T"))
    if base == "5mC":
        return BasePath(("5mC", "5mC", "C"))
    if base == "C":
        return BasePath(("C", "U", "T"))
    raise ValueError("oxBS input must be C, 5mC or 5hmC")


SOURCE = ('<a href="https://doi.org/10.1126/science.1220671">Booth et al., Science (2012)</a>; '
          'separately labelled reference implementation from '
          '<a href="https://doi.org/10.1038/nprot.2013.115">Booth et al., Nature Protocols (2013)</a>.')
DETAIL = 'Published 2013 protocol PMC3919000, Steps 1, 6–22 and 32–36, Supplementary Table 2'


# 2013 Supplementary Table 2, Q38 2:2 sequencing control and Q3/Q8 primers.
# In the printed primer orders, 5 denotes 5mC. Step 1 includes dhmCTP as
# the sole cytosine nucleotide, so non-primer cytosines in both PCR strands are 5hmC.
Q38_CONTROL = (
    "CTCACCCACAACCACAAACAATTTAAATACGATTAAATAATATT"
    "AATATATTATCGATTAAATAATAATTAATTAATATTTGATGTGA"
    "TGGGTGGTATGG"
)
Q3_ORDER = "CT5AC5CACAAC5ACAAACA"
Q8_ORDER = "CCATA5CAC5CATCA5ATCA"


def _control_strand(sequence, order, primer):
    primer_bases = order.replace("5", "C")
    if not sequence.startswith(primer_bases):
        raise ValueError(f"{primer} does not match the published Q38 control strand")
    methylated = ", ".join(str(i) for i, base in enumerate(order, 1) if base == "5")
    return [
        Segment(f"{primer} primer region", primer_bases,
                note=f"5mC at positions {methylated} in this primer; other C sites are unmodified."),
        Segment(f"{primer} extension region", sequence[len(primer_bases):],
                note="Each C in this extension region was incorporated from dhmCTP as 5hmC."),
    ]


def _add_q38_control(scene):
    forward = _control_strand(Q38_CONTROL, Q3_ORDER, "Q3")
    reverse = _control_strand(revcomp(Q38_CONTROL), Q8_ORDER, "Q8")
    scene.strand("q38_top", forward, label="Q38 2:2 control, Q3-primed strand")
    scene.anneal("q38_bottom", reverse, to="q38_top",
                 pair=(reverse[1].name, forward[0].name),
                 label="Q38 2:2 control, Q8-primed strand")
    scene.note("q38_top", forward[0].note + " Every C in the extension is 5hmC.")
    scene.note("q38_bottom", reverse[0].note + " Every C in the extension is 5hmC.")
    return scene


REFERENCE_DA = Segment('Reference insert terminal dA', 'A', inferred=True)
REFERENCE_DT = Segment('Reference adapter terminal dT', 'T', inferred=True)

# INFERRED standard vendor chemistry (2026-12-20 rule): the 2013 protocol names
# TruSeq DNA LT Set A FC-121-2001. Illumina Adapter Sequences #1000000002694
# prints the TruSeq universal adapter and the single-index adapter body; the
# study's selected index member is not reported, so the i7 window stays a
# whitelist feature. Illumina's TruSeq kit datasheet 770-2009-039 describes the
# adapters as methylated, so adapter cytosines are drawn unchanged through
# bisulfite conversion.
TRUSEQ_OLIGOS = ("Illumina Adapter Sequences #1000000002694, TruSeq Single Indexes: "
                 "TruSeq Universal Adapter and TruSeq Adapter, Index 1–12 (LT Set A)")
TRUSEQ_DATASHEET = ("Illumina TruSeq DNA and RNA Library Preparation Kits v2 datasheet "
                    "770-2009-039: universal, methylated adaptor design")
P5_ARM = Segment('P5 extension', il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], 'p5', inferred=True)
R1_ARM = Segment('TruSeq Read 1 arm', il.TRUSEQ_READ1[:-1], 'r1', inferred=True)
R2_ARM = Segment('TruSeq Read 2 arm', revcomp(il.TRUSEQ_READ2)[1:], 'r2', inferred=True)
I7 = Segment('i7 sample index', 'N' * 6, 'cbc', inferred=True, feature=feature(
    'oxbs.truseq.i7', 'sample_index', 'whitelist', whitelist=TRUSEQ_OLIGOS))
P7_ARM = Segment('P7 complement', revcomp(il.P7), 'p7', inferred=True)
# PCR Primer Cocktail 15031748: Illumina does not print its oligo orders. A
# cocktail that enriches full-length TruSeq LT ligation products must prime
# the outer P5 and P7 ends; the drawn outer primers use the same P5/P7 windows
# as the printed KAPA library-quantification primers (lib/illumina.py).
PPC_P5 = PCRPrimer('Inferred PPC P5 primer', il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS[0], inferred=True)
PPC_P7 = PCRPrimer('Inferred PPC P7 primer', il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS[1], inferred=True)


def _adapted_region(insert):
    return (P5_ARM, R1_ARM, REFERENCE_DT, role(insert), REFERENCE_DA, R2_ARM, I7, P7_ARM)


def truseq_lt_adapter():
    """INFERRED TruSeq LT Y adapter: universal and indexed strands paired over 12 bases."""
    tail = il.TRUSEQ_READ1[-13:-1]
    core = Segment('Paired adapter core', tail, inferred=True)
    universal = Segment('Universal fork arm', il.TRUSEQ_P5_FULL[:-13], 'r1', inferred=True)
    indexed_core = Segment('Indexed paired core', R2_ARM.top[:len(tail)], inferred=True)
    indexed_fork = Segment('Indexed fork arm', R2_ARM.top[len(tail):], 'r2', inferred=True)
    scene = Scene()
    scene.strand('universal', [universal, core, REFERENCE_DT],
                 label='INFERRED TruSeq Universal Adapter strand')
    scene.anneal('indexed', [indexed_core, indexed_fork, I7, P7_ARM], to='universal',
                 pair=(indexed_core.name, core.name),
                 label='INFERRED TruSeq indexed adapter strand',
                 unpaired=(indexed_fork.name, I7.name, P7_ARM.name))
    scene.ligation_end('universal', REFERENCE_DT.name, kind='cohesive',
                       polarity='3-prime', owner='adapter')
    return scene


def _state(name, *, controls=False, digestion=False, show_q38=False, adapter_ends=False):
    parts = _adapted_region(name) if adapter_ends else (role(name),)
    sc = molecule(name, parts)
    if controls:
        sc.strand('sequencing_controls', [role('separate sequencing-control DNA molecules')],
                  label='spiked sequencing controls (separate molecules; strand-specific modifications not modelled)')
    if show_q38:
        _add_q38_control(sc)
    if digestion:
        sc.strand("digestion_control", [role("separate digestion-control DNA")])
    return sc


def _library(name, signal):
    return Construct(_adapted_region(signal), name=name)


OX_LIBRARY = _library('2013 oxBS reference library', 'original C→T; 5mC→C; 5hmC→T after PCR')
BS_LIBRARY = _library('2013 matched BS reference library', 'original C→T; 5mC/5hmC→C after PCR')
FINAL_LIBRARY = OX_LIBRARY
SEQ_PRIMERS = ()


def reference_graph():
    g = ProtocolGraph('oxBS: separately labelled detailed 2013 reference', authority=DETAIL)
    dna = g.input('genomic_dna', '2013 reference: 100 ng–1 µg genomic DNA', MaterialKind.BIOLOGICAL,
                  state=_state('genomic DNA with coexisting C, 5mC and 5hmC sites'), primary=True)
    shear = g.input('sonication', 'sonication, recommended whole-genome fragment range 100–400 bp', MaterialKind.CONDITION)
    fragmented = g.product('fragmented_dna', 'sonicated genomic DNA', MaterialKind.MOLECULAR,
                           state=_state('sonicated genomic DNA'))
    g.react('fragment', 'Sonicate genomic DNA (Step 6)', StepKind.FRAGMENTATION,
            ((dna, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (fragmented,))
    controls = g.input('sequencing_controls', 'sequencing-control DNA spike-in, 0.5% by weight (Step 7)',
                       MaterialKind.BIOLOGICAL, state=_add_q38_control(Scene()))
    mixed = g.product('control_mix', 'genomic DNA plus sequencing controls', MaterialKind.MOLECULAR,
                      state=_state('genomic DNA', show_q38=True))
    g.react('spike_controls', 'Add sequencing controls before library preparation (Q38 2:2 example)', StepKind.GENERIC,
            ((fragmented, InputRole.TEMPLATE), (controls, InputRole.SPIKE_IN)), (mixed,), changes_molecule=False)
    guide = 'Illumina TruSeq DNA Sample Preparation Guide 15026486 Rev. C, LS workflow Fig. 29'
    repair = g.input('truseq_repair_mix', 'TruSeq end-repair mix', MaterialKind.CATALYST, source=guide)
    body = Segment('Genomic duplex interior', 'N' * 24, placeholder=True,
                   note='Schematic span. Native fragment length and sequence remain open.')
    blunt_scene = Scene.duplex([body], label='INFERRED — representative blunt end-repaired duplex')
    blunt_scene.strand('controls', [role('independent sequencing-control species')])
    repaired = g.product('truseq_repaired_dna', 'End-repaired genomic DNA and controls',
                         MaterialKind.MOLECULAR, state=blunt_scene, inferred=True, source=guide)
    g.react('truseq_end_repair', 'INFERRED — repair fragment ends before adapter preparation',
            StepKind.END_REPAIR, ((mixed, InputRole.TEMPLATE), (repair, InputRole.CATALYST)),
            (repaired,), source=guide)
    adenylation = g.input('truseq_a_tail_mix', 'TruSeq 3′ adenylation mix', MaterialKind.CATALYST, source=guide)
    tail = REFERENCE_DA
    tailed_scene = Scene()
    tailed_scene.strand('top strand', [body, tail], label='INFERRED — representative dA-tailed duplex')
    tailed_scene.anneal('opposite strand', [body, tail], to='top strand', pair=(body.name, body.name))
    tailed_scene.overhang('top strand', tail.name, polarity='3-prime', owner='substrate')
    tailed_scene.overhang('opposite strand', tail.name, polarity='3-prime', owner='substrate')
    tailed_scene.strand('controls', [role('independent sequencing-control species')])
    tailed = g.product('truseq_tailed_dna', 'A-tailed genomic fragments and controls',
                       MaterialKind.MOLECULAR, state=tailed_scene, inferred=True, source=guide)
    g.react('truseq_tail', 'INFERRED — add reciprocal 3′ dA overhangs',
            StepKind.TAILING, ((repaired, InputRole.TEMPLATE), (adenylation, InputRole.CATALYST)),
            (tailed,), source=guide)
    kit = g.input('truseq_kit', 'TruSeq DNA LT Set A indexed adapter (FC-121-2001)',
                  MaterialKind.ADAPTER, state=truseq_lt_adapter(),
                  inferred=True, source=guide + '; ' + TRUSEQ_OLIGOS)
    adapter_geometry = AdapterLigationGeometry.known(
        'cohesive', tailed.state, kit.state,
        statement='Rev. C, p. 67 specifies a single 3′ dT that pairs with the insert 3′ dA. '
                  'Adapter strands are the vendor-printed TruSeq LT universal and indexed '
                  'adapters; the study does not report which Set A index it used.')
    ligase = g.input('truseq_ligase', 'TruSeq adapter ligation mix', MaterialKind.CATALYST, source=guide)
    adapted = g.product('adapted_dna', 'Adapted DNA before the Step 9 bead cleanup', MaterialKind.MOLECULAR,
                        state=_state('TruSeq-adapted genomic DNA', controls=True, adapter_ends=True))
    g.react('native_library_prep', 'INFERRED — ligate adapters before the Step 9 cleanup',
            StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (kit, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
            (adapted,), geometry=adapter_geometry, source=guide)
    beads = g.input('step9_beads', 'AMPure XP: 1:1 for sonicated genomic DNA',
                    MaterialKind.SELECTION)
    ethanol = g.input('step9_wash', 'Two 80% ethanol washes', MaterialKind.CONDITION)
    purified = g.product('step9_purified', 'Adapted DNA eluted in 22.5 µL pure water',
                         MaterialKind.MOLECULAR, state=adapted.state)
    waste = g.product('step9_waste', 'Step 9 supernatant and washes', MaterialKind.WASTE)
    g.react('step9_cleanup', 'Purify adapted DNA, remove ethanol and elute in water',
            StepKind.CLEANUP, ((adapted, InputRole.TEMPLATE), (beads, InputRole.SELECTION),
                               (ethanol, InputRole.CONDITION)), (purified, waste), source=DETAIL)
    g.discard(waste, 'AMPure supernatant and washes physically removed')
    ox = g.product('ox_aliquot', 'Step 9 oxBS library aliquot', MaterialKind.MOLECULAR,
                   state=purified.state)
    bs = g.product('bs_aliquot', 'Step 9 nonoxidized BS aliquot set aside',
                   MaterialKind.MOLECULAR, state=purified.state)
    g.react('reserve_bs_aliquot', 'Set aside part of the purified DNA for matched BS',
            StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (ox, bs), source=DETAIL)
    digestion = g.input('digestion_control', 'digestion-control DNA, 0.5% by weight (Step 10)', MaterialKind.BIOLOGICAL)
    oxmix_scene = _state('native adapted genomic DNA', controls=True, adapter_ends=True)
    oxmix_scene.strand('digestion_control', [role('separate digestion-control DNA')])
    oxmix = g.product('ox_control_mix', 'oxBS aliquot plus digestion control', MaterialKind.MOLECULAR, state=oxmix_scene)
    g.react('spike_digestion_control', 'Add digestion control to oxBS aliquot (Step 10)', StepKind.GENERIC,
            ((ox, InputRole.TEMPLATE), (digestion, InputRole.SPIKE_IN)), (oxmix,), changes_molecule=False)
    p6 = g.input('p6_column', 'water-equilibrated Bio-Spin P-6 column', MaterialKind.SELECTION)
    exchanged = g.product('water_exchanged', 'DNA in water, P-6 eluate', MaterialKind.MOLECULAR, state=oxmix.state)
    p6w = g.product('p6_retained', 'column-retained buffer components', MaterialKind.WASTE)
    g.react('exchange_buffer', 'Remove buffer/ethanol contamination; retain eluate (Steps 11–13)', StepKind.CLEANUP,
            ((oxmix, InputRole.TEMPLATE), (p6, InputRole.SELECTION)), (exchanged, p6w))
    g.discard(p6w, 'buffer components retained by column; DNA eluate recovered')
    naoh = g.input('naoh', 'NaOH denaturation: 37°C 30 min, then ice 5 min', MaterialKind.CONDITION)
    ss = g.product('denatured_dna', 'denatured genomic library strands', MaterialKind.MOLECULAR,
                   state=_state('population of separate native library strands: C, 5mC, 5hmC',
                                controls=True, digestion=True, adapter_ends=True))
    opposite = g.product('denatured_opposite', 'opposite denatured genomic library strands', MaterialKind.MOLECULAR,
                         state=_state('opposite native library strand population'))
    g.react('denature', 'Alkaline-denature adapted DNA (Steps 14–16)', StepKind.STRAND_SEPARATION,
            ((exchanged, InputRole.TEMPLATE), (naoh, InputRole.CONDITION)), (ss, opposite))
    oxidant = g.input('perruthenate', 'potassium perruthenate; on ice 60 min', MaterialKind.CONDITION)
    oxidized = g.product('oxidized_dna', 'oxidized library strands', MaterialKind.MOLECULAR,
                         state=_state('native library strands: C and 5mC retained; 5hmC→5fC',
                                      controls=True, digestion=True, adapter_ends=True))
    g.react('oxidize', 'Oxidize 5hmC to 5fC (Steps 17–18)', StepKind.CHEMICAL_CONVERSION,
            ((ss, InputRole.TEMPLATE), (opposite, InputRole.TEMPLATE), (oxidant, InputRole.CONDITION)), (oxidized,))
    recovered = g.product('oxidized_eluate', 'postoxidation P-6 eluate', MaterialKind.MOLECULAR, state=oxidized.state)
    ow = g.product('oxidation_column_waste', 'postoxidation column-retained components', MaterialKind.WASTE)
    g.react('recover_oxidized', 'Recover DNA through water-equilibrated P-6 (Step 19)', StepKind.CLEANUP,
            ((oxidized, InputRole.TEMPLATE), (p6, InputRole.SELECTION)), (recovered, ow))
    g.discard(ow, 'column-retained components separated from recovered DNA eluate')
    bisulfite = g.input('bisulfite', 'EpiTect FFPE kit with modified conversion program (Steps 20–22)', MaterialKind.CONDITION)
    epitect = (DETAIL + '; Step 22 delegates purification to QIAGEN EpiTect Bisulfite Handbook '
               '09/2009, FFPE protocol, printed pp. 28–30')
    column = g.input('epitect_column', 'EpiTect membrane column and binding mixture',
                     MaterialKind.SELECTION, source=epitect)
    bd = g.input('epitect_desulfonation', 'EpiTect Buffer BD',
                 MaterialKind.CONDITION, source=epitect)
    eb = g.input('epitect_elution', 'EpiTect membrane wash and elution solutions',
                 MaterialKind.CONDITION, source=epitect)
    pcr_source = DETAIL + '; printed p. 1849, Steps 32–34'
    mass = g.input('pcr_template_volume', '2 µl converted DNA per 50 µl PCR',
                   MaterialKind.CONDITION, source=pcr_source)
    cycles = g.input('pcr_cycles', '12–15 cycles: 95°C 30 s / 60°C 20 s / 72°C 45 s', MaterialKind.CONDITION)
    cleanup = g.input('post_pcr_beads', '50 µl AMPure XP; 22.5 µl water eluate (Step 34)', MaterialKind.SELECTION)
    for branch, precursor, signal, final in (
            ('oxbs', recovered, 'original C→U; 5mC retained; original 5hmC→5fC→U', OX_LIBRARY),
            ('bs', bs, 'original C→U; 5mC retained; 5hmC→stable methylsulfonate adduct (reads C)', BS_LIBRARY)):
        incubated = g.product(branch + '_bisulfite_incubated', branch + ' bisulfite reaction mixture',
                              MaterialKind.MOLECULAR,
                              state=_state('Native strands and sulfonated products before column workup',
                                           controls=True, digestion=branch == 'oxbs', adapter_ends=True))
        g.react(branch + '_bisulfite', 'Incubate the ' + branch + ' aliquot with bisulfite (Steps 20–21)',
                StepKind.CHEMICAL_CONVERSION,
                ((precursor, InputRole.TEMPLATE), (bisulfite, InputRole.CONDITION)), (incubated,))
        bound = g.product(branch + '_epitect_bound', 'Converted DNA retained on the EpiTect membrane',
                          MaterialKind.MOLECULAR, state=incubated.state)
        flowthrough = g.product(branch + '_epitect_flowthrough', 'Removed binding and initial wash liquids',
                                MaterialKind.WASTE)
        g.react(branch + '_epitect_bind', 'Bind converted DNA to the membrane and wash',
                StepKind.CLEANUP, ((incubated, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (bound, flowthrough), source=epitect)
        g.discard(flowthrough, 'Discarded by the delegated column workup.')
        desulfonated = g.product(
            branch + '_epitect_desulfonated', 'Membrane-bound DNA after desulfonation',
            MaterialKind.MOLECULAR,
            state=_state('Native single-strand library: ' + signal, controls=True,
                         digestion=branch == 'oxbs', adapter_ends=True))
        g.react(branch + '_epitect_desulfonate', 'Desulfonate the membrane-bound DNA',
                StepKind.CHEMICAL_CONVERSION, ((bound, InputRole.TEMPLATE), (bd, InputRole.CONDITION)),
                (desulfonated,), source=epitect)
        converted = g.product(branch + '_converted', branch + ' purified library DNA before PCR',
                              MaterialKind.MOLECULAR, state=desulfonated.state)
        washed_out = g.product(branch + '_epitect_removed', 'Removed Buffer BD and final wash liquids',
                              MaterialKind.WASTE)
        g.react(branch + '_epitect_recover', 'Wash the membrane and recover the DNA eluate (Step 22)',
                StepKind.CLEANUP, ((desulfonated, InputRole.TEMPLATE), (eb, InputRole.CONDITION)),
                (converted, washed_out), source=epitect)
        g.discard(washed_out, 'Removed before the recovered eluate enters amplification.')
        g.declare_reviewed_scope((branch + '_epitect_bind', branch + '_epitect_desulfonate',
                                  branch + '_epitect_recover'), epitect)
        pcr_input = g.product(branch + '_pcr_input', branch + ' 2 µl converted-DNA PCR contribution',
                              MaterialKind.MOLECULAR, state=converted.state)
        remainder = g.product(branch + '_converted_remainder', branch + ' eluate outside this PCR contribution',
                              MaterialKind.MOLECULAR, state=converted.state)
        g.react(branch + '_allocate_pcr', 'Allocate the converted-DNA aliquot for library PCR',
                StepKind.SAMPLING, ((converted, InputRole.TEMPLATE), (mass, InputRole.CONDITION)),
                (pcr_input, remainder), changes_molecule=False, source=pcr_source)
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The per-PCR allocation does not establish total eluate use or its division into QC assays.'))
        g.declare_reviewed_scope((branch + '_allocate_pcr',), pcr_source)
        forward = g.product(branch + '_pcr_forward', 'INFERRED P5-end primer in this TruSeq cocktail',
                            MaterialKind.OLIGO, inferred=True,
                            state=Construct([Segment(PPC_P5.name, PPC_P5.sequence, 'p5', inferred=True)],
                                            name=PPC_P5.name))
        reverse = g.product(branch + '_pcr_reverse', 'INFERRED P7-end primer in this TruSeq cocktail',
                            MaterialKind.OLIGO, inferred=True,
                            state=Construct([Segment(PPC_P7.name, PPC_P7.sequence, 'p7', inferred=True)],
                                            name=PPC_P7.name))
        primer_mix = g.input(branch + '_pcr_primer_mix', '1.5 µl of TruSeq PCR primer cocktail',
                            MaterialKind.MOLECULAR, source=pcr_source)
        polymerase = g.input(branch + '_pfuturbo_cx', 'Agilent PfuTurbo Cx polymerase for this reaction',
                            MaterialKind.CATALYST, source=pcr_source)
        dntps = g.input(branch + '_pcr_dntps', '2 µl of 10 mM dNTP stock for this reaction',
                       MaterialKind.MOLECULAR, source=pcr_source)
        buffer = g.input(branch + '_pcr_buffer', '5 µl of 10× Pfu buffer',
                         MaterialKind.CONDITION, source=pcr_source)
        water = g.input(branch + '_pcr_water', '38.5 µl of separately added Milli-Q water',
                        MaterialKind.CONDITION, source=pcr_source)
        inventory = branch + '_pcr_primer_inventory'
        g.react(inventory, 'Identify the two primer roles in this TruSeq cocktail',
                StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),),
                (forward, reverse), changes_molecule=False, source=pcr_source)
        g.declare_reviewed_scope((inventory, primer_mix.id, polymerase.id, dntps.id,
                                  buffer.id, water.id), pcr_source)
        amplified = g.product(branch + '_amplified',
                              branch + ' PCR mixture with genomic library and possible control products',
                              MaterialKind.MOLECULAR, state=final)
        g.react(branch + '_pcr', 'Amplify the converted library DNA', StepKind.PCR,
                ((pcr_input, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (dntps, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION),
                 (water, InputRole.CONDITION), (cycles, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.exact(
                    Construct(_adapted_region('converted insert: ' + signal),
                              name=branch + ' converted TruSeq library strand pair'),
                    PPC_P5, PPC_P7,
                    statement='INFERRED — outer P5/P7 primers on the vendor TruSeq LT adapter ends. '
                              'Illumina does not print the PCR Primer Cocktail 15031748 orders; '
                              'control-derived DNA in the same tube is not modelled here.'))
        g.annotate(Highlight(branch + '_pcr', 'One recovered PCR preparation',
                             'Genomic amplicons and possible control-derived DNA enter the same bead cleanup. '
                             'The displayed construct is a representative genomic product. '
                             'Control-specific conversion and amplification are not modelled here.'))
        library = g.product(branch + '_library', branch + ' purified reference library', MaterialKind.LIBRARY, state=final)
        w = g.product(branch + '_post_pcr_waste', branch + ' bead supernatant/washes', MaterialKind.WASTE)
        g.react(branch + '_cleanup', 'AMPure-purify PCR products (Step 34)', StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)), (library, w))
        g.discard(w, 'supernatant and washes physically removed during bead recovery')
        qc_source = 'Booth et al. 2013 Nature Protocols, step 35'
        concentration = g.product(branch + '_concentration_aliquot', 'Aliquot for library concentration measurement',
                                  MaterialKind.QC, state=library.state)
        size = g.product(branch + '_size_aliquot', 'Aliquot to measure the library size distribution',
                         MaterialKind.QC, state=library.state)
        stock = g.product(branch + '_sequencing_stock', 'Library stock retained for the sequencer',
                          MaterialKind.LIBRARY, state=library.state)
        g.react(branch + '_allocate_library_qc', 'Allocate library aliquots for concentration and size QC',
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (concentration, size, stock),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(concentration.id, Disposition.QC, 'Step 35 specifies qPCR or Qubit.'))
        g.mark_terminal(Terminal(size.id, Disposition.QC, 'Step 35 specifies TapeStation or Bioanalyzer.'))
        g.declare_reviewed_scope((branch + '_allocate_library_qc', stock.id), qc_source)
        g.sequence(stock, SequencingPlan(
            library=stock.state, acquisition='unspecified',
            limitation='2013 step 35 permits Illumina MiSeq or HiSeq for both branches. It does not specify the acquired roles, run cycles, or native primer sites.'))
    g.declare_reviewed_scope(('epitect_column', 'epitect_desulfonation', 'epitect_elution'), epitect)
    g.annotate(Highlight('native_library_prep', 'Implementation boundary',
        'The detailed graph is the separately labelled 2013 sonicated TruSeq reference, not the 2012 oxRRBS recipe. '
        'The guide supports the conditional end-repair, dA-tailing and ligation sequence. The first declared amplification follows conversion. Control DNA species remain independent molecules. Their exact modification patterns and Step 23–31 digestion QC '
        'are outside this bounded molecular reconstruction; QC primers are not genomic-library PCR primers.'))
    g.annotate(Highlight('bs_bisulfite', 'Physical product versus sequencing signal',
        'Ordinary BS converts 5hmC to a stable methylsulfonate adduct, read as C after PCR. '
        '5hmC abundance requires matched BS-minus-oxBS comparison; one oxBS molecule does not distinguish original C from 5hmC.'))
    g.annotate(SourceDiscrepancy('oxidize', 'Published Supplementary Fig. 1b substrate wording',
        (SourceClaim('2013 Supplementary Fig. 1b, opening/final clauses', 'DNA made with d5fCTP; 5fC conversion to U'),
         SourceClaim('2013 Supplementary Fig. 1b, middle clause', 'names 5hmC as the conversion substrate')),
        'Model uses 5fC→U after oxidation, following the surrounding caption and main protocol.',
        'The surrounding figure describes the 5fC experiment.',
        'The inconsistent 5hmC clause appears erroneous; intended wording remains unresolved.'))
    g.declare_reviewed_scope((
        'genomic_dna', 'sonication', 'fragment',
        'sequencing_controls', 'spike_controls', 'truseq_kit', 'truseq_repair_mix',
        'truseq_end_repair', 'truseq_a_tail_mix', 'truseq_tail', 'truseq_ligase',
        'native_library_prep', 'step9_beads',
        'step9_wash', 'step9_cleanup', 'reserve_bs_aliquot', 'digestion_control', 'spike_digestion_control', 'p6_column', 'exchange_buffer',
        'naoh', 'denature', 'perruthenate', 'oxidize', 'recover_oxidized', 'bisulfite', 'pcr_template_volume',
        'pcr_cycles', 'post_pcr_beads', 'oxbs_bisulfite', 'bs_bisulfite',
        'oxbs_pcr', 'bs_pcr', 'oxbs_cleanup', 'bs_cleanup', 'oxbs_library', 'bs_library'), DETAIL + '; defining 2012 main article; 2013 Supplementary Fig. 1b')
    return g.require_publishable()


SPEC = SimpleNamespace(
    TITLE='oxBS-seq — oxidative bisulfite sequencing', NOTES='01_oxbs_seq.html', SOURCE=SOURCE,
    SUMMARY='Oxidation converts 5hmC to 5fC before bisulfite. PCR reports original C and 5hmC as T, and 5mC as C. Matched ordinary BS reports 5mC plus 5hmC as C.',
    CAVEAT='INFERRED TruSeq LT adapter arms and outer PCR primers — drawn from the vendor-printed TruSeq universal and single-index adapters for kit FC-121-2001; the study does not report its Set A index, and Illumina does not print the PCR Primer Cocktail orders. The graph is the 2013 reference implementation. The original 2012 oxRRBS library construction remains outside this graph pending its original SOM. No acquired read layout is inferred from kit compatibility.',
    oligos=lambda: (), FINAL_LIBRARY=OX_LIBRARY, SEQ_PRIMERS=(),
    FINAL_CAPTION='INFERRED TruSeq LT arms — 2013 oxBS PCR endpoint; cytosine outcomes are population interpretations, not separated base-class molecules.',
    EXTRA_MOLECULAR_STATES=(('Matched ordinary BS reference endpoint', BS_LIBRARY,
        'INFERRED TruSeq LT arms — original 5mC and 5hmC both report C after PCR.'),),
    SEQUENCING_ENDING='2013 Step 35 names MiSeq or HiSeq but prints no read lengths, read count or index-read setting for the reference libraries.',
    READ_SPECS=(sp.read_spec('Sequencing output', 'not printed',
                            'Reference use on MiSeq or HiSeq; Step 35 prints no read roles or cycles',
                            'undetermined'),),
    protocol_graph=reference_graph)


PCR_PRIMER_EXCEPTIONS = {}
