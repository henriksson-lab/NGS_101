"""PacBio Kinnex full-length RNA ordered-array workflow."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import complement_segments, Construct, Scene, Segment, feature
from concatemer import SegmentedArray
from adapter_ligation import AdapterLigationGeometry
from dumbbell import (Dumbbell, dumbbell_rows, smrtbell_circuit,
                      smrtbell_sequencing_plan)
from pcr import PCRGeometry
from protocol_graph import (DetailView, Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph,
                            StepKind, Terminal)


def role(name: str, width: int, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("inferred", True)
    kw.setdefault("note", "Schematic placeholder width; physical sequence length is not assigned.")
    return Segment(name, "X" * width, tag, placeholder=True, **kw)


TITLE = "PacBio Kinnex full-length RNA — eight-insert arrays"
NOTES = "01_kinnex-full-length-rna.html"
SOURCE = ('Commercial defining source: PacBio <a href="https://www.pacb.com/wp-content/'
          'uploads/Procedure-checklist-Preparing-Kinnex-libraries-using-the-Kinnex-full-'
          'length-RNA-kit.pdf">Preparing Kinnex libraries using the Kinnex full-length '
          'RNA kit, 103-238-700 Rev09</a>.')
ARRAY_SOURCE = ('PacBio <a href="https://www.pacb.com/wp-content/uploads/Technical-overview-'
                'Kinnex-kits-for-single-cell-RNA-full-length-RNA-and-16S-rRNA-sequencing.pdf#page=18">'
                'Kinnex technical overview, 103-343-700 Rev02, pp. 18–21</a>.')
FULL_LENGTH_ARRAY_SOURCE = (
    'PacBio <a href="https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-library-'
    'preparation-using-Kinnex-full-length-RNA-kit-training.pdf#page=26">'
    'full-length RNA kit training, 103-344-700, pp. 26–28</a>.')
SUMMARY = ("Full-length cDNA is copied in eight parallel orientation-specific PCRs; the "
           "products assemble into ordered eight-insert arrays whose terminal adapters "
           "form nuclease-resistant SMRTbell templates for HiFi sequencing.")
CAVEAT = ("PacBio's Kinnex index FASTA confirms the four six-base terminal-adapter barcode choices. One index is selected per library and shared by both terminal adapters. "
          "The official MAS8 reference FASTA gives nine short segmentation motifs (A–H and Q), "
          "and the SMRT Link guide prints Iso-Seq v2 cDNA primer-trimming references. "
          "The transcript-sense 3′ trimming interval is shown in inferred amplified cDNA. "
          "These analysis references do not establish complete Kinnex PCR primer constructs, "
          "the sequence, length or strand polarity of the ligating overhangs, or complete "
          "terminal-adapter arms. The kit's complementary overhangs direct array assembly. "
          "The array order and topology remain "
          "shown as named unknown DNA where the physical construct is unresolved. "
          "The 3-prime trimming reference excludes poly(T) and is reverse-complemented; "
          "it is not an oligo ordering sequence. Placeholder widths are schematic, not physical lengths.")

KINNEX_TERMINAL_BARCODES = {"bcM0001": "ACAGTC", "bcM0002": "ATGACG",
                            "bcM0003": "CACGTG", "bcM0004": "CATCGC"}
# Analysis-reference sequences, not a physical PCR-primer ordering declaration.
# SMRT Link v13.1 p100 explicitly excludes Ts and reverse-complements the 3p entry.
ISOSEQ_V2_BC01_5P_REFERENCE = "CTACACGACGCTCTTCCGATCTACTACACGCAATGAAGTCGCAGGGTTGGG"
ISOSEQ_V2_3P_REFERENCE = "AAGCAGTGGTATCAACGCAGAGTAC"

# PacBio MAS-Seq Adapter v3 (MAS8) analysis reference, mas8_primers.fasta.
# These are segmentation recognition motifs, not complete physical PCR oligos.
MAS8_REFERENCE_MOTIFS = {
    "A": "AGCTTACTTGTGAAGAT", "B": "ACTTGTAAGCTGTCTAT",
    "C": "ACTCTGTCAGGTCCGAT", "D": "ACCTCCTCCTCCAGAAT",
    "E": "AACCGGACACACTTAGT", "F": "AGAGTCCAATTCGCAGT",
    "G": "AATCAAGGCTTAACGGT", "H": "ATGTTGAATCCTAGCGT",
    "Q": "AGTAGCTGTGTGCA",
}

def oligos():
    return [f"<b>Kinnex terminal-adapter barcode {name}</b> — 5′-{bases}-3′ "
            "(barcode only; adapter body unresolved)"
            for name, bases in KINNEX_TERMINAL_BARCODES.items()]

ISOSEQ_INDEX = feature("isoseq_sample_index", "sample_index", "whitelist",
                       whitelist="PacBio Iso-Seq primer barcodes bc01–12")
INSERTS = tuple(Construct([
                    Segment("Iso-Seq primer barcode", "[Iso-Seq barcode]", "cbc",
                            placeholder=True, inferred=True, feature=ISOSEQ_INDEX),
                    role("full-length cDNA", 18, "r1"),
                    role("poly(A)-side interval", 5),
                    Segment("Iso-Seq v2 3′ trimming-reference interval", ISOSEQ_V2_3P_REFERENCE,
                            "r2", inferred=True,
                            note="Inferred in transcript sense from the 3′ trimming FASTA. "
                                 "Poly(A) extent and the complete ordered oligo are unassigned.")],
                          name=f"orientation-specific Kinnex product {i}")
                for i in range(1, 9))
TERMINAL_INDEX = feature(
    "kinnex_terminal_index", "sample_index", "whitelist",
    whitelist="PacBio Kinnex adapter indexes bcM0001–bcM0004",
    note="Six-base index within the adapter; native position is unassigned")
JUNCTIONS = tuple(role(f"segmentation junction {i}|{i + 1}", 8, "r3")
                  for i in range(1, 8))
ARRAY = SegmentedArray(INSERTS, JUNCTIONS,
                       role("left terminal adapter including selected index", 12, "r2",
                            feature=TERMINAL_INDEX),
                       role("right terminal adapter including same index", 12, "r2",
                            feature=TERMINAL_INDEX),
                       name="eight-insert Kinnex array")
SMRTBELL = Dumbbell(ARRAY.core(), "N" * 18, "N" * 18,
                    name="Kinnex array SMRTbell", insert_overhang="",
                    adapter_overhang="", junction_unavailable=True)
KINNEX_PCR_REACTIONS = 8
KINNEX_PRIMER_MIXES = ("A", "B", "C", "D", "E", "F", "G", "HQ")  # 103-238-700 Rev09 p6, step 4.1
ISOSEQ_PCR_CYCLES = 10   # 103-238-700 Rev09 step 3.1.5
KINNEX_PCR_CYCLES = 9    # 103-238-700 Rev09 step 4.1 PCR program
ARRAY_FORMATION = (45, 60)
DNA_REPAIR = (45, 30)
NUCLEASE = (37, 15)


def terminal_adapter_index_view():
    """Barcode cores of both co-present adapters in each alternative stock."""
    indexes = Scene()
    for name, bases in KINNEX_TERMINAL_BARCODES.items():
        barcode = Segment('terminal-adapter index core', bases, 'cbc',
                          feature=TERMINAL_INDEX)
        indexes.strand(f'{name} forward adapter', [barcode],
                       label=f'{name} stock, forward adapter core for array end A')
        indexes.strand(f'{name} reverse adapter', [barcode],
                       label=f'{name} stock, reverse adapter core for array end Q')
    return indexes


def oriented_pool_state(inserts):
    pool = Scene()
    for mix, insert in zip(KINNEX_PRIMER_MIXES, inserts, strict=True):
        interior = insert.get("full-length cDNA")
        opposite_interior, = complement_segments((interior,))
        pool.strand(mix, list(insert), label=f'Unjoined PCR product, mix {mix}')
        pool.anneal(f'{mix} opposite strand', [opposite_interior], to=mix,
                    pair=(opposite_interior.name, interior.name),
                    label='Paired insert interior; opposite-strand end geometry unassigned')
    return pool


def polymerase_cycle() -> Construct:
    core = ARRAY.core()
    return Construct([
        *core,
        ARRAY.right_terminal,
        *complement_segments(core.segments),
        ARRAY.left_terminal,
    ], name="one Kinnex SMRTbell polymerase circuit")


def _bead_cleanup(graph, identifier, label, template, beads, kept, reason, *, companions=()):
    """One SMRTbell bead cleanup: the bound fraction is kept, the supernatant discarded."""
    waste = graph.product(identifier + "_supernatant",
                          f"supernatant not retained by {beads.label}", MaterialKind.WASTE)
    graph.react(identifier, label, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE),
                 *((material, InputRole.TEMPLATE) for material in companions),
                 (beads, InputRole.CONDITION)), (kept, waste), changes_molecule=False, reason=reason)
    graph.discard(waste, f"supernatant discarded after {beads.label} binding")
    return kept


def _isoseq_first_copy(*, switched=False):
    """Regional first copy with ordered regions and unassigned oligo sequences."""
    scene = Scene()
    regions = [
        Segment("RT-primer-derived region", "[RT primer-derived region]", placeholder=True),
        Segment("RNA-derived cDNA", "[copied RNA]", placeholder=True),
    ]
    if switched:
        regions.append(Segment("Template-switch-derived 3′ handle", "[copied TSO]", placeholder=True))
    scene.strand("first cDNA", regions, label="INFERRED — representative first-strand cDNA")
    if switched:
        scene.junction("first cDNA", regions[-2].name, regions[-1].name)
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    rna = graph.input("rna", "300 ng total RNA (RIN ≥7) containing poly(A) RNA",
                      MaterialKind.BIOLOGICAL, primary=True)
    rt_primer = graph.input(
        "rt_primer", "poly(A)-primed Iso-Seq RT primer mix", MaterialKind.OLIGO,
        inferred=True, source=SOURCE + " (primer bases unverified)")
    annealed = graph.product("annealed_rna", "RNA prepared with its assigned RT primer mix",
                             MaterialKind.MOLECULAR)
    carried_primer = graph.product("carried_rt_primer", "RT primer mix carried from annealing",
                                   MaterialKind.OLIGO, inferred=True)
    graph.react("anneal_rt_primer", "Anneal the RT primer mix (70 °C, 5 min) before adding the enzyme",
                StepKind.HYBRIDIZATION,
                ((rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL)),
                (annealed, carried_primer), source=SOURCE + " (section 2.2)")
    reverse_transcriptase = graph.input(
        "reverse_transcriptase", "Iso-Seq RT enzyme mix (template-switching reverse transcriptase)",
        MaterialKind.CATALYST)
    first = graph.product("first_strand", "full-length first-strand cDNA",
                          MaterialKind.MOLECULAR, state=_isoseq_first_copy(), inferred=True)
    graph.react("reverse_transcribe",
                "Extend the annealed RT primer (42 °C, 45 min) before adding TSO 2.0",
                StepKind.REVERSE_TRANSCRIPTION,
                ((annealed, InputRole.TEMPLATE), (carried_primer, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (first,))
    tso = graph.input(
        "tso", "Iso-Seq Express TSO 2.0", MaterialKind.OLIGO,
        inferred=True, source=SOURCE + " (oligo bases unverified)")
    switched = _isoseq_first_copy(switched=True)
    full_length = graph.product(
        "full_length_cdna", "full-length cDNA with terminal PCR handles",
        MaterialKind.MOLECULAR, state=switched, inferred=True)
    graph.react("template_switch", "Add TSO 2.0 and template-switch 42 °C 15 min",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (full_length,))
    rt_beads = graph.input("rt_beads", "1.3X SMRTbell cleanup beads", MaterialKind.CONDITION)
    full_clean = graph.product("full_length_clean", "purified full-length cDNA",
                               MaterialKind.MOLECULAR, state=switched, inferred=True)
    _bead_cleanup(graph, "rt_cleanup", "Purify RT/template-switch reaction with 1.3X beads",
                  full_length, rt_beads, full_clean,
                  "103-238-700 Rev09 section 2.4: 29 µL elution buffer + 65 µL beads, 21 µL eluate.")
    isoseq_forward = graph.input(
        "isoseq_forward", "Iso-Seq barcoded cDNA amplification primer (selected member unassigned)",
        MaterialKind.OLIGO, source=SOURCE + " (kit reagent role; analysis FASTA is not a full physical oligo specification)")
    isoseq_reverse = graph.input(
        "isoseq_reverse", "Iso-Seq cDNA amplification primer (physical oligo sequence unassigned)",
        MaterialKind.OLIGO, source=SOURCE + " (kit reagent role; analysis FASTA is not a full physical oligo specification)")
    cdna_pcr_mix = graph.input("cdna_pcr_mix", "Iso-Seq cDNA PCR mix", MaterialKind.CATALYST)
    amplified = graph.product(
        "amplified_cdna", "barcoded full-length cDNA pool", MaterialKind.MOLECULAR,
        state=INSERTS[0], inferred=True, source=SOURCE + " (selected barcode and completed cDNA ends not specified)")
    graph.react("isoseq_pcr", f"INFERRED 3′ interval — amplify and barcode cDNA ({ISOSEQ_PCR_CYCLES} cycles)",
                StepKind.PCR,
                ((full_clean, InputRole.TEMPLATE),
                 (isoseq_forward, InputRole.STRUCTURAL),
                 (isoseq_reverse, InputRole.STRUCTURAL),
                 (cdna_pcr_mix, InputRole.CATALYST)), (amplified,),
                source=SOURCE + " (step 3.1: 98 °C 45 s; 10 × [98 °C 10 s, 60 °C 15 s, 72 °C 3 min]; 72 °C 5 min)",
                geometry=PCRGeometry.unavailable(
                    full_clean.state, reason="The source names the cDNA amplification reagents. Primer-trimming references do not establish complete physical PCR oligos or their binding geometry in this declaration."))

    cdna_beads = graph.input("cdna_beads", "0.9X (or 0.86X) SMRTbell cleanup beads",
                             MaterialKind.CONDITION)
    cdna_clean = graph.product("amplified_cdna_clean",
                               "size-enriched barcoded cDNA (selected guide permits equal-mass pooling)",
                               MaterialKind.MOLECULAR, state=amplified.state, inferred=True,
                               source=amplified.source)
    _bead_cleanup(graph, "cdna_cleanup", "Purify amplified cDNA with 0.9X beads",
                  amplified, cdna_beads, cdna_clean,
                  "103-238-700 Rev09 sections 3.2–3.3: 45 µL PCR + 55 µL elution buffer + "
                  "90 µL beads (86 µL for longer cDNA), 24 µL eluate; ≥25 ng (55 ng "
                  "recommended) enters Kinnex PCR; equal-mass pooling of barcoded cDNA "
                  "to 55 ng is not drawn as a separate step.")
    qc_source = "PacBio 103-238-700 Rev09 steps 3.2.14–3.2.16 and 3.3.1"
    qc_aliquot = graph.product("cdna_qc_aliquot", "Separate analytical cDNA aliquot",
                               MaterialKind.MOLECULAR,state=cdna_clean.state)
    production = graph.product("cdna_production", "Purified cDNA remaining for Kinnex PCR",
                               MaterialKind.MOLECULAR,state=cdna_clean.state)
    graph.react("allocate_cdna_qc", "Withdraw the recommended 1 µL cDNA QC aliquot",
                StepKind.SPLIT,((cdna_clean,InputRole.TEMPLATE),),(qc_aliquot,production),
                changes_molecule=False,source=qc_source)
    qc_assays = graph.input("cdna_qc_assays", "Qubit dsDNA HS and Bioanalyzer High Sensitivity DNA",
                            MaterialKind.CONDITION,source=qc_source)
    qc_result = graph.product("cdna_qc_result", "Measured analytical cDNA sample",
                              MaterialKind.QC,state=qc_aliquot.state)
    mass_estimate = graph.product("cdna_mass_estimate", "Measured cDNA concentration",
                                  MaterialKind.CONDITION)
    graph.react("measure_cdna_qc", "Measure concentration and size distribution on the QC branch",
                StepKind.GENERIC,((qc_aliquot,InputRole.TEMPLATE),(qc_assays,InputRole.CONDITION)),
                (qc_result,mass_estimate),changes_molecule=False,source=qc_source)
    graph.mark_terminal(Terminal(qc_result.id, Disposition.QC, "The analyzed aliquot is separate from production cDNA."))
    graph.declare_reviewed_scope(("allocate_cdna_qc",qc_assays.id,"measure_cdna_qc"),qc_source)
    kinnex_input_source = "PacBio 103-238-700 Rev09 steps 3.2.16, 3.3 and 4.1.3"
    kinnex_input = graph.product("kinnex_input", "Selected 55 ng barcoded cDNA for Kinnex PCR",
                                 MaterialKind.MOLECULAR, state=cdna_clean.state,
                                 source=kinnex_input_source)
    cdna_remainder = graph.product("cdna_remainder", "Remaining purified barcoded cDNA",
                                    MaterialKind.MOLECULAR, state=cdna_clean.state,
                                    source=kinnex_input_source)
    graph.react("select_kinnex_input", "Allocate the recommended cDNA mass for Kinnex PCR",
                StepKind.SPLIT, ((production, InputRole.TEMPLATE), (mass_estimate, InputRole.CONDITION)),
                (kinnex_input, cdna_remainder), changes_molecule=False, source=kinnex_input_source)
    graph.mark_terminal(Terminal(cdna_remainder.id, Disposition.STORED,
                                 "Rev09 allows storage of remaining purified cDNA."))
    kinnex_mix = graph.input("kinnex_pcr_mix", "Kinnex PCR mix for Master Mix 1",
                             MaterialKind.MOLECULAR)
    master_water = graph.input("master_mix_water", "PCR-grade water for Master Mix 1",
                               MaterialKind.CONDITION)
    master_mix = graph.product("master_mix", "198 µL Kinnex Master Mix 1 including overage",
                               MaterialKind.MOLECULAR, state=cdna_clean.state)
    graph.react("prepare_master_mix", "Prepare Master Mix 1 with 55 ng cDNA, Kinnex PCR mix and water",
                StepKind.GENERIC, ((kinnex_input, InputRole.TEMPLATE), (kinnex_mix, InputRole.STRUCTURAL),
                                   (master_water, InputRole.CONDITION)), (master_mix,),
                changes_molecule=False, source=SOURCE + " (step 4.1.3)")
    aliquots = tuple(graph.product(
        f"aliquot_{i}", f"22.5 µL Master Mix 1 for tube {i}",
        MaterialKind.MOLECULAR, state=master_mix.state) for i in range(1, 9))
    master_overage = graph.product("master_mix_overage", "Untransferred Master Mix 1 overage",
                                   MaterialKind.MOLECULAR, state=master_mix.state)
    graph.react("split_eight",
                "Allocate 22.5 µL Master Mix 1 to each of eight tubes",
                StepKind.SPLIT, ((master_mix, InputRole.TEMPLATE),), (*aliquots, master_overage),
                changes_molecule=False, source=SOURCE + " (step 4.1.4)")
    graph.mark_terminal(Terminal(master_overage.id, Disposition.UNRESOLVED,
                                 "The guide includes overage in the prepared volume. Its later fate is open."))
    oriented = []
    reviewed = [
        "rna", "rt_primer", "anneal_rt_primer", "reverse_transcriptase", "reverse_transcribe", "tso",
        "template_switch", "isoseq_forward", "isoseq_reverse",
        "isoseq_pcr", "split_eight", "rt_beads", "rt_cleanup", "full_length_clean",
        "cdna_pcr_mix", "cdna_beads", "cdna_cleanup", "amplified_cdna_clean",
        "kinnex_input", "cdna_remainder", "select_kinnex_input",
        "kinnex_pcr_mix", "master_mix_water", "prepare_master_mix",
    ]
    for i, aliquot in enumerate(aliquots, 1):
        tube = f"tube_{i}"
        mix = KINNEX_PRIMER_MIXES[i - 1]
        mix_source = SOURCE + " (reagent list and steps 4.1.4–4.1.6)"
        primer_mix = graph.input(tube + "_primer_mix", f"2.5 µL Kinnex primer mix {mix}",
                                 MaterialKind.MOLECULAR, source=mix_source)
        template = graph.product(tube + "_template", f"cDNA in tube {i}",
                                 MaterialKind.MOLECULAR, state=aliquot.state)
        polymerase = graph.product(tube + "_polymerase", "Catalyst from the Master Mix 1 aliquot",
                                   MaterialKind.CATALYST)
        forward = graph.product(tube + "_forward", f"Upstream-priming oligo contribution from mix {mix}",
                                MaterialKind.OLIGO, inferred=True, source=mix_source)
        reverse = graph.product(tube + "_reverse", f"Downstream-priming oligo contribution from mix {mix}",
                                MaterialKind.OLIGO, inferred=True, source=mix_source)
        setup = tube + "_setup"
        graph.react(setup, f"Add primer mix {mix} to Master Mix 1 in tube {i}",
                    StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (primer_mix, InputRole.STRUCTURAL)),
                    (template, polymerase, forward, reverse), changes_molecule=False, source=mix_source,
                    reason="Outputs describe components co-present in one tube. Priming roles are inferred.")
        product = graph.product(
            f"oriented_{i}", f"orientation-specific Kinnex PCR product {i}",
            MaterialKind.MOLECULAR,
            state=Construct([
                role(f"Mix {mix} upstream segmentation region before cleavage", 8, "r3"),
                *template.state,
                role(f"Mix {mix} downstream segmentation region before cleavage", 8, "r3"),
            ], name=f"orientation-specific Kinnex product {i}"),
            inferred=True,
            source=FULL_LENGTH_ARRAY_SOURCE + " (pre-cleavage PCR products, p. 26)")
        step_id = f"orientation_pcr_{i}"
        graph.react(
            step_id, f"INFERRED — install orientation-{i} segmentation ends by PCR with primer mix {mix} "
                     f"({KINNEX_PCR_CYCLES} cycles)", StepKind.PCR,
            ((template, InputRole.TEMPLATE),
             (forward, InputRole.STRUCTURAL),
             (reverse, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (product,),
            source=SOURCE + " (step 4.1: 98 °C 3 min; 9 × [98 °C 20 s, 68 °C 30 s, 72 °C 4 min]; 72 °C 5 min)",
            geometry=PCRGeometry.unavailable(
                template.state,
                reason="The kit fixes the eight primer-mix identities (A–G, HQ). "
                       "The analysis motifs identify segmentation registers after assembly. "
                       "The training figure places dU in the installed segmentation regions "
                       "before Kinnex enzyme cleavage. Exact dU positions and complete physical "
                       "primer sequences and contacts on native cDNA remain open."))
        transfer = graph.product(tube + "_pool_aliquot", f"23 µL from tube {i} for the pool",
                                 MaterialKind.MOLECULAR, state=product.state)
        remainder = graph.product(tube + "_remainder", f"Untransferred PCR mixture from tube {i}",
                                  MaterialKind.MOLECULAR, state=product.state)
        allocate = tube + "_allocate_pool"
        graph.react(allocate, f"Transfer 23 µL from PCR tube {i} to the pool",
                    StepKind.SPLIT, ((product, InputRole.TEMPLATE),), (transfer, remainder),
                    changes_molecule=False, source=SOURCE + " (step 4.2.1)")
        graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                     "The guide specifies only the transferred volume. The leftover volume and fate remain open."))
        oriented.append(transfer)
        reviewed.extend((primer_mix.id, setup, step_id, allocate))
    pooled = graph.product("pooled_products", "equal-volume pool of eight oriented products",
                           MaterialKind.MOLECULAR,
                           state=oriented_pool_state(transfer.state for transfer in oriented))
    graph.react("pool_eight", "Pool exactly 23 µL of each of the eight oriented products",
                StepKind.POOL, tuple((x, InputRole.TEMPLATE) for x in oriented), (pooled,),
                changes_molecule=False, source=SOURCE + " (step 4.2)")
    pool_beads = graph.input("pool_beads", "1.05X SMRTbell cleanup beads", MaterialKind.CONDITION)
    pooled_clean = graph.product("pooled_clean", "purified pooled Kinnex PCR products",
                                 MaterialKind.MOLECULAR, state=pooled.state)
    _bead_cleanup(graph, "pool_cleanup", "Purify the pool with 1.05X beads", pooled,
                  pool_beads, pooled_clean,
                  "103-238-700 Rev09 step 4.2: 193 µL beads to 184 µL, 40 µL elution; "
                  "typical yield 6–18 µg, 5 µg enters array formation.")
    reviewed.extend(("pool_eight", "pool_beads", "pool_cleanup", "pooled_clean"))

    assembly_source = "PacBio 103-238-700 Rev09 step 5.1.1"
    array_volume = graph.input("array_volume", "Elution buffer if dilution is needed",
                               MaterialKind.CONDITION, source=assembly_source)
    array_input = graph.product("array_input", "Selected 5 µg pooled cDNA in 39 µL",
                                 MaterialKind.MOLECULAR, state=pooled_clean.state,
                                 source=assembly_source)
    remainder = graph.product("pool_remainder", "Any untransferred pooled cDNA",
                               MaterialKind.MOLECULAR, state=pooled_clean.state,
                               source=assembly_source)
    graph.react("select_array_input", "Allocate the specified pooled cDNA for array ligation",
                StepKind.SPLIT, ((pooled_clean, InputRole.TEMPLATE),
                                 (array_volume, InputRole.CONDITION)),
                (array_input, remainder), changes_molecule=False, source=assembly_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred pool quantity and disposition remain unassigned."))

    assembly_components = graph.input(
        "assembly_components", "Kinnex terminal adapter bc01–04 stock (one per library)",
        MaterialKind.ADAPTER, state=terminal_adapter_index_view(), inferred=True,
        source=SOURCE + " (step 5.1) " + FULL_LENGTH_ARRAY_SOURCE)
    mix_source = "PacBio 103-238-700 Rev09 step 5.1.2"
    array_buffer = graph.input("array_buffer", "Kinnex array and repair buffer",
                               MaterialKind.CONDITION, source=mix_source)
    assembly_enzyme = graph.input("assembly_enzyme", "Kinnex enzyme",
                                  MaterialKind.CATALYST, source=mix_source)
    ligase = graph.input("array_ligase", "Kinnex ligase", MaterialKind.CATALYST,
                          source=mix_source)
    full_array_rows = tuple(dumbbell_rows(SMRTBELL))
    partial_view = Scene()
    partial_view.strand("partial arrays", [role("Unresolved partial array structure", 24)],
                        label="Companion partial arrays before nuclease enrichment")
    assembled_population = (*full_array_rows, *partial_view.rows())
    closed = graph.product(
        "closed_array", "Kinnex arrays with terminal adapters (full and partial arrays)",
        MaterialKind.MOLECULAR, state=assembled_population, inferred=True,
        source=SOURCE + " (kit-defined index alternatives; whole adapter arms and junctions unresolved)")
    graph.react(
        "assemble_array", "INFERRED — 'Kinnex primer digestion/ligation' (45 °C 60 min) exposes "
        "complementary overhangs, joins the ordered array and attaches terminal adapters",
        StepKind.LIGATION,
        ((array_input, InputRole.TEMPLATE), (assembly_components, InputRole.STRUCTURAL),
         (array_buffer, InputRole.CONDITION), (assembly_enzyme, InputRole.CATALYST),
         (ligase, InputRole.CATALYST)), (closed,),
        source=SOURCE + " (step 5.1) " + ARRAY_SOURCE + " " + FULL_LENGTH_ARRAY_SOURCE,
        geometry=AdapterLigationGeometry.unavailable(
            "Kinnex enzyme generates a one-nucleotide gap at dU within the segmentation adapter "
            "to expose a single-stranded overhang. Neighboring cDNA copies present complementary "
            "ends (illustrated as B and B′). The pre-mixed forward and reverse terminal adapters "
            "carry the same barcode and join the A and Q array ends, respectively. Their barcode "
            "cores identify each paired stock. These cores assign barcode identity, while the "
            "overhang sequences, lengths, strand polarity and exact sealed junctions remain unresolved.",
            array_input.state, assembly_components.state))
    neighboring_ends = Scene()
    for mix, end_name, place_first in (("A", "B′", False), ("B", "B", True)):
        incoming = array_input.state.strands[mix].segs
        core = next(part for part in incoming if part.name == "full-length cDNA")
        overhang = role(f"{end_name} contact; width and polarity unassigned", 4, "r3")
        parts = [overhang, *incoming] if place_first else [*incoming, overhang]
        neighboring_ends.strand(mix, parts, label=f"INFERRED — neighboring mix {mix} cDNA interior")
        partner = array_input.state.strands[f"{mix} opposite strand"].segs
        neighboring_ends.anneal(f"{mix} opposite strand", partner, to=mix,
                                 pair=(partner[0].name, core.name))
        neighboring_ends.mark(mix, overhang.name, f"Conditional assembly interface {end_name}")
    graph.annotate(DetailView(
        "assemble_array", "INFERRED — neighboring cDNA ends at the B/B′ interface",
        "The technical overview pairs B and B′ after primer digestion. This reference follows "
        "two neighboring PCR products from the actual pool and identifies their compatible contact. "
        "The native overhang sequence and orientation, and the sealed junction, remain unassigned.",
        state=neighboring_ends,
    ))
    repair = graph.input("repair", "DNA repair mix", MaterialKind.CATALYST)
    repaired = graph.product("repaired", "repaired Kinnex arrays",
                             MaterialKind.MOLECULAR, state=closed.state,
                             inferred=True, source=closed.source)
    graph.react("repair_array", "Add DNA repair mix directly and repair 45 °C 30 min",
                StepKind.END_REPAIR,
                ((closed, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,),
                source=SOURCE + " (step 5.1 DNA damage repair program)")
    array_beads = graph.input("array_beads", "1X SMRTbell cleanup beads (post-array)",
                              MaterialKind.CONDITION)
    repaired_clean = graph.product("repaired_clean", "purified Kinnex arrays",
                                   MaterialKind.MOLECULAR, state=repaired.state,
                                   inferred=True, source=closed.source)
    _bead_cleanup(graph, "array_cleanup", "Purify arrays with 1X beads", repaired,
                  array_beads, repaired_clean, "103-238-700 Rev09 section 5.2: 60 µL beads.")
    nuclease_source = SOURCE + " §6.1 and application note 102-326-591 Rev03 p. 3"
    nuclease = graph.input("nuclease", "Nuclease mix", MaterialKind.CATALYST, source=nuclease_source)
    nuclease_buffer = graph.input("nuclease_buffer", "Nuclease buffer for the same treatment",
                                  MaterialKind.CONDITION, source=nuclease_source)
    digested = graph.product("digested", "Nuclease-treated fraction enriched for complete arrays",
                             MaterialKind.MOLECULAR, state=full_array_rows,
                             inferred=True, source=closed.source)
    fragments = graph.product("partial_array_fragments", "Digestion products from partial arrays",
                              MaterialKind.MOLECULAR, source=nuclease_source)
    graph.react("remove_incomplete", "Nuclease treatment at 37 °C for 15 minutes digests partial arrays",
                StepKind.DIGESTION, ((repaired_clean, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST),
                                     (nuclease_buffer, InputRole.CONDITION)), (digested, fragments),
                source=nuclease_source)
    final_beads = graph.input("final_beads", "1X SMRTbell cleanup beads (final)",
                              MaterialKind.CONDITION)
    library = graph.product("library", SMRTBELL.name, MaterialKind.LIBRARY,
                            state=digested.state, inferred=True, source=closed.source)
    _bead_cleanup(graph, "final_cleanup", "Final 1X bead cleanup of the nuclease-treated library",
                  digested, final_beads, library,
                  "103-238-700 Rev09 section 6.2: 50 µL beads to 50 µL; expect 10–25% "
                  "recovery of the Kinnex PCR product; digestion fragments leave with the supernatant.",
                  companions=(fragments,))
    graph.declare_reviewed_scope((nuclease_buffer.id,), nuclease_source)
    primer = graph.input("sequencing_primer", "Vendor Kinnex sequencing primer",
                         MaterialKind.OLIGO)
    annealing_buffer = graph.input("annealing_buffer", "PacBio annealing buffer",
                                   MaterialKind.CONDITION)
    primer_bound = graph.product("primer_bound_library", "SMRTbell library after primer annealing",
                                 MaterialKind.LIBRARY, state=library.state, inferred=True)
    graph.react("anneal_sequencing_primer", "Anneal the Kinnex sequencing primer",
                StepKind.HYBRIDIZATION,
                ((library, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (annealing_buffer, InputRole.CONDITION)),
                (primer_bound,), source=SOURCE + " (section 7.1–7.5)")
    polymerase = graph.input("sequencing_polymerase", "Sequencer-compatible polymerase dilution",
                             MaterialKind.MOLECULAR)
    bound = graph.product("polymerase_bound_library", "Polymerase-bound SMRTbell library",
                          MaterialKind.LIBRARY, state=library.state, inferred=True)
    graph.react("bind_sequencing_polymerase", "Bind sequencing polymerase to the primed library",
                StepKind.BINDING, ((primer_bound, InputRole.TEMPLATE), (polymerase, InputRole.STRUCTURAL)),
                (bound,), source=SOURCE + " (section 7.6–7.12)")
    binding_beads = graph.input("post_binding_beads", "1× SMRTbell cleanup beads after binding",
                                MaterialKind.CONDITION)
    cleaned = graph.product("post_binding_eluate", "Purified polymerase-bound library in Loading Buffer",
                            MaterialKind.LIBRARY, state=library.state, inferred=True)
    _bead_cleanup(graph, "post_binding_cleanup", "Remove excess polymerase and elute in Loading Buffer",
                  bound, binding_beads, cleaned, "103-238-700 Rev09 section 7.13–7.22.")
    loading_source = "PacBio 103-238-700 Rev09 sections 7.23–7.24"
    aliquot = graph.product("bound_library_qc", "1 µL polymerase-bound library QC aliquot",
                            MaterialKind.QC, state=cleaned.state)
    retained = graph.product("bound_library_retained", "Polymerase-bound library retained for loading",
                             MaterialKind.LIBRARY, state=cleaned.state, inferred=True)
    graph.react("allocate_bound_library_qc", "Withdraw a separate library aliquot for quantification",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (aliquot, retained),
                source=loading_source, changes_molecule=False)
    qubit = graph.input("bound_library_qubit", "Qubit fluorometer with 1× dsDNA HS kit",
                        MaterialKind.CONDITION, source=loading_source)
    measured = graph.product("bound_library_qc_measured", "Assayed aliquot", MaterialKind.QC)
    concentration = graph.product("bound_library_concentration", "Measured DNA concentration",
                                  MaterialKind.CONDITION)
    graph.react("quantify_bound_library", "Measure DNA concentration in the QC aliquot",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
                (measured, concentration), source=loading_source, changes_molecule=False)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical aliquot."))
    calculator = graph.input("loading_calculator", "SMRT Link v13.3 or higher Loading Calculator",
                             MaterialKind.CONDITION, source=loading_source)
    prepared = graph.product("sequencing_library", "Library prepared for the sequencing reagent plate",
                             MaterialKind.LIBRARY, state=retained.state, inferred=True)
    graph.react("prepare_plate_input", "Prepare the retained stock for plate loading",
                StepKind.GENERIC,
                ((retained, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
                 (calculator, InputRole.CONDITION)),
                (prepared,), source=loading_source, changes_molecule=False)
    graph.declare_reviewed_scope(("allocate_bound_library_qc", qubit.id,
                                  "quantify_bound_library", calculator.id,
                                  "prepare_plate_input", prepared.id), loading_source)
    plan = smrtbell_sequencing_plan(
        SMRTBELL, smrtbell_circuit(SMRTBELL),
        limitation="Rev09 section 7 names the Kinnex sequencing primer. Its bases and binding "
                   "site remain unresolved. The application note describes HiFi consensus reads "
                   "from the array and computational segmentation into individual cDNA reads.")
    graph.sequence(prepared, replace(
        plan, read_uses={"Polymerase read": "Yes — derive HiFi consensus, then segment cDNA reads"}))
    reviewed.extend((
        "array_volume", "array_input", "pool_remainder", "select_array_input",
        "assembly_components", "array_buffer", "assembly_enzyme", "array_ligase", "assemble_array",
        "repair", "repair_array", "array_beads", "array_cleanup", "repaired_clean",
        "nuclease", "remove_incomplete", "digested", "final_beads", "final_cleanup",
        "library", "sequencing_primer", "annealing_buffer", "anneal_sequencing_primer",
        "sequencing_polymerase", "bind_sequencing_polymerase", "post_binding_beads",
        "post_binding_cleanup", "post_binding_eluate"))
    graph.annotate(Highlight(
        "amplified_cdna_clean", "Kit-defined cDNA handoff into segmentation PCR",
        "PacBio 103-238-700 Rev09 uses Iso-Seq Express 2.0 reagents in its own steps 2–3 "
        "and transfers the cleaned barcoded cDNA into its separately allocated eight Kinnex PCRs. "
        "The separate 102-396-000 Rev10 monomer preparation is not assigned as the source stock."))
    graph.declare_reviewed_scope(reviewed, SOURCE)
    return graph.require_publishable()
