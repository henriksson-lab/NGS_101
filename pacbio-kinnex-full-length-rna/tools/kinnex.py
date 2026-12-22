"""PacBio Kinnex full-length RNA ordered-array workflow."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import complement_segments, Construct, HairpinCapVisual, Scene, Segment, feature, revcomp
from concatemer import SegmentedArray
from adapter_ligation import AdapterLigationGeometry
from dumbbell import Dumbbell, dumbbell_rows, smrtbell_sequencing_plan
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
RUN_DESIGN_GUIDE = (
    "https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-kits-for-"
    "single-cell-RNA-full-length-RNA-and-16S-rRNA-sequencing.pdf"
)
SMRT_LINK_V25_3 = "https://www.pacb.com/wp-content/uploads/SMRT-Link-v25.3-user-guide.pdf"
ARRAY_SOURCE = (f'PacBio <a href="{RUN_DESIGN_GUIDE}#page=18">'
                'Kinnex technical overview, 103-343-700 Rev02, pp. 18–21</a>.')
FULL_LENGTH_TRAINING = (
    "https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-library-"
    "preparation-using-Kinnex-full-length-RNA-kit-training.pdf")
FULL_LENGTH_ARRAY_SOURCE = (
    f'PacBio <a href="{FULL_LENGTH_TRAINING}#page=26">'
    'full-length RNA kit training, 103-344-700 Rev02, pp. 26–28</a>.')
CAP_STOCK_SOURCE = (
    'PacBio <a href="https://www.pacb.com/wp-content/uploads/Insert-Kinnex-concatenation-kit.pdf">'
    'Kinnex concatenation kit 103-071-800, insert 103-293-300 Rev02</a>.')
RT_STRUCTURE_SOURCE = (
    f'PacBio <a href="{FULL_LENGTH_TRAINING}#page=17">'
    'full-length RNA kit training, 103-344-700 Rev02, p. 17</a>.')
PRIMER_SIDE_SOURCE = (
    f'PacBio <a href="{RUN_DESIGN_GUIDE}#page=21">Kinnex technical overview p. 21</a>. '
    + FULL_LENGTH_ARRAY_SOURCE + ' PacBio <a href="https://www.pacb.com/wp-content/uploads/'
    'Technical-note-Concatenating-amplicons-using-Kinnex-kits.pdf#page=3">'
    'Concatenating amplicons using the Kinnex kits, 102-326-636 Rev01</a>.')
REVIO_SPRQ_BUNDLE_SOURCE = (
    "https://www.pacb.com/products-and-services/consumables/hifi-sequencing-kits/")
REVIO_SPRQ_INSERT_SOURCE = (
    "https://www.pacb.com/wp-content/uploads/Insert-Revio-SPRQ-polymerase-kit.pdf")
REVIO_SPRQ_SOURCE = (
    'PacBio full-length RNA kit checklist 103-238-700 Rev09 p. 3 and §7. '
    f'<a href="{REVIO_SPRQ_BUNDLE_SOURCE}">Revio SPRQ kit package 103-520-100</a> '
    f'and <a href="{REVIO_SPRQ_INSERT_SOURCE}">component insert 103-548-900 Rev02</a>.')
ISOSEQ_PCR_SOURCE = (
    'PacBio <a href="https://www.pacb.com/wp-content/uploads/'
    'Technical-note-Concatenating-amplicons-using-Kinnex-kits.pdf#page=3">'
    '102-326-636 Rev01, Figure 3 Example 2</a>.')
SUMMARY = ("Full-length cDNA is copied in eight parallel orientation-specific PCRs; the "
           "products assemble into ordered eight-insert arrays whose terminal adapters "
           "form nuclease-resistant SMRTbell templates for HiFi sequencing.")
CAVEAT = ("PacBio's Kinnex index FASTA confirms the four six-base terminal-adapter barcode choices. One index is selected per library and shared by both terminal adapters. "
          "The official MAS8 reference FASTA gives nine short segmentation motifs (A–H and Q), "
          "and the SMRT Link guide prints Iso-Seq v2 cDNA primer-trimming references. "
          "The physical cDNA amplification oligos shown come from the vendor figure. "
          "These analysis references do not establish complete Kinnex PCR primer constructs, "
          "the sequence, length or strand polarity of the ligating overhangs, or complete "
          "terminal-adapter arms. The kit's complementary overhangs direct array assembly. "
          "The array order and topology remain "
          "shown as named unknown DNA where the physical construct is unresolved. "
          "The 3-prime trimming reference excludes poly(T) and is reverse-complemented; "
          "it is not an oligo ordering sequence. Placeholder widths are schematic, not physical lengths.")

KINNEX_TERMINAL_BARCODES = {"bcM0001": "ACAGTC", "bcM0002": "ATGACG",
                            "bcM0003": "CACGTG", "bcM0004": "CATCGC"}
KINNEX_CAP_STOCKS = ("103-109-600", "103-109-700", "103-109-800", "103-109-900")
# Analysis-reference sequences, not a physical PCR-primer ordering declaration.
# SMRT Link v13.1 p100 explicitly excludes Ts and reverse-complements the 3p entry.
ISOSEQ_V2_BC01_5P_REFERENCE = "CTACACGACGCTCTTCCGATCTACTACACGCAATGAAGTCGCAGGGTTGGG"
ISOSEQ_V2_3P_REFERENCE = "AAGCAGTGGTATCAACGCAGAGTAC"
# PacBio 102-326-636 Rev01 Fig. 3, Example 2 supplies ordered PCR oligos.
ISOSEQ_FORWARD_PARTS = ("CTACACGACGCTCTTCCGATCT", "ACTACAC", "GCAATGAAGTCGCAGGGTTGGG")
ISOSEQ_REVERSE_PRIMER = "AAGCAGTGGTATCAACGCAGAGTAC"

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
                    Segment("Iso-Seq forward primer handle", ISOSEQ_FORWARD_PARTS[0], "r1"),
                    Segment("Iso-Seq primer barcode bc01 example", ISOSEQ_FORWARD_PARTS[1],
                            "cbc", feature=ISOSEQ_INDEX),
                    Segment("Iso-Seq forward primer 3′ arm", ISOSEQ_FORWARD_PARTS[2], "r1"),
                    role("full-length cDNA", 18, "r1"),
                    role("poly(A)-side interval", 5),
                    Segment("Complement of Iso-Seq reverse PCR primer", revcomp(ISOSEQ_REVERSE_PRIMER),
                            "r2", inferred=True,
                            note="Inferred in transcript sense from the physical reverse PCR oligo. "
                                 "Poly(A) extent is unassigned.")],
                          name=f"orientation-specific Kinnex product {i}")
                for i in range(1, 9))
TERMINAL_INDEX = feature(
    "kinnex_terminal_index", "sample_index", "whitelist",
    whitelist="PacBio Kinnex adapter indexes bcM0001–bcM0004",
    note="Six-base index between the hairpin loop and the A- or Q-side contact; "
         "exact strand coordinates are unassigned")
ARRAY_INTERFACES = tuple(zip("ABCDEFGH", "BCDEFGHQ", strict=True))
JUNCTIONS = tuple(role(f"{end} segmentation junction", 8, "r3")
                  for end in "BCDEFGH")
ARRAY = SegmentedArray(INSERTS, JUNCTIONS,
                       role("A-side forward adapter stem with selected index", 12, "r2",
                            feature=TERMINAL_INDEX),
                       role("Q-side reverse adapter stem with same index", 12, "r2",
                            feature=TERMINAL_INDEX),
                       name="eight-insert Kinnex array")
# Rev02 pp. 26–28 establishes the relative order of these regions. The
# size and strand positions of the barcode, contact and remaining stem
# bases are open, so the stem and terminal contacts stay placeholders.
CORE = Construct([
    ARRAY.left_terminal,
    role("A-side terminal assembly contact", 5, "r3"),
    *ARRAY.core(),
    role("Q-side terminal assembly contact", 5, "r3"),
    ARRAY.right_terminal,
], name="Kinnex array and terminal contact regions")
SMRTBELL = Dumbbell(CORE, "N" * 18, "N" * 18,
                    name="Kinnex array SMRTbell", insert_overhang="",
                    adapter_overhang="", junction_unavailable=True)
def closed_array_rows(q_label: str = "Q cap"):
    """Identify the two cap roles without specifying the occupied bases."""
    rows = dumbbell_rows(SMRTBELL)
    cap_row = rows[2]
    rails, forward_cap, reverse_cap = cap_row.visual
    assert isinstance(forward_cap, HairpinCapVisual) and isinstance(reverse_cap, HairpinCapVisual)
    cap_row.visual = (
        rails,
        replace(forward_cap, label="A cap"),
        replace(reverse_cap, label=q_label),
    )
    return tuple(rows)


KINNEX_PCR_REACTIONS = 8
KINNEX_PRIMER_MIXES = ("A", "B", "C", "D", "E", "F", "G", "HQ")  # 103-238-700 Rev09 p6, step 4.1
PCR_PRIMER_EXCEPTIONS = {
    f"orientation_pcr_{tube}":
        f"PacBio checklist 103-238-700 Rev09 §4.1 identifies stock {mix}. "
        "Training 103-344-700 Rev02 p. 26 shows engineered dU-bearing segmentation ends. "
        "The MAS8 analysis motifs do not specify the ordered stock oligos, their full "
        "primer-binding arms, or physical dU positions for this premix."
    for tube, mix in enumerate(KINNEX_PRIMER_MIXES, 1)
}
ISOSEQ_PCR_CYCLES = 10   # 103-238-700 Rev09 step 3.1.5
KINNEX_PCR_CYCLES = 9    # 103-238-700 Rev09 step 4.1 PCR program
ARRAY_FORMATION = (45, 60)
DNA_REPAIR = (45, 30)
NUCLEASE = (37, 15)


def terminal_adapter_index_view():
    """Barcode cores of both co-present adapters in each alternative stock."""
    indexes = Scene()
    for (name, bases), stock in zip(KINNEX_TERMINAL_BARCODES.items(), KINNEX_CAP_STOCKS, strict=True):
        barcode = Segment('terminal-adapter index core', bases, 'cbc',
                          feature=TERMINAL_INDEX)
        indexes.strand(f'{name} forward adapter', [barcode],
                       label=f'{name} stock {stock}, forward cap core at end A')
        indexes.strand(f'{name} reverse adapter', [barcode],
                       label=f'{name} stock {stock}, reverse cap core at end Q')
    return indexes


def oriented_pool_state(inserts):
    pool = Scene()
    for mix, insert in zip(KINNEX_PRIMER_MIXES, inserts, strict=True):
        interior = insert.get("full-length cDNA")
        opposite = complement_segments(tuple(insert))
        pool.strand(mix, list(insert), label=f'Unjoined PCR product, mix {mix}')
        pool.anneal(f'{mix} opposite strand', opposite, to=mix,
                    pair=(interior.name + "'", interior.name),
                    label='Opposite strand of the same PCR product')
    return pool


def neighboring_interface(array_input):
    """Draw the two exposed rails at the B/B′ interface in the vendor figure."""
    scene = Scene()
    for mix, left, right in (("A", "A", "B"), ("B", "B", "C")):
        incoming = array_input.state.strands[mix].segs
        top = (role(f"{left} retained duplex region", 8, "r3"), *incoming[1:-1],
               role(f"{right} retained duplex region", 8, "r3"))
        bottom = complement_segments(top)
        exposed_right = role(f"{right}′ exposed contact", 5, "r3")
        exposed_left = role(f"{left} exposed contact", 5, "r3")
        scene.strand(mix, (*top, exposed_right),
                     label=f"Mix {mix} after Kinnex enzyme treatment")
        scene.anneal(f"{mix} opposite strand", (*bottom, exposed_left), to=mix,
                     pair=("full-length cDNA'", "full-length cDNA"))
        if mix == "A":
            scene.mark(mix, exposed_right.name, "B′ protrudes on the upper rail")
        else:
            scene.mark(f"{mix} opposite strand", exposed_left.name,
                       "B protrudes on the lower rail")
    return scene


def polymerase_cycle() -> Construct:
    core = SMRTBELL.insert
    return Construct([
        *core,
        Segment("Q-side reverse hairpin", SMRTBELL.right_adapter, "r3",
                placeholder=True, inferred=True),
        *(replace(part, name=part.name + " (opposite strand)", top=revcomp(part.top))
          for part in reversed(core.segments)),
        Segment("A-side forward hairpin", SMRTBELL.left_adapter, "r3",
                placeholder=True, inferred=True),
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
        Segment("Other RT-primer bases", "[RT primer remainder]", placeholder=True),
        Segment("poly(T) primer interval", "T" * 10, inferred=True,
                note="Representative poly(T) interval in vendor diagram. "
                     "The exact tract length and full oligo are unassigned."),
        Segment("RNA-derived cDNA", "[copied RNA]", placeholder=True),
    ]
    if switched:
        regions.append(Segment("Template-switch C interval", "CCC", inferred=True,
                               note="Representative C addition drawn by PacBio. "
                                    "The per-molecule tract length is unassigned."))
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
    rna_primer_contact = Scene()
    rna_primer_contact.strand("polyadenylated RNA", [
        Segment("transcript", "[RNA]", placeholder=True),
        Segment("poly(A) RNA interval", "A" * 10, inferred=True),
    ])
    rna_primer_contact.anneal("annealed RT primer", [
        Segment("Other RT-primer bases", "[RT primer remainder]", placeholder=True),
        Segment("poly(T) primer interval", "T" * 10, inferred=True),
    ], to="polyadenylated RNA", pair=("poly(T) primer interval", "poly(A) RNA interval"))
    annealed = graph.product("annealed_rna", "RNA prepared with its assigned RT primer mix",
                             MaterialKind.MOLECULAR, state=rna_primer_contact, inferred=True,
                             source=RT_STRUCTURE_SOURCE)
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
                          MaterialKind.MOLECULAR, state=_isoseq_first_copy(), inferred=True,
                          source=RT_STRUCTURE_SOURCE)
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
                                 MaterialKind.MOLECULAR, state=switched, inferred=True,
                                 source=RT_STRUCTURE_SOURCE)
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
        "isoseq_forward", "Iso-Seq barcoded cDNA amplification primer (bc01 example)",
        MaterialKind.OLIGO, source=ISOSEQ_PCR_SOURCE,
        state=Construct([Segment("IsoSeqX bc01 FWD", "".join(ISOSEQ_FORWARD_PARTS))]))
    isoseq_reverse = graph.input(
        "isoseq_reverse", "Iso-Seq reverse cDNA amplification primer",
        MaterialKind.OLIGO, source=ISOSEQ_PCR_SOURCE,
        state=Construct([Segment("IsoSeqX REV", ISOSEQ_REVERSE_PRIMER)]))
    cdna_pcr_mix = graph.input("cdna_pcr_mix", "Iso-Seq cDNA PCR mix", MaterialKind.CATALYST)
    amplified = graph.product(
        "amplified_cdna", "barcoded full-length cDNA pool", MaterialKind.MOLECULAR,
        state=INSERTS[0], inferred=True, source=SOURCE + " (bc01 represented) " + ISOSEQ_PCR_SOURCE)
    graph.react("isoseq_pcr", f"Amplify cDNA and install its Iso-Seq sample index ({ISOSEQ_PCR_CYCLES} cycles)",
                StepKind.PCR,
                ((full_clean, InputRole.TEMPLATE),
                 (isoseq_forward, InputRole.STRUCTURAL),
                 (isoseq_reverse, InputRole.STRUCTURAL),
                 (cdna_pcr_mix, InputRole.CATALYST)), (amplified,),
                source=SOURCE + " (step 3.1) " + ISOSEQ_PCR_SOURCE,
                geometry=PCRGeometry.unavailable(
                    full_clean.state, reason="Figure 3 provides the ordered PCR oligos. The "
                    "RT-primer and TSO sequences and exact occupied PCR contacts are unassigned."))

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
        left, right = ARRAY_INTERFACES[i - 1]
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
                role(f"{left} segmentation end before cleavage", 8, "r3"),
                *template.state,
                role(f"{right}′ segmentation end before cleavage", 8, "r3"),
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

    pool_qc_source = "PacBio 103-238-700 Rev09 §§4.2.15–4.2.16"
    pool_qc = graph.product("pooled_qc_sample", "Analytical sample from the cleaned PCR pool",
                            MaterialKind.QC, state=pooled_clean.state)
    pool_stock = graph.product("pooled_stock", "Cleaned eight-product pool retained for array formation",
                               MaterialKind.MOLECULAR, state=pooled_clean.state)
    graph.react("allocate_pool_qc", "Reserve a concentration sample from the cleaned pool",
                StepKind.SPLIT, ((pooled_clean, InputRole.TEMPLATE),), (pool_qc, pool_stock),
                changes_molecule=False, source=pool_qc_source)
    pool_qubit = graph.input("pooled_qubit", "1:10 elution-buffer dilution and Qubit dsDNA HS",
                             MaterialKind.CONDITION, source=pool_qc_source)
    assayed_pool = graph.product("pooled_qc_assayed", "Assayed pool sample", MaterialKind.QC)
    pool_concentration = graph.product("pooled_concentration", "Measured PCR pool concentration",
                                       MaterialKind.CONDITION)
    graph.react("measure_pool_qc", "Measure the diluted PCR pool sample",
                StepKind.GENERIC, ((pool_qc, InputRole.TEMPLATE), (pool_qubit, InputRole.CONDITION)),
                (assayed_pool, pool_concentration), changes_molecule=False, source=pool_qc_source)
    graph.mark_terminal(Terminal(assayed_pool.id, Disposition.QC, "Separate analytical sample."))
    graph.declare_reviewed_scope((pool_qc.id, pool_stock.id, "allocate_pool_qc", pool_qubit.id,
                                  assayed_pool.id, pool_concentration.id, "measure_pool_qc"), pool_qc_source)

    assembly_source = "PacBio 103-238-700 Rev09 §§4.2.16 and 5.1.1"
    array_volume = graph.input("array_volume", "Elution buffer if dilution is needed",
                               MaterialKind.CONDITION, source=assembly_source)
    array_input = graph.product("array_input", "Selected 5 µg pooled cDNA in 39 µL",
                                 MaterialKind.MOLECULAR, state=pool_stock.state,
                                 source=assembly_source)
    remainder = graph.product("pool_remainder", "Any untransferred pooled cDNA",
                               MaterialKind.MOLECULAR, state=pool_stock.state,
                               source=assembly_source)
    graph.react("select_array_input", "Allocate the specified pooled cDNA for array ligation",
                StepKind.SPLIT, ((pool_stock, InputRole.TEMPLATE),
                                 (pool_concentration, InputRole.CONDITION),
                                 (array_volume, InputRole.CONDITION)),
                (array_input, remainder), changes_molecule=False, source=assembly_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred pool quantity and disposition remain unassigned."))

    assembly_components = graph.input(
        "assembly_components", "Kinnex terminal adapter bc01–04 stock (one per library)",
        MaterialKind.ADAPTER, state=terminal_adapter_index_view(), inferred=True,
        source=SOURCE + " (step 5.1) " + FULL_LENGTH_ARRAY_SOURCE + " " + CAP_STOCK_SOURCE)
    mix_source = "PacBio 103-238-700 Rev09 step 5.1.2"
    array_buffer = graph.input("array_buffer", "Kinnex array and repair buffer",
                               MaterialKind.CONDITION, source=mix_source)
    assembly_enzyme = graph.input("assembly_enzyme", "Kinnex enzyme",
                                  MaterialKind.CATALYST, source=mix_source)
    ligase = graph.input("array_ligase", "Kinnex ligase", MaterialKind.CATALYST,
                          source=mix_source)
    full_array_rows = closed_array_rows()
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
    graph.annotate(DetailView(
        "assemble_array", "Neighboring cDNA ends at the B/B′ interface",
        "The full-length RNA kit drawing shows the neighboring overhangs on opposite "
        "rails after enzyme treatment. The strand directions in this view are schematic. "
        "Overhang bases, lengths, chemical end polarities and the sealed junction remain open.",
        state=neighboring_interface(array_input),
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
                  "recovery of the Kinnex PCR product. The protocol discards the bulk "
                  "supernatant and leaves individual fragment fates open.",
                  companions=(fragments,))
    graph.declare_reviewed_scope((nuclease_buffer.id,), nuclease_source)
    pre_abc_source = "PacBio 103-238-700 Rev09 §§6.2.13–6.2.16, recovered-library quantification before primer annealing"
    array_qc = graph.product("pre_abc_array_qc", "1 µL closed-array concentration sample",
                             MaterialKind.QC, state=library.state)
    array_stock = graph.product("pre_abc_array_stock", "Closed arrays retained for primer annealing",
                                MaterialKind.LIBRARY, state=library.state, inferred=True)
    graph.react("allocate_pre_abc_array_qc", "Reserve a concentration sample from the recovered arrays",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (array_qc, array_stock),
                changes_molecule=False, source=pre_abc_source)
    qc_dilution = graph.input("pre_abc_array_qc_dilution", "Elution buffer for the 1:5 analytical dilution",
                              MaterialKind.CONDITION, source=pre_abc_source)
    array_qubit = graph.input("pre_abc_array_qubit", "Qubit fluorometer with 1× dsDNA HS kit",
                              MaterialKind.CONDITION, source=pre_abc_source)
    assayed_array_qc = graph.product("pre_abc_array_qc_assayed", "Assayed closed-array sample", MaterialKind.QC)
    array_concentration = graph.product("pre_abc_array_concentration", "Measured closed-array DNA concentration",
                                        MaterialKind.CONDITION)
    graph.react("measure_pre_abc_array_qc", "Measure closed-array DNA concentration in the diluted sample",
                StepKind.GENERIC, ((array_qc, InputRole.TEMPLATE), (qc_dilution, InputRole.CONDITION),
                                   (array_qubit, InputRole.CONDITION)),
                (assayed_array_qc, array_concentration), changes_molecule=False, source=pre_abc_source)
    graph.mark_terminal(Terminal(assayed_array_qc.id, Disposition.QC, "Separate analytical aliquot."))
    abc_input = graph.product("pre_abc_array_input", "25 µL closed-array library at primer-annealing concentration",
                              MaterialKind.LIBRARY, state=array_stock.state, inferred=True)
    graph.react("normalize_pre_abc_array_input", "Adjust the retained closed-array concentration if needed",
                StepKind.GENERIC, ((array_stock, InputRole.TEMPLATE), (array_concentration, InputRole.CONDITION)),
                (abc_input,), changes_molecule=False, source=pre_abc_source,
                reason="Rev09 calls for normalizing the 25 µL input below 60 ng/µL when needed.")
    graph.declare_reviewed_scope((array_qc.id, array_stock.id, "allocate_pre_abc_array_qc", qc_dilution.id,
                                  array_qubit.id, assayed_array_qc.id, array_concentration.id,
                                  "measure_pre_abc_array_qc", abc_input.id, "normalize_pre_abc_array_input"),
                                 pre_abc_source)
    primer = graph.input("sequencing_primer", "Kinnex sequencing primer 103-179-000",
                         MaterialKind.OLIGO, source=PRIMER_SIDE_SOURCE + " " + REVIO_SPRQ_SOURCE)
    annealing_buffer = graph.input("annealing_buffer", "Revio SPRQ annealing buffer 102-797-600",
                                   MaterialKind.CONDITION, source=REVIO_SPRQ_SOURCE)
    primer_bound = graph.product(
        "primer_bound_library", "SMRTbell library after primer annealing",
        MaterialKind.LIBRARY, inferred=True,
        state=closed_array_rows("Q cap · primed"))
    graph.react("anneal_sequencing_primer", "Anneal the Kinnex primer at the Q-side hairpin",
                StepKind.HYBRIDIZATION,
                ((abc_input, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (annealing_buffer, InputRole.CONDITION)),
                (primer_bound,), source=REVIO_SPRQ_SOURCE + " " + PRIMER_SIDE_SOURCE)
    polymerase = graph.input("sequencing_polymerase", "Revio SPRQ sequencing polymerase 103-512-800",
                             MaterialKind.MOLECULAR, source=REVIO_SPRQ_SOURCE)
    polymerase_buffer = graph.input("polymerase_buffer", "Revio SPRQ polymerase buffer 102-797-800",
                                    MaterialKind.CONDITION, source=REVIO_SPRQ_SOURCE)
    bound = graph.product(
        "polymerase_bound_library", "Polymerase-bound SMRTbell library",
        MaterialKind.LIBRARY, inferred=True,
        state=closed_array_rows("Q cap · bound"))
    graph.react("bind_sequencing_polymerase", "Bind Revio SPRQ polymerase at the primed Q-side hairpin",
                StepKind.BINDING,
                ((primer_bound, InputRole.TEMPLATE), (polymerase, InputRole.STRUCTURAL),
                 (polymerase_buffer, InputRole.CONDITION)),
                (bound,), source=REVIO_SPRQ_SOURCE + " " + PRIMER_SIDE_SOURCE)
    binding_beads = graph.input("post_binding_beads", "SMRTbell cleanup beads 102-158-300",
                                MaterialKind.SELECTION, source=REVIO_SPRQ_SOURCE)
    loading_buffer = graph.input("loading_buffer", "Revio SPRQ Loading Buffer 103-485-400",
                                 MaterialKind.CONDITION, source=REVIO_SPRQ_SOURCE)
    retained_on_beads = graph.product("post_binding_bead_fraction", "Beads retaining the polymerase-bound library",
                                      MaterialKind.LIBRARY, state=bound.state, inferred=True)
    cleaned = graph.product("post_binding_eluate", "Purified polymerase-bound library in Loading Buffer",
                            MaterialKind.LIBRARY, state=retained_on_beads.state, inferred=True)
    cleanup_waste = graph.product("post_binding_cleanup_supernatant",
                                  "Supernatant containing excess polymerase", MaterialKind.WASTE)
    graph.react("post_binding_cleanup", "Capture bound SMRTbells and remove excess polymerase",
                StepKind.CLEANUP,
                ((bound, InputRole.TEMPLATE), (binding_beads, InputRole.SELECTION)),
                (retained_on_beads, cleanup_waste), changes_molecule=False,
                source="PacBio 103-238-700 Rev09 §7.13–7.17")
    graph.discard(cleanup_waste, "Discarded after bead capture of the bound library.")
    spent_beads = graph.product("spent_post_binding_beads", "Spent cleanup beads", MaterialKind.WASTE)
    graph.react("elute_bound_library", "Recover the bound complex in Loading Buffer",
                StepKind.CLEANUP,
                ((retained_on_beads, InputRole.TEMPLATE), (loading_buffer, InputRole.CONDITION)),
                (cleaned, spent_beads), changes_molecule=False,
                source="PacBio 103-238-700 Rev09 §7.18–7.22. Add 25 µL of SPRQ Loading Buffer directly "
                       "without an ethanol wash and transfer the clarified eluate.")
    graph.discard(spent_beads, "Discarded after transferring the clear eluate to a new tube.")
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
    calculator = graph.input("loading_calculator", "SMRT Link v13.3+ Loading Calculator, 130–160 pM recommended",
                             MaterialKind.CONDITION, source=loading_source)
    prepared = graph.product("plate_input", "26 µL final loading dilution for the Revio SPRQ plate",
                             MaterialKind.LIBRARY, state=retained.state, inferred=True)
    design_source = f"PacBio 103-343-700 Rev02 pp. 26, 28 ({RUN_DESIGN_GUIDE})"
    library_type = graph.input(
        "run_design_library_type", "SMRT Link library type Kinnex; molecule consensus mode",
        MaterialKind.CONDITION, source=design_source)
    control_source = ("PacBio 103-585-900 Rev01 pp. 35–37, Revio SPRQ plate preparation; "
                      "Revio SPRQ box insert 103-548-900 Rev02 p. 1")
    control = graph.input("sprq_sequencing_control", "1 µL diluted SPRQ sequencing control 103-508-800",
                           MaterialKind.MOLECULAR, source=control_source)
    graph.react("prepare_plate_input", "Dilute the retained Kinnex library and add the SPRQ control",
                StepKind.GENERIC,
                ((retained, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
                 (calculator, InputRole.CONDITION), (library_type, InputRole.CONDITION),
                 (control, InputRole.SPIKE_IN), (loading_buffer, InputRole.CONDITION)),
                (prepared,), source=f"{loading_source}. {design_source}. {control_source}",
                changes_molecule=False)
    graph.declare_reviewed_scope(("allocate_bound_library_qc", qubit.id,
                                  "quantify_bound_library", calculator.id,
                                  "prepare_plate_input"), loading_source)
    graph.declare_reviewed_scope((library_type.id,), design_source)
    graph.declare_reviewed_scope((control.id, prepared.id), control_source)
    instrument_source = "PacBio 103-585-900 Rev01 p. 37, step 6, Sample loading on sequencing plate."
    plate = graph.input("revio_sprq_plate", "Revio SPRQ sequencing plate",
                        MaterialKind.CONDITION, source=instrument_source)
    loaded = graph.product("sequencing_library", "23 µL of Kinnex loading dilution on the Revio SPRQ plate",
                           MaterialKind.LIBRARY, state=prepared.state, inferred=True, source=instrument_source)
    remainder = graph.product("plate_transfer_remainder", "Loading dilution remaining after the plate transfer",
                              MaterialKind.MOLECULAR, state=prepared.state, inferred=True)
    graph.react("load_revio_sprq", "Transfer the prepared library to the Revio SPRQ plate",
                StepKind.SAMPLING, ((prepared, InputRole.TEMPLATE), (plate, InputRole.CONDITION)),
                (loaded, remainder), changes_molecule=False, source=instrument_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "The guide gives no fate for the remaining loading dilution."))
    graph.declare_reviewed_scope((plate.id, "load_revio_sprq", loaded.id), instrument_source)
    plan = smrtbell_sequencing_plan(
        SMRTBELL, polymerase_cycle(),
        limitation="The vendor diagram places the annealed and bound complex on the Q-side "
                   "reverse hairpin. The primer sequence, first copied base and the "
                   "base-level seams at both caps remain open. HiFi consensus of the array "
                   "precedes computational segmentation into individual cDNA reads.")
    graph.sequence(loaded, replace(
        plan, read_uses={"Polymerase read": "Yes — derive HiFi consensus, then segment cDNA reads"}))
    reviewed.extend((
        "array_volume", "array_input", "pool_remainder", "select_array_input",
        "assembly_components", "array_buffer", "assembly_enzyme", "array_ligase", "assemble_array",
        "repair", "repair_array", "array_beads", "array_cleanup", "repaired_clean",
        "nuclease", "remove_incomplete", "digested", "final_beads", "final_cleanup",
        "library", "sequencing_primer", "annealing_buffer", "anneal_sequencing_primer",
        "sequencing_polymerase", "polymerase_buffer", "bind_sequencing_polymerase",
        "post_binding_beads", "loading_buffer", "post_binding_cleanup", "post_binding_bead_fraction",
        "elute_bound_library", "post_binding_eluate"))
    graph.annotate(Highlight(
        "amplified_cdna_clean", "Kit-defined cDNA handoff into segmentation PCR",
        "PacBio 103-238-700 Rev09 uses Iso-Seq Express 2.0 reagents in its own steps 2–3 "
        "and transfers the cleaned barcoded cDNA into its separately allocated eight Kinnex PCRs. "
        "The separate 102-396-000 Rev10 monomer preparation is not assigned as the source stock."))
    graph.declare_reviewed_scope(reviewed, SOURCE)
    return graph.require_publishable()
