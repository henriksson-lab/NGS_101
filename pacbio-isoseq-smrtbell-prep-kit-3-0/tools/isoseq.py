"""PacBio Iso-Seq v2 / SMRTbell prep kit 3.0 workflow."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from batch_ngs import seg
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from dumbbell import Dumbbell, dumbbell_rows
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
from protocol_graph import AnnotationSlot, DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import role, molecule
from protocol_handoff import export_material
import seqprimers as sp

TITLE = "PacBio Iso-Seq v2 — SMRTbell prep kit 3.0"
NOTES = "01_isoseq.html"
SOURCE = 'Commercial protocol: PacBio <a href="https://www.pacb.com/wp-content/uploads/Procedure-checklist-%E2%80%93-Preparing-Kinnex-compatible-cDNA-using-Iso-Seq-express-2.0-kit-1.pdf">Preparing Kinnex-compatible cDNA using Iso-Seq express 2.0 kit, 102-396-000 Rev10</a>; <a href="https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/REF-primers/IsoSeq_v2_primers_12.fasta">official primer FASTA</a>; the monomer SMRTbell procedure that Rev10 links, <a href="https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-multiplexed-amplicon-libraries-using-SMRTbell-prep-kit-3.0.pdf">Preparing multiplexed amplicon libraries using SMRTbell prep kit 3.0, 102-359-000 Rev08</a>.'
SPK3 = ('PacBio 102-359-000 Rev08 sections 2–4 (repair & A-tailing, adapter ligation '
        'and 1.3X cleanup, nuclease treatment and 1.3X cleanup), the monomer route '
        'named by 102-396-000 Rev10 pp. 1 and 13')
STANDARD_PRIMER_STOCK = "102-797-700"
ADAPTER_STOCK = "102-167-800"
AMPLICON_TRAINING = (
    "https://www.pacb.com/wp-content/uploads/Technical-overview-Multiplexed-amplicon-"
    "and-hybrid-capture-library-preparation-using-SMRTbell-prep-kit-3.0.pdf"
)
SPRQ_TRAINING = (
    "https://www.pacb.com/wp-content/uploads/"
    "Technical-overview-Revio-system-ICS-v13.3-and-SPRQ-chemistry-training.pdf"
)
SPRQ_CONTROL_STOCK = "103-508-800"
LEGACY_MONOMER_GUIDE = (
    "https://web.archive.org/web/20251120030033id_/https://www.pacb.com/wp-content/"
    "uploads/Procedure-checklist-Preparing-Iso-Seq-libraries-using-SMRTbell-"
    "prep-kit-3.0.pdf"
)
MAY_2026_MONOMER_GUIDE = (
    "https://pacbio.cn/wp-content/uploads/"
    "Procedure-checklist-Preparing-Iso-Seq-libraries-using-SMRTbell-prep-kit-3.0.pdf"
)
STANDARD_LIBRARY_SOURCE = (
    '<a href="https://www.pacb.com/wp-content/uploads/SMRT-Link-User-Guide-v13.1.pdf#page=25">'
    'PacBio SMRT Link v13.1, p. 25</a>')
RT_STRUCTURE_SOURCE = (
    '<a href="https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-library-'
    'preparation-using-Kinnex-full-length-RNA-kit-training.pdf#page=17">'
    'PacBio 103-344-700 Rev02, p. 17</a>')
SUMMARY = ("Repeated polymerase passes through the circular SMRTbell give a HiFi cDNA read. "
           "The opening full-length cDNA comes from poly(A)-primed reverse transcription "
           "and template switching. The sample barcode is introduced in cDNA PCR.")
CAVEAT = ("PacBio 102-396-000 Rev10 supplies the cDNA before the separate monomer "
          "procedure 102-359-000 Rev08. The June 2025 Iso-Seq Rev07 used the same "
          "classes of repair and adapter reagents and names the Standard primer. "
          "The diagram follows Rev10 and its Rev08 delegate. The hairpin dT is inferred "
          "from the dA-tailed cDNA and the kit insert's overhang adapter description. "
          "The remaining hairpin bases, stem footprint, full RT and TSO primers and "
          "sequencing primer site remain open. The PCR product uses bc01 as a representative.")
ISOSEQ_5P_PREFIX = "CTACACGACGCTCTTCCGATCT"
ISOSEQ_5P_SUFFIX = "GCAATGAAGTCGCAGGGTTGGG"
ISOSEQ_BARCODES = (
    "ACTACAC", "ACTAGTA", "AGTGTAC", "ATCACTA", "CAGCTGT", "CAGTCAC",
    "CATGTAT", "CGTATGT", "GACATGT", "GAGTCTA", "GTAGATA", "GTATGAC",
)
ISOSEQ_3P = "AAGCAGTGGTATCAACGCAGAGTAC"
EXAMPLE_TAIL = "A" * 10


def barcoded_primer(number: int) -> str:
    if not 1 <= number <= len(ISOSEQ_BARCODES):
        raise ValueError("Iso-Seq barcode number must be 1..12")
    return ISOSEQ_5P_PREFIX + ISOSEQ_BARCODES[number - 1] + ISOSEQ_5P_SUFFIX


INSERT = Construct([
    seg("bc01 5-prime common arm", ISOSEQ_5P_PREFIX, "r1"),
    seg("bc01 sample barcode", ISOSEQ_BARCODES[0], "cbc",
        feature=feature("isoseq_sample_index", "sample_index", "whitelist",
                        whitelist="PacBio Iso-Seq primer barcodes bc01–12")),
    seg("bc01 3-prime common arm", ISOSEQ_5P_SUFFIX, "r1"),
    seg("full-length transcript cDNA", "X"*44, placeholder=True),
    seg("other native tail bases", "X"*12, placeholder=True),
    seg("copy of the illustrative poly(A) interval", EXAMPLE_TAIL, inferred=True),
    seg("cDNA amplification-primer reverse complement", revcomp(ISOSEQ_3P), "r2"),
], name="barcoded full-length Iso-Seq cDNA")
FIRST_STRAND = (
    role("RT-primer remainder"),
    *complement_segments(INSERT.segments[3:-1]),
)
PRE_PCR = molecule("unbarcoded post-template-switch cDNA", (
    *FIRST_STRAND,
    role("Template-switch-derived 3′ cDNA handle"),
))
SEQUENCING_LIMITATION = ("Rev08 uses one Standard sequencing primer and the same adapter "
                         "stock at both sides. The SMRT Link guide describes matching hairpin "
                         "loops in Standard mode. The precise priming register, first copied "
                         "base and the complete two hairpin junction sequences remain open.")
READ_SPECS = (sp.ReadContent("Polymerase read", "variable",
                            "Repeated passes through the forward and reverse cDNA of one SMRTbell",
                            "Derive a single HiFi consensus from the passes"),)
TAILED_CDNA = dA_tailed_scene(
    EndPreparedDuplex(INSERT, five_prime_phosphate=None, three_prime_overhang="A"),
    label="repaired cDNA; exact insert length and 5′ groups unassigned")
KIT_INSERT = "https://www.pacb.com/wp-content/uploads/Insert-SMRTbell-prep-kit-3.0.pdf"
HAIRPIN_OVERHANG = "T"
HAIRPIN_END = reported_adapter_end(
    f"SMRTbell hairpin {ADAPTER_STOCK}", kind="cohesive", polarity="3-prime",
    terminal_sequence=HAIRPIN_OVERHANG, inferred=True, substrate_scenes=(TAILED_CDNA,),
    statement=("Rev08 §§2–3 prepares dA-tailed cDNA and directly ligates the orange "
               "SMRTbell adapter. The PacBio insert for kit 102-141-700 identifies "
               "the orange adapter 102-167-800 and describes overhang adapters. "
               "A complementary 3′ dT ligating end is inferred; hairpin sequence "
               "and stem footprint remain unassigned."))


def close_with_hairpins(tailed):
    """Keep the paired dA/dT seam bases outside the unresolved adapter bodies."""
    stem = Construct([
        Segment("hairpin-derived dT", HAIRPIN_OVERHANG, inferred=True),
        *tailed.strands["top"].segs,
    ], name="Iso-Seq cDNA duplex with its inferred A/T cap contacts")
    return Dumbbell(stem, "N" * 18, "N" * 18, name="Iso-Seq SMRTbell",
                    insert_overhang="", adapter_overhang="", junction_unavailable=True)


def sequencing_circuit(template):
    core = template.insert
    circuit = Construct([
        *core,
        Segment("Right hairpin body", template.right_adapter, placeholder=True),
        *complement_segments(core.segments),
        Segment("Left hairpin body", template.left_adapter, placeholder=True),
    ], name="Iso-Seq polymerase circuit")
    if circuit.top().upper() != template.pass_sequence.upper():
        raise ValueError("the Iso-Seq traversal differs from the closed template")
    return circuit


def sealed_junction(insert=INSERT):
    """Show one of the two equivalent terminal connections in the closed product."""
    sc = Scene()
    sc.strand("top", [
        *insert.segments,
        Segment("cDNA 3′ dA", "A"),
        Segment("hairpin 5′ side", "XXXXX", placeholder=True, inferred=True),
    ], label="closed cDNA to hairpin")
    bottom = complement_segments(insert.segments)
    sc.anneal("bottom", [
        Segment("hairpin 3′ side", "XXXXX", placeholder=True, inferred=True),
        Segment("hairpin 3′ dT", HAIRPIN_OVERHANG, inferred=True),
        *bottom,
    ], to="top", pair=("hairpin 3′ dT", "cDNA 3′ dA"),
        label="closed hairpin to opposite cDNA strand")
    sc.junction("top", "cDNA 3′ dA", "hairpin 5′ side", "inferred sealed junction")
    sc.junction("bottom", "hairpin 3′ dT", bottom[0].name,
                "inferred sealed junction")
    return sc


def oligos():
    return [
        *(f"<b>Iso-Seq primer bc{i:02d}</b> — 5′-{barcoded_primer(i)}-3′"
          for i in range(1, len(ISOSEQ_BARCODES) + 1)),
        f"<b>Iso-Seq cDNA amplification primer (IsoSeqX_3p)</b> — 5′-{ISOSEQ_3P}-3′",
    ]


def _bead_cleanup(g, identifier, label, template, beads, kept, reason, *, companions=()):
    """Declare one SMRTbell bead cleanup whose supernatant is discarded."""
    waste = g.product(identifier + "_supernatant",
                      f"supernatant not retained by {beads.label}", MaterialKind.WASTE)
    g.react(identifier, label, StepKind.CLEANUP,
            ((template, InputRole.TEMPLATE), *((material, InputRole.TEMPLATE) for material in companions),
             (beads, InputRole.CONDITION)),
            (kept, waste), changes_molecule=False, reason=reason)
    g.discard(waste, f"supernatant discarded after {beads.label} binding")
    return kept


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    rna_tail = Segment("Example RNA poly(A) interval", EXAMPLE_TAIL, inferred=True)
    rna = g.input("rna", "300 ng total RNA (RIN ≥7) containing poly(A) RNA",
                  MaterialKind.MOLECULAR, state=molecule("poly(A) RNA substrate", (
                      role("RNA body"), role("remaining native tail"), rna_tail)), primary=True)
    rt_primer = g.input("rt_primer", "Iso-Seq RT primer mix 103-104-000", MaterialKind.OLIGO, state=molecule("kit RT primer mix", (role("source-named RT primer species; sequence/length not yet assigned"),)),
                        inferred=True, source=SOURCE + " (current primer bases not verified in inspected sources)")
    annealing_water = g.input("annealing_water", "Nuclease-free water in Reaction Mix 1",
                              MaterialKind.CONDITION)
    contact = Scene()
    contact.strand("RNA", rna.state.strands["molecule"].segs)
    contact.anneal("RT primer", FIRST_STRAND[:2], to="RNA",
                   pair=(FIRST_STRAND[1].name, rna_tail.name))
    annealed = g.product("annealed_rna", "Poly(A) RNA with its annealed RT primer",
                         MaterialKind.MOLECULAR, state=contact, inferred=True,
                         source=RT_STRUCTURE_SOURCE)
    priming_stock = g.product("carried_rt_primer", "RT primer mix carried in the same tube",
                             MaterialKind.OLIGO, state=rt_primer.state, inferred=True)
    g.react("anneal_rt_primer", "Anneal the RT primer mix before adding the enzyme",
            StepKind.HYBRIDIZATION,
            ((rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
             (annealing_water, InputRole.CONDITION)), (annealed, priming_stock),
            source=SOURCE + " (102-396-000 Rev10 §§2.2–2.3)")
    rt = g.input("rt", "Iso-Seq RT enzyme mix (template-switching reverse transcriptase)",
                 MaterialKind.CATALYST)
    first = g.product("first", "first-strand full-length cDNA", MaterialKind.MOLECULAR,
                      state=molecule("first-strand cDNA", FIRST_STRAND), inferred=True,
                      source=RT_STRUCTURE_SOURCE)
    g.react("reverse_transcribe",
            "Extend the previously annealed RT primer at 42 °C for 45 min",
            StepKind.REVERSE_TRANSCRIPTION,
            ((annealed, InputRole.TEMPLATE), (priming_stock, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST)), (first,),
            source=SOURCE + " (102-396-000 Rev10 sections 2.2–2.3)")
    tso = g.input("tso", "Iso-Seq Express TSO 2.0 (103-104-300)", MaterialKind.OLIGO,
                  inferred=True, source=SOURCE + " (current oligo bases not verified in inspected sources)")
    full = g.product("full", "full-length cDNA with terminal PCR handles",
                     MaterialKind.MOLECULAR, state=PRE_PCR)
    g.react("template_switch", "Template switching adds the opposite PCR handle",
            StepKind.TEMPLATE_SWITCHING,
            ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST)), (full,),
            source=SOURCE + " (102-396-000 Rev10 steps 2.3.5–2.3.8)")
    rt_beads = g.input("rt_beads", "1.3X SMRTbell cleanup beads", MaterialKind.CONDITION)
    full_clean = g.product("full_clean", "purified full-length cDNA", MaterialKind.MOLECULAR, state=full.state)
    _bead_cleanup(g, "rt_cleanup", "Purify RT/template-switch reaction with 1.3X beads",
                  full, rt_beads, full_clean,
                  "102-396-000 Rev10 section 2.4: 29 µL elution buffer + 65 µL beads, "
                  "two 80% ethanol washes, 21 µL elution.")
    fwd = g.input("forward", "published Iso-Seq bc01 primer (representative choice, one barcode primer per sample)",
                  MaterialKind.OLIGO,
                  state=Construct(list(INSERT)[:3], name="source-selected representative bc01 primer"),
                  source=SOURCE + " (official IsoSeq_v2_primers_12.fasta)")
    rev = g.input("reverse", "published Iso-Seq cDNA amplification primer",
                  MaterialKind.OLIGO, state=ISOSEQ_3P,
                  source=SOURCE + " (official IsoSeq_v2_primers_12.fasta)")
    pol = g.input("polymerase", "Iso-Seq cDNA PCR mix", MaterialKind.CATALYST)
    precursor = full_clean.state.strands["molecule"]
    copied_reverse_arm = replace(INSERT.segments[-1], top=revcomp(rev.state))
    copied_interior = complement_segments(precursor.segs[1:-1], suffix="")
    amplified_insert = Construct(
        (*fwd.state.segments, *copied_interior, copied_reverse_arm), name=INSERT.name)
    amplified = g.product("amplified", "barcoded full-length duplex cDNA",
                          MaterialKind.MOLECULAR,
                          state=amplified_insert,
                          source=SOURCE + " (exact terminal PCR-primer bases; transcript schematic)")
    g.react("pcr", "Amplification installs the sample barcode on the full-length cDNA",
            StepKind.PCR,
            ((full_clean, InputRole.TEMPLATE), (fwd, InputRole.STRUCTURAL),
             (rev, InputRole.STRUCTURAL), (pol, InputRole.CATALYST)), (amplified,),
            source=SOURCE + " (102-396-000 Rev10 section 3.1: 98 °C 45 s; 12 × "
                            "[98 °C 10 s, 60 °C 15 s, 72 °C 3 min]; 72 °C 5 min)",
            geometry=PCRGeometry.unavailable(
                full_clean.state,
                reason=("The official FASTA supplies complete PCR primers, while the actual starting cDNA precedes introduction of the barcode primer's 5′ portion. "
                        "The current model has not reconstructed the RT-primer/TSO-derived precursor ends or the initial strand-copying phase. "
                        "An already barcoded duplex product cannot establish those starting binding sites.")))
    pcr_beads = g.input("pcr_beads", "1.1X (or 0.9X) SMRTbell cleanup beads",
                        MaterialKind.CONDITION)
    amplified_clean = g.product("amplified_clean", "size-enriched bc01-barcoded cDNA",
                                MaterialKind.MOLECULAR, state=amplified.state)
    _bead_cleanup(g, "pcr_cleanup", "Recover amplified cDNA with length-selective beads",
                  amplified, pcr_beads, amplified_clean,
                  "102-396-000 Rev10 sections 3.2–3.3: 45 µL PCR + 49.5 µL (1.1X) or "
                  "40.5 µL (0.9X, longer cDNA) beads, 47 µL elution for SMRTbell prep "
                  "kit 3.0; ≥100 ng per sample; equal-mass pooling up to 500 ng is "
                  "not drawn as a separate step.")
    spk3_source = "PacBio 102-359-000 Rev08 §§1.4–1.5, linked by 102-396-000 Rev10"
    spk3_aliquot = g.product("spk3_aliquot", "Selected mass of barcoded monomer cDNA",
                              MaterialKind.MOLECULAR, state=amplified_clean.state,
                              source=spk3_source)
    spk3_remainder = g.product("spk3_remainder", "Any untransferred cleaned cDNA",
                                MaterialKind.MOLECULAR, state=amplified_clean.state,
                                source=spk3_source)
    g.react("select_spk3_aliquot", "Transfer the route-specific cDNA mass into the Rev08 procedure",
            StepKind.SPLIT, ((amplified_clean, InputRole.TEMPLATE),),
            (spk3_aliquot, spk3_remainder), changes_molecule=False, source=spk3_source)
    g.mark_terminal(Terminal(spk3_remainder.id, Disposition.UNRESOLVED,
                             "Untransferred mass and later disposition remain unassigned."))
    g.declare_reviewed_scope(("select_spk3_aliquot", "spk3_aliquot", "spk3_remainder"), spk3_source)
    input_beads = g.input("spk3_input_beads", "1.3X SMRTbell beads for Rev08 amplicon input cleanup", MaterialKind.CONDITION)
    spk3_input = g.product("spk3_input", "barcoded cDNA after Rev08 input cleanup", MaterialKind.MOLECULAR, state=spk3_aliquot.state)
    _bead_cleanup(g, "spk3_input_cleanup", "Clean up amplicon input before Rev08 repair", spk3_aliquot, input_beads, spk3_input,
                  "102-359-000 Rev08 section1.5: 1.3X bead cleanup before section2 repair/A-tailing.")
    end_mix = g.input("end_mix", "Repair buffer, End repair mix and DNA repair mix",
                      MaterialKind.CATALYST, source=SOURCE + " (" + SPK3 + ")")
    ready_insert = spk3_input.state
    tail_view = dA_tailed_scene(
        EndPreparedDuplex(ready_insert, five_prime_phosphate=None, three_prime_overhang="A"),
        label="repaired cDNA; exact insert length and 5′ groups unassigned")
    tailed = g.product("tailed", "repaired dA-tailed full-length cDNA",
                       MaterialKind.MOLECULAR, state=tail_view)
    g.react("end_prep", "Repair and A-tail amplified cDNA (37 °C 30 min, 65 °C 5 min)",
            StepKind.END_REPAIR,
            ((spk3_input, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)), (tailed,),
            source=SOURCE + " (" + SPK3 + ")")
    hairpins = g.input("hairpins", f"SMRTbell adapter {ADAPTER_STOCK} with inferred 3′ dT end",
                       MaterialKind.ADAPTER, state=HAIRPIN_END.scenes[0], inferred=True,
                       source=SOURCE + " (" + SPK3 + " §3.1; adapter bases unverified)")
    ligase = g.input("ligase", "Ligation mix + Ligation enhancer", MaterialKind.CATALYST,
                     source=SOURCE + " (" + SPK3 + ")")
    closed_reference = close_with_hairpins(tailed.state)
    closed_rows = tuple(dumbbell_rows(closed_reference))
    hairpin_geometry = replace(HAIRPIN_END, scenes=(hairpins.state, tailed.state))
    closed = g.product("closed", "ligation mixture; a closed SMRTbell candidate is shown",
                       MaterialKind.MOLECULAR, state=closed_rows, inferred=True,
                       source=SOURCE + " (hairpin bases not verified in inspected sources)")
    g.react("ligate", "INFERRED — Seal cohesive hairpin junctions at both cDNA ends (20 °C 30 min)", StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (hairpins, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (closed,), geometry=hairpin_geometry,
            source=SOURCE + f' (<a href="{KIT_INSERT}">kit component insert</a>)')
    g.annotate(DetailView(
        "ligate", "Inferred dA/dT contact at one hairpin",
        "The same orange adapter ligates at both ends. The paired dA/dT bases survive "
        "in the closed template. Adjacent adapter bases and exact stem geometry remain open.",
        state=sealed_junction(ready_insert),
    ))
    lig_beads = g.input("lig_beads", "1.3X SMRTbell cleanup beads (post-ligation)",
                        MaterialKind.CONDITION)
    closed_clean = g.product("closed_clean", "purified ligation products",
                             MaterialKind.MOLECULAR, state=closed.state, inferred=True,
                             source=SOURCE + " (hairpin bases not verified in inspected sources)")
    _bead_cleanup(g, "lig_cleanup", "Purify ligation with 1.3X beads", closed, lig_beads,
                  closed_clean, "102-359-000 Rev08 section 3: 124 µL beads to 95 µL, "
                  "40 µL elution.")
    nuclease = g.input("nuclease", "Nuclease mix", MaterialKind.CATALYST,
                       source=SOURCE + " (" + SPK3 + ")")
    nuclease_buffer = g.input("nuclease_buffer", "Nuclease buffer", MaterialKind.CONDITION,
                              source=SOURCE + " (" + SPK3 + " §4.1)")
    g.declare_reviewed_scope((nuclease_buffer.id,), SOURCE + " (" + SPK3 + " §4.1)")
    digested = g.product("digested", "nuclease-treated ligation mixture; a closed candidate is shown",
                         MaterialKind.MOLECULAR, state=closed_rows, inferred=True,
                         source=SOURCE + " (hairpin bases not verified in inspected sources)")
    other_nuclease_products = g.product(
        "nuclease_other_products", "nuclease-treatment byproducts; fragment identities and yields unresolved",
        MaterialKind.MOLECULAR,
    )
    g.react("remove_open", "Treat ligation products with the source nuclease mix (37 °C 15 min)",
            StepKind.DIGESTION,
            ((closed_clean, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST),
             (nuclease_buffer, InputRole.CONDITION)),
            (digested, other_nuclease_products),
            source=SOURCE + " (" + SPK3 + ")")
    nuc_beads = g.input("nuc_beads", "1.3X SMRTbell cleanup beads (post-nuclease)",
                        MaterialKind.CONDITION)
    library = g.product("library", "closed full-length Iso-Seq SMRTbell library",
                        MaterialKind.LIBRARY, state=digested.state, inferred=True,
                        chemical_state=closed_reference,
                        source=SOURCE + " (hairpin bases not verified in inspected sources)")
    _bead_cleanup(g, "nuc_cleanup", "Recover closed templates after nuclease treatment with 1.3X beads",
                  digested, nuc_beads, library,
                  "102-359-000 Rev08 section 4: 65 µL beads to 50 µL, 26 µL elution; "
                  f'<a href="{AMPLICON_TRAINING}#page=29">PacBio 103-705-200 Rev01, pp. 29–30</a> '
                  "shows that the treatment and cleanup remove unligated fragments and excess adapters. "
                  "The bulk supernatant is discarded. Individual fragment fates and yields remain open.",
                  companions=(other_nuclease_products,))
    pre_abc_source = "PacBio 102-359-000 Rev08 §§4.21–4.23, closed-library quantification before primer annealing"
    library_qc = g.product("pre_abc_qc", "1 µL closed-library concentration sample",
                           MaterialKind.QC, state=library.state)
    library_stock = g.product("pre_abc_stock", "Closed SMRTbell library retained for primer annealing",
                              MaterialKind.LIBRARY, state=library.state, chemical_state=closed_reference,
                              inferred=True)
    g.react("allocate_pre_abc_qc", "Reserve a concentration sample from the recovered closed library",
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (library_qc, library_stock),
            changes_molecule=False, source=pre_abc_source)
    qc_diluent = g.input("pre_abc_qc_diluent", "Elution buffer or water for the concentration sample",
                         MaterialKind.CONDITION, source=pre_abc_source)
    pre_abc_qubit = g.input("pre_abc_qubit", "Qubit fluorometer with 1X dsDNA HS kit",
                            MaterialKind.CONDITION, source=pre_abc_source)
    measured_library_qc = g.product("pre_abc_qc_assayed", "Assayed closed-library sample", MaterialKind.QC)
    library_concentration = g.product("pre_abc_concentration", "Measured closed-library DNA concentration",
                                      MaterialKind.CONDITION)
    g.react("measure_pre_abc_qc", "Measure the diluted sample’s closed-library DNA concentration",
            StepKind.GENERIC, ((library_qc, InputRole.TEMPLATE), (qc_diluent, InputRole.CONDITION),
                               (pre_abc_qubit, InputRole.CONDITION)),
            (measured_library_qc, library_concentration), changes_molecule=False, source=pre_abc_source)
    g.mark_terminal(Terminal(measured_library_qc.id, Disposition.QC, "Separate analytical aliquot."))
    normalized = g.product("pre_abc_library", "25 µL closed-library input for primer annealing",
                           MaterialKind.LIBRARY, state=library_stock.state, chemical_state=closed_reference,
                           inferred=True)
    g.react("normalize_pre_abc_library", "Set the retained library concentration for primer annealing",
            StepKind.GENERIC, ((library_stock, InputRole.TEMPLATE), (library_concentration, InputRole.CONDITION)),
            (normalized,), changes_molecule=False, source=pre_abc_source,
            reason="The checklist prescribes dilution if needed to reach the size-dependent input concentration.")
    g.declare_reviewed_scope((library_qc.id, library_stock.id, "allocate_pre_abc_qc", qc_diluent.id,
                              pre_abc_qubit.id, measured_library_qc.id, library_concentration.id,
                              "measure_pre_abc_qc", normalized.id, "normalize_pre_abc_library"), pre_abc_source)
    abc_source = "PacBio 102-359-000 Rev08 section 5, selected Revio SPRQ branch"
    reagent_source = abc_source + "; Revio SPRQ polymerase insert 103-548-900 Rev02, p. 1"
    sequencing_primer = g.input("standard_sequencing_primer", f"Standard sequencing primer {STANDARD_PRIMER_STOCK}",
                                MaterialKind.OLIGO, source=reagent_source)
    annealing_buffer = g.input("sequencing_annealing_buffer", "Annealing buffer 102-797-600",
                               MaterialKind.CONDITION, source=reagent_source)
    annealed = g.product("primer_annealed_library", "SMRTbell library with annealed sequencing primer",
                         MaterialKind.MOLECULAR, state=normalized.state, inferred=True, source=abc_source)
    g.react("anneal_sequencing_primer", "Anneal the Standard sequencing primer to the hairpin loop",
            StepKind.HYBRIDIZATION,
            ((normalized, InputRole.TEMPLATE),(sequencing_primer, InputRole.STRUCTURAL),
             (annealing_buffer, InputRole.CONDITION)),
            (annealed,), source=abc_source)
    sequencing_polymerase = g.input("sequencing_polymerase", "Revio SPRQ sequencing polymerase 103-512-800",
                                    MaterialKind.MOLECULAR, source=reagent_source)
    polymerase_buffer = g.input("polymerase_buffer", "Polymerase buffer 102-797-800",
                                MaterialKind.CONDITION, source=reagent_source)
    bound = g.product("polymerase_bound_library", "Polymerase-bound SMRTbells and free polymerase",
                      MaterialKind.MOLECULAR, state=annealed.state, inferred=True, source=abc_source)
    g.react("bind_sequencing_polymerase", "Bind sequencing polymerase to the primer-annealed library",
            StepKind.BINDING,
            ((annealed, InputRole.TEMPLATE), (sequencing_polymerase, InputRole.STRUCTURAL),
             (polymerase_buffer, InputRole.CONDITION)),
            (bound,), changes_molecule=False, source=abc_source)
    abc_beads = g.input("post_binding_beads", "1.3X SMRTbell cleanup beads",
                        MaterialKind.CONDITION, source=abc_source)
    loading_buffer = g.input("loading_buffer", "SPRQ Loading Buffer 96 (103-485-400)",
                             MaterialKind.CONDITION, source=reagent_source)
    cleaned = g.product("post_binding_eluate", "Recovered polymerase-bound library in Loading Buffer 96",
                        MaterialKind.LIBRARY, state=bound.state, chemical_state=closed_reference,
                        inferred=True, source=abc_source)
    cleanup_waste = g.product("post_binding_cleanup_waste", "Removed supernatant and spent beads",
                              MaterialKind.WASTE)
    g.react("post_binding_cleanup", "Remove excess polymerase and elute the bound library",
            StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (abc_beads, InputRole.CONDITION),
                               (loading_buffer, InputRole.CONDITION)), (cleaned, cleanup_waste),
            changes_molecule=False, source=abc_source)
    g.discard(cleanup_waste, "Rev08 §§5.13–5.22 remove supernatant after binding and beads after elution.")

    loading_source = "PacBio 102-359-000 Rev08 §§5.23–5.24"
    qc = g.product("post_binding_qc", "1 µL polymerase-bound library QC aliquot",
                   MaterialKind.QC, state=cleaned.state)
    retained = g.product("retained_for_loading", "Polymerase-bound library retained for loading",
                         MaterialKind.LIBRARY, state=cleaned.state, chemical_state=closed_reference,
                         inferred=True)
    g.react("allocate_loading_qc", "Separate the library aliquot for quantification",
            StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (qc, retained),
            changes_molecule=False, source=loading_source)
    qubit = g.input("loading_qubit", "Qubit fluorometer with 1X dsDNA HS kit",
                    MaterialKind.CONDITION, source=loading_source)
    measured_qc = g.product("measured_loading_qc", "Assayed Qubit aliquot", MaterialKind.QC)
    concentration = g.product("loading_concentration", "Measured DNA concentration", MaterialKind.CONDITION)
    g.react("measure_loading_qc", "Measure DNA concentration in the QC aliquot",
            StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
            (measured_qc, concentration), changes_molecule=False, source=loading_source)
    g.mark_terminal(Terminal(measured_qc.id, Disposition.QC, "Separate analytical aliquot."))
    calculator = g.input("loading_calculator", "SMRT Link Loading Calculator",
                         MaterialKind.CONDITION, source=loading_source)
    control_source = (
        "PacBio 103-585-900 Rev01 pp. 35–37, Revio SPRQ plate preparation; "
        "Revio SPRQ polymerase insert 103-548-900 Rev02 p. 1."
    )
    sequencing_control = g.input(
        "sequencing_control", f"1 µL diluted Revio SPRQ sequencing control {SPRQ_CONTROL_STOCK}",
        MaterialKind.MOLECULAR, source=control_source)
    loading_mix = g.product("sprq_loading_mix", "26 µL final SPRQ loading dilution",
                            MaterialKind.LIBRARY, state=retained.state, chemical_state=closed_reference,
                            inferred=True, source=control_source)
    g.react("prepare_plate_input", "Dilute the retained Iso-Seq complex with the SPRQ sequencing control",
            StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
                               (calculator, InputRole.CONDITION),
                               (sequencing_control, InputRole.SPIKE_IN),
                               (loading_buffer, InputRole.CONDITION)), (loading_mix,),
            changes_molecule=False, source=loading_source + ". " + control_source)
    plate = g.input("sprq_plate", "Revio SPRQ sequencing reagent plate", MaterialKind.CONDITION,
                    source=control_source)
    ready = g.product("sequencing_ready_library", "23 µL of loading dilution on the SPRQ reagent plate",
                      MaterialKind.LIBRARY, state=loading_mix.state, chemical_state=closed_reference,
                      inferred=True, source=control_source)
    transfer_residual = g.product("plate_transfer_residual", "Loading dilution remaining after the plate transfer",
                                  MaterialKind.MOLECULAR, state=loading_mix.state,
                                  chemical_state=closed_reference, inferred=True)
    g.react("load_sprq_plate", "Transfer the retained Iso-Seq mixture to the SPRQ plate",
            StepKind.SAMPLING, ((loading_mix, InputRole.TEMPLATE), (plate, InputRole.CONDITION)),
            (ready, transfer_residual), changes_molecule=False, source=control_source)
    g.mark_terminal(Terminal(transfer_residual.id, Disposition.UNRESOLVED,
                             "The plate preparation guide gives no fate for the remaining mixture."))
    g.declare_reviewed_scope((sequencing_control.id, loading_mix.id, plate.id,
                              "load_sprq_plate", ready.id), control_source)
    circuit = sequencing_circuit(closed_reference)
    g.sequence(ready, SequencingPlan(library=circuit, acquired_roles=("Polymerase read",),
        read_uses={"Polymerase read": "Yes — derive HiFi consensus from repeated polymerase passes"},
        limitation=SEQUENCING_LIMITATION))
    g.annotate(DetailView(
        ready.id, "Final SMRTbell topology",
        "Two hairpins close the full-length cDNA. Exact hairpin bases and sequencing primer footprint remain open.",
        slot=AnnotationSlot.SEQUENCING,
    ))
    g.declare_reviewed_scope(("rna", "rt_primer", "annealing_water", "anneal_rt_primer", "rt", "reverse_transcribe", "tso",
                              "template_switch", "rt_beads", "rt_cleanup", "full_clean",
                              "forward", "reverse", "polymerase", "pcr", "pcr_beads",
                              "pcr_cleanup", "amplified_clean", "spk3_input_beads", "spk3_input_cleanup", "end_mix", "end_prep",
                              "hairpins", "ligase", "ligate", "lig_beads", "lig_cleanup",
                              "closed_clean", "nuclease", "remove_open", "nuc_beads",
                              "nuc_cleanup", "library"), SOURCE)
    g.declare_reviewed_scope(("standard_sequencing_primer", "sequencing_annealing_buffer",
                              "sequencing_polymerase", "polymerase_buffer", "loading_buffer"), reagent_source)
    g.declare_reviewed_scope(("anneal_sequencing_primer", "bind_sequencing_polymerase",
                              "post_binding_beads", "post_binding_cleanup", "post_binding_eluate"), abc_source)
    g.declare_reviewed_scope(("allocate_loading_qc", "measure_loading_qc", "loading_qubit", "loading_calculator",
                              "prepare_plate_input"), loading_source)
    export_material(
        g, "monomer_cdna_for_spk3", amplified_clean,
        protocol="pacbio-isoseq-smrtbell-prep-kit-3-0", version="102-396-000 Rev10",
        page="pacbio-isoseq.html",
        source="PacBio 102-396-000 Rev10 §§3.1–3.3; monomer handoff to 102-359-000 Rev08 §1.5.",
        limitation=("This is the size-enriched barcoded monomer cDNA before the separate Rev08 cleanup, "
                    "repair and ligation. Kinnex full-length arrays use a separate PCR preparation. "
                    "Exact transcript boundaries, occupied initial contacts and current hairpin bases remain open."))
    return g.require_publishable()
