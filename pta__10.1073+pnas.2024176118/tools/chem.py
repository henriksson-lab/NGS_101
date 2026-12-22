"""Source-owned PTA populations and native, unresolved KAPA/IDT library ends."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from chemdraw import Construct, Scene, Segment, revcomp, feature
from illumina import P5, P7, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry
from protocol_graph import (DetailView, InputRole as I, MaterialKind as M,
                            ProtocolGraph, SequencingPlan, StepKind as K, Terminal, Disposition)

TITLE = "PTA — primary template-directed whole-genome amplification"
NOTES = "01_pta.html"
SOURCE = ('<a href="https://doi.org/10.1073/pnas.2024176118">Gonzalez-Pena et al., '
          '<i>PNAS</i> (2021)</a>, Results, Methods and Supplementary Figure S1.')
AUTHORITY = "https://doi.org/10.1073/pnas.2024176118; PMC8214697 JATS Results 83–85, Methods 172–177; published SI Fig S1"
SUMMARY = ("Random-primed phi29 synthesis incorporates exonuclease-resistant alpha-thio-ddNTPs. "
           "The entire purified PTA reaction enters KAPA HyperPlus without fragmentation, "
           "followed by IDT unique-dual-index adapter ligation, 15 PCR cycles and gel recovery.")
CAVEAT = ("The random-primer length and modification pattern, and the allocation of PTA product ends, "
          "are not printed. The IDT UDI adapter arms are inferred standard TruSeq-style sequence; the "
          "UDI wells used are not reported. Terminated PTA daughters retain their no-3′-OH chemistry; "
          "ordinary PCR copies do not inherit a template phosphorothioate modification. "
          "P5 and P7 terminal intervals are inferred for the amplified library. Component recovery, "
          "kit processing of blocked ends, index widths and the read mask remain open. The ligation-ready "
          "dA-tailed duplex is an inferred kit reference for the compatible substrate class.")
END_PREP_SOURCE = "PTA Methods, Library Preparation; KAPA HyperPlus KR1145 v5.19, Workflow and Fig. 1"
LIBRARY_SOURCE = ("KAPA HyperPlus KR1145 v5.19, Library Amplification; Illumina Adapter "
                  "Sequences 1000000002694 v11, IDT UDI sections")
# Standard vendor chemistry (AGENTS.md 2026-12-20): the Methods name IDT unique dual index
# adapters ligated in KAPA HyperPlus and followed by P5/P7 library PCR.  IDT's full-length
# UDI adapters for Illumina carry the TruSeq P5-i5-Read 1 and Read 2-i7-P7 arms (Illumina
# Adapter Sequences 1000000002694, IDT for Illumina TruSeq UD Indexes).  Bases inferred.
P5_INTERVAL = Segment("P5 flow-cell arm", P5, "p5", inferred=True)
P7_INTERVAL = Segment("P7 flow-cell arm'", P7_RC, "p7", inferred=True)
READ1_ARM = Segment("TruSeq Read 1 site (UDI adapter)", TRUSEQ_READ1, "r1", inferred=True)
READ2_ARM = Segment("TruSeq Read 2 site' (UDI adapter)", revcomp(TRUSEQ_READ2), "r2", inferred=True)
I5_INDEX = feature("pta.udi.i5", "sample_index", "unknown", group="pta.udi")
I7_INDEX = feature("pta.udi.i7", "sample_index", "unknown", group="pta.udi")
I5_REGION = Segment("i5 index region", "[i5 index; IDT UDI well not reported]",
                    placeholder=True, inferred=True, feature=I5_INDEX)
I7_REGION = Segment("i7 index region", "[i7 index; IDT UDI well not reported]",
                    placeholder=True, inferred=True, feature=I7_INDEX)
FINAL_LIBRARY = None
SEQ_PRIMERS = ()
SEQUENCING_ENDING = "NovaSeq 6000 sequencing of the recovered 400–700-bp library; native primer sites and run/index mask remain unassigned."
READ_SPECS = (sp.read_spec("Sequencing output", None, "Native PTA genomic library; exact read/index acquisition unassigned", "include"),)


def role(name):
    return Segment(name, "[" + name + "]", placeholder=True)


def amplification_product():
    """One product class; not a claim that every recovered molecule is terminated."""
    return Construct([
        role("random-primer 5′ end: random bases; primer length and exonuclease-resistant linkages not printed"),
        role("primary-template-derived DNA"),
        Segment("irreversible terminator", "[alpha-thio-ddN]", placeholder=True,
                note="alpha-thio-ddN: no 3′-OH; exonuclease-resistant phosphorothioate bond"),
    ], name="terminated PTA daughter class")


def populations(stage, *, prepared_insert=None):
    """Independent polymers; role tokens deliberately supply no invented end bases."""
    sc = Scene()
    if stage == "genome":
        sc.strand("genome", [role("denatured genomic DNA")], label="genomic template population")
    elif stage in {"amplified", "purified"}:
        sc.strand("original", [role("primary genomic templates; recovery unassigned")], label="independent original DNA")
        sc.strand("terminated", list(amplification_product()), label="terminated daughter class", mod3="no 3′-OH")
        sc.strand("other", [role("other PTA DNA and residual primer classes; identities and recovery unassigned")], label="independent possible carried populations")
    elif stage == "prepared":
        body = Construct([Segment("Selected compatible PTA-derived duplex", "XXXX", placeholder=True)])
        sc = dA_tailed_scene(
            EndPreparedDuplex(body, five_prime_phosphate=True, overhang_inferred=True),
            label="INFERRED kit reference for compatible DNA",
        )
        sc.note("top", "KAPA's standard duplex product geometry. Which PTA input ends "
                       "can yield this product remains unassigned.")
        sc.strand("carried", [role("possible carried genomic DNA, terminated products and primers; class allocation unassigned")], label="independent possible carried originals")
    elif stage == "ligated":
        sc.strand("ligated", [P5_INTERVAL, I5_REGION, READ1_ARM, prepared_insert,
                             READ2_ARM, I7_REGION, P7_INTERVAL],
                  label="Conditional dual-index-bearing strand with retained PTA interval")
        sc.strand("carried", [role("possible unligated/terminated originals and free adapters; physical recovery unassigned")], label="independent possible carried populations")
    elif stage in {"pcr", "selected"}:
        sc.strand("copies", [
            P5_INTERVAL, I5_REGION, READ1_ARM, prepared_insert,
            READ2_ARM, I7_REGION, P7_INTERVAL,
        ], label="Representative amplified strand with inferred outer intervals")
        sc.strand("carried", [role("possible carried original DNA, alpha-thio-ddN products, adapters and primers; recovery unassigned")], label="independent possible original populations")
        sc.note("copies", "DNA copying does not recreate a template phosphorothioate bond. Gel selection does not establish component-specific removal within the retained window.")
    else:
        raise ValueError(stage)
    return sc


def protocol_graph():
    g = ProtocolGraph("PTA", authority=AUTHORITY)
    genome = g.input("genome", "single-cell genomic DNA after lysis, alkaline denaturation with the primer, and neutralization", M.BIOLOGICAL, state=populations("genome"), primary=True)
    primer = g.input("random_primer", "exonuclease-resistant random primer, 1 µL of 500 µM added with Buffer D2 before denaturation; native bases/length/modification pattern unassigned", M.OLIGO)
    phi29 = g.input("phi29", "REPLI-g amplification mix / phi29", M.CATALYST)
    terminators = g.input("terminators", "alpha-thio-ddNTPs at equal ratios in the 56-µL amplification mix; stated 1,200 µM (per-ddNTP vs total and reference volume not specified)", M.MOLECULAR)
    amplified = g.product("pta_product", "PTA reaction: genomic originals and daughter populations", M.MOLECULAR, state=populations("amplified"))
    pta_program = g.input("pta_program", "30 °C for 8 h, then 65 °C for 3 min; lysis denaturation 65 °C for 15 min", M.CONDITION)
    g.react("pta_amplification", "Random-prime and displace the genomic DNA", K.EXTENSION,
            ((genome,I.TEMPLATE),(primer,I.STRUCTURAL),(phi29,I.CATALYST),(terminators,I.STRUCTURAL),(pta_program,I.CONDITION)),(amplified,))
    beads = g.input("beads", "AMPure XP, 2:1 beads:reaction", M.SELECTION)
    purified = g.product("purified", "purified entire PTA reaction; class recovery unassigned", M.MOLECULAR, state=populations("purified"))
    bead_waste = g.product("bead_waste", "physically removed bead-cleanup fraction; composition unassigned", M.WASTE)
    g.react("cleanup", "Purify PTA reaction with AMPure XP", K.CLEANUP, ((amplified,I.TEMPLATE),(beads,I.SELECTION)),(purified,bead_waste),changes_molecule=False)
    g.discard(bead_waste,"Source bead-cleanup removal; no specific terminated-product depletion is inferred.")
    kit = g.input("kapa", "KAPA ERAT enzyme contribution; exact variant unassigned",
                  M.CATALYST, source=END_PREP_SOURCE, inferred=True)
    erat_buffer = g.input("erat_buffer", "Guide End Repair & A-Tailing Buffer",
                         M.CONDITION, source=END_PREP_SOURCE, inferred=True)
    g.declare_reviewed_scope((erat_buffer.id,), END_PREP_SOURCE)
    g.declare_reviewed_scope((pta_program.id,), AUTHORITY)
    prepared = g.product("prepared", "Native KAPA-prepared population with a compatible duplex reference",
                         M.MOLECULAR, state=populations("prepared"), inferred=True)
    g.react("native_preparation", "INFERRED compatible duplex — prepare PTA DNA ends without fragmentation",
            K.END_REPAIR, ((purified,I.TEMPLATE),(kit,I.CATALYST),(erat_buffer,I.CONDITION)),(prepared,),
            source=END_PREP_SOURCE)
    stock = Scene()
    i5_strand = [Segment("P5 arm", P5, "p5", inferred=True),
                 Segment("i5 index", "[i5; well not reported]", placeholder=True, inferred=True,
                         feature=I5_INDEX),
                 Segment("Read 1 arm", TRUSEQ_READ1[:-13], "r1", inferred=True),
                 Segment("Read 1 stem", TRUSEQ_READ1[-13:-1], "r1", inferred=True),
                 Segment("3′ T overhang", TRUSEQ_READ1[-1], inferred=True)]
    stem = Segment("Read 2 arm stem", revcomp(TRUSEQ_READ1[-13:-1]), "r2", inferred=True)
    i7_strand = [stem,
                 Segment("Read 2 arm", revcomp(TRUSEQ_READ2)[len(stem.top) + 1:], "r2", inferred=True),
                 Segment("i7 index", "[i7; well not reported]", placeholder=True, inferred=True,
                         feature=I7_INDEX),
                 Segment("P7 arm'", P7_RC, "p7", inferred=True)]
    stock.strand("i5 strand", i5_strand, label="INFERRED IDT UDI adapter, TruSeq-style (vendor reference)")
    stock.anneal("i7 strand", i7_strand, to="i5 strand", pair=(stem.name, "Read 1 stem"),
                 unpaired=tuple(x.name for x in i7_strand[1:]), mod5="p")
    adapters = g.input("udi_adapters", "IDT UDI adapters, 2.5 µM; native strands/member unassigned",
                       M.ADAPTER, state=stock)
    ligase = g.input("ligase", "ligation reagents assumed from the KAPA HyperPlus kit; not itemized in Methods177", M.CATALYST)
    compatible_insert, _ = prepared.state.strands["top"].segs
    ligated = g.product("ligated", "native UDI-ligated reaction", M.MOLECULAR,
                        state=populations("ligated", prepared_insert=compatible_insert))
    g.react("adapter_ligation", "INFERRED duplex end — ligate source IDT unique-dual-index adapters", K.LIGATION,
            ((prepared,I.TEMPLATE),(adapters,I.STRUCTURAL),(ligase,I.CATALYST)),(ligated,),
            geometry=AdapterLigationGeometry.unavailable(
                "The defining Methods identify the KAPA-prepared PTA population and IDT UDI stock. "
                "Blocked-end allocation, stock strands and sealed junctions remain open.",
                prepared.state, adapters.state))
    guide_contact = reported_adapter_end(
        "KAPA-compatible adapter end", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(prepared.state,),
        statement="KAPA HyperPlus KR1145 v5.19, p. 2, specifies a dTMP overhang "
                  "for adapters used with its standard dA-tailed duplex substrate.")
    g.annotate(DetailView(
        "adapter_ligation", "Conditional KAPA ligation contact",
        "The guide specifies this local contact for compatible duplexes. The paper names "
        "IDT UDI adapters without the ordered strands or product code, and does not establish "
        "which recovered PTA termini were converted or sealed. The guide geometry is a separate reference.",
        state=guide_contact.scenes[0]))
    cleanup_source = "KAPA HyperPlus KR1145 v5.19, Post-ligation Processing and Reaction Cleanups"
    ligation_beads = g.input("ligation_beads", "Beads for the guide's post-ligation cleanup",
                             M.SELECTION, inferred=True, source=cleanup_source)
    recovered_library = g.product(
        "post_ligation_eluate", "INFERRED — recovered ligation products for library PCR",
        M.MOLECULAR, state=ligated.state, inferred=True, source=cleanup_source,
    )
    removed = g.product("ligation_cleanup_waste", "Guide cleanup supernatant and washes",
                        M.WASTE, inferred=True, source=cleanup_source)
    g.react("clean_ligation", "INFERRED — recover the ligated fraction before amplification",
            K.CLEANUP, ((ligated, I.TEMPLATE), (ligation_beads, I.SELECTION)),
            (recovered_library, removed), source=cleanup_source, changes_molecule=False)
    g.discard(removed, "Guide workup fractions. The study leaves the bead formulation, "
                       "actual cleanup settings and molecular recovery unassigned.")
    g.declare_reviewed_scope((ligation_beads.id, "clean_ligation"), cleanup_source)
    forward = g.input("pcr_forward", "INFERRED — P5 library amplification primer (standard KAPA/Illumina P5 end; Methods do not print it)", M.OLIGO,
                      state=Construct([Segment("P5 primer", P5, "p5", inferred=True)]), inferred=True, source=LIBRARY_SOURCE)
    reverse = g.input("pcr_reverse", "INFERRED — P7 library amplification primer (standard KAPA/Illumina P7 end; Methods do not print it)", M.OLIGO,
                      state=Construct([Segment("P7 primer", P7, "p7", inferred=True)]), inferred=True, source=LIBRARY_SOURCE)
    polymerase = g.input("pcr_polymerase", "native library PCR mix", M.CATALYST)
    ligated_insert = ligated.state.strands["ligated"].segs[3]
    amplified_library = g.product("library", "15-cycle library PCR population", M.MOLECULAR,
                                  state=populations("pcr", prepared_insert=ligated_insert))
    g.react("library_pcr", "INFERRED P5/P7 intervals — amplify the recovered library for 15 cycles", K.PCR,
            ((recovered_library,I.TEMPLATE),(forward,I.STRUCTURAL),(reverse,I.STRUCTURAL),(polymerase,I.CATALYST)),
            (amplified_library,), source=LIBRARY_SOURCE,
            geometry=PCRGeometry.unavailable(
                recovered_library.state, reason="The reported 15-cycle PTA library PCR takes the "
                "HyperPlus ligation products prepared without fragmentation. Cleanup follows the "
                "guide comparison. Native ordered primers and occupied registers remain unassigned."))
    gel = g.input("gel", "1% agarose E-Gel / ZymoClean Gel DNA Recovery", M.SELECTION)
    selected = g.product("selected", "400–700-bp recovered library fraction", M.LIBRARY,state=amplified_library.state)
    rejected = g.product("gel_waste", "physically excluded gel fraction", M.WASTE)
    g.react("size_select", "INFERRED P5/P7 intervals — recover the 400–700-bp gel fraction", K.SELECTION,
            ((amplified_library,I.TEMPLATE),(gel,I.SELECTION)),(selected,rejected),changes_molecule=False)
    g.discard(rejected,"Physically outside recovered gel slice; no computational read filtering is represented as molecular disposal.")
    qc_source = "Gonzalez-Pena et al., published Methods, Library Preparation (PMC8214697, line 177)"
    retained = g.product("sequencing_stock", "Recovered PTA library retained for NovaSeq",
                         M.LIBRARY,state=selected.state)
    qubit_sample = g.product("qubit_sample", "Separate analytical sample for Qubit", M.QC,
                             state=selected.state)
    bioanalyzer_sample = g.product("bioanalyzer_sample", "Separate sample for Bioanalyzer", M.QC,
                                   state=selected.state)
    g.react("allocate_library_qc", "Withdraw samples for Qubit and Bioanalyzer assays",
            K.SPLIT, ((selected,I.TEMPLATE),), (retained,qubit_sample,bioanalyzer_sample),
            source=qc_source, changes_molecule=False)
    for name, sample, method in (
        ("qubit", qubit_sample, "Qubit dsDNA BR Kit"),
        ("bioanalyzer", bioanalyzer_sample, "Agilent 2100 Bioanalyzer"),
    ):
        assay = g.input(name + "_assay", method, M.CONDITION, source=qc_source)
        assessed = g.product(name + "_assessed", "Assayed " + method + " aliquot", M.QC)
        step = "assess_" + name
        g.react(step, "Assess the analytical aliquot with " + method, K.GENERIC,
                ((sample,I.TEMPLATE),(assay,I.CONDITION)), (assessed,),
                source=qc_source, changes_molecule=False)
        g.mark_terminal(Terminal(assessed.id, Disposition.QC, "Outside the sequencing stock."))
        g.declare_reviewed_scope((assay.id, step), qc_source)
    g.declare_reviewed_scope(("allocate_library_qc", retained.id), qc_source)
    g.sequence(retained, SequencingPlan(acquisition="unspecified", limitation=SEQUENCING_ENDING))
    g.declare_reviewed_scope(("genome","random_primer","phi29","terminators","pta_amplification",
                             "beads","cleanup","kapa","native_preparation","udi_adapters","ligase",
                             "adapter_ligation","pcr_forward","pcr_reverse","pcr_polymerase",
                             "library_pcr","gel","size_select","selected"),AUTHORITY)
    return g.require_publishable()
