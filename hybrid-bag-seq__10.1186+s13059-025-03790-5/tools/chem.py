"""Local source and reaction model for hybrid-bag-seq."""
from chemdraw import Construct, Scene, Segment, Workflow, feature, revcomp
import seqprimers as sp
from illumina import P5
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal, Disposition, DetailView
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role
from rare_cell_and_affinity import _scene, _workflow
from types import SimpleNamespace

TRANSCRIPT = role("transcript-derived insert")
GENOMIC = role("genomic insert")
BAG_DNA_CAPTURE_WRITTEN = "/5ACryd//iSp18/TGTGTTGGGTGTGTTTGG NBBBB KKKKKKKGKKKKKKKKNN"
BAG_RNA_CAPTURE_WRITTEN = "/5ACryd//iSp18/TGTGTTGGGTGTGTTTGG DDDDDNNN T(30)"
HYBRID_TSO_WRITTEN = "AAGGCTCTTGACATGAAGGATAGrGrGrG"
CUSTOM_READ1_PRIMER = "CGCTGTCCAAGGCTCTTGACACGAAGGATAG"
P5_ADAPTER3 = "AATGATACGGCGACCACCGAGATCTACACCGCTGTCCAAGGCTCTTGACACGAAGGATAG"
N701_PRIMER = "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGG"
ROUND3_TG_PRIMER = "TGTGTTGGGTGTGTTTGG"
ROUND3_ADAPTER3_EXAMPLE = "AAGGCTCTTGACACGAAGGATAGTACCGTNNGACCGACTCGCATTACCCTAT"
BAG_BARCODE = feature("bag_barcode", "cell_barcode", "combinatorial",
                      group="bag_barcode")
BAG_VARIETAL = feature("varietal_tag", "umi", "combinatorial",
                       group="varietal_tag")

ADAPTER1_COMMON = "ACGCAGAGTCCGCTC"          # Adapter1-BC1-vt1-X 5' arm; Adapter2 3' arm
ADAPTER2_COMMON = "GACCGACTCGCATTACCCTAT"    # Adapter2 5' arm; Adapter3 3' arm
ADAPTER3_COMMON = "AAGGCTCTTGACACGAAGGATAG"  # Adapter3 5' arm
P5_EXTENSION = "CGCTGTCC"                    # P5-Adapter3 / Read1-Adapter3 spacer

ROUND1_ADAPTER1_TIP_WRITTEN = "CA+T+G"
ROUND1_ADAPTER1_BARCODE = "CTAAG"
ROUND1_ADAPTER1_WRITTEN = (
    f"{ADAPTER1_COMMON} {ROUND1_ADAPTER1_BARCODE} NNNN {ROUND1_ADAPTER1_TIP_WRITTEN}"
)
NLAIII_END = "CATG"


# The common arms are the shared overlaps of the printed oligo families; refuse to
# assemble if a transcription change breaks those overlaps.
if (CUSTOM_READ1_PRIMER != P5_EXTENSION + ADAPTER3_COMMON
        or P5_ADAPTER3 != P5 + CUSTOM_READ1_PRIMER
        or not ROUND3_ADAPTER3_EXAMPLE.startswith(ADAPTER3_COMMON)
        or not ROUND3_ADAPTER3_EXAMPLE.endswith(ADAPTER2_COMMON)):
    raise ValueError("hybrid BAG adapter arms do not overlap as printed")


def _ident(name, n, feat, tag):
    return Segment(name, "N" * n, tag, placeholder=True, feature=feat)


def _round1_adapter_parts():
    return [
        Segment("Adapter1 common arm", ADAPTER1_COMMON, "linker"),
        Segment("BAG barcode round 1", ROUND1_ADAPTER1_BARCODE, "cbc", feature=BAG_BARCODE),
        _ident("varietal tag round 1", 4, BAG_VARIETAL, "umi"),
        Segment("Adapter1 terminal CATG", ROUND1_ADAPTER1_TIP_WRITTEN.replace("+", ""),
                note="Author workbook first-split member 1, terminal T and G are LNA"),
    ]


def _round1_template():
    scene = Scene()
    cut_end = Segment("NlaIII 3′ CATG", NLAIII_END)
    body = role("local cut-fragment body")
    scene.strand("overhang", [body, cut_end], label="NlaIII-cut template strand")
    return scene, cut_end, body


def _round1_cut_scene():
    scene, cut_end, recipient = _round1_template()
    scene.anneal("recipient", [recipient], to="overhang",
                 pair=(recipient.name, recipient.name), mod5="P",
                 unpaired=(recipient.name,), label="recessed recipient strand")
    return scene, cut_end, recipient


def _round1_ligation_scenes():
    parts = _round1_adapter_parts()
    tip = parts[-1]
    cut, cut_end, recipient = _round1_cut_scene()
    cut.overhang("overhang", cut_end.name, polarity="3-prime", owner="substrate")

    ready, _, _ = _round1_cut_scene()
    ready.anneal("adapter", parts, to="overhang", pair=(tip.name, cut_end.name),
                 label="INFERRED — Adapter1 member 1 aligned to the NlaIII overhang")
    ready.overhang("adapter", tip.name, polarity="3-prime",
                   text="Source-printed 3′ CA+T+G end")
    geometry = AdapterLigationGeometry.known(
        "cohesive", ready, statement=(
            "INFERRED — local alignment from the hybrid author workbook’s first-split barcode "
            "sheet and PDF steps 22–26. The original BAG Methods explicitly identify "
            "the NlaIII 3′ CATG overhang and the two terminal LNA bases."
        ))

    product, _, _ = _round1_template()
    product.anneal("joined", [*parts, recipient], to="overhang", pair=(tip.name, cut_end.name),
                   unpaired=(recipient.name,), label="INFERRED — Adapter1 joined to recipient")
    product.junction("joined", tip.name, recipient.name, "Adapter1 3′OH joined to recipient 5′P")
    product.note("joined", "Local ligation junction. The extent of Klenow extension and the full gel-bound product are unassigned.")
    return cut, geometry, product


def bag_final_library() -> Construct:
    """Read-1-side order derived from the author-protocol oligo polarities.

    Adapter3's 3' arm equals Adapter2's 5' arm, and Adapter2's 3' arm equals
    Adapter1's 5' arm, so the P5-Adapter3 strand reads Adapter3, BC3, Adapter2,
    BC2/vt2, Adapter1, BC1/vt1 and then CATG. The article places the genomic
    four varietal bases two bases beyond CATG. The Tn5 end is unassigned here.
    """
    return Construct([
        Segment("P5", P5, "p5"),
        Segment("P5-Adapter3 spacer", P5_EXTENSION, "r1"),
        Segment("Adapter3 common arm", ADAPTER3_COMMON, "r1"),
        _ident("BAG barcode round 3", 6, BAG_BARCODE, "cbc"),
        Segment("round-3 2N stagger (3N family also printed)", "NN", placeholder=True),
        Segment("Adapter2 common arm", ADAPTER2_COMMON, "linker"),
        _ident("BAG barcode round 2", 6, BAG_BARCODE, "cbc"),
        _ident("varietal tag round 2", 4, BAG_VARIETAL, "umi"),
        Segment("Adapter1 common arm", ADAPTER1_COMMON, "linker"),
        _ident("BAG barcode round 1", 5, BAG_BARCODE, "cbc"),
        _ident("varietal tag round 1", 4, BAG_VARIETAL, "umi"),
        Segment("CATG NlaIII site", NLAIII_END),
        role("two template bases after CATG", length_bp=2),
        role("template-derived varietal bases", length_bp=4, molecular_feature=BAG_VARIETAL),
        role("remaining DNA- or RNA-derived insert"),
        role("Tn5 end, N7 index and P7 (Nextera adapter not printed in hybrid sources)"),
    ], name="hybrid BAG-seq library")

def bag_workflow() -> Workflow:
    captured = _scene("hybrid BAG", role("polyacrylamide gel matrix"),
                      role("5′-Acrydite random-TG DNA primer"),
                      role("5′-Acrydite poly(dT) RNA primer"),
                      role("single nucleus"))
    copies = _scene("gel-bound copies", role("Acrydite anchor"), GENOMIC,
                    role("Acrydite anchor"), TRANSCRIPT, role("TSO-derived NlaIII site"))
    cut = _scene("NlaIII-cleaved copies", role("Acrydite anchor"),
                 role("DNA- or RNA-derived copy"), role("CATG sticky end"))
    tagged = _scene("three-round tagged molecules", role("UP1"),
                    role("BAG barcode 1 + varietal tag 1"),
                    role("BAG barcode 2 + varietal tag 2"),
                    role("BAG barcode 3"), role("DNA- or RNA-derived copy"))
    final = bag_final_library()
    return _workflow(_scene("single nucleus", role("single sorted nucleus")), (
        ("Co-encapsulate at 85 °C and polymerize the hybrid BAG", captured,
         "Both 5′-Acrydite primers copolymerize into the gel; the lower denaturation temperature preserves RNA."),
        ("Reverse-transcribe RNA and Klenow-extend genomic DNA", copies,
         "Both copy types remain covalently gel-bound; the TSO supplies a double-stranded NlaIII site to cDNA."),
        ("Treat with Exonuclease I and RNase H", _scene("enzyme-treated copies", role("Acrydite anchor"),
                                                         role("DNA- or RNA-derived copy")),
         "Author protocol steps 17–19 (37 °C, 1.5 h, then washes); the protocol does not state the molecular targets."),
        ("Digest the bound copies with NlaIII (two sequential reactions)", cut,
         "Cleavage exposes the sticky end used by the first split-pool extension."),
        ("Ligation-extension tag, NaOH denaturation, Bst-extension tag, then split PCR", tagged,
         "Round 1 Adapter1 (Klenow exo− + Quick Ligase); NaOH/Brij-35 denaturation and neutralization; round 2 Adapter2 with Bst 2.0; "
         "150 µm filtration of fused BAGs; round 3 KAPA HiFi PCR with TG primer and Adapter3. The three rounds form a 17-nt BAG barcode."),
        ("Pool, AMPure-purify and tagment the amplicons", _scene("tagmented BAG amplicons", role("tag-bearing end"),
                                                       role("random Tn5 end")),
         "Two pooled 0.8× AMPure XP cleanups; ~1.5 ng amplicon is tagmented with Amplicon Tagment enzyme (55 °C, 5 min) and neutralized."),
        ("Add P5 and the N7 sample index by PCR", _scene("hybrid BAG-seq library", *tuple(final)),
         "P5-Adapter3 and a Nextera_N70x primer (10 cycles, Nextera PCR mix), then 0.8× AMPure XP. Paired-end 150-bp sequencing: the custom Read1-Adapter3 primer reads the tag-bearing end; the other read starts at a random tagmentation end."),
    ))

SPEC = SimpleNamespace(
    TITLE="Hybrid BAG-seq — joint single-nucleus DNA and RNA sequencing",
    NOTES="01_hybrid_bag_seq.html",
    SOURCE='Defining source: <a href="https://doi.org/10.1186/s13059-025-03790-5">Li et al., Genome Biology (2025)</a>; hybrid capture-primer sequences and split-pool chemistry are printed in the <a href="https://doi.org/10.17504/protocols.io.rm7vzqr92vx1/v1">linked author protocol</a>.',
    SUMMARY="Acrydite random-TG and poly(dT) primers copolymerized into one gel capture genomic DNA and RNA-derived cDNA from the same nucleus before three rounds of split-pool tagging.",
    CAVEAT=("The tag-bearing end is assembled from the author-protocol common arms; barcodes, varietal tags and the 2N stagger stay placeholders (a 3N round-3 family is also printed). "
            "INFERRED — the first-round adapter alignment and local ligation junction follow from the NlaIII overhang and printed Adapter1. "
            "The Read 1 order is derived from oligo polarity, not copied from a figure. The Tn5/N7/P7 end is a role because the Nextera adapter is not printed in the hybrid sources. "
            "The Exonuclease I/RNase H step is shown as performed, but its molecular targets are not stated by the protocol. N701 is a family representative. The older BAG capture primers differ from this hybrid version."),
    FINAL_LIBRARY=bag_final_library(),
    SEQ_PRIMERS=(sp.custom("Read 1", "Read1-Adapter3", CUSTOM_READ1_PRIMER,
                           "protocols.io rm7vzqr92vx1 v1 Primers and step 41"),),
    READ_LENGTHS={"Read 1": 150},
    ACQUIRED_ROLES=("Read 1",),
    SHOW_READ_CONTENT=False,
    READ_SPECS=(sp.read_spec("Read 1", 150, "BAG barcode 3, stagger, Adapter2, BAG barcode 2 + varietal tag 2, Adapter1, BAG barcode 1 + varietal tag 1, CATG, then template; article trims the first 80 bases after extracting barcode/varietal tags", "extract_then_include"),
                sp.read_spec("Read 2", 150, "random Tn5 end into template; Adapter1-derived GAGCGGACTCTGCG trimmed when present (primer not placed here)", "include"),
                sp.read_spec("Index 1 (i7)", None, "Nextera N70x sample index; acquisition length not stated in inspected sources", "undetermined"),
                sp.read_spec("Index 2 (i5)", None, "no i5 index in P5-Adapter3; acquisition not described", "undetermined")),
    FINAL_CAPTION="Tag-bearing end with source-printed common arms; Read 1 begins at BAG barcode round 3. The Tn5 end is a role.",
    SEQUENCING_INTRO="The custom Read1-Adapter3 primer (author protocol step 41) ends where BAG barcode round 3 begins. Read 2, from the random tagmentation end, and index reads are not placed in this model.",
    SEQUENCING_ENDING="NovaSeq 6000 paired-end 150-bp reads were used. Read 1 begins with an 80-base tag/adapter block containing the 17-nt BAG barcode and 12-nt varietal tag.",
    SEQUENCING_UNAVAILABLE=("Read 2 and the i7 index read start in the Nextera Tn5 end, whose adapter "
                            "sequence and read primers are not printed in the hybrid sources; they are not placed here."),
    workflow=bag_workflow,
    oligos=lambda: (f"5′-{BAG_DNA_CAPTURE_WRITTEN}-3′ — Acrydite random-TG DNA capture primer",
                             f"5′-{BAG_RNA_CAPTURE_WRITTEN}-3′ — Acrydite poly(dT) RNA capture primer",
                             f"5′-{HYBRID_TSO_WRITTEN}-3′ — hybrid template-switch oligo",
                             f"5′-{ROUND1_ADAPTER1_WRITTEN}-3′ — Adapter1-BC1-vt1-1 (author workbook)",
                             f"5′-{CUSTOM_READ1_PRIMER}-3′ — custom Read 1 primer (Read1-Adapter3; author protocol)",
                             f"5′-{P5_ADAPTER3}-3′ — final P5-Adapter3 PCR primer (author protocol)",
                             f"5′-{N701_PRIMER}-3′ — illustrative Nextera_N701 indexed PCR primer (author workbook)"),
)

def _bag_graph(spec):
    source = spec.SOURCE
    graph = ProtocolGraph(spec.TITLE, authority=source)
    nucleus = graph.input("nucleus", "single sorted nucleus containing genomic DNA and RNA",
                          MaterialKind.BIOLOGICAL,
                          state=_scene("single nucleus", role("genomic DNA"), role("RNA")),
                          primary=True)
    gel = graph.input("gel_condition", "hybrid-BAG polymerization and co-encapsulation condition",
                      MaterialKind.CONDITION)
    bag = graph.product("bag", "one nucleus co-encapsulated in a hybrid BAG",
                        MaterialKind.MOLECULAR,
                        state=_scene("hybrid BAG", role("polyacrylamide gel matrix"),
                                     role("Acrydite random-TG primer"),
                                     role("Acrydite poly(dT) primer"), role("single nucleus")))
    excluded = graph.product("excluded", "uncaptured nuclei or empty gels", MaterialKind.WASTE)
    graph.react("encapsulate", "Co-encapsulate and polymerize the hybrid BAG",
                StepKind.PARTITION,
                ((nucleus, InputRole.TEMPLATE), (gel, InputRole.CONDITION)),
                (bag, excluded), changes_molecule=False)
    graph.discard(excluded, "does not retain a one-nucleus hybrid gel particle")
    rt_primer = graph.input("rna_capture_primer", "Acrydite poly(dT) RNA capture primer",
                            MaterialKind.OLIGO, state=BAG_RNA_CAPTURE_WRITTEN)
    tso = graph.input("template_switch_oligo", "hybrid TSO carrying an NlaIII site",
                      MaterialKind.OLIGO, state=HYBRID_TSO_WRITTEN.replace("rG", "G"))
    rtase = graph.input("reverse_transcriptase", "Maxima H− reverse transcriptase (TSO added after 15 min; 42 °C 1 h)",
                        MaterialKind.CATALYST)
    rna_copy = graph.product("rna_copy", "gel-bound transcript cDNA",
                             MaterialKind.MOLECULAR, state=bag.state)
    graph.react("reverse_transcribe", "Reverse-transcribe gel-captured RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((bag, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (tso, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (rna_copy,))
    dna_primer = graph.input("dna_capture_primer", "Acrydite random-TG DNA capture primer",
                             MaterialKind.OLIGO, state=BAG_DNA_CAPTURE_WRITTEN)
    klenow = graph.input("klenow", "DNA polymerase I Large (Klenow) fragment added to the RT tube, 42 °C 30 min", MaterialKind.CATALYST)
    copies = graph.product("copies", "gel-bound genomic and transcript-derived copies",
                           MaterialKind.MOLECULAR, state=rna_copy.state)
    graph.react("copy_dna", "Klenow-extend genomic DNA in the same BAG",
                StepKind.EXTENSION,
                ((rna_copy, InputRole.TEMPLATE), (dna_primer, InputRole.STRUCTURAL),
                 (klenow, InputRole.CATALYST)), (copies,))
    exo = graph.input("exo_rnaseh", "Exonuclease I and RNase H (37 °C, 1.5 h)", MaterialKind.CATALYST)
    treated = graph.product("exo_treated", "Exo I/RNase H-treated gel-bound copies",
                            MaterialKind.MOLECULAR, state=copies.state)
    exo_waste = graph.product("exo_waste", "digestion products and released material removed by STOP-buffer washes (targets not stated)",
                              MaterialKind.WASTE)
    graph.react("exo_rnaseh_treat", "Treat BAGs with Exonuclease I and RNase H", StepKind.DIGESTION,
                ((copies, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (treated, exo_waste))
    graph.discard(exo_waste, "BAGs are centrifuged and washed with STOP-25/STOP-10; the protocol does not name the digested species")
    nla = graph.input("nlaiii", "NlaIII restriction endonuclease (two sequential reactions)", MaterialKind.CATALYST)
    cut_scene, ligation_geometry, joined_scene = _round1_ligation_scenes()
    cut = graph.product("cut", "NlaIII-cleaved gel-bound DNA and cDNA copies",
                        MaterialKind.MOLECULAR, state=cut_scene)
    graph.react("digest", "Digest gel-bound copies with NlaIII", StepKind.DIGESTION,
                ((treated, InputRole.TEMPLATE), (nla, InputRole.CATALYST)), (cut,))
    reviewed = ["nucleus", "gel_condition", "encapsulate", "rna_capture_primer",
                "template_switch_oligo",
                "reverse_transcriptase", "reverse_transcribe", "dna_capture_primer",
                "klenow", "copy_dna", "exo_rnaseh", "exo_rnaseh_treat", "nlaiii", "digest"]
    adapter = graph.input("round1_adapter", "Adapter1-BC1-vt1 (workbook member 1 shown)",
                          MaterialKind.ADAPTER, state=ROUND1_ADAPTER1_WRITTEN)
    enzyme = graph.input("round1_enzyme", "Klenow exo− and Quick Ligase", MaterialKind.CATALYST)
    tagged = graph.product("round1_product", "BAG-tagged molecules after round 1",
                           MaterialKind.MOLECULAR, state=joined_scene)
    graph.react("round1_ligation_extension", "Add first BAG tag by ligation-extension",
                StepKind.LIGATION,
                ((cut, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST)), (tagged,), geometry=ligation_geometry)
    naoh = graph.input("naoh_denaturation", "NaOH/Brij-35 denaturation (3 washes) then Tris/NaCl/EDTA/Tween neutralization",
                       MaterialKind.CONDITION)
    dna_parts = tagged.state.strands["joined"].segs
    retained = Scene()
    retained.strand("dna", dna_parts, label="INFERRED — gel-retained DNA-derived strand, local interval")
    retained.junction("dna", dna_parts[-2].name, dna_parts[-1].name,
                      "Prior Adapter1-to-recipient covalent bond")
    retained.strand("companions", [role("other gel-anchored copies, geometry unassigned")])
    single = graph.product(
        "denatured", "gel-anchored strands after alkaline denaturation", MaterialKind.MOLECULAR,
        state=retained, inferred=True)
    released = graph.product("released_strands", "non-covalently bound strands released by NaOH (inferred fate)",
                             MaterialKind.WASTE)
    graph.react("denature", "INFERRED strand allocation — Denature and neutralize before round 2",
                StepKind.STRAND_SEPARATION,
                ((tagged, InputRole.TEMPLATE), (naoh, InputRole.CONDITION)), (single, released),
                source="Author protocol rm7vzqr92vx1/v1, steps 29–30")
    graph.discard(released, "Supernatants are discarded after each NaOH wash; which strands leave is inferred from the covalent Acrydite anchor, not stated")
    adapter = graph.input("round2_adapter", "BAG barcode/varietal-tag adapter round 2",
                          MaterialKind.ADAPTER)
    enzyme = graph.input("round2_enzyme", "Bst 2.0 DNA polymerase", MaterialKind.CATALYST)
    current = graph.product(
        "round2_product", "BAG-tagged molecules after round 2", MaterialKind.MOLECULAR,
        state=_scene("two-round tagged strands", role("DNA- or RNA-derived copy"),
                     role("first-round BAG tag"), role("second-round BAG tag")))
    graph.react("round2_linear_extension", "Add second BAG tag by hybridization and Bst extension",
                StepKind.EXTENSION,
                ((single, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST)), (current,))
    reviewed.extend(("round1_adapter", "round1_enzyme", "round1_ligation_extension",
                     "naoh_denaturation", "denature", "round2_adapter", "round2_enzyme",
                     "round2_linear_extension"))
    strainer = graph.input("strainer", "150 µm PluriStrainer filtration", MaterialKind.SELECTION)
    filtered = graph.product("filtered", "unfused BAGs carrying two-round tags", MaterialKind.MOLECULAR,
                             state=current.state)
    fused = graph.product("fused_bags", "fused BAGs retained by the strainer", MaterialKind.WASTE)
    graph.react("filter_bags", "Filter out fused BAGs before round 3", StepKind.SELECTION,
                ((current, InputRole.TEMPLATE), (strainer, InputRole.SELECTION)), (filtered, fused))
    graph.discard(fused, "retained on the 150 µm strainer")
    reviewed.extend(("strainer", "filter_bags"))
    current = filtered
    round3_f = graph.input("round3_forward", "TG primer (TGTGTTGGGTGTGTTT*G*G; UP1)",
                           MaterialKind.OLIGO, state=ROUND3_TG_PRIMER)
    round3_r = graph.input("round3_reverse", "Adapter3-BC3-Adapter2-Z (2N member 1 shown)",
                           MaterialKind.OLIGO, state=ROUND3_ADAPTER3_EXAMPLE)
    polymerase = graph.input("round3_polymerase", "KAPA HiFi master mix, 10 cycles",
                             MaterialKind.CATALYST)
    round3_source = "Hybrid BAG-seq author protocol v1, steps 34–35."
    dilution_water = graph.input("round3_water", "Water for the shared TG primer/BAG mix",
                                 MaterialKind.CONDITION, source=round3_source)
    primer_pool = graph.product("round3_tg_pool", "Shared suspension of washed BAGs and TG primer",
                                MaterialKind.MOLECULAR, state=current.state)
    graph.react("prepare_round3_tg_pool", "Mix the washed BAG suspension with TG primer",
                StepKind.GENERIC, ((current, InputRole.TEMPLATE), (round3_f, InputRole.STRUCTURAL),
                                   (dilution_water, InputRole.CONDITION)), (primer_pool,),
                changes_molecule=False, source=round3_source)
    well = graph.product("round3_well_input", "9 µL TG primer/BAG suspension in one well",
                         MaterialKind.MOLECULAR, state=primer_pool.state)
    other_wells = graph.product("round3_other_tg_fractions", "Other TG primer/BAG fractions",
                                MaterialKind.MOLECULAR, state=primer_pool.state)
    graph.react("allocate_round3_tg_pool", "Allocate the TG primer/BAG suspension to round 3 wells",
                StepKind.SPLIT, ((primer_pool, InputRole.TEMPLATE),), (well, other_wells),
                changes_molecule=False, source=round3_source)
    graph.mark_terminal(Terminal(other_wells.id, Disposition.UNRESOLVED,
                                 "The other wells are represented later by their parallel PCR products."))
    graph.declare_reviewed_scope(("round3_water", "prepare_round3_tg_pool",
                                  "allocate_round3_tg_pool"), round3_source)
    amplified = graph.product("amplified", "three-round BAG-tagged amplicons",
                              MaterialKind.MOLECULAR, state=well.state)
    graph.react("round3_pcr", "Add the third BAG barcode by split PCR", StepKind.PCR,
                ((well, InputRole.TEMPLATE), (round3_f, InputRole.STRUCTURAL),
                 (round3_r, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    well.state, reason="TG primer arrives with the BAG suspension, while Adapter3 is "
                                       "added separately to this well. Complete contacts on the two-round "
                                       "tagged strands remain unassigned."))
    current = amplified
    workup_source = "Hybrid BAG-seq author protocol v1, steps 36.1–36.2."
    column_peers = graph.input("column_peers", "PCR products from seven other wells in this column",
                               MaterialKind.MOLECULAR, source=workup_source)
    column_pool = graph.product("column_pool", "Pooled PCR products from eight wells",
                                MaterialKind.MOLECULAR, state=current.state)
    graph.react("column_pooling", "Pool eight PCR wells from the represented column", StepKind.POOL,
                ((current, InputRole.TEMPLATE), (column_peers, InputRole.TEMPLATE)), (column_pool,),
                changes_molecule=False, source=workup_source)
    beads = graph.input("round3_cleanup_beads", "AMPure XP for the two cleanup stages",
                        MaterialKind.SELECTION, source=workup_source)

    def recover_amplicons(key, title, pool):
        eluate = graph.product(key + "_eluate", title, MaterialKind.MOLECULAR, state=pool.state)
        unbound = graph.product(key + "_unbound", "Bead-cleanup supernatant and washes",
                                MaterialKind.WASTE)
        graph.react(key + "_cleanup", "Recover " + title.lower() + " with 0.8× AMPure XP",
                    StepKind.CLEANUP,
                    ((pool, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (eluate, unbound),
                    source=workup_source)
        graph.discard(unbound, "Physical bead-cleanup fractions.")
        return eluate

    column_eluate = recover_amplicons("column", "Represented column eluate", column_pool)
    peer_columns = tuple(
        graph.input(f"cleaned_column_{column}", f"Aliquot from independently cleaned column {column}",
                    MaterialKind.MOLECULAR, source=workup_source)
        for column in range(2, 13)
    )
    first_tube_pool = graph.product("tube_pool", "Six-column pool in tube 1",
                                    MaterialKind.MOLECULAR, state=column_eluate.state)
    graph.react("tube_pooling", "Combine six cleaned column aliquots in tube 1", StepKind.POOL,
                tuple((column, InputRole.TEMPLATE) for column in (column_eluate, *peer_columns[:5])),
                (first_tube_pool,), changes_molecule=False, source=workup_source)
    second_tube_pool = graph.product("second_tube_pool", "Six-column pool in tube 2",
                                     MaterialKind.MOLECULAR)
    graph.react("second_tube_pooling", "Combine six cleaned column aliquots in tube 2", StepKind.POOL,
                tuple((column, InputRole.TEMPLATE) for column in peer_columns[5:]), (second_tube_pool,),
                changes_molecule=False, source=workup_source)
    first_eluate = recover_amplicons("tube", "Tube 1 eluate", first_tube_pool)
    second_eluate = recover_amplicons("second_tube", "Tube 2 eluate", second_tube_pool)
    purified = graph.product("purified", "Combined amplicons from both second-cleanup tubes",
                             MaterialKind.MOLECULAR, state=first_eluate.state)
    graph.react("pool_clean_eluates", "Combine the two cleaned eluates", StepKind.POOL,
                ((first_eluate, InputRole.TEMPLATE), (second_eluate, InputRole.TEMPLATE)), (purified,),
                changes_molecule=False, source=workup_source)
    graph.declare_reviewed_scope((
        "column_peers", "column_pooling", "round3_cleanup_beads", "column_cleanup",
        *(column.id for column in peer_columns), "tube_pooling", "second_tube_pooling",
        "tube_cleanup", "second_tube_cleanup", "pool_clean_eluates",
    ), workup_source)
    mass_source = "Hybrid BAG-seq author protocol v1, steps 37 and 38.1."
    qc_aliquot = graph.product("bioanalyzer_sample", "Analytical sample from the cleaned PCR pool",
                               MaterialKind.QC)
    prep_stock = graph.product("tagmentation_stock", "Pool retained for tagmentation",
                               MaterialKind.MOLECULAR,state=purified.state)
    graph.react("allocate_bioanalyzer", "Withdraw a Bioanalyzer aliquot from the purified pool",
                StepKind.SPLIT,((purified,InputRole.TEMPLATE),),(qc_aliquot,prep_stock),
                changes_molecule=False,source=mass_source)
    chip = graph.input("bioanalyzer_chip", "Agilent High Sensitivity DNA chip",
                       MaterialKind.CONDITION)
    qc_result = graph.product("bioanalyzer_result", "Assayed pool aliquot", MaterialKind.QC)
    concentration = graph.product("pre_tagment_concentration", "Measured DNA concentration",
                                  MaterialKind.CONDITION)
    graph.react("measure_pre_tagment", "Quantify the purified pool on the Bioanalyzer",
                StepKind.GENERIC,((qc_aliquot,InputRole.TEMPLATE),(chip,InputRole.CONDITION)),
                (qc_result,concentration),changes_molecule=False,source=mass_source)
    graph.mark_terminal(Terminal(qc_result.id,Disposition.QC,"Analytical quantification sample."))
    tagment_input = graph.product("tagment_input", "Approximately 1.5 ng from the purified pool",
                                  MaterialKind.MOLECULAR,state=prep_stock.state)
    remainder = graph.product("tagmentation_stock_remainder", "Untransferred purified amplicon stock",
                              MaterialKind.MOLECULAR,state=prep_stock.state)
    graph.react("allocate_tagment_input", "Select the reported DNA mass using the concentration estimate",
                StepKind.SAMPLING,((prep_stock,InputRole.TEMPLATE),(concentration,InputRole.CONDITION)),
                (tagment_input,remainder),changes_molecule=False,source=mass_source)
    graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,"Its later fate is unassigned."))
    graph.declare_reviewed_scope((chip.id,"allocate_bioanalyzer","measure_pre_tagment","allocate_tagment_input"),mass_source)
    transposome = graph.input("transposome", "Amplicon Tagment enzyme in Nextera TD buffer (55 °C, 5 min)", MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Tn5 transposase (Nextera XT kit)", MaterialKind.CATALYST)
    tagmented = graph.product("tagmented", "tagmented BAG-tagged amplicons", MaterialKind.MOLECULAR,
                              state=_scene("tagmented precursor", role("retained round-3 Adapter3-bearing end"),
                                           role("opposite Tn5-derived end and gaps unassigned")))
    waste = graph.product("tn5_waste", "fragments lacking the tag-bearing end (candidate nonamplifying class)",
                          MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment ~1.5 ng pooled amplicons",
                StepKind.TAGMENTATION,
                ((tagment_input, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagmented, waste))
    neutralizer = graph.input("tagment_neutralizer", "Nextera Neutralization Buffer",
                              MaterialKind.CONDITION)
    neutralized = graph.product("neutralized_tagmented", "Neutralized Tn5 fragment mixture",
                                MaterialKind.MOLECULAR,state=tagmented.state)
    graph.react("neutralize_tagmentation", "Neutralize the tagmentation mixture before index PCR",
                StepKind.QUENCHING,((tagmented,InputRole.TEMPLATE),(waste,InputRole.TEMPLATE),
                                    (neutralizer,InputRole.CONDITION)),
                (neutralized,),changes_molecule=False)
    landing = Scene()
    adapter_site = Segment("Adapter3 reverse complement", revcomp(ADAPTER3_COMMON), inferred=True)
    landing.strand("retained candidate strand", [role("tagged fragment continues"), adapter_site])
    landing.anneal("P5-Adapter3", [Segment("P5 spacer and platform arm", P5_ADAPTER3[:-len(ADAPTER3_COMMON)]),
                                  Segment("Adapter3 contact", ADAPTER3_COMMON)],
                   to="retained candidate strand",
                   pair=("Adapter3 contact", adapter_site.name),
                   unpaired=("P5 spacer and platform arm",))
    graph.annotate(DetailView(neutralized.id, "Conditional P5-Adapter3 contact before index PCR",
                            "INFERRED — the common Adapter3 arm is retained in this selected class. "
                            "The view checks that paired interval; the Tn5/N70x end remains unassigned.",
                            state=landing))
    p5_primer = graph.input("p5_adapter3", "P5-Adapter3 final PCR primer", MaterialKind.OLIGO,
                            state=P5_ADAPTER3)
    n7_primer = graph.input("n7_primer", "Nextera N70x indexed final PCR primer (N701 representative)", MaterialKind.OLIGO,
                            state=N701_PRIMER)
    index_source = "Hybrid BAG-seq author protocol v1, steps 38.3–38.4."
    final_mix = graph.input("final_polymerase", "Nextera PCR mix", MaterialKind.MOLECULAR,
                            source=index_source)
    final_polymerase = graph.product("final_pcr_enzyme", "Polymerase in the Nextera PCR mix",
                                     MaterialKind.CATALYST)
    final_mix_other = graph.product("final_pcr_mix_other", "Other constituents of the same Nextera mix",
                                    MaterialKind.MOLECULAR)
    graph.react("final_pcr_mix_roles", "Identify co-present Nextera PCR mix contributions",
                StepKind.GENERIC, ((final_mix, InputRole.TEMPLATE),), (final_polymerase, final_mix_other),
                changes_molecule=False, source=index_source)
    final_water = graph.input("final_pcr_water", "Water added separately to the neutralized preparation",
                              MaterialKind.CONDITION, source=index_source)
    final_program = graph.input("final_pcr_program", "Source 10-cycle 95/55/72 °C indexing program",
                                MaterialKind.CONDITION, source=index_source)
    graph.declare_reviewed_scope(("final_pcr_mix_roles", final_water.id, final_program.id), index_source)
    pcr_product = graph.product("index_pcr_product", "indexed PCR product", MaterialKind.MOLECULAR,
                                state=spec.FINAL_LIBRARY)
    graph.react("index_pcr", "Add P5 and the N7 sample index by PCR", StepKind.PCR,
                ((neutralized, InputRole.TEMPLATE),
                 (p5_primer, InputRole.STRUCTURAL),
                 (n7_primer, InputRole.STRUCTURAL), (final_polymerase, InputRole.CATALYST),
                 (final_mix_other, InputRole.STRUCTURAL), (final_water, InputRole.CONDITION),
                 (final_program, InputRole.CONDITION)),
                (pcr_product,), source=index_source, geometry=PCRGeometry.unavailable(
                    neutralized.state, reason="The input is the neutralized tagmentation mixture from pooled "
                                               "third-round PCR products. A selected retained Adapter3 arm gives the "
                                               "conditional P5 contact shown separately. Native fragment termini and "
                                               "the opposing N70x register remain open."))
    final_beads = graph.input("ampure_final", "0.8× AMPure XP cleanup", MaterialKind.SELECTION)
    library = graph.product("library", "hybrid BAG-seq library", MaterialKind.LIBRARY,
                            state=spec.FINAL_LIBRARY)
    final_unbound = graph.product("final_unbound", "primers and short products not bound at 0.8×", MaterialKind.WASTE)
    graph.react("cleanup_final", "Purify the indexed library with 0.8× AMPure XP", StepKind.CLEANUP,
                ((pcr_product, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)), (library, final_unbound))
    graph.discard(final_unbound, "removed with the bead supernatant")
    graph.sequence(library, SequencingPlan(library=spec.FINAL_LIBRARY, primers=tuple(spec.SEQ_PRIMERS),
                                           acquired_roles=spec.ACQUIRED_ROLES,
                                           read_lengths=spec.READ_LENGTHS))
    reviewed.extend(("round3_forward", "round3_reverse", "round3_polymerase", "round3_pcr",
                     "transposome", "tn5", "tagment", "tagment_neutralizer", "neutralize_tagmentation", "p5_adapter3", "n7_primer",
                     "final_polymerase", "index_pcr", "ampure_final", "cleanup_final", "library"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()

def protocol_graph():
    return _bag_graph(SPEC)

SPEC.protocol_graph = protocol_graph
