"""Construct model for the custom-Nextera itChIP-seq library."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Row, Scene, Segment, complement_segments, duplex_rows, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_model import role
from protocol_handoff import declare_input_origin
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind)

# Verbatim representative oligos from Ai et al., Supplementary Table 1.
SOURCE_T5_1 = "TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG"
SOURCE_T7_1 = "GTCTCGTGGGCTCGGCTGTCCCTGTCCCGAGTAATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG"
SOURCE_I5_N501 = "AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTC"
SOURCE_I7_N701 = "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGG"

CONNECTOR_A = "TCGTCGGCAGCGTCTCCACGC"
CONNECTOR_B = "GTCTCGTGGGCTCGGCTGTCCCTGTCC"
T5_BARCODE = "TATAGCCT"
T7_BARCODE = "CGAGTAAT"
ME_A_SPACER = "GCGATCGAGGACGGC"
ME_B_SPACER = "CACCGTCTCCGCCTC"
EXTENDED_ME_A = ME_A_SPACER + nx.ME
EXTENDED_ME_B = ME_B_SPACER + nx.ME
COMMON_ANNEALING = nx.ME_RC
I5_OLIGO_INDEX = "TAGATCGC"
I7_OLIGO_INDEX = "TCGCCTTA"


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def t5_segments() -> list[Segment]:
    return [seg("connector A", CONNECTOR_A, "s5"),
            seg("T5 barcode", T5_BARCODE, "cbc",
                feature=feature("cell_t5", "cell_barcode", "combinatorial", group="cell_id", part="T5")),
            seg("ME-A spacer", ME_A_SPACER, "r1"),
            seg("ME", nx.ME, "me")]


def t7_segments() -> list[Segment]:
    return [seg("connector B", CONNECTOR_B, "s7"),
            seg("T7 barcode", T7_BARCODE, "cbc",
                feature=feature("cell_t7", "cell_barcode", "combinatorial", group="cell_id", part="T7")),
            seg("ME-B spacer", ME_B_SPACER, "r2"),
            seg("ME", nx.ME, "me")]


def loaded_end_scene(which: str) -> Scene:
    """Representative transferred strand paired to the phosphorylated ME strand."""
    if which not in ("T5", "T7"):
        raise ValueError("which must be 'T5' or 'T7'")
    transferred = t5_segments() if which == "T5" else t7_segments()
    common = [seg("ME'", COMMON_ANNEALING, "me")]
    sc = Scene()
    sc.strand("transferred", transferred, label=f"{which}-1 oligo")
    sc.anneal("non-transferred", common, to="transferred",
              pair=("ME'", "ME"), label="common annealing primer", mod5="p")
    sc.mark("transferred", f"{which} barcode", "cell barcode")
    return sc


PCR_I5 = feature("sample_i5", "sample_index", "whitelist", whitelist="published Nextera PCR index set")
PCR_I7 = feature("sample_i7", "sample_index", "whitelist", whitelist="published Nextera PCR index set")


def indexed_p5_segments() -> list[Segment]:
    return [seg("P5", il.P5, "p5"), seg("i5", I5_OLIGO_INDEX, "cbc", feature=PCR_I5),
            seg("s5", nx.S5, "s5")]


def indexed_p7_segments() -> list[Segment]:
    return [seg("P7", il.P7, "p7"), seg("i7 oligo", I7_OLIGO_INDEX, "cbc", feature=PCR_I7),
            seg("s7", nx.S7, "s7")]


def gap_filled_fragment() -> Construct:
    """A heterotypic T5--T7 product after the tagmentation gaps are filled."""
    right = complement_segments(t7_segments(), suffix="'")
    return Construct([*t5_segments(),
                      seg("immunoprecipitated DNA", "XXXXXXXX...XXXXXXXX",
                          placeholder=True),
                      *right], name="gap-filled T5--T7 fragment")


def final_library() -> Construct:
    """PCR-completed custom-Nextera library, top strand 5' to 3'."""
    right = complement_segments(t7_segments(), suffix="'")
    return Construct([
        seg("P5", il.P5, "p5"),
        seg("i5", I5_OLIGO_INDEX, "cbc",
            feature=PCR_I5),
        *t5_segments(),
        seg("immunoprecipitated DNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        *right,
        seg("i7", revcomp(I7_OLIGO_INDEX), "cbc",
            feature=PCR_I7),
        seg("P7'", il.P7_RC, "p7"),
    ], name="itChIP-seq custom-Nextera library")


SEQ_PRIMERS = [
    sp.custom("Read 1", "itChIP Read 1", EXTENDED_ME_A,
              "Ai et al. Supplementary Table 1"),
    sp.custom("Index 1 (i7)", "itChIP Index 1", revcomp(EXTENDED_ME_B),
              "Ai et al. Supplementary Table 1"),
    sp.custom("Index 2 (i5)", "grafted P5", il.P5,
              "Ai et al. Supplementary Table 1"),
    sp.custom("Read 2", "itChIP Read 2", EXTENDED_ME_B,
              "Ai et al. Supplementary Table 1"),
]
READ_LENGTHS = {"Read 1": 69, "Index 1 (i7)": 43, "Index 2 (i5)": 37, "Read 2": 69}
BENCH = "Ai et al., Protocol Exchange pex-555 v1, single-cell custom Nextera steps 26–29"
TABLE_1 = "Ai et al. 2019 Supplementary Table 1 (MOESM3), Custom primer sheet"


def _validate_model() -> None:
    if CONNECTOR_A[:len(nx.S5)] != nx.S5 or CONNECTOR_B[:len(nx.S7)] != nx.S7:
        raise ValueError("itChIP connectors no longer begin with canonical s5/s7")
    if EXTENDED_ME_A[-len(nx.ME):] != nx.ME or EXTENDED_ME_B[-len(nx.ME):] != nx.ME:
        raise ValueError("extended mosaic ends no longer terminate in canonical ME")
    if "".join(s.top for s in t5_segments()) != SOURCE_T5_1:
        raise ValueError("assembled T5-1 differs from Supplementary Table 1")
    if "".join(s.top for s in t7_segments()) != SOURCE_T7_1:
        raise ValueError("assembled T7-1 differs from Supplementary Table 1")
    if "".join(s.top for s in indexed_p5_segments()) != SOURCE_I5_N501:
        raise ValueError("assembled i5-N501 differs from Supplementary Table 1")
    if "".join(s.top for s in indexed_p7_segments()) != SOURCE_I7_N701:
        raise ValueError("assembled i7-N701 differs from Supplementary Table 1")
    loaded_end_scene("T5").rows()
    loaded_end_scene("T7").rows()
    Scene.duplex(list(gap_filled_fragment())).rows()
    Scene.duplex(list(final_library())).rows()
    problems = sp.verify(final_library(), SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid itChIP sequencing layout: " + "; ".join(problems))


_validate_model()


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/s41556-019-0383-5"
    graph = ProtocolGraph("itChIP-seq", authority=source)
    chromatin = graph.input("chromatin", "opened chromatin in first-round wells",
                            MaterialKind.BIOLOGICAL, primary=True)
    transposomes = graph.input("barcoded_transposomes", "paired T5/T7 barcoded Tn5 ends",
                               MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagged = graph.product("tagged_chromatin", "T5/T7-tagged chromatin",
                           MaterialKind.MOLECULAR)
    tagmentation_waste = graph.product("tagmentation_waste",
                                       "candidate non-library tagmentation products", MaterialKind.MOLECULAR)
    graph.react("tagmentation", "Tagment opened chromatin with one T5/T7 pair per well",
                StepKind.TAGMENTATION,
                ((chromatin, InputRole.TEMPLATE), (transposomes, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged, tagmentation_waste))
    graph.mark_terminal(Terminal(tagmentation_waste.id, Disposition.UNRESOLVED, "Amplification eligibility does not demonstrate physical discard of candidate insertion products."))
    antibody = graph.input("antibody", "ChIP antibody", MaterialKind.SELECTION)
    selected = graph.product("selected_chromatin", "immunoprecipitated tagged chromatin",
                             MaterialKind.MOLECULAR)
    unselected = graph.product("unselected_chromatin", "unselected chromatin",
                               MaterialKind.WASTE)
    graph.react("chip", "Pool, release chromatin and immunoprecipitate the target",
                StepKind.AFFINITY_CAPTURE,
                ((tagged, InputRole.TEMPLATE), (antibody, InputRole.SELECTION)),
                (selected, unselected))
    graph.discard(unselected, "chromatin not retained by immunoprecipitation is washed away")
    polymerase = graph.input("polymerase", "2× KAPA master mix for gap fill and PCR",
                             MaterialKind.CATALYST, source=BENCH)
    filled = graph.product("gap_filled", "gap-filled heterotypic T5/T7 fragments",
                           MaterialKind.MOLECULAR, state=gap_filled_fragment())
    graph.react("gap_fill", "Fill the transposase-generated gaps (initial 72 °C, 5 min hold)", StepKind.EXTENSION,
                ((selected, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST)), (filled,), source=BENCH)
    i5 = graph.input("i5_primer", "i5-N501 PCR primer (representative)", MaterialKind.OLIGO,
                     state=Construct(indexed_p5_segments()), source=TABLE_1)
    i7 = graph.input("i7_primer", "i7-N701 PCR primer (representative)", MaterialKind.OLIGO,
                     state=Construct(indexed_p7_segments()), source=TABLE_1)
    final = final_library()
    amplified = graph.product("amplified", "indexed PCR product before cleanup",
                              MaterialKind.MOLECULAR, state=final)
    graph.react("library_pcr", "Amplify with one i5 and one i7 primer (18–20 cycles)",
                StepKind.PCR,
                ((filled, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                 (i7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.exact(
                    filled.state,
                    PCRPrimer("i5-N501", SOURCE_I5_N501, len(nx.S5)),
                    PCRPrimer("i7-N701", SOURCE_I7_N701, len(nx.S7)),
                    statement="The published index primers bind the complementary S5 and S7 "
                              "sites on the gap-filled T5/T7 fragment.",
                    amplicon_id="amplified"),
                source=BENCH + "; " + TABLE_1, relations=(MolecularRelation.PCR_PRODUCT,))
    beads = graph.input("ampure", "AMPure XP for 1× cleanup and two 0.5× size-selection stages",
                        MaterialKind.SELECTION, source=BENCH)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final)
    discarded = graph.product("size_selection_loss", "PCR carryover and fragments outside 200–1000 bp",
                              MaterialKind.WASTE)
    graph.react("size_selection", "Clean up and select 200–1000 bp products", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (library, discarded), changes_molecule=False, source=BENCH)
    graph.discard(discarded, "PCR carryover and out-of-range fragments are removed by bead cleanup")
    sequencing_source = BENCH + "; DOI 10.21203/rs.2.11366/v1, p. 9, steps 28–29"
    qc = graph.product("library_qpcr_sample", "qPCR concentration sample",
                       MaterialKind.QC, state=library.state)
    sequencing_stock = graph.product("library_for_loading", "Retained itChIP sequencing stock",
                                      MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_loading_qc", "Take a library qPCR sample before lane loading",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qc, sequencing_stock),
                changes_molecule=False, source=sequencing_source)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Analytical library quantification."))
    phix = graph.input("phix", "PhiX sequencing control library", MaterialKind.LIBRARY,
                       source=sequencing_source)
    balance_state = Scene()
    balance_state.strand("connector A interval", (
        role("Connector A replaced by a randomized 21-base region", length_bp=21),
    ), label="Diversity stock, partial interval A")
    balance_state.strand("connector B interval", (
        role("Connector B replaced by a randomized 27-base region", length_bp=27),
    ), label="Same diversity stock, partial interval B")
    balance_control = graph.input("base_diversity_stock",
                                  "Study-prepared base-diversity library with randomized connector regions",
                                  MaterialKind.LIBRARY, state=balance_state, source=sequencing_source)
    declare_input_origin(
        graph, balance_control, stage="Completed randomized-connector library for the custom Nextera lane",
        title="Ai et al., ItChIP-simultaneous indexing and tagmentation",
        url="https://protocolexchange.researchsquare.com/article/pex-555/v1.pdf",
        version="Protocol Exchange version 1 (10.21203/rs.2.11366/v1)",
        source="Custom single-cell Nextera sequencing, step 29",
        limitation="Step 29 establishes both randomized connector widths; the stock preparation, "
                   "remaining polymer structure, and individual sequences remain unassigned.",
    )
    selected_rows = duplex_rows(
        sequencing_stock.state, label="Selected itChIP library duplex",
        unpaired=tuple(p.name + "'" for p in sequencing_stock.state if p.is_role_token()))
    control_rows = (
        Row(chunks=[("Independent PhiX sequencing control library", None, False)]),
        *balance_control.state.rows(),
    )
    loaded = graph.product("lane_stock", "Custom Nextera sequencing pool with both control libraries",
                           MaterialKind.LIBRARY, state=(*selected_rows, *control_rows))
    graph.react("pool_with_controls", "Add the PhiX and base-diversity control libraries for sequencing",
                StepKind.POOL, ((sequencing_stock, InputRole.TEMPLATE), (phix, InputRole.TEMPLATE),
                                (balance_control, InputRole.TEMPLATE)),
                (loaded,), changes_molecule=False, source=sequencing_source)
    graph.declare_reviewed_scope(("allocate_loading_qc", phix.id, balance_control.id, "pool_with_controls", loaded.id),
                                 sequencing_source)
    graph.sequence(loaded, SequencingPlan(
        library=sequencing_stock.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS), read_lengths=READ_LENGTHS,
        read_length_basis="recommended",
        limitation="Protocol Exchange step 29 gives this custom HiSeq 2500 recipe for the "
                   "single-cell Nextera route.",
        read_uses={"Read 1": "include", "Index 1 (i7)": "extract",
                   "Index 2 (i5)": "extract", "Read 2": "include"}))
    graph.declare_reviewed_scope((
        "chromatin", "barcoded_transposomes", "tn5", "tagmentation", "antibody",
        "chip", "polymerase", "gap_fill", "i5_primer", "i7_primer",
        "library_pcr", "ampure", "size_selection", "library"), source)
    return graph.require_publishable()
