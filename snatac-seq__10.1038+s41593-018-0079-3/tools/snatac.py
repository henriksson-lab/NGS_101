"""Molecular model for snATAC-seq (Preissl et al. 2018)."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, MolecularState, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
import illumina as il
import nextera as nx
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer
from protocol_handoff import declare_input_origin
from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind, MolecularRelation,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            StepKind, Terminal)


# Constant portions of the two barcoded transposons, Supplementary Table 5.
P5_LINKER = "TCCACGC"
P7_LINKER = "CTGTCCCTGTCC"
READ1_SITE = "GCGATCGAGGACGGC"
READ2_SITE = "CACCGTCTCCGCCTC"
BARCODE_LEN = 8
P5_BARCODES = 8
P7_BARCODES = 12
PCR_INDEX_LEN = 8

PMENTS = nx.ME_RC
READ1_PRIMER = READ1_SITE + nx.ME
READ2_PRIMER = READ2_SITE + nx.ME
INDEX1_PRIMER = revcomp(READ2_PRIMER)

# Representative verbatim rows retained for the small transcription test.
P5_1 = "TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG"
P7_1 = "GTCTCGTGGGCTCGGCTGTCCCTGTCCCGAGTAATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG"
N701 = "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGG"
S502 = "AATGATACGGCGACCACCGAGATCTACACCTCTCTATTCGTCGGCAGCGTC"
P5_1_BARCODE = "TATAGCCT"
P7_1_BARCODE = "CGAGTAAT"
N701_ORDERED_INDEX = "TCGCCTTA"
S502_INDEX = "CTCTCTAT"


def _seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def barcode(name: str, value: str | None, letter: str) -> Segment:
    """A real or placeholder barcode whose required length is enforced here."""
    seq = letter * BARCODE_LEN if value is None else value
    if len(seq) != BARCODE_LEN:
        raise ValueError(f"{name} must be {BARCODE_LEN} nt")
    role = "cell_barcode" if name in ("p5 barcode", "p7 barcode") else "cell_barcode"
    part = name.replace(" barcode", "")
    return _seg(name, seq, "cbc", placeholder=value is None,
                feature=feature(f"cell_{part.replace(' ', '_')}", role, "combinatorial",
                                group="cell_id", part=part))


def p5_transposon(value: str | None = None) -> list[Segment]:
    return [_seg("s5", nx.S5, "s5"), _seg("p5 linker", P5_LINKER, "r2"),
            barcode("p5 barcode", value, "A"), _seg("Read 1 site", READ1_SITE, "r1"),
            _seg("ME", nx.ME, "me")]


def p7_transposon(value: str | None = None) -> list[Segment]:
    return [_seg("s7", nx.S7, "s7"), _seg("p7 linker", P7_LINKER, "r3"),
            barcode("p7 barcode", value, "B"), _seg("Read 2 site", READ2_SITE, "r1"),
            _seg("ME", nx.ME, "me")]


def tagged_fragment() -> Construct:
    """The amplifiable A...B tagmentation product after its 9-nt gaps are filled."""
    right = p7_transposon()
    return Construct([
        *p5_transposon(),
        _seg("genomic insert", "XXXXXXXX...XXXXXXXX", placeholder=True),
        *[Segment(s.name + "'", revcomp(s.top) if not s.placeholder else s.top.lower(),
                  s.tag, s.placeholder, feature=s.feature) for s in reversed(right)],
    ], name="gap-filled snATAC fragment")


SEQ_PRIMERS = (
    sp.custom("Read 1", "snATAC Read 1", READ1_PRIMER,
              "Preissl et al. Supplementary Table 5"),
    sp.custom("Index 1 (i7)", "snATAC Index 1", INDEX1_PRIMER,
              "Preissl et al. Supplementary Table 5"),
    sp.custom("Index 2 (i5)", "flow-cell P5 oligo", il.P5,
              "HiSeq 2500 forward-strand index workflow",
              "No separate Index 2 sequencing primer is listed."),
    sp.custom("Read 2", "snATAC Read 2", READ2_PRIMER,
              "Preissl et al. Supplementary Table 5"),
)


PCR_I5 = feature("cell_i5", "cell_barcode", "combinatorial", group="cell_id", part="i5")
PCR_I7 = feature("cell_i7", "cell_barcode", "combinatorial", group="cell_id", part="i7")


def final_library() -> Construct:
    """Dual-PCR-indexed, dual-transposon-indexed snATAC library.

    The B-side sequence is generated from the ordered p7 oligo rather than retyped.
    Primer placement is validated here so no caller can obtain an unsequenceable model.
    """
    tagged = tagged_fragment()
    con = Construct([
        _seg("P5", il.P5, "p5"),
        _seg("i5", "N" * PCR_INDEX_LEN, "cbc", placeholder=True,
             feature=PCR_I5),
        *tagged.segments,
        _seg("i7 read", "N" * PCR_INDEX_LEN, "cbc", placeholder=True,
             feature=PCR_I7),
        _seg("P7'", il.P7_RC, "p7"),
    ], name="snATAC-seq library")
    errors = sp.verify(con, SEQ_PRIMERS)
    if errors:
        raise ValueError("invalid snATAC library: " + "; ".join(errors))
    return con


def p5_index_primer(value: str | None = None) -> list[Segment]:
    idx = barcode("i5", value, "N")
    idx.feature = PCR_I5
    return [_seg("P5", il.P5, "p5"), idx,
            _seg("s5", nx.S5, "s5")]


def p7_index_primer(value: str | None = None) -> list[Segment]:
    idx = barcode("i7 as ordered", value, "N")
    idx.feature = PCR_I7
    return [_seg("P7", il.P7, "p7"),
            idx,
            _seg("s7", nx.S7, "s7")]


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1038/s41593-018-0079-3"
    graph=ProtocolGraph("snATAC-seq",authority=source)
    nuclei=graph.input("nuclei","isolated nuclei",MaterialKind.BIOLOGICAL,primary=True)
    well_a=graph.product("tagment_well_a","representative tagmentation well A nuclei",
                         MaterialKind.BIOLOGICAL)
    well_b=graph.product("tagment_well_b","representative tagmentation well B nuclei",
                         MaterialKind.BIOLOGICAL)
    graph.react("tagment_split","Split nuclei across indexed tagmentation wells",StepKind.SPLIT,
                ((nuclei,InputRole.TEMPLATE),),(well_a,well_b))
    transposomes=graph.input("indexed_transposomes","paired p5/p7 indexed transposome set",
                             MaterialKind.ADAPTER)
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    stopped_wells = []
    pool_view = Scene()
    for key, well in (("a", well_a), ("b", well_b)):
        tagged_view = Scene()
        for arm, placeholder in (("p5", "A"), ("p7", "B")):
            region = (barcode(arm + " barcode", None, placeholder),
                      role("Transferred end and adjacent genomic sequence; gap unresolved"))
            strand_name = "well " + key + " " + arm + " end"
            strand_label = "Well " + key.upper() + " " + arm + " end class; member unassigned"
            tagged_view.strand(strand_name, region, label=strand_label)
            pool_view.strand(strand_name, region, label=strand_label)
        tagged_well = graph.product("tagged_" + key, "Tagged nuclei and co-present DNA classes in well " + key.upper(),
                                    MaterialKind.MOLECULAR, state=tagged_view)
        graph.react("tagment_" + key, "Tagment accessible chromatin in indexed well " + key.upper(),
                    StepKind.TAGMENTATION,
                    ((well, InputRole.TEMPLATE), (transposomes, InputRole.STRUCTURAL),
                     (tn5, InputRole.CATALYST)), (tagged_well,))
        edta = graph.input("edta_stop_" + key, "EDTA stop aliquot for well " + key.upper(),
                           MaterialKind.CONDITION)
        stopped = graph.product("stopped_" + key, "Stopped tagmentation mixture in well " + key.upper(),
                                MaterialKind.MOLECULAR, state=tagged_well.state)
        graph.react("quench_" + key, "Stop tagmentation with EDTA before pooling", StepKind.QUENCHING,
                    ((tagged_well, InputRole.TEMPLATE), (edta, InputRole.CONDITION)), (stopped,))
        stopped_wells.append(stopped)
    pooled=graph.product("pooled_nuclei","pooled round-1-indexed nuclei",MaterialKind.MOLECULAR,state=pool_view)
    graph.react("pool","Pool stopped indexed tagmentation wells",StepKind.POOL,
                tuple((well, InputRole.TEMPLATE) for well in stopped_wells),(pooled,))
    pcr_source = source + "; Combinatorial ATAC-seq Methods, post-sort recovery and PCR"
    i7 = graph.input("i7_primer", "Second-round i7 primer supplied in the sort buffer",
                     MaterialKind.OLIGO, state=Construct(p7_index_primer()))
    sorter=graph.input("pcr_well_sort","sort 25 nuclei per PCR well, combinatorial second indexing",MaterialKind.SELECTION)
    wells=graph.product("pcr_wells","25 round-1-indexed nuclei per PCR well",MaterialKind.MOLECULAR,state=pooled.state)
    excluded=graph.product("excluded_events","events excluded by the sorting gate",MaterialKind.WASTE)
    sorted_i7 = graph.product("sort_well_i7","i7 primer present in the destination well",
                              MaterialKind.OLIGO,state=i7.state)
    graph.react("sort","Sort 25 nuclei into each second-index PCR well",StepKind.SELECTION,
                ((pooled, InputRole.TEMPLATE), (sorter, InputRole.SELECTION), (i7, InputRole.STRUCTURAL)),
                (wells, excluded, sorted_i7), source=pcr_source)
    graph.discard(excluded,"events excluded by the sorting gate are excluded")
    i5 = graph.input("i5_primer", "Second-round i5 primer added after SDS quenching",
                     MaterialKind.OLIGO, state=Construct(p5_index_primer()))
    sds = graph.input("sds_release", "SDS treatment in the destination wells",
                      MaterialKind.CONDITION, source=pcr_source)
    released = graph.product("released_well_dna", "Tagged DNA after SDS treatment of sorted nuclei",
                             MaterialKind.MOLECULAR, state=wells.state)
    graph.react("release_well_dna", "Treat the sorted nuclei with SDS before amplification",
                StepKind.DEPROTEINIZATION, ((wells, InputRole.TEMPLATE), (sds, InputRole.CONDITION)),
                (released,), source=pcr_source)
    triton = graph.input("triton_quench", "Triton-X added to quench SDS",
                         MaterialKind.CONDITION, source=pcr_source)
    quenched = graph.product("quenched_well_dna", "Tagged DNA from the SDS-quenched wells",
                             MaterialKind.MOLECULAR, state=released.state)
    graph.react("quench_well_sds", "Quench SDS before introducing the amplification master mix",
                StepKind.QUENCHING, ((released, InputRole.TEMPLATE), (triton, InputRole.CONDITION)),
                (quenched,), changes_molecule=False, source=pcr_source)
    graph.declare_reviewed_scope((sds.id, triton.id, "release_well_dna", "quench_well_sds"),
                                 pcr_source)
    gap_pol = graph.input("gap_fill_polymerase", "NEBNext High-Fidelity 2× PCR Master Mix",
                          MaterialKind.CATALYST, source=pcr_source)
    tagged = tagged_fragment()
    filled = graph.product("gap_filled", "Representative gap-filled A-to-B tagmentation fragments",
                           MaterialKind.MOLECULAR, state=tagged)
    carried_i5 = graph.product("pcr_carried_i5",i5.label,MaterialKind.OLIGO,state=i5.state)
    carried_i7 = graph.product("pcr_carried_i7",i7.label,MaterialKind.OLIGO,state=sorted_i7.state)
    carried_mix = graph.product("pcr_carried_mix",gap_pol.label,MaterialKind.CATALYST)
    graph.react("gap_fill", "Fill the transposition gaps during the opening 72 °C hold",
                StepKind.EXTENSION,
                ((quenched, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                 (sorted_i7, InputRole.STRUCTURAL), (gap_pol, InputRole.CATALYST)),
                (filled,carried_i5,carried_i7,carried_mix), source=pcr_source)
    forward = tuple(i5.state)
    reverse = tuple(i7.state)
    final=final_library()
    amplified=graph.product("amplified_wells","Indexed PCR products in their wells",MaterialKind.MOLECULAR,state=final)
    graph.react("indexed_pcr","Add second i5/i7 barcode pair: 11 PCR cycles (main); 13 for species mix",StepKind.PCR,
                ((filled,InputRole.TEMPLATE),(carried_i5,InputRole.STRUCTURAL),
                 (carried_i7,InputRole.STRUCTURAL),(carried_mix,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.exact(
                    tagged,
                    PCRPrimer("i5 PCR primer", "".join(segment.top for segment in forward), len(nx.S5)),
                    PCRPrimer("i7 PCR primer", "".join(segment.top for segment in reverse), len(nx.S7)),
                    statement="Supplementary Table 5 places the indexed primers inward at S5 and S7 on the gap-filled A-to-B fragment."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    pooled_pcr = graph.product("pooled_pcr", "Combined PCR well products", MaterialKind.MOLECULAR,
                               state=final)
    graph.react("pool_pcr_wells", "Combine the PCR products from the indexed wells",
                StepKind.GENERIC, ((amplified, InputRole.TEMPLATE),), (pooled_pcr,),
                changes_molecule=False)
    minelute = graph.input("minelute", "Four MinElute columns with PB and sodium acetate",
                           MaterialKind.SELECTION)
    minelute_source = "Preissl et al., published combinatorial ATAC-seq Methods, PMC5862073 line 164"
    allocations = tuple(
        graph.product(f"minelute_input_{column}", f"Indexed DNA loaded on MinElute column {column}",
                      MaterialKind.MOLECULAR, state=pooled_pcr.state)
        for column in range(1, 5))
    graph.react("allocate_minelute_columns", "Distribute the indexed DNA across four MinElute columns",
                StepKind.SPLIT, ((pooled_pcr, InputRole.TEMPLATE),), allocations, source=minelute_source)
    recovered_eluates = []
    for column, incoming in enumerate(allocations, 1):
        kept = graph.product(f"minelute_eluate_{column}", f"Indexed DNA eluate from column {column}",
                             MaterialKind.MOLECULAR, state=incoming.state)
        filtrate = graph.product(f"minelute_waste_{column}", "Excluded column flow-through and washes",
                                 MaterialKind.WASTE)
        step = f"minelute_recovery_{column}"
        graph.react(step, f"Recover indexed DNA in the eluate from column {column}",
                    StepKind.CLEANUP, ((incoming, InputRole.TEMPLATE), (minelute, InputRole.SELECTION)),
                    (kept, filtrate), source=minelute_source)
        graph.discard(filtrate, "Excluded during column recovery")
        graph.declare_reviewed_scope((step,), minelute_source)
        recovered_eluates.append(kept)
    eluate = graph.product("combined_minelute_eluate", "Combined MinElute column eluates",
                           MaterialKind.MOLECULAR, state=pooled_pcr.state)
    graph.react("minelute_recovery", "Combine the four indexed DNA eluates",
                StepKind.POOL, tuple((kept, InputRole.TEMPLATE) for kept in recovered_eluates),
                (eluate,), changes_molecule=False, source=minelute_source)
    graph.declare_reviewed_scope(("allocate_minelute_columns",), minelute_source)
    selected = graph.product("selected_eluate", "30 µL combined eluate for bead cleanup",
                             MaterialKind.MOLECULAR, state=final)
    stock = graph.product("remaining_eluate", "Unselected MinElute eluate",
                          MaterialKind.MOLECULAR, state=final)
    graph.react("allocate_bead_cleanup", "Select 30 µL of eluate for bead cleanup",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (selected, stock))
    graph.mark_terminal(Terminal(stock.id, Disposition.UNRESOLVED, "Remaining eluate fate unassigned"))
    first_beads = graph.input("ampure_first", "First AMPure XP bead addition (0.55×)",
                              MaterialKind.SELECTION)
    supernatant = graph.product("retained_supernatant", "Retained supernatant after first bead cut",
                                MaterialKind.MOLECULAR, state=final)
    pellet = graph.product("excluded_first_pellet", "Excluded first bead pellet", MaterialKind.WASTE)
    graph.react("first_size_cut", "Transfer the supernatant after the first AMPure XP cut",
                StepKind.CLEANUP, ((selected, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
                (supernatant, pellet))
    graph.discard(pellet, "Outside the transferred supernatant")
    second_beads = graph.input("ampure_second", "Second AMPure XP bead addition",
                               MaterialKind.SELECTION)
    recovered = graph.product("recovered_library", final.name, MaterialKind.LIBRARY, state=final)
    waste = graph.product("second_bead_waste", "Second supernatant and bead washes", MaterialKind.WASTE)
    graph.react("recover_library", "Recover the second bead-bound fraction by washing and elution",
                StepKind.CLEANUP,
                ((supernatant, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION)),
                (recovered, waste))
    graph.discard(waste, "Excluded during second magnetic recovery")
    qc_source = "Preissl et al., published combinatorial ATAC-seq Methods, PMC5862073 line 164"
    retained = graph.product("retained_library", "Library stock remaining after QC allocation",
                             MaterialKind.LIBRARY, state=final)
    assay_specs = (
        ("qubit", "Qubit fluorimeter", "library concentration"),
        ("tapestation", "Agilent High Sensitivity D1000 TapeStation", "nucleosomal fragment pattern"),
    )
    aliquots = tuple(graph.product(key + "_aliquot", instrument + " analytical aliquot",
                                   MaterialKind.QC, state=final)
                     for key, instrument, _ in assay_specs)
    graph.react("allocate_library_qc", "Separate the Qubit and TapeStation assay samples",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (retained, *aliquots), source=qc_source)
    for (key, instrument, measurement), aliquot in zip(assay_specs, aliquots):
        device = graph.input(key + "_instrument", instrument, MaterialKind.CONDITION, source=qc_source)
        measured = graph.product(key + "_measurement", measurement + " measured", MaterialKind.QC)
        graph.react(key + "_measure", "Measure " + measurement + " by " + instrument,
                    StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (device, InputRole.CONDITION)),
                    (measured,), changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical sample."))
        graph.declare_reviewed_scope((key + "_instrument", key + "_measure"), qc_source)
    library = graph.product("library", "25 pM library contribution for one HiSeq 2500 lane",
                            MaterialKind.LIBRARY, state=final)
    remainder = graph.product("remaining_library", "Library stock outside the selected lane loading",
                              MaterialKind.LIBRARY, state=final)
    graph.react("allocate_loading", "Allocate the selected 25 pM HiSeq lane contribution",
                StepKind.SPLIT, ((retained, InputRole.TEMPLATE),), (library, remainder), source=qc_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred library volume and fate are unassigned."))
    graph.declare_reviewed_scope(("allocate_library_qc", "allocate_loading"), qc_source)
    # Table 5 rows X536_spike-in and X755_spike-in provide the PCR orders.
    spike_i5 = (
        Segment("P5", il.P5),
        Segment("X536 i5", "TCCTACGG", feature=feature("snatac.spike_i5", "sample_index", "fixed")),
        Segment("X536 fixed 3′ arm", "AGCAGCCGTCGCAG"),
    )
    spike_i7 = (
        Segment("P7", il.P7),
        Segment("X755 i7", "CTAAGAAC", feature=feature("snatac.spike_i7", "sample_index", "fixed")),
        Segment("X755 fixed 3′ arm", "CAGAGCACCCGAGCC"),
    )
    insert = role("Other spike-in intervals and insert remain unresolved", inferred=True)
    spike_view = Scene.duplex(
        (*spike_i5, insert, *complement_segments(spike_i7)),
        label="INFERRED — primer-derived intervals in the separate base-diversity library",
        unpaired=(insert.name + "'",),
    )
    spike_in = graph.input("base_diversity_library", "Separate base-diversity library from Supplementary Table 5",
                           MaterialKind.LIBRARY, source=qc_source, state=spike_view, inferred=True)
    declare_input_origin(
        graph, spike_in, title="Preissl et al. 2018 and Supplementary Table 5",
        url="https://doi.org/10.1038/s41593-018-0079-3",
        stage="Independently prepared sequencing-ready base-diversity library",
        source=qc_source + "; Supplementary Table 5 spike-in rows",
        limitation="The source describes different transposon and PCR oligos for this library. "
                   "It enters only at lane loading. Its complete product ensemble and "
                   "contribution to the lane remain unassigned.")
    main_view = Scene.duplex(
        library.state.segments, label="Main snATAC library",
        unpaired=tuple(part.name + "'" for part in library.state if part.is_role_token()),
    )
    lane_view = MolecularState(
        "Independent libraries in the HiSeq lane",
        tuple(main_view.rows()) + tuple(spike_in.state.rows()),
    )
    lane = graph.product("main_lane_library_mix", "snATAC library and independent base-diversity control",
                         MaterialKind.LIBRARY, state=lane_view)
    graph.react("mix_base_diversity_library", "Combine the selected lane contribution with the sequencing spike-in",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (spike_in, InputRole.TEMPLATE)),
                (lane,), changes_molecule=False, source=qc_source,
                reason="The published Methods use different transposon and PCR oligos for the control library.")
    graph.declare_reviewed_scope(("base_diversity_library", "mix_base_diversity_library", "main_lane_library_mix"), qc_source)
    hiseq = graph.input("hiseq_2500", "Illumina HiSeq 2500 for the main native lane",
                        MaterialKind.CONDITION, source=qc_source)
    acquired = graph.product("loaded_main_lane", "Retained snATAC and base-diversity library lane",
                             MaterialKind.LIBRARY, state=lane.state)
    graph.react("load_main_lane", "Load the library lane for the reported main HiSeq run",
                StepKind.GENERIC, ((lane, InputRole.TEMPLATE), (hiseq, InputRole.CONDITION)),
                (acquired,), changes_molecule=False, source=qc_source)
    graph.declare_reviewed_scope((hiseq.id, "load_main_lane", acquired.id), qc_source)
    graph.sequence(acquired,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        read_lengths={"Read 1":50,"Index 1 (i7)":43,"Index 2 (i5)":37,"Read 2":50},
        limitation="The table shows the main HiSeq run. The separate human–mouse mixture used 13 PCR cycles and a 44/43/37/44-cycle MiSeq run.",
        read_uses={"Read 1":"include","Index 1 (i7)":"extract",
                   "Index 2 (i5)":"extract","Read 2":"include"}))
    graph.declare_reviewed_scope((
        "nuclei","tagment_split","indexed_transposomes","tn5","tagment_a",
        "tagment_b","edta_stop_a","edta_stop_b","quench_a","quench_b","pool","pcr_well_sort","sort","gap_fill_polymerase",
        "gap_fill","i5_primer","i7_primer","indexed_pcr","pool_pcr_wells","minelute",
        "minelute_recovery","allocate_bead_cleanup","ampure_first","first_size_cut",
        "ampure_second","recover_library","library"),source)
    graph.annotate(SourceDiscrepancy(
        target="indexed_pcr", title="Published i7 primer concentration in the sort well",
        claims=(
            SourceClaim("Preissl et al. Methods, sort-well PCR mix", "Lists i7 primer as 50 pM."),
            SourceClaim("The same Methods, sort-well PCR mix", "Adds 2 µL of 25 µM i5 primer, about 1 µM final.")),
        model_choice="The graph records both index primers without assigning an unverified stock concentration.",
        evidence="The reported i7 and i5 concentrations differ by orders of magnitude despite sharing the indexed PCR.",
        uncertainty="The intended i7 unit could be nM or µM; no correction was found in the reviewed source.",
        slot=AnnotationSlot.INTRO))
    return graph.require_publishable()
