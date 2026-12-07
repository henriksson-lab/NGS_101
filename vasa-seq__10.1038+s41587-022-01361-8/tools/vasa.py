"""Molecular model for VASA-seq as defined by Salmen et al. (2022).

Supplementary Table 12 (`MOESM13`) prints the shared RA3/RTP pair and all 46+46
VASA-drop index primers; Supplementary Table 14 (`MOESM15`) names, for every oligo
it does *not* print, the publication it came from: the VASA-plate CEL-seq2 capture
primers to Muraro et al. 2016 (doi:10.1016/j.cels.2016.09.002, barcodes in
GSE176588), the VASA-plate RA3/RTP to Hashimshony et al. 2012
(doi:10.1016/j.celrep.2012.08.003), and the inDrop v3 bead barcoding to Briggs et
al. 2018 (doi:10.1126/science.aar5780).  Their exact assignment has not been established in this model, so
regions requiring that evidence remain inferred placeholders here.  The scg_lib_structs
drawn page prints reconstructions of all of them; it is not used.
"""
from __future__ import annotations

import sys
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, feature, revcomp
from illumina import P5, P7, TRUSEQ_SMALL_RNA_RA3
import nextera as nx
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind)


# Supplementary Table 12 (MOESM13) prints "/5rApp/TGGAATTCTCGGGTGCCAAGG/3SpC3/" and
# "GCCTTGGCACCCGAGAATTCCA"; those bases are the canonical TruSeq Small RNA RA3 and its
# matching RT primer, so RA3 is imported rather than retyped.
RA3 = TRUSEQ_SMALL_RNA_RA3
RTP = "GCCTTGGCACCCGAGAATTCCA"
# The 15-nt tail shared by every VD_ILMN8_i7 primer, verbatim from Supplementary Table 12.
DROP_COMMON = "GGGTGTCGGGTGCAG"
INDEX_LEN = 8
UFI_LEN = 6
DROP_BARCODE_LEN = 8
PLATE_BARCODE_LEN = 8
UFI_FEATURE = feature("ufi", "umi", "random")
PLATE_CELL = feature("cell_barcode_plate", "cell_barcode", "whitelist",
                     whitelist="vasa-plate-barcode-set")
DROP_BC1 = feature("cell_barcode_drop_1", "cell_barcode", "combinatorial",
                   group="cell_barcode", part="barcode 1")
DROP_BC2 = feature("cell_barcode_drop_2", "cell_barcode", "combinatorial",
                   group="cell_barcode", part="barcode 2")
I5_FEATURE = feature("sample_index_i5", "sample_index", "unknown")
I7_FEATURE = feature("sample_index_i7", "sample_index", "unknown")
FEATURES = {"UFI": UFI_FEATURE, "UFI'": UFI_FEATURE,
            "cell barcode": PLATE_CELL, "barcode 1'": DROP_BC1,
            "barcode 2'": DROP_BC2, "i5": I5_FEATURE, "i7": I7_FEATURE,
            "i7'": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


def inferred(name: str, token: str, tag: str | None = None) -> Segment:
    """Create an unpublished molecular region with mandatory inferred styling."""
    if not (token.startswith("[") and token.endswith("]")):
        raise ValueError("inferred molecular regions must be bracketed role tokens")
    return seg(name, token, tag, placeholder=True, inferred=True)


def poly_a(name: str = "added poly(A)", display_bases: int = 12) -> Segment:
    """Display the published poly(A)-tailing reaction without asserting tail length."""
    if display_bases < 2:
        raise ValueError("poly(A) display must be legible")
    return seg(name, "A" * display_bases, inferred=True)


def repaired_fragment(fragment=None) -> Construct:
    return Construct([
        fragment if fragment is not None else seg("RNA fragment", "X" * 24, placeholder=True),
        poly_a(),
    ], name="fragmented, repaired and poly(A)-tailed cellular RNA")


def capture_primer(fmt: str) -> Construct:
    if fmt not in {"plate", "drop"}:
        raise ValueError("VASA format must be 'plate' or 'drop'")
    ufi = seg("UFI", "N" * UFI_LEN, "umi", placeholder=True)
    if fmt == "drop":
        identifiers = [
            seg("barcode 1", "N" * DROP_BARCODE_LEN, "cbc", placeholder=True, feature=DROP_BC1),
            inferred("bead linker", "[proprietary bead linker]"),
            seg("barcode 2", "N" * DROP_BARCODE_LEN, "cbc", placeholder=True, feature=DROP_BC2),
            ufi,
        ]
    else:
        identifiers = [ufi, seg("cell barcode", "N" * PLATE_BARCODE_LEN, "cbc", placeholder=True)]
    return Construct([
        inferred(f"{fmt} upstream T7 region", f"[{fmt} upstream capture region]"),
        *identifiers, seg("oligo-dT", "T" * 12, inferred=True),
    ], name=f"VASA-{fmt} capture oligo (schematic)")


def ivt_template(fmt: str) -> Construct:
    p = capture_primer(fmt)
    return Construct([
        *p.segments,
        seg("fragment cDNA", "X" * 24, placeholder=True),
    ], name=f"VASA-{fmt} IVT template (schematic)")


def schematic_duplex(con: Construct) -> Scene:
    """Pair every sequence-like column; exempt only bracketed role placeholders."""
    unpaired = [s.name + "'" for s in con if s.placeholder and s.top.startswith("[")]
    return Scene.duplex(list(con), unpaired=unpaired)


def ligated_arna() -> Construct:
    return Construct([
        seg("rRNA-depleted aRNA", "X" * 24, placeholder=True),
        seg("RA3", RA3, "r2"),
    ], name="rRNA-depleted aRNA after RA3 ligation")


def ra3_end():
    sc = Scene()
    sc.strand("RA3", [seg("5′-rApp ligating end", RA3, "r2")], mod5="rApp", mod3="SpC3",
              label="Published RA3")
    sc.ligation_end("RA3", "5′-rApp ligating end", kind="single-strand",
                    polarity="5-prime", owner="adapter")
    return sc


def ra3_ligation_geometry(adapter=None, acceptor=None):
    from adapter_ligation import AdapterLigationGeometry
    scenes = (ra3_end() if adapter is None else adapter,)
    if acceptor is not None:
        scenes += (acceptor,)
    return AdapterLigationGeometry.known("single-strand", *scenes,
        statement="Table 12 prints /5rApp/-RA3-/3SpC3/: its activated 5′ end ligates to aRNA 3′-OH, while the 3′ block prevents concatemerization; this is not a duplex overhang.")


def rtp_segments() -> list[Segment]:
    """RTP assembled so its published 21-nt annealing core is guaranteed from RA3."""
    core = revcomp(RA3)
    if RTP != "G" + core:
        raise ValueError("published RTP no longer equals 5' G plus reverse-complement RA3")
    return [seg("RTP 5' G", RTP[0]), seg("RTP core", core, "r2")]


def drop_i5_primer(index: str) -> Construct:
    if len(index) != INDEX_LEN:
        raise ValueError("VASA-drop i5 index must be 8 nt")
    return Construct([seg("P5", P5, "p5"), seg("i5", index, "cbc"),
                      seg("s5", nx.S5, "s5")], name="VD_ILMN8_i5")


def drop_i7_primer(index: str) -> Construct:
    if len(index) != INDEX_LEN:
        raise ValueError("VASA-drop i7 index must be 8 nt")
    return Construct([seg("P7", P7, "p7"), seg("i7", index, "cbc"),
                      seg("15-nt common sequence", DROP_COMMON)], name="VD_ILMN8_i7")


def plate_library() -> Construct:
    """Final VASA-plate molecule at the resolution supported by the defining paper."""
    con = Construct([
        inferred("plate P5-side PCR arm", "[plate P5-side arm]", "p5"),
        seg("UFI", "N" * UFI_LEN, "umi", placeholder=True),
        seg("cell barcode", "N" * PLATE_BARCODE_LEN, "cbc", placeholder=True),
        seg("poly(T) read-through", "T" * 12),
        seg("fragment cDNA", "X" * 24, placeholder=True),
        seg("RA3", RA3, "r2"),
        inferred("plate P7-side PCR arm", "[plate P7-side arm]", "p7"),
    ], name="VASA-plate final library")
    _require_order(con, ("UFI", "cell barcode", "poly(T) read-through", "fragment cDNA", "RA3"))
    return con


def drop_library(copied_cdna=None) -> Construct:
    """Final VASA-drop molecule using paper-supported read boundaries.

    The disputed ligation-adapter/bead-linker sequence is deliberately represented
    only by a role placeholder.
    """
    read_interval = (
        seg("fragment cDNA", "X" * 24, placeholder=True),
        poly_a("poly(A) copy"),
        seg("UFI'", "N" * UFI_LEN, "umi", placeholder=True),
        seg("barcode 2'", "N" * DROP_BARCODE_LEN, "cbc", placeholder=True),
        inferred("bead linker", "[proprietary bead linker]"),
        seg("barcode 1'", "N" * DROP_BARCODE_LEN, "cbc", placeholder=True),
    )
    if copied_cdna is not None:
        copied_interval = copied_cdna.slice("5′ / fragment cDNA'", "5′ / barcode 1'")
        read_interval = tuple(
            replace(part, name=reference.name)
            for part, reference in zip(copied_interval, read_interval, strict=True)
        )
    con = Construct([
        *drop_i5_primer("N" * INDEX_LEN).segments,
        *read_interval,
        seg("common sequence'", revcomp(DROP_COMMON)),
        seg("i7'", "N" * INDEX_LEN, "cbc", placeholder=True),
        seg("P7'", revcomp(P7), "p7"),
    ], name="VASA-drop final library")
    _require_order(con, ("fragment cDNA", "UFI'", "barcode 2'", "bead linker",
                         "barcode 1'", "common sequence'", "i7'"))
    return con


def _require_order(con: Construct, ordered: tuple[str, ...]) -> None:
    names = [s.name for s in con]
    try:
        positions = [names.index(name) for name in ordered]
    except ValueError as exc:
        raise ValueError(f"{con.name} lacks a read-layout segment") from exc
    if positions != sorted(positions):
        raise ValueError(f"{con.name} read-layout segments are out of order")


def read_layouts(graph):
    """Read boundaries reported by the defining paper, checked against the models."""
    plate, drop = plate_library(), drop_library()
    _require_order(plate, ("UFI", "cell barcode", "poly(T) read-through"))
    _require_order(drop, ("fragment cDNA", "UFI'", "barcode 2'", "barcode 1'",
                          "common sequence'", "i7'"))
    contents = {
        "plate": {"Read 1": "UFI 6 + cell barcode 8 + poly(T)",
                  "Index 1 (i7)": "plate sample index; sequence member unassigned",
                  "Read 2": "fragment cDNA"},
        "drop": {"Read 1": "fragment cDNA",
                 "Index 1 (i7)": "barcode 1 (8) + common sequence (15) + i7 (8)",
                 "Index 2 (i5)": "i5",
                 "Read 2": "barcode 2 (8) + UFI (6)"},
    }
    for fmt, content in contents.items():
        plan = graph.sequencing[f"{fmt}_pcr_cleanup_2_library"]
        rows = tuple((role, plan.read_lengths.get(role), content[role], plan.read_uses[role])
                     for role in plan.acquired_roles)
        yield fmt, rows, plan.limitation


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/s41587-022-01361-8"
    unresolved = source + "; capture oligos and complete terminal PCR arm assignments remain unverified"
    graph = ProtocolGraph("VASA-seq", authority=source)
    rna = graph.input("total_rna", "cellular total RNA", MaterialKind.BIOLOGICAL,
                      primary=True)
    heat = graph.input("heat_condition", "heat-fragmentation condition",
                       MaterialKind.CONDITION)
    fragment = seg("RNA fragment", "X" * 24, placeholder=True)
    fragmented_view = Scene()
    fragmented_view.strand("fragment", [fragment],
                           label="RNA-fragment class; breakpoints and end groups unassigned")
    fragmented = graph.product("fragmented_rna", "heat-fragmented total RNA",
                               MaterialKind.MOLECULAR, state=fragmented_view)
    graph.react("fragmentation", "Heat-fragment total RNA", StepKind.FRAGMENTATION,
                ((rna, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (fragmented,))
    repair_source = "Published VASA-seq Methods, VASA-plate and VASA-drop PNK/poly(A) reaction"
    repair = graph.input("repair_enzymes", "T4 polynucleotide kinase in the repair/poly(A) mix",
                         MaterialKind.CATALYST)
    repaired_view = Scene()
    repaired_view.strand("fragment", fragmented.state.strands["fragment"].segs, mod3="OH",
                         label="Selected 3′-repaired RNA fragment; 5′ end remains unassigned")
    repaired = graph.product("repaired_rna", "end-repaired RNA fragments",
                             MaterialKind.MOLECULAR, state=repaired_view)
    graph.react("end_repair", "Repair fragmented RNA ends", StepKind.END_REPAIR,
                ((fragmented, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,),
                source=repair_source)
    tailing = graph.input("poly_a_polymerase", "poly(A) polymerase", MaterialKind.CATALYST)
    tailed_state = repaired_fragment(repaired.state.strands["fragment"].segs[0])
    tailed = graph.product("polya_rna", tailed_state.name, MaterialKind.MOLECULAR,
                           state=tailed_state)
    graph.react("poly_a_tailing", "Add poly(A) to an eligible repaired RNA end",
                StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)), (tailed,),
                source=repair_source,
                reason="The separate states identify activities in one source reaction. No transfer "
                       "or complete processing of all fragments is implied.")
    plate_input = graph.product("plate_rna", "VASA-plate RNA aliquot", MaterialKind.MOLECULAR,
                                state=tailed.state)
    drop_input = graph.product("drop_rna", "VASA-drop RNA aliquot", MaterialKind.MOLECULAR,
                               state=tailed.state)
    graph.react("format_split", "Split into VASA-plate and VASA-drop formats", StepKind.SPLIT,
                ((tailed, InputRole.TEMPLATE),), (plate_input, drop_input),
                changes_molecule=False)
    rt = graph.input("reverse_transcriptase", "reverse transcriptase", MaterialKind.CATALYST)
    ds_polymerase = graph.input("ds_polymerase", "second-strand DNA polymerase",
                                MaterialKind.CATALYST)
    t7 = graph.input("t7_polymerase", "T7 RNA polymerase", MaterialKind.CATALYST)
    rnase_h = graph.input("rnase_h", "thermostable RNase H rRNA-depletion enzyme",
                          MaterialKind.CATALYST)
    ra3 = graph.input("ra3", "published 5′-rApp RA3 adapter", MaterialKind.ADAPTER,
                      state=ra3_end())
    ligase = graph.input("rna_ligase", "RNA adapter ligase", MaterialKind.CATALYST)
    rtp = graph.input("rtp", "published RTP reverse-transcription primer",
                      MaterialKind.OLIGO, state=Construct(rtp_segments(), name="RTP"))
    branch_data = (
        ("plate", plate_input, plate_library(),
         "VASA-plate capture oligo and PCR arm assignments remain unverified.",
         {"Read 1": 26, "Index 1 (i7)": 8, "Read 2": 135},
         {"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"}),
        ("drop", drop_input, drop_library(),
         "The VASA-drop bead linker and complete sequencing-primer landing sites are not published.",
         {"Read 1": 247, "Index 1 (i7)": 31, "Index 2 (i5)": 8, "Read 2": 14},
         {"Read 1": "include", "Index 1 (i7)": "extract",
          "Index 2 (i5)": "demultiplex", "Read 2": "extract"}),
    )
    reviewed = [
        "total_rna", "heat_condition", "fragmentation", "repair_enzymes", "end_repair",
        "poly_a_polymerase", "poly_a_tailing", "format_split", "reverse_transcriptase",
        "ds_polymerase", "t7_polymerase", "rnase_h", "ra3", "rna_ligase", "rtp"]
    for fmt, branch_input, final, limitation, lengths, uses in branch_data:
        capture = graph.input(f"{fmt}_capture_oligo", f"VASA-{fmt} capture oligo",
                              MaterialKind.OLIGO, state=capture_primer(fmt), inferred=True,
                              source=unresolved)
        ivt_template_state = ivt_template(fmt)
        first_view = Scene()
        first_view.strand("first cDNA", list(ivt_template_state))
        first = graph.product(f"{fmt}_first_strand", f"VASA-{fmt} barcoded first-strand cDNA",
                              MaterialKind.MOLECULAR, state=first_view,
                              inferred=True, source=unresolved)
        graph.react(f"{fmt}_rt", f"Barcode and reverse-transcribe VASA-{fmt} RNA",
                    StepKind.REVERSE_TRANSCRIPTION,
                    ((branch_input, InputRole.TEMPLATE), (capture, InputRole.STRUCTURAL),
                     (rt, InputRole.CATALYST)), (first,), source=unresolved)
        template_view = schematic_duplex(ivt_template_state)
        template_view.strands["top"].label = "Promoter-bearing coding DNA strand"
        template_view.strands["bottom"].label = "Complementary T7 template DNA strand"
        template = graph.product(f"{fmt}_ivt_template", ivt_template_state.name,
                                 MaterialKind.MOLECULAR, state=template_view,
                                 chemical_state=ivt_template_state, inferred=True, source=unresolved)
        if fmt == "drop":
            drop_source = "Salmen et al. published VASA-drop Methods, PMC9750877 JATS line 386"
            demulsifier = graph.input("drop_demulsifier", "HFE-7500 and perfluoro-1-octanol workup",
                                       MaterialKind.CONDITION, source=drop_source)
            recovered_droplets = graph.product("drop_recovered_cdna", "First-strand cDNA recovered from one drop fraction",
                                               MaterialKind.MOLECULAR, state=first.state)
            oil = graph.product("drop_discarded_oil", "Physically removed mineral and fluorocarbon oil",
                                MaterialKind.WASTE)
            graph.react("drop_demulsify_cdna", "Break the emulsion and recover the fraction for inDrop workup",
                        StepKind.EXTRACTION, ((first, InputRole.TEMPLATE), (demulsifier, InputRole.CONDITION)),
                        (recovered_droplets, oil), changes_molecule=False, source=drop_source)
            graph.discard(oil, "The removed oil leaves the preparation. Loss of individual cDNA classes is unassigned.")
            graph.declare_reviewed_scope((demulsifier.id, "drop_demulsify_cdna"), drop_source)
            first = recovered_droplets
        graph.react(f"{fmt}_second_strand", f"Make the VASA-{fmt} double-stranded IVT template",
                    StepKind.EXTENSION,
                    ((first, InputRole.TEMPLATE), (ds_polymerase, InputRole.CATALYST)),
                    (template,), source=unresolved)
        if fmt == "plate":
            plate_source = ("Salmen et al. published VASA-plate Methods, PMC9750877 line 288; "
                            "Muraro et al. cited SORT-seq, PMC5092539 line 250")
            peers = graph.input("plate_other_well_cdna", "Independently synthesized barcoded cDNA from other wells",
                                MaterialKind.MOLECULAR, source=plate_source)
            pooled = graph.product("plate_cdna_pool", "Pool of completed plate cDNA reactions before phase separation",
                                   MaterialKind.MOLECULAR, state=template.state,
                                   chemical_state=template.chemical_state)
            graph.react("plate_pool_cdna", "Pool barcoded double-stranded cDNA from the plate wells",
                        StepKind.POOL, ((template, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                        (pooled,), changes_molecule=False, source=plate_source)
            phase_method = graph.input("plate_phase_separation", "Cited SORT-seq aqueous/oil separation",
                                       MaterialKind.CONDITION, source=plate_source)
            aqueous = graph.product("plate_aqueous_ivt_template", "Aqueous cDNA pool entering IVT",
                                    MaterialKind.MOLECULAR, state=pooled.state,
                                    chemical_state=pooled.chemical_state)
            oil = graph.product("plate_discarded_oil", "Separate oil phase", MaterialKind.WASTE)
            graph.react("plate_recover_aqueous", "Recover the pooled aqueous cDNA for IVT",
                        StepKind.EXTRACTION, ((pooled, InputRole.TEMPLATE), (phase_method, InputRole.CONDITION)),
                        (aqueous, oil), changes_molecule=False, source=plate_source)
            graph.discard(oil, "The separated oil is outside the IVT preparation.")
            graph.declare_reviewed_scope((peers.id, phase_method.id, "plate_pool_cdna", "plate_recover_aqueous"),
                                         plate_source)
            template = aqueous
        coding = template.chemical_state
        copied_parts = (
            replace(part, name="copied poly(U)" if part.name == "oligo-dT" else part.name,
                    top=part.top.replace("T", "U")) if not part.placeholder else part
            for part in coding.segments[1:]
        )
        initiation = inferred("unresolved RNA initiation segment", "[IVT start]")
        arna_reference = Construct((initiation, *copied_parts),
                                   name=f"Released VASA-{fmt} antisense RNA")
        arna_view = Scene()
        arna_view.strand("aRNA", list(arna_reference), label=arna_reference.name)
        arna_view.note("aRNA", "Shows the recovered RNA class. DNA and original RNA carryover remain unassigned.")
        ivt_view = schematic_duplex(coding)
        ivt_view.strands["top"].label = "Retained promoter-bearing coding DNA"
        ivt_view.strands["bottom"].label = "Retained T7 template DNA"
        coding_start = coding.span(coding.segments[1].name)[0]
        rna_start = arna_reference.span(arna_reference.segments[1].name)[0]
        ivt_view.strand("aRNA", list(arna_reference), at=coding_start - rna_start,
                        label=arna_reference.name + " aligned to the copied interval")
        ivt_view.note("aRNA", "Released RNA is independent of the retained DNA. Exact initiation is unresolved.")
        arna = graph.product(f"{fmt}_arna", f"VASA-{fmt} IVT mixture containing released RNA",
                             MaterialKind.MOLECULAR, state=ivt_view,
                             chemical_state=arna_reference, inferred=True)
        graph.react(f"{fmt}_ivt", f"Transcribe released VASA-{fmt} antisense RNA from the retained DNA",
                    StepKind.TRANSCRIPTION,
                    ((template, InputRole.TEMPLATE), (t7, InputRole.CATALYST)), (arna,))
        ivt_stock = arna
        qc_source = "Salmen et al. published VASA-seq Methods, post-IVT library preparation, JATS line 390"
        if fmt == "plate":
            exosap = graph.input("plate_post_ivt_exosap", "Source ExoSAP-IT stock",
                                MaterialKind.CATALYST, source=qc_source)
            ivt_stock = graph.product("plate_arna_exosap", "Plate IVT mixture after ExoSAP-IT",
                                      MaterialKind.MOLECULAR, state=arna.state,
                                      chemical_state=arna.chemical_state)
            graph.react("plate_treat_ivt_exosap", "Treat the plate IVT mixture with ExoSAP-IT",
                        StepKind.DIGESTION, ((arna, InputRole.TEMPLATE), (exosap, InputRole.CATALYST)),
                        (ivt_stock,), source=qc_source)
            reviewed.extend((exosap.id, "plate_treat_ivt_exosap"))
        recovery = graph.input(f"{fmt}_ivt_cleanup_beads", "AMPure XP for post-IVT RNA recovery",
                               MaterialKind.SELECTION, source=qc_source)
        recovered = graph.product(f"{fmt}_ivt_recovered", "Post-IVT RNA recovered in 10 µL",
                                 MaterialKind.MOLECULAR, state=arna_view,
                                 chemical_state=ivt_stock.chemical_state)
        waste = graph.product(f"{fmt}_ivt_cleanup_waste", "Nonretained cleanup material", MaterialKind.WASTE)
        graph.react(f"{fmt}_recover_ivt", "Recover the amplified RNA on AMPure XP",
                    StepKind.CLEANUP, ((ivt_stock, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
                    (recovered, waste), source=qc_source)
        graph.discard(waste, "This fraction leaves the recovered RNA preparation.")
        qubit_sample = graph.product(f"{fmt}_qubit_sample", "Analytical RNA aliquot for Qubit", MaterialKind.QC)
        stock = graph.product(f"{fmt}_ivt_retained", "Amplified RNA retained for depletion",
                             MaterialKind.MOLECULAR, state=recovered.state, chemical_state=recovered.chemical_state)
        graph.react(f"{fmt}_allocate_qubit", "Separate the Qubit sample from the retained stock",
                    StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (qubit_sample, stock),
                    changes_molecule=False, source=qc_source)
        qubit = graph.input(f"{fmt}_qubit", "Qubit fluorometric RNA concentration assay",
                            MaterialKind.CONDITION, source=qc_source)
        assayed = graph.product(f"{fmt}_qubit_assayed", "Assayed amplified RNA aliquot", MaterialKind.QC)
        concentration = graph.product(f"{fmt}_arna_concentration", "Measured amplified RNA concentration",
                                      MaterialKind.CONDITION)
        graph.react(f"{fmt}_measure_arna", "Measure concentration of recovered amplified RNA",
                    StepKind.GENERIC, ((qubit_sample, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
                    (assayed, concentration), changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "This aliquot does not enter rRNA depletion."))
        normalized = graph.product(f"{fmt}_normalized_arna", "Amplified RNA adjusted to at most 100 ng/µL",
                                  MaterialKind.MOLECULAR, state=stock.state,
                                  chemical_state=stock.chemical_state)
        graph.react(f"{fmt}_adjust_arna", "Use the measured concentration to adjust the retained RNA",
                    StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (concentration, InputRole.CONDITION)),
                    (normalized,), changes_molecule=False, source=qc_source)
        selected = graph.product(f"{fmt}_depletion_input", "6 µL adjusted RNA for rRNA depletion",
                                 MaterialKind.MOLECULAR, state=normalized.state,
                                 chemical_state=normalized.chemical_state)
        remainder = graph.product(f"{fmt}_depletion_reserve", "Remaining adjusted RNA",
                                  MaterialKind.MOLECULAR, state=normalized.state,
                                  chemical_state=normalized.chemical_state)
        graph.react(f"{fmt}_allocate_depletion", "Transfer the source aliquot for rRNA depletion",
                    StepKind.SPLIT, ((normalized, InputRole.TEMPLATE),), (selected, remainder),
                    changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                     "Untransferred volume and subsequent fate are unassigned."))
        reviewed.extend((recovery.id, f"{fmt}_recover_ivt", f"{fmt}_allocate_qubit", qubit.id,
                         f"{fmt}_measure_arna", f"{fmt}_adjust_arna", f"{fmt}_allocate_depletion"))
        finish_source = "VASA-seq published Methods, downstream library preparation, PMC9750877 line 390"
        probes = graph.input(f"{fmt}_depletion_probes", "Source rRNA depletion DNA probes",
                              MaterialKind.OLIGO)
        hybrid_conditions = graph.input(f"{fmt}_depletion_hybrid_conditions", "Source probe hybridization buffer and cooling ramp",
                                          MaterialKind.CONDITION)
        hybrid = graph.product(f"{fmt}_depletion_hybrid", "RNA and hybridized depletion probes",
                                MaterialKind.MOLECULAR,state=selected.state)
        graph.react(f"{fmt}_hybridize_depletion_probes", "Hybridize the rRNA probes before adding RNase H",
                    StepKind.HYBRIDIZATION, ((selected, InputRole.TEMPLATE),(probes, InputRole.STRUCTURAL),
                                              (hybrid_conditions, InputRole.CONDITION)), (hybrid,),
                    source=finish_source)
        graph.declare_reviewed_scope((probes.id,hybrid_conditions.id,f"{fmt}_hybridize_depletion_probes"),
                                     finish_source)
        ready_view = Scene()
        ready_view.strand("aRNA", list(arna.chemical_state), mod3="OH",
                          label="Selected retained aRNA 3′ end")
        ready_view.ligation_end("aRNA", arna.chemical_state.segments[-1].name, kind="single-strand",
                                polarity="3-prime", owner="substrate")
        depleted = graph.product(f"{fmt}_depleted", f"rRNA-depleted VASA-{fmt} aRNA",
                                 MaterialKind.MOLECULAR, state=ready_view,
                                 chemical_state=arna.chemical_state, inferred=True)
        rrna = graph.product(f"{fmt}_rrna_waste", f"digested VASA-{fmt} rRNA-derived aRNA",
                             MaterialKind.MOLECULAR)
        graph.react(f"{fmt}_depletion", f"Digest rRNA from VASA-{fmt} aRNA with hybridized probes",
                    StepKind.DIGESTION,
                    ((hybrid, InputRole.TEMPLATE), (rnase_h, InputRole.CATALYST)),
                    (depleted, rrna))
        dnase = graph.input(f"{fmt}_depletion_dnase", "RQ DNase I", MaterialKind.CATALYST)
        dnase_conditions = graph.input(f"{fmt}_depletion_dnase_conditions", "Water and CaCl₂ for the DNase reaction",
                                       MaterialKind.CONDITION)
        digested = graph.product(f"{fmt}_dnase_treated", "DNase-treated mixture with retained aRNA and reaction products",
                                 MaterialKind.MOLECULAR,state=depleted.state)
        graph.react(f"{fmt}_digest_depletion_probes", "Digest DNA probes in the retained RNase H mixture",
                    StepKind.DIGESTION,
                    ((depleted, InputRole.TEMPLATE), (rrna, InputRole.TEMPLATE),
                     (dnase, InputRole.CATALYST), (dnase_conditions, InputRole.CONDITION)),
                    (digested,), source=finish_source)
        beads = graph.input(f"{fmt}_depletion_beads", "1.6× AMPure XP for aRNA recovery", MaterialKind.SELECTION)
        recovered = graph.product(f"{fmt}_depletion_recovered", "Recovered aRNA eluate",
                                  MaterialKind.MOLECULAR,state=depleted.state,
                                  chemical_state=depleted.chemical_state,inferred=True)
        separated = graph.product(f"{fmt}_depletion_separated", "Separated cleanup fractions",
                                   MaterialKind.WASTE)
        graph.react(f"{fmt}_cleanup_depleted_arna", "Recover the DNase-treated aRNA",
                    StepKind.CLEANUP, ((digested, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, separated), changes_molecule=False,source=finish_source)
        graph.discard(separated, "Physical cleanup fractions. Class-specific recovery is unassigned.")
        ligation_input = graph.product(f"{fmt}_ra3_input", "5 µL recovered aRNA for RA3 ligation",
                                        MaterialKind.MOLECULAR,state=recovered.state,
                                        chemical_state=recovered.chemical_state,inferred=True)
        remaining = graph.product(f"{fmt}_ra3_reserve", "Remaining aRNA eluate",
                                    MaterialKind.MOLECULAR,state=recovered.state)
        graph.react(f"{fmt}_allocate_ra3_input", "Take 5 µL of aRNA eluate for ligation",
                    StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (ligation_input, remaining),
                    changes_molecule=False,source=finish_source)
        graph.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED, "Remainder lies outside the ligation aliquot."))
        graph.declare_reviewed_scope((dnase.id,dnase_conditions.id,beads.id,
                                      f"{fmt}_digest_depletion_probes",f"{fmt}_cleanup_depleted_arna",
                                      f"{fmt}_allocate_ra3_input"),finish_source)
        ligated_reference = ligated_arna()
        if fmt == "drop":
            ligated_reference = Construct([
                *depleted.chemical_state, ligated_reference.segments[-1],
            ], name="Representative barcoded VASA-drop aRNA with ligated RA3")
        ligated_view = Scene()
        ligated_view.strand("ligated aRNA", list(ligated_reference), mod3="SpC3",
                            label=ligated_reference.name)
        ligated_view.junction("ligated aRNA", ligated_reference.segments[-2].name,
                              ligated_reference.segments[-1].name, "aRNA–RA3 bond")
        ligated = graph.product(f"{fmt}_ra3_ligated", f"RA3-ligated VASA-{fmt} aRNA",
                                MaterialKind.MOLECULAR, state=ligated_view,
                                chemical_state=ligated_reference)
        graph.react(f"{fmt}_ra3_ligation", f"Ligate RA3 to VASA-{fmt} aRNA",
                    StepKind.LIGATION,
                    ((ligation_input, InputRole.TEMPLATE), (ra3, InputRole.STRUCTURAL),
                     (ligase, InputRole.CATALYST)), (ligated,), geometry=ra3_ligation_geometry(ra3.state, ligation_input.state))
        anneal_source = "VASA-seq published Methods, downstream library preparation, PMC9750877 line 390"
        anneal_hold = graph.input(f"{fmt}_rtp_anneal_conditions", "Source RTP anneal hold and rapid cooling",
                                  MaterialKind.CONDITION,source=anneal_source)
        primed = graph.product(f"{fmt}_rtp_primed", f"RA3-ligated VASA-{fmt} aRNA prepared with RTP",
                               MaterialKind.MOLECULAR,state=ligated.state,
                               chemical_state=ligated.chemical_state)
        carried_primer = graph.product(f"{fmt}_rtp_carried", "RTP already added before reverse transcriptase",
                                       MaterialKind.OLIGO,state=rtp.state)
        graph.react(f"{fmt}_rtp_anneal","Prepare adapter-ligated aRNA with RTP before reverse transcriptase",
                    StepKind.HYBRIDIZATION,
                    ((ligated,InputRole.TEMPLATE),(rtp,InputRole.STRUCTURAL),(anneal_hold,InputRole.CONDITION)),
                    (primed,carried_primer),source=anneal_source)
        graph.declare_reviewed_scope((anneal_hold.id,f"{fmt}_rtp_anneal"),anneal_source)
        cdna_state = Scene()
        copying = copied_cdna = None
        if fmt == "drop":
            copying = PrimerExtension(
                ligated.chemical_state, rtp.state,
                len(RA3), "The source-reported drop RTP anneals to RA3; the 5′ G overhangs.",
                template_mod3="SpC3",
            )
            copied_cdna = copying.product("Representative RTP-extended VASA-drop cDNA")
            cdna_state.strand("copied_cdna", list(copied_cdna), label=copied_cdna.name)
        else:
            cdna_state.strand("plate_cdna", [
                seg("Unassigned plate cDNA", "[plate cDNA and adapter boundaries]", placeholder=True),
            ], label="Plate cDNA; cited adapter and primer assignments unresolved")
        post_rt = Scene()
        copied_strand = next(iter(cdna_state.strands.values()))
        post_rt.strand(copied_strand.name, copied_strand.segs, label=copied_strand.label)
        rna_parent = primed.state.strands["ligated aRNA"]
        post_rt.strand("aRNA with RA3", rna_parent.segs, mod3=rna_parent.mod3,
                       label="Retained RNA–adapter template before RNase A")
        second = graph.product(f"{fmt}_second_cdna", f"RTP-primed VASA-{fmt} cDNA",
                               MaterialKind.MOLECULAR, state=post_rt, chemical_state=copied_cdna)
        graph.react(f"{fmt}_second_rt", f"Reverse-transcribe VASA-{fmt} aRNA from RTP",
                    StepKind.REVERSE_TRANSCRIPTION,
                    ((primed, InputRole.TEMPLATE), (carried_primer, InputRole.STRUCTURAL),
                     (rt, InputRole.CATALYST)), (second,), geometry=copying)
        rnase_a = graph.input(f"{fmt}_rnase_a", "RNase A after second reverse transcription", MaterialKind.CATALYST)
        digested_mixture = Scene()
        digested_mixture.strand(copied_strand.name, copied_strand.segs, label=copied_strand.label)
        digested_mixture.strand("RNA-derived material", [
            seg("RNA digestion products and possible residual template", "[RNA fragments]", placeholder=True),
        ], label="Copresent after RNase A before bead recovery")
        dna_only = graph.product(f"{fmt}_rna_depleted_cdna", f"VASA-{fmt} cDNA after RNA digestion",
                                 MaterialKind.MOLECULAR, state=digested_mixture, chemical_state=copied_cdna)
        graph.react(f"{fmt}_digest_rna", "Digest excess RNA before final PCR", StepKind.DIGESTION,
                    ((second, InputRole.TEMPLATE), (rnase_a, InputRole.CATALYST)), (dna_only,))
        recovery_source = "Published Methods, VASA-plate and VASA-drop downstream library preparation"
        beads = graph.input(f"{fmt}_post_rnase_beads", "AMPure XP for post-RNase cDNA recovery",
                            MaterialKind.SELECTION)
        recovered = graph.product(f"{fmt}_pcr_stock", "cDNA recovered in 20 µL water",
                                  MaterialKind.MOLECULAR, state=cdna_state, chemical_state=copied_cdna)
        separated = graph.product(f"{fmt}_post_rnase_waste", "Physically separated bead cleanup fractions",
                                   MaterialKind.WASTE)
        graph.react(f"{fmt}_recover_cdna", "Purify after RNA digestion with a 1× bead cleanup",
                    StepKind.CLEANUP, ((dna_only, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, separated), source=recovery_source)
        graph.discard(separated, "Physical cleanup fractions; exact molecular recovery is unassigned.")
        aliquot = graph.product(f"{fmt}_pcr_aliquot", "10 µL of recovered cDNA for indexing PCR",
                                 MaterialKind.MOLECULAR, state=cdna_state, chemical_state=copied_cdna)
        remainder = graph.product(f"{fmt}_pcr_remainder", "Remaining recovered cDNA",
                                   MaterialKind.MOLECULAR, state=cdna_state, chemical_state=copied_cdna)
        graph.react(f"{fmt}_allocate_pcr", "Select half of the recovered cDNA for indexing",
                    StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (aliquot, remainder),
                    changes_molecule=False, source=recovery_source)
        graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                     "Subsequent use of the other half remains open."))
        primers = graph.input(f"{fmt}_pcr_primers", f"VASA-{fmt} terminal PCR-primer set",
                              MaterialKind.MOLECULAR, inferred=True, source=unresolved)
        forward_state = reverse_state = None
        primer_source = unresolved
        pcr_geometry_limit = limitation
        if fmt == "drop":
            forward_state = drop_i5_primer("N" * INDEX_LEN)
            reverse_state = drop_i7_primer("N" * INDEX_LEN)
            primer_source = "Published Supplementary Table 12, VD_ILMN8 families with unassigned members"
            pcr_geometry_limit = (
                "The recovered aliquot is a single-stranded RTP-extended cDNA. "
                "Its modeled known intervals do not establish a complementary site for "
                "either published VD_ILMN8 3′ tail. The terminal library contains primer-derived "
                "sequence but cannot establish a site on the incoming cDNA. "
                "The distal adapter and linker intervals and first PCR copy remain open."
            )
        primer_forward = graph.product(f"{fmt}_pcr_forward", "Forward member of terminal PCR set",
                                      MaterialKind.OLIGO, state=forward_state,
                                      inferred=fmt == "plate", source=primer_source)
        primer_reverse = graph.product(f"{fmt}_pcr_reverse", "Reverse member of terminal PCR set",
                                      MaterialKind.OLIGO, state=reverse_state,
                                      inferred=fmt == "plate", source=primer_source)
        graph.react(f"{fmt}_pcr_components", "Identify the two roles in the terminal PCR set",
                    StepKind.GENERIC, ((primers, InputRole.TEMPLATE),),
                    (primer_forward, primer_reverse), changes_molecule=False)
        mix_label = ("25 µL NEBNext High-Fidelity 2× PCR Master Mix" if fmt == "plate"
                     else "25 µL KAPA HiFi HotStart PCR Mix")
        pcr_mix = graph.input(f"{fmt}_pcr_mix", mix_label, MaterialKind.MOLECULAR,
                              source=recovery_source)
        pcr_polymerase = graph.product(f"{fmt}_pcr_polymerase", "Polymerase from this master mix",
                                       MaterialKind.CATALYST)
        components = graph.product(f"{fmt}_pcr_mix_components", "Other master mix contributions",
                                   MaterialKind.MOLECULAR)
        graph.react(f"{fmt}_pcr_mix_inventory", "Identify co-present master mix contributions",
                    StepKind.GENERIC, ((pcr_mix, InputRole.TEMPLATE),), (pcr_polymerase, components),
                    changes_molecule=False, source=recovery_source)
        water_volume = 11 if fmt == "plate" else 10
        water = graph.input(f"{fmt}_pcr_water", f"{water_volume} µL separately added nuclease-free water",
                            MaterialKind.CONDITION, source=recovery_source)
        programs = {
            "plate": "98 °C for 30 s; 7–8 cycles of 98 °C for 10 s, 60 °C for 30 s and "
                     "72 °C for 30 s; 72 °C for 10 min",
            "drop": "After the first two cycles, 5–6 cycles of 98 °C for 20 s, "
                    "65 °C for 30 s and 72 °C for 40 s; "
                    "72 °C for 5 min",
        }
        program = graph.input(f"{fmt}_pcr_program", programs[fmt], MaterialKind.CONDITION,
                              source=recovery_source)
        reviewed.extend((pcr_mix.id, water.id, program.id, f"{fmt}_pcr_mix_inventory"))
        pcr_inputs = ((primer_forward, InputRole.STRUCTURAL), (primer_reverse, InputRole.STRUCTURAL),
                      (pcr_polymerase, InputRole.CATALYST), (components, InputRole.STRUCTURAL),
                      (water, InputRole.CONDITION))
        cycling_template = aliquot
        cycling_limit = pcr_geometry_limit
        if fmt == "drop":
            final = drop_library(aliquot.chemical_state)
            initial_program = graph.input("drop_founder_program", "98 °C for 2 min; then two cycles of 98 °C for 20 s, 55 °C for 30 s and 72 °C for 40 s",
                                          MaterialKind.CONDITION, source=recovery_source)
            founder_state = deepcopy(aliquot.state)
            founder_state.strand("founding copy class", (
                role("Possible early primer extension products; exact boundaries unassigned"),
            ), label="Alongside retained source cDNA")
            founded = graph.product("drop_founding_mixture", "Mixed cDNA preparation after the first two PCR cycles",
                                    MaterialKind.MOLECULAR, state=founder_state)
            carried = tuple(
                (graph.product(item.id + "_carried", item.label + " in the same PCR tube",
                               item.kind, state=item.state), port)
                for item, port in pcr_inputs
            )
            graph.react("drop_founder_cycles", "Run the first two VASA-drop cycles",
                        StepKind.PCR, ((aliquot, InputRole.TEMPLATE), *pcr_inputs,
                                       (initial_program, InputRole.CONDITION)),
                        (founded, *(item for item, _ in carried)), source=recovery_source,
                        geometry=PCRGeometry.unavailable(aliquot.state, reason=pcr_geometry_limit))
            graph.declare_reviewed_scope((initial_program.id, "drop_founder_cycles"), recovery_source)
            pcr_inputs = carried
            cycling_template = founded
            cycling_limit = (
                "The tube carries the RTP-derived strand and any founding products after the "
                "two lower-temperature cycles. The founding products' primer-occupied sites "
                "and boundaries remain unassigned."
            )
        library = graph.product(f"{fmt}_library", final.name, MaterialKind.LIBRARY,
                                state=final, inferred=True, source=unresolved)
        graph.react(f"{fmt}_pcr", f"PCR-complete the VASA-{fmt} library", StepKind.PCR,
                    ((cycling_template, InputRole.TEMPLATE), *pcr_inputs, (program, InputRole.CONDITION)),
                    (library,), geometry=PCRGeometry.unavailable(
                        cycling_template.state, reason=cycling_limit), source=primer_source)
        for cleanup_round in (1, 2):
            cleanup_id = f"{fmt}_pcr_cleanup_{cleanup_round}"
            cleanup_beads = graph.input(f"{cleanup_id}_beads", "AMPure XP for 0.8× cleanup",
                                        MaterialKind.SELECTION, source=recovery_source)
            recovered_library = graph.product(f"{cleanup_id}_library",
                                               f"Indexed VASA-{fmt} library after cleanup {cleanup_round}",
                                               MaterialKind.LIBRARY, state=library.state)
            waste = graph.product(f"{cleanup_id}_waste", "Physically separated cleanup fractions",
                                  MaterialKind.WASTE)
            graph.react(cleanup_id, f"Purify the indexed library with AMPure XP ({cleanup_round} of 2)",
                        StepKind.CLEANUP,
                        ((library, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION)),
                        (recovered_library, waste), changes_molecule=False, source=recovery_source)
            graph.discard(waste, "Physical cleanup fractions; exact molecular recovery is unassigned.")
            graph.declare_reviewed_scope((cleanup_beads.id, cleanup_id, recovered_library.id),
                                         recovery_source)
            library = recovered_library
        graph.sequence(library, SequencingPlan(
            limitation=limitation, acquired_roles=tuple(lengths),
            read_lengths=lengths, read_uses=uses))
        reviewed.extend((
            f"{fmt}_capture_oligo", f"{fmt}_rt", f"{fmt}_second_strand",
            f"{fmt}_ivt", f"{fmt}_depletion", f"{fmt}_ra3_ligation",
            f"{fmt}_second_rt", f"{fmt}_pcr_primers", f"{fmt}_pcr_components", f"{fmt}_pcr",
            f"{fmt}_library", f"{fmt}_post_rnase_beads", f"{fmt}_recover_cdna",
            f"{fmt}_allocate_pcr"))
    reviewed.extend(("plate_rnase_a", "plate_digest_rna", "drop_rnase_a", "drop_digest_rna"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
