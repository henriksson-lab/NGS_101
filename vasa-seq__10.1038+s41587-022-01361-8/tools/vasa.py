"""Molecular model for VASA-seq as defined by Salmen et al. (2022).

Supplementary Table 12 (`MOESM13`) prints the shared RA3/RTP pair and all 46+46
VASA-drop index primers; Supplementary Table 14 (`MOESM15`) names, for every oligo
it does *not* print, the publication it came from: the VASA-plate CEL-seq2 capture
primers to Muraro et al. 2016 (doi:10.1016/j.cels.2016.09.002, barcodes in
GSE176588), the VASA-plate RA3/RTP to Hashimshony et al. 2012
(doi:10.1016/j.celrep.2012.08.003), and the inDrop v3 bead barcoding to Briggs et
al. 2018 (doi:10.1126/science.aar5780). VASA Extended Data Figure 1b and the
independent inDrops v3 orders support an inferred local i7 contact. The exact
VASA-drop bead order and i5 finishing junction remain unassigned.
"""
from __future__ import annotations

import sys
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, feature, revcomp
from illumina import P5, P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5, TRUSEQ_SMALL_RNA_PCR_ARM
import nextera as nx
import seqprimers as sp
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from protocol_graph import (DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph,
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


PLATE_SOURCE = (
    "VASA-seq Methods and Supplementary Table 14 cite SORT-seq for the 5′ capture oligo "
    "and the plate PE1/PE2 finish. Muraro et al. 2016, Single-Cell mRNA Sequencing, names "
    "the Small RNA 5′ handle and Illumina TruSeq Small RNA primers. Sequences for the "
    "inferred common adapter and PCR arms are from Illumina document 1000000002694 v22."
)
PLATE_LIMIT = (
    "The plate diagram uses the common TruSeq Small RNA arms supported by the cited "
    "SORT-seq preparation. The run reports eight i7 cycles. The vendor's reference RPI "
    "family has six-base indexes. The historical PE2 index width and member are unassigned."
)
DROP_I7_SOURCE = (
    "VASA-seq Extended Data Figure 1b and Supplementary Table 12; "
    "Tattikota et al. eLife 2020, Single hemocyte encapsulation and sequencing, "
    "independent inDrops v3 bead and PCR stock orders."
)
DROP_LIMIT = (
    "A 15-base common tract supports an inferred i7 contact and P7 arm. "
    "The printed drop i5 priming arm has no complementary site in the printed RA3/RTP region. "
    "The i5 handoff, reciprocal duplex and exact sequencing-primer contacts remain open."
)
PCR_PRIMER_EXCEPTIONS = {
    "plate_pcr": (
        "VASA-seq Methods delegate plate PE1/PE2 to original CEL-seq and SORT-seq. "
        "SORT-seq names the TruSeq Small RNA family, supporting the fixed arms of the "
        "candidate PE2. VASA reports eight index cycles, while the reference RPI orders "
        "carry six-base indexes. The original complete plate PE2 order and index width remain open."
    ),
}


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
            inferred("bead linker", "[inter-barcode linker unassigned]"),
            seg("barcode 2", "N" * DROP_BARCODE_LEN, "cbc", placeholder=True, feature=DROP_BC2),
            ufi,
        ]
    else:
        identifiers = [ufi, seg("cell barcode", "N" * PLATE_BARCODE_LEN, "cbc", placeholder=True)]
    arms = [inferred(f"{fmt} upstream T7 region", f"[{fmt} upstream capture region]")]
    if fmt == "plate":
        arms.append(seg("TruSeq Small RNA 5′ arm", TRUSEQ_SMALL_RNA_RA5, "r1", inferred=True))
    else:
        arms.append(seg("i7-side common tract", DROP_COMMON, inferred=True))
    return Construct([*arms, *identifiers, seg("oligo-dT", "T" * 12, inferred=True)],
                     name=f"VASA-{fmt} capture oligo (schematic)")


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


def plate_primers():
    rp1_arm = TRUSEQ_SMALL_RNA_RA5.removesuffix("CGATC")
    forward = Construct([
        seg("P5", P5, "p5", inferred=True),
        seg("RP1 priming arm", rp1_arm, "r1", inferred=True),
    ], name="Inferred plate RP1 family")
    reverse = Construct([
        seg("P7", P7, "p7", inferred=True),
        inferred("i7", "[plate index; width unassigned]", "cbc"),
        seg("RPI priming arm", TRUSEQ_SMALL_RNA_PCR_ARM, "r2", inferred=True),
    ], name="Inferred plate RPI family")
    return forward, reverse


def plate_library(copied_cdna):
    forward, reverse = plate_primers()
    first = PrimerExtension(copied_cdna, forward, len(forward.segments[-1]),
                            "The candidate RP1 3′ arm anneals to the copied 5′ Small RNA adapter.")
    second = PrimerExtension(first.product("RP1-initiated strand"), reverse, len(RA3),
                             "The candidate RPI 3′ arm anneals to the RA3 copy on the first PCR daughter.")
    product = PrimerExtension(
        second.product("RPI-initiated strand"), forward, len(forward.segments[-1]),
        "Reciprocal copying preserves both PCR-added termini in the plate duplex.",
    ).product("Inferred VASA-plate TruSeq Small RNA library")
    old_names = ("P5", "RP1 arm", "Read 1 arm continuation", "UFI", "cell barcode",
                 "poly(T)", "RNA-derived insert", "RPI arm complement", "i7", "P7 complement")
    return Construct(tuple(replace(part, name=name) for name, part in zip(old_names, product, strict=True)),
                     name=product.name), second


def drop_library(copied_cdna: Construct, i7_daughter: Construct) -> Construct:
    """Build the VASA-drop readout with a supported i7-side inference."""
    interval_names = ("fragment cDNA", "poly(A) copy", "UFI'", "barcode 2'",
                      "bead linker", "barcode 1'", "common sequence'")
    copied_interval = copied_cdna.slice("5′ / fragment cDNA'", "5′ / i7-side common tract'")
    read_interval = tuple(replace(part, name=name)
                          for part, name in zip(copied_interval, interval_names, strict=True))
    p7, i7 = i7_daughter.segments[:2]
    con = Construct([
        # The printed VD_ILMN8_i5 oligos (Table 12) place P5 immediately 5' of the i5
        # window, and the source reports an 8-cycle Index 2 read used to demultiplex.
        # A sequenced molecule carrying that i5 therefore carries the printed P5 tail;
        # standard Illumina flow-cell chemistry also requires P5 at this end. The
        # junction between S5 and the insert stays open (RA3/RTP lacks an S5 site).
        seg("P5", P5, "p5", inferred=True),
        seg("i5", "N" * INDEX_LEN, "cbc", placeholder=True),
        seg("S5 primer-derived interval", nx.S5, "s5", inferred=True),
        inferred("i5 junction", "[i5-to-insert junction unassigned]"),
        *read_interval,
        seg("i7'", revcomp(i7.top), "cbc", placeholder=True),
        seg("P7 complement", revcomp(p7.top), "p7", inferred=True),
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
    plate = graph.sequencing["plate_pcr_cleanup_2_library"].library
    drop = graph.sequencing["drop_pcr_cleanup_2_library"].library
    _require_order(plate, ("UFI", "cell barcode", "poly(T)"))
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
        ("plate", plate_input, PLATE_LIMIT,
         {"Read 1": 26, "Index 1 (i7)": 8, "Read 2": 135},
         {"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"}),
        ("drop", drop_input, DROP_LIMIT,
         {"Read 1": 247, "Index 1 (i7)": 31, "Index 2 (i5)": 8, "Read 2": 14},
         {"Read 1": "include", "Index 1 (i7)": "extract",
          "Index 2 (i5)": "demultiplex", "Read 2": "extract"}),
    )
    reviewed = [
        "total_rna", "heat_condition", "fragmentation", "repair_enzymes", "end_repair",
        "poly_a_polymerase", "poly_a_tailing", "format_split", "reverse_transcriptase",
        "ds_polymerase", "t7_polymerase", "rnase_h", "ra3", "rna_ligase", "rtp"]
    for fmt, branch_input, limitation, lengths, uses in branch_data:
        capture = graph.input(f"{fmt}_capture_oligo", f"VASA-{fmt} capture oligo",
                              MaterialKind.OLIGO, state=capture_primer(fmt), inferred=True,
                              source=DROP_I7_SOURCE if fmt == "drop" else unresolved)
        ivt_template_state = ivt_template(fmt)
        first_view = Scene()
        first_view.strand("first cDNA", list(ivt_template_state))
        first = graph.product(f"{fmt}_first_strand", f"VASA-{fmt} barcoded first-strand cDNA",
                              MaterialKind.MOLECULAR, state=first_view,
                              inferred=True, source=unresolved)
        rt_inputs = ((branch_input, InputRole.TEMPLATE), (capture, InputRole.STRUCTURAL))
        rt_source = unresolved
        if fmt == "drop":
            rt_source = "Salmen et al. published VASA-drop Methods, PMC9750877 JATS line 386"
            drop_rt = graph.input("drop_rt_enzyme", "SuperScript III in the reverse-transcription injection",
                                  MaterialKind.CATALYST, source=rt_source)
            drop_dntps = graph.input("drop_rt_dntps", "dNTPs in the injected mixture", MaterialKind.MOLECULAR,
                                     source=rt_source)
            drop_rt_hold = graph.input("drop_rt_hold", "50 °C for 2 h in the collected droplet fraction",
                                       MaterialKind.CONDITION, source=rt_source)
            rt_inputs += ((drop_rt, InputRole.CATALYST), (drop_dntps, InputRole.NUCLEOTIDES),
                          (drop_rt_hold, InputRole.CONDITION))
            graph.declare_reviewed_scope((drop_rt.id, drop_dntps.id, drop_rt_hold.id), rt_source)
        else:
            rt_inputs += ((rt, InputRole.CATALYST),)
        graph.react(f"{fmt}_rt", f"Barcode and reverse-transcribe VASA-{fmt} RNA",
                    StepKind.REVERSE_TRANSCRIPTION,
                    rt_inputs, (first,), source=rt_source)
        template_view = schematic_duplex(ivt_template_state)
        template_view.strands["top"].label = "Promoter-bearing coding DNA strand"
        template_view.strands["bottom"].label = "Complementary T7 template DNA strand"
        template = graph.product(f"{fmt}_ivt_template", ivt_template_state.name,
                                 MaterialKind.MOLECULAR, state=template_view,
                                 chemical_state=ivt_template_state, inferred=True, source=unresolved)
        if fmt == "drop":
            drop_source = rt_source
            heat_stop = graph.input("drop_rt_heat_stop", "70 °C for 20 min", MaterialKind.CONDITION,
                                    source=drop_source)
            stopped = graph.product("drop_heat_stopped_cdna", "Droplets containing heat-stopped first-strand cDNA",
                                    MaterialKind.MOLECULAR, state=first.state)
            graph.react("drop_stop_rt", "Heat-inactivate reverse transcription before breaking the droplets",
                        StepKind.THERMAL_TREATMENT,
                        ((first, InputRole.TEMPLATE), (heat_stop, InputRole.CONDITION)), (stopped,),
                        changes_molecule=False, source=drop_source)
            demulsifier = graph.input("drop_demulsifier", "HFE-7500 and perfluoro-1-octanol workup",
                                       MaterialKind.CONDITION, source=drop_source)
            recovered_droplets = graph.product("drop_recovered_cdna", "First-strand cDNA recovered from one drop fraction",
                                               MaterialKind.MOLECULAR, state=first.state)
            oil = graph.product("drop_discarded_oil", "Physically removed mineral and fluorocarbon oil",
                                MaterialKind.WASTE)
            graph.react("drop_demulsify_cdna", "Break the emulsion and recover the fraction for inDrop workup",
                        StepKind.EXTRACTION, ((stopped, InputRole.TEMPLATE), (demulsifier, InputRole.CONDITION)),
                        (recovered_droplets, oil), changes_molecule=False, source=drop_source)
            graph.discard(oil, "The removed oil leaves the preparation. Loss of individual cDNA classes is unassigned.")
            graph.declare_reviewed_scope((heat_stop.id, "drop_stop_rt", demulsifier.id, "drop_demulsify_cdna"),
                                         drop_source)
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
        graph.react(f"{fmt}_allocate_ra3_input", "Take an aRNA aliquot for ligation",
                    StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (ligation_input, remaining),
                    changes_molecule=False,source=finish_source)
        graph.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED, "Remainder lies outside the ligation aliquot."))
        graph.declare_reviewed_scope((dnase.id,dnase_conditions.id,beads.id,
                                      f"{fmt}_digest_depletion_probes",f"{fmt}_cleanup_depleted_arna",
                                      f"{fmt}_allocate_ra3_input"),finish_source)
        branch_ra3, branch_rtp = ra3, rtp
        if fmt == "plate":
            branch_ra3 = graph.input("plate_ra3", "Candidate plate RA3 adapter", MaterialKind.ADAPTER,
                                     state=ra3_end(), inferred=True, source=PLATE_SOURCE)
            branch_rtp = graph.input("plate_rtp", "Candidate plate RTP primer", MaterialKind.OLIGO,
                                     state=rtp.state, inferred=True, source=PLATE_SOURCE)
            graph.declare_reviewed_scope((branch_ra3.id, branch_rtp.id), PLATE_SOURCE)
        ligated_reference = Construct([
            *depleted.chemical_state, ligated_arna().segments[-1],
        ], name=f"Representative barcoded VASA-{fmt} aRNA with ligated RA3")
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
                    ((ligation_input, InputRole.TEMPLATE), (branch_ra3, InputRole.STRUCTURAL),
                     (ligase, InputRole.CATALYST)), (ligated,), geometry=ra3_ligation_geometry(branch_ra3.state, ligation_input.state))
        anneal_source = "VASA-seq published Methods, downstream library preparation, PMC9750877 line 390"
        anneal_hold = graph.input(f"{fmt}_rtp_anneal_conditions", "Source RTP anneal hold and rapid cooling",
                                  MaterialKind.CONDITION,source=anneal_source)
        primed = graph.product(f"{fmt}_rtp_primed", f"RA3-ligated VASA-{fmt} aRNA prepared with RTP",
                               MaterialKind.MOLECULAR,state=ligated.state,
                               chemical_state=ligated.chemical_state)
        carried_primer = graph.product(f"{fmt}_rtp_carried", "RTP already added before reverse transcriptase",
                                       MaterialKind.OLIGO,state=branch_rtp.state)
        graph.react(f"{fmt}_rtp_anneal","Prepare adapter-ligated aRNA with RTP before reverse transcriptase",
                    StepKind.HYBRIDIZATION,
                    ((ligated,InputRole.TEMPLATE),(branch_rtp,InputRole.STRUCTURAL),(anneal_hold,InputRole.CONDITION)),
                    (primed,carried_primer),source=anneal_source)
        graph.declare_reviewed_scope((anneal_hold.id,f"{fmt}_rtp_anneal"),anneal_source)
        cdna_state = Scene()
        copying = PrimerExtension(
            ligated.chemical_state, branch_rtp.state,
            len(RA3), "RTP anneals to the ligated RA3 arm with its 5′ G overhanging.",
            template_mod3="SpC3",
        )
        copied_cdna = copying.product(f"Representative RTP-extended VASA-{fmt} cDNA")
        cdna_state.strand("copied_cdna", list(copied_cdna), label=copied_cdna.name)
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
        forward_state, reverse_state = (plate_primers() if fmt == "plate" else (None, None))
        primer_source = PLATE_SOURCE
        if fmt == "drop":
            forward_state = drop_i5_primer("N" * INDEX_LEN)
            reverse_state = drop_i7_primer("N" * INDEX_LEN)
            primer_source = "Published Supplementary Table 12, VD_ILMN8 families with unassigned members"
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
        cycling_limit = limitation
        if fmt == "plate":
            final, reciprocal = plate_library(aliquot.chemical_state)
        if fmt == "drop":
            initial_program = graph.input("drop_founder_program", "98 °C for 2 min; then two cycles of 98 °C for 20 s, 55 °C for 30 s and 72 °C for 40 s",
                                          MaterialKind.CONDITION, source=recovery_source)
            i7_geometry = StrandPCRGeometry(aliquot.state, (
                PCRStrandContact("copied_cdna", primer_reverse.id, reverse_state, len(DROP_COMMON)),
            ), "The inferred copied 15-base tract pairs with the published i7 primer tail. "
               "The printed i5 contact remains open.")
            i7_product = i7_geometry.bindings()[0].product("Inferred i7-initiated PCR daughter")
            final = drop_library(aliquot.chemical_state, i7_product)
            founder_state = deepcopy(aliquot.state)
            founder_state.strand("i7 daughter", list(i7_product), label=i7_product.name)
            founded = graph.product("drop_founding_mixture", "cDNA and inferred i7 daughter after early PCR",
                                    MaterialKind.MOLECULAR, state=founder_state, inferred=True,
                                    source=DROP_I7_SOURCE)
            carried = tuple(
                (graph.product(item.id + "_carried", item.label + " in the same PCR tube",
                               item.kind, state=item.state), port)
                for item, port in pcr_inputs
            )
            graph.react("drop_founder_cycles", "Run the first two VASA-drop cycles",
                        StepKind.PCR, ((aliquot, InputRole.TEMPLATE), *pcr_inputs,
                                       (initial_program, InputRole.CONDITION)),
                        (founded, *(item for item, _ in carried)), source=recovery_source,
                        geometry=i7_geometry)
            graph.declare_reviewed_scope((initial_program.id, "drop_founder_cycles"), recovery_source)
            pcr_inputs = carried
            cycling_template = founded
            cycling_limit = (
                "The inferred i7 daughter carries P7. The published RA3/RTP region does not "
                "establish a site for i5 or the complementary full-length PCR copy."
            )
        geometry = (
            StrandPCRGeometry(aliquot.state, (
                PCRStrandContact("copied_cdna", primer_forward.id, forward_state,
                                 len(forward_state.segments[-1])),
            ), "Candidate RP1 binds the RA5 copy on recovered plate cDNA. "
               "The complementary RPI contact is on the daughter.")
            if fmt == "plate" else PCRGeometry.unavailable(cycling_template.state, reason=cycling_limit)
        )
        library = graph.product(f"{fmt}_library", final.name, MaterialKind.LIBRARY,
                                state=final, inferred=True, source=primer_source)
        graph.react(f"{fmt}_pcr", f"PCR-complete the VASA-{fmt} library", StepKind.PCR,
                    ((cycling_template, InputRole.TEMPLATE), *pcr_inputs, (program, InputRole.CONDITION)),
                    (library,), geometry=geometry, source=primer_source)
        if fmt == "plate":
            graph.annotate(DetailView("plate_pcr", "RPI contact on the RP1 daughter",
                                      reciprocal.statement, state=reciprocal.rows()))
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
        plate_contacts = (
            sp.SeqPrimer("Read 1", "Candidate Small RNA Read 1 contact", TRUSEQ_SMALL_RNA_RA5),
            sp.SeqPrimer("Read 2", "Candidate Small RNA Read 2 contact", TRUSEQ_SMALL_RNA_PCR_ARM),
            sp.SeqPrimer("Index 1 (i7)", "Candidate Small RNA index contact",
                         revcomp(TRUSEQ_SMALL_RNA_PCR_ARM)),
        ) if fmt == "plate" else ()
        graph.sequence(library, SequencingPlan(
            library=final, primers=plate_contacts, limitation=limitation, acquired_roles=tuple(lengths),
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
