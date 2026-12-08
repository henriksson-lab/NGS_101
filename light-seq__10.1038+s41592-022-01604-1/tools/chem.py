"""Light-directed covalent spatial barcoding and Light-Seq library chemistry.

Light-Seq's final library is a deliberately asymmetric Nextera product: a custom
S5XX.GATE primer selects the original GATE end while a normal N7XX primer selects a
tagmented end.  Keeping that assembly here makes the read structure a consequence of
the published oligos rather than a prose assertion in the page builder.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, Scene, Segment, feature, inline_sequence, oligo, revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import chain, molecule, role


RT_5N_3G = "TTTACACGATTGAGTTATNNNNNGGG"
RT_DOCK = RT_5N_3G[:-8]
GATE = "GGAGTTGGAGTGAGTGGATGAGTGATG"
GATC = "GAGAATGTGAGTGAAGATGTATGGTGA"
GATC_20T = GATC + "T" * 20

# Verbatim base strings from the protocols.io oligo table. Modifications are kept in
# the display strings below because cnvK and the 3-prime dyes are not ordinary bases.
BARCODE_1 = GATE + "D" * 12 + "TATGGATGAGTTATATAACTCA"
BARCODE_2 = GATE + "D" * 12 + "GTTAGGTGAGTTATATAACTCA"
BARCODE_3 = GATE + "D" * 12 + "AGGGTATGAGTTATATAACTCA"
BARCODE_DOCK_TAIL = "TCGTGTAAAT"
BARCODE_1_AS_WRITTEN = BARCODE_1 + "[cnvK]" + BARCODE_DOCK_TAIL + "[Cy5-3]"
BARCODE_2_AS_WRITTEN = BARCODE_2 + "[cnvK]" + BARCODE_DOCK_TAIL + "[Cy3-3]"
BARCODE_3_AS_WRITTEN = BARCODE_3 + "[cnvK]" + BARCODE_DOCK_TAIL + "[Fl-3]"

READ1_PRIMER = "CGCC" + GATE
INDEX2_PRIMER = revcomp(READ1_PRIMER)
S502_INDEX = "CTCTCTAT"
S502_GATE = il.P5 + S502_INDEX + READ1_PRIMER
N701_INDEX = "TCGCCTTA"
N701 = il.P7 + N701_INDEX + nx.S7


UMI = feature("light_seq.umi", "umi", "random",
              note="12 IUPAC D positions in the published barcode strand")
ROI = feature("light_seq.roi", "spatial_barcode", "fixed",
              note="six-base ROI identity parsed by the authors' analysis code")
I5 = feature("light_seq.i5", "sample_index", "fixed",
             note="representative S502 index")
I7 = feature("light_seq.i7", "sample_index", "fixed",
             note="representative N701 index")


def final_library() -> tuple[Construct, tuple]:
    """Representative S502/N701 library, checked against all four run primers."""
    lib = Construct([
        seg("P5", il.P5, "p5"),
        seg("i5 S502", S502_INDEX, "cbc", feature=I5),
        seg("custom Read 1 landing prefix", "CGCC", "r1"),
        seg("GATE", GATE, "r1"),
        seg("12-nt UMI", "D" * 12, "umi", placeholder=True, feature=UMI),
        seg("ROI barcode 1", "TATGGA", "cbc", feature=ROI),
        seg("barcode constant", "TGAGTTAT"),
        role("cross-junction and captured transcript cDNA", inferred=True),
        seg("right mosaic end reverse complement", nx.ME_RC, "me"),
        seg("S7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 N701 reverse complement", revcomp(N701_INDEX), "cbc", feature=I7),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="representative Light-Seq S502/N701 library")
    primers = (
        sp.custom("Read 1", "P5.GATE custom Read 1", READ1_PRIMER,
                  "Light-Seq protocols.io protocol, oligo table"),
        sp.NEXTERA["I1"],
        sp.custom("Index 2 (i5)", "GATE*.P5* custom i5", INDEX2_PRIMER,
                  "Light-Seq protocols.io protocol, oligo table",
                  "The protocol reports inefficient i5 index sequencing on NovaSeq and recommends unique i7 indexes."),
        sp.NEXTERA["R2"],
    )
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("Light-Seq final library: " + "; ".join(problems))
    return lib, primers


def workflow():
    spatial = feature("light_seq.roi.workflow", "spatial_barcode", "fixed")
    umi = feature("light_seq.umi.workflow", "umi", "random")
    return chain(molecule("fixed, permeabilized tissue RNA", (
        role("RNA template"),)), (
        ("Prime total RNA in situ with RT.5N.3G and reverse-transcribe",
         molecule("RNA–cDNA hybrid", (
             role("RNA template"), role("cDNA"), role("5-prime docking site"))),
         "Five random bases followed by three G bases prime RNAs without requiring poly(A); the primer's 5-prime constant becomes the barcode docking site."),
        ("Add a 3-prime poly(dA) tail to cDNA",
         molecule("A-tailed RNA–cDNA hybrid", (
             role("RNA template"), role("cDNA"), role("poly(dA)"),
             role("5-prime docking site"))),
         "Terminal transferase creates the handle used by GATC.20T during cross-junction synthesis."),
        ("Hybridize a cnvK barcode and illuminate only the selected ROI",
         molecule("photocrosslinked barcode–cDNA complex", (
             role("GATE PCR handle"),
             role("12-nt UMI", length_bp=12, molecular_feature=umi),
             role("ROI barcode", length_bp=6, molecular_feature=spatial),
             role("cnvK covalent photocrosslink"), role("docking site"),
             role("cDNA"), role("RNA template"))),
         "UV makes an interstrand covalent bond only inside the optical mask. A stringent formamide wash removes hybridized but non-crosslinked barcode strands; orthogonal barcodes can label further ROIs."),
        ("Digest RNA with RNase H and collect crosslinked barcode–cDNA",
         molecule("released crosslinked DNA complex", (
             role("barcode strand"), role("cnvK covalent photocrosslink"),
             role("cDNA"), role("poly(dA)"))),
         "The sample remains on the slide. RNase H releases the selected cDNAs by cleaving their RNA templates."),
        ("Extend GATC.20T across the cross-junction",
         molecule("single stitched readout strand", (
             role("GATC handle"), role("captured transcript cDNA"),
             role("cross-junction P domain"),
             role("ROI barcode", length_bp=6, molecular_feature=spatial),
             role("12-nt UMI", length_bp=12, molecular_feature=umi),
             role("GATE handle"))),
         "Bst DNA polymerase large fragment extends to the crosslink, then the shared P domain forms a three-way junction and branch-migrates onto the barcode template. The new product contains barcode and cDNA on one uncrosslinked strand."),
        ("Amplify with GATE and GATC primers",
         molecule("Light-Seq amplicon", (
             role("GATE"), role("12-nt UMI", length_bp=12, molecular_feature=umi),
             role("ROI barcode", length_bp=6, molecular_feature=spatial),
             role("captured transcript cDNA"), role("GATC"))),
         "The authors choose the endpoint from a small qPCR aliquot to avoid over-amplification."),
        ("Tagment, then select GATE-to-Nextera fragments with S5XX.GATE and N7XX",
         molecule("indexed Light-Seq library", (
             role("P5 and i5"), role("custom GATE Read 1 site"),
             role("12-nt UMI", length_bp=12, molecular_feature=umi),
             role("ROI barcode", length_bp=6, molecular_feature=spatial),
             role("captured transcript cDNA"), role("Nextera S7, i7 and P7"))),
         "Unlike ordinary Nextera XT, the custom S50X.GATE i5-side primer anchors PCR at the original GATE end (12 cycles with NPM). The opposite end is a random Nextera tagmentation boundary. 0.9× AMPure cleanup follows."),
    ))


def oligos():
    return (
        f"RT.5N.3G — {inline_sequence(RT_5N_3G, 'RT.5N.3G')}",
        oligo("GATE.D12.B1", (Segment("barcode strand", BARCODE_1, placeholder=True),
              Segment("photocrosslinker", "[cnvK]", placeholder=True),
              Segment("docking tail", "TCGTGTAAAT")), three="[Cy5-3]-3′"),
        oligo("GATE.D12.B2", (Segment("barcode strand", BARCODE_2, placeholder=True),
              Segment("photocrosslinker", "[cnvK]", placeholder=True),
              Segment("docking tail", "TCGTGTAAAT")), three="[Cy3-3]-3′"),
        oligo("GATE.D12.B3", (Segment("barcode strand", BARCODE_3, placeholder=True),
              Segment("photocrosslinker", "[cnvK]", placeholder=True),
              Segment("docking tail", "TCGTGTAAAT")), three="[Fl-3]-3′"),
        f"GATC.20T — {inline_sequence(GATC_20T, 'GATC.20T')}",
        f"GATE PCR primer — {inline_sequence(GATE, 'GATE PCR primer')}",
        f"GATC PCR primer — {inline_sequence(GATC, 'GATC PCR primer')}",
        f"P5.GATE custom Read 1 — {inline_sequence(READ1_PRIMER, 'P5.GATE')}",
        f"GATE*.P5* custom i5 — {inline_sequence(INDEX2_PRIMER, 'GATE*.P5*')}",
        f"S502.GATE example — {inline_sequence(S502_GATE, 'S502.GATE')}",
        f"Next.N701 example — {inline_sequence(N701, 'Next.N701')}",
    )


# Supplementary Information oligo table (MOESM1, extracted lines 1145-1265); the
# authors' protocols.io procedure prints the same RT, GATC.20T, GATE/GATC and S502.GATE bases.
OLIGO_TABLE = "Kishi et al. 2022 Supplementary Information oligo table"


def _printed(name: str, sequence: str) -> Construct:
    """A whole oligo exactly as printed (no modifications in the table)."""
    return Construct([Segment(name, sequence)])


def cdna_docking_scene(*, tailed=False, crosslinked=False, rna_present=True):
    """Draw the selected retinal cDNA dock and its barcode contact."""
    scene = Scene()
    parts = [
        Segment("Dock distal bases", RT_DOCK[:-9]),
        Segment("Dock base opposite cnvK", RT_DOCK[-9:-8]),
        Segment("Dock by the ROI junction", RT_DOCK[-8:]),
        role("cDNA insert and RT priming bases"),
    ]
    if tailed:
        parts.append(role("3′ poly(dA) tail"))
    scene.strand("cdna", parts, label="Selected cDNA")
    if crosslinked:
        # The eight bases of the P domain pair with the last eight dock bases.
        # cnvK carries the covalent connection in that duplex.
        split = len(GATE)
        barcode = [
            Segment("GATE", GATE),
            Segment("12-nt UMI", "D" * 12, "umi", placeholder=True, feature=UMI),
            Segment("Outer nuclear layer barcode", BARCODE_1[split + 12:split + 18],
                    "cbc", feature=ROI),
            Segment("Barcode constant", BARCODE_1[split + 18:split + 26]),
            Segment("P domain on the original barcode", BARCODE_1[-8:]),
            Segment("cnvK crosslink", "X", placeholder=True),
            Segment("Barcode docking tail", BARCODE_DOCK_TAIL[:-1]),
            Segment("Terminal unpaired T", BARCODE_DOCK_TAIL[-1:]),
        ]
        scene.anneal(
            "barcode", barcode, to="cdna",
            pair=("P domain on the original barcode", "Dock by the ROI junction"),
            unpaired=tuple(part.name for part in barcode[:4]) + ("cnvK crosslink",),
            label="Original ONL barcode · Cy5",
        )
        scene.mark("barcode", "cnvK crosslink", "Covalent link to the cDNA dock")
    if rna_present:
        scene.strand("rna", [role("template RNA opposite the cDNA insert; exact occupancy open")],
                     label="RNA component, insert pairing omitted")
        scene.blank("rna")
    return scene


def stitched_barcode_strand() -> Construct:
    """Track one productive barcode-1 strand from the Fig. 3b cross-junction reaction."""
    roi = BARCODE_1[len(GATE) + 12:len(GATE) + 18]
    constant = BARCODE_1[len(GATE) + 18:len(GATE) + 26]
    return Construct([
        seg("GATC", GATC),
        seg("GATC.20T primer tract", GATC_20T[len(GATC):]),
        role("copied cDNA and transcript-specific boundaries", inferred=True),
        role("cross-junction interval", inferred=True),
        seg("copied barcode constant", revcomp(constant), inferred=True),
        seg("copied ROI barcode 1", revcomp(roi), "cbc", feature=ROI, inferred=True),
        seg("copied UMI", "H" * 12, "umi", placeholder=True, bottom="D" * 12,
            feature=UMI, inferred=True),
        seg("copied GATE", revcomp(GATE), inferred=True),
    ], name="productive GATC.20T-derived barcode-1 strand")


def _single_strand(reference: Construct) -> Scene:
    scene = Scene()
    scene.strand("tracked", list(reference), label=reference.name)
    return scene


def _graph(spec):
    source = spec.SOURCE
    graph = ProtocolGraph(spec.TITLE, authority=source)
    rna = graph.input("tissue_rna", "fixed permeabilized tissue RNA",
                      MaterialKind.BIOLOGICAL,
                      state=molecule("fixed tissue RNA", (role("RNA templates in situ"),)),
                      primary=True)
    rt_primer = graph.input("rt_primer", "RT.5N.3G random RT primer", MaterialKind.OLIGO,
                            state=_printed("RT.5N.3G", RT_5N_3G), source=OLIGO_TABLE)
    rt_enzyme = graph.input("reverse_transcriptase", "Maxima H Minus reverse transcriptase (22 °C, 12-cycle 8–42 °C ramp, 42 °C 30 min)",
                            MaterialKind.CATALYST)
    cdna = graph.product("cdna", "RNA–cDNA hybrids carrying the docking site",
                         MaterialKind.MOLECULAR, state=cdna_docking_scene())
    graph.react("reverse_transcribe", "Random-prime total RNA in situ",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (rt_enzyme, InputRole.CATALYST)), (cdna,))
    tdt = graph.input("tdt", "terminal transferase with 1 mM dATP and 25 µM ddATP (37 °C, 45 min)", MaterialKind.CATALYST)
    tailed = graph.product("tailed", "poly(dA)-tailed RNA–cDNA hybrids",
                           MaterialKind.MOLECULAR, state=cdna_docking_scene(tailed=True))
    graph.react("tail", "Add a 3-prime poly(dA) tail to cDNA", StepKind.TAILING,
                ((cdna, InputRole.TEMPLATE), (tdt, InputRole.CATALYST)), (tailed,))
    barcode = graph.input("barcode", "cnvK ROI-barcode oligo", MaterialKind.OLIGO)
    uv = graph.input("uv_mask", "ROI-specific illumination condition", MaterialKind.CONDITION)
    linked = graph.product("linked", "photocross-linked barcode–cDNA complexes",
                           MaterialKind.MOLECULAR,
                           state=cdna_docking_scene(tailed=True, crosslinked=True))
    graph.react("photocrosslink", "Hybridize barcode and illuminate the selected ROI",
                StepKind.HYBRIDIZATION,
                ((tailed, InputRole.TEMPLATE), (barcode, InputRole.STRUCTURAL),
                 (uv, InputRole.CONDITION)), (linked,))
    rnase = graph.input("rnase_h", "RNase H in ThermoPol buffer (37 °C), then 75 °C heat inactivation with GATC.20T", MaterialKind.CATALYST)
    released = graph.product("released", "released cross-linked DNA complexes",
                             MaterialKind.MOLECULAR,
                             state=cdna_docking_scene(tailed=True, crosslinked=True, rna_present=False))
    release_remainder = graph.product("release_remainder", "Other material after RNase H release",
                                      MaterialKind.MOLECULAR)
    graph.react("remove_rna", "Digest RNA and release selected cDNA", StepKind.DIGESTION,
                ((linked, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
                (released, release_remainder))
    graph.mark_terminal(Terminal(
        release_remainder.id, Disposition.UNRESOLVED,
        "RNA fragments and tissue-associated material are outside the illustrated selected "
        "complex. Component-specific recovery is unassigned.",
    ))
    gatc = graph.input("gatc_20t", "GATC.20T cross-junction primer", MaterialKind.OLIGO,
                       state=_printed("GATC.20T", GATC_20T), source=OLIGO_TABLE)
    bst = graph.input("bst", "Bst DNA polymerase large fragment (37 °C 30 min, 80 °C inactivation)", MaterialKind.CATALYST)
    stitched_reference = stitched_barcode_strand()
    stitched = graph.product("stitched", "single stitched barcode–cDNA readout strands",
                             MaterialKind.MOLECULAR, state=_single_strand(stitched_reference),
                             chemical_state=stitched_reference, inferred=True)
    stitched_template = graph.product("stitch_originals", "Possible original crosslinked templates",
                                      MaterialKind.MOLECULAR, state=released.state)
    graph.react("stitch", "INFERRED productive strand — Extend GATC.20T across the cross-junction", StepKind.EXTENSION,
                ((released, InputRole.TEMPLATE), (gatc, InputRole.STRUCTURAL),
                 (bst, InputRole.CATALYST)), (stitched, stitched_template))
    graph.mark_terminal(Terminal(
        stitched_template.id, Disposition.UNRESOLVED,
        "Copying produces an uncrosslinked strand. It does not determine the physical "
        "fate of the original covalently linked complex.",
    ))
    gate = graph.input("gate_primer", "GATE PCR primer", MaterialKind.OLIGO,
                       state=_printed("GATE", GATE), source=OLIGO_TABLE)
    gatc_pcr = graph.input("gatc_primer", "GATC PCR primer", MaterialKind.OLIGO,
                           state=_printed("GATC", GATC), source=OLIGO_TABLE)
    pcr_enzyme = graph.input("pcr_polymerase", "KAPA HiFi HotStart polymerase",
                             MaterialKind.CATALYST)
    qc_source = ("Authors’ Light-Seq protocol v1, pp. 31–34, qPCR to Determine Amplification "
                 "Cycle Number and Amplification of Full Samples")
    test_sample = graph.product("test_pcr_sample", "Cross-junction synthesis aliquot for test qPCR",
                                MaterialKind.QC, state=stitched.state)
    production = graph.product("production_pcr_sample", "Remaining stitched material for bulk PCR",
                               MaterialKind.MOLECULAR, state=stitched.state,
                               chemical_state=stitched_reference, inferred=True)
    graph.react("allocate_test_pcr", "Reserve a test qPCR aliquot from the stitched preparation",
                StepKind.SPLIT, ((stitched, InputRole.TEMPLATE),), (test_sample, production),
                changes_molecule=False, source=qc_source)
    dye = graph.input("test_pcr_dye", "SYBR Green I contribution to the test qPCR",
                      MaterialKind.CONDITION, source=qc_source)
    spent = graph.product("test_pcr_products", "Test qPCR products and spent analytical mixture",
                          MaterialKind.QC)
    cycles = graph.product("selected_pcr_cycles", "Bulk cycle setting selected from the test curve",
                           MaterialKind.CONDITION)
    test_contact = StrandPCRGeometry(
        test_sample.state, (PCRStrandContact("tracked", gate.id, gate.state, len(GATE)),),
        "The GATE primer recognizes the stitched starting strand. The GATC contact arises on a copy.",
    )
    graph.react("test_pcr", "Measure amplification in the reserved test aliquot and select bulk cycles",
                StepKind.PCR, ((test_sample, InputRole.TEMPLATE), (gate, InputRole.STRUCTURAL),
                               (gatc_pcr, InputRole.STRUCTURAL), (pcr_enzyme, InputRole.CATALYST),
                               (dye, InputRole.CONDITION)), (spent, cycles),
                geometry=test_contact, source=qc_source)
    graph.mark_terminal(Terminal(spent.id, Disposition.QC, "Test reaction stays separate from bulk PCR."))
    graph.declare_reviewed_scope(("allocate_test_pcr", dye.id, "test_pcr"), qc_source)
    first = PrimerExtension(stitched_reference, gate.state, len(GATE),
                            statement="GATE anneals to the barcode handle copied by Bst.")
    gate_copy = first.product("GATE-primed founding PCR copy")
    first_product = graph.product("gate_copy", gate_copy.name, MaterialKind.MOLECULAR,
                                  state=_single_strand(gate_copy), chemical_state=gate_copy,
                                  inferred=True)
    graph.react("gate_extension", "INFERRED within PCR — GATE copies the stitched strand",
                StepKind.EXTENSION, ((production, InputRole.TEMPLATE), (gate, InputRole.STRUCTURAL),
                                     (pcr_enzyme, InputRole.CATALYST)),
                (first_product,), geometry=first)
    second = PrimerExtension(gate_copy, gatc_pcr.state, len(GATC),
                             statement="GATC anneals to its site on the GATE-primed copy.")
    gatc_copy = second.product("GATC-primed opposite PCR copy")
    if not PrimerExtension.matches_reference(gatc_copy, stitched_reference):
        raise ValueError("Light-Seq founding copies do not preserve both stitched ends")
    duplex = Scene.duplex(list(gate_copy), label="representative GATE-to-GATC duplex",
                          unpaired=tuple(x.name + "'" for x in gate_copy if x.is_role_token()))
    duplex_product = graph.product("founding_duplex", "representative founding PCR duplex",
                                   MaterialKind.MOLECULAR, state=duplex,
                                   chemical_state=gatc_copy, inferred=True)
    graph.react("gatc_extension", "INFERRED within PCR — GATC copies the GATE strand",
                StepKind.EXTENSION, ((first_product, InputRole.TEMPLATE), (gatc_pcr, InputRole.STRUCTURAL),
                                     (pcr_enzyme, InputRole.CATALYST)),
                (duplex_product,), geometry=second)
    amplicon = graph.product("amplicon", "GATE-to-GATC Light-Seq amplicons",
                             MaterialKind.MOLECULAR, state=duplex, inferred=True)
    graph.react("amplify", "Amplify with GATE and GATC primers", StepKind.PCR,
                ((duplex_product, InputRole.TEMPLATE), (gate, InputRole.STRUCTURAL),
                 (gatc_pcr, InputRole.STRUCTURAL), (pcr_enzyme, InputRole.CATALYST),
                 (cycles, InputRole.CONDITION)),
                (amplicon,), geometry=PCRGeometry.exact(
                    gate_copy, PCRPrimer("GATE", GATE, len(GATE)),
                    PCRPrimer("GATC", GATC, len(GATC)),
                    statement="Supplementary Table 6 GATE and GATC primers face inward "
                              "on the inferred founding duplex before tagmentation."))
    tn5_adapter = graph.input("tn5_adapter", "Nextera XT Amplicon Tagment Mix adapters (2 ng input, 55 °C 5 min)",
                              MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Nextera XT Tn5", MaterialKind.CATALYST)
    tagged_state = Scene()
    gate_end = gate_copy.segments[:-2]
    tagged_state.strand(
        "gate_end", [*gate_end, role("tagmented boundary and incomplete adapter end")],
        label="Representative GATE-containing strand",
    )
    tagged_state.strand(
        "other_fragments", [role("other fragment classes and original templates")],
        label="Unresolved remainder of tagmentation mixture",
    )
    tagged_state.blank("other_fragments")
    tagged = graph.product("tagged", "Tagmented Light-Seq amplicons",
                           MaterialKind.MOLECULAR, state=tagged_state)
    graph.react("tagment", "Tagment the Light-Seq amplicon", StepKind.TAGMENTATION,
                ((amplicon, InputRole.TEMPLATE), (tn5_adapter, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged,))
    stop = graph.input("nt_buffer", "Nextera XT NT tagmentation stop buffer",
                       MaterialKind.CONDITION)
    neutralized = graph.product("neutralized", "Neutralized tagmentation mixture",
                                MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("quench_tagmentation", "Stop tagmentation before adding indexing primers",
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (neutralized,), changes_molecule=False)
    s5 = graph.input("s5_gate", "S5XX.GATE custom primer (S502.GATE drawn)", MaterialKind.OLIGO,
                     state=_printed("S502.GATE", S502_GATE), source=OLIGO_TABLE)
    n7 = graph.input("n7_primer", "N7XX Nextera primer (Next.N701 drawn)", MaterialKind.OLIGO,
                     state=_printed("Next.N701", N701), source=OLIGO_TABLE)
    index_source = "Light-Seq protocols.io v1, Sample indexing PCR steps 2–5"
    index_polymerase = graph.input("index_polymerase", "15 µL Nextera XT NPM PCR master mix",
                                   MaterialKind.CATALYST, source=index_source)
    water = graph.input("index_water", "6.5 µL water added at PCR setup",
                        MaterialKind.CONDITION, source=index_source)
    extended = graph.product("index_extended", "Initial extension mixture; occupied sites unresolved",
                             MaterialKind.MOLECULAR, state=neutralized.state, inferred=True)
    carried_s5 = graph.product("s5_in_cycling", "S5XX.GATE contribution in the same tube",
                               MaterialKind.OLIGO, state=s5.state)
    carried_n7 = graph.product("n7_in_cycling", "Next.N70X contribution in the same tube",
                               MaterialKind.OLIGO, state=n7.state)
    carried_mix = graph.product("npm_in_cycling", "NPM carried from initial extension",
                                MaterialKind.CATALYST)
    graph.react("index_extension", "INFERRED — initial indexing extension in the assembled tube",
                StepKind.EXTENSION, ((neutralized, InputRole.TEMPLATE), (s5, InputRole.STRUCTURAL),
                (n7, InputRole.STRUCTURAL), (index_polymerase, InputRole.CATALYST),
                (water, InputRole.CONDITION)), (extended, carried_s5, carried_n7, carried_mix),
                source=index_source)
    indexed = graph.product("indexed", "Indexed Light-Seq PCR mixture",
                            MaterialKind.MOLECULAR, state=spec.FINAL_LIBRARY)
    graph.react("index_pcr", "Select GATE-to-Nextera fragments during 12 indexing cycles",
                StepKind.PCR,
                ((extended, InputRole.TEMPLATE), (carried_s5, InputRole.STRUCTURAL),
                 (carried_n7, InputRole.STRUCTURAL), (carried_mix, InputRole.CATALYST)),
                (indexed,), geometry=PCRGeometry.unavailable(
                    extended.state,
                    reason="Cycling uses the same tube after the initial extension hold. "
                    "The tagmentation pool contains several orientations, and the completed "
                    "library does not establish both inward sites on any precursor."),
                source=index_source)
    graph.declare_reviewed_scope(("index_extension", "index_water"), index_source)
    graph.annotate(SourceDiscrepancy(
        "index_pcr", "i5-side primer named for the indexing PCR",
        (SourceClaim("Published Methods, ‘Library preparation and sequencing’ (PMC9636025)",
                     "1.75 µl of custom i5 primer (GATE*.P5* in Supplementary Table 6) is added to the Nextera XT indexing PCR."),
         SourceClaim("Supplementary Table 6 (MOESM1) and protocols.io v1 ‘Sample indexing PCR’ step 2c",
                     "S50X.GATE (P5–i5–CGCC–GATE) is the i5-side library-prep primer; GATE*.P5* (CATCACTCATCC…CCGGCG) is the custom i5 index sequencing primer.")),
        "The graph uses S50X.GATE for indexing PCR and GATE*.P5* only as the Index 2 sequencing primer.",
        "GATE*.P5* is the reverse complement of the custom Read 1 primer and carries no P5 sequence, so it cannot add the P5 flow-cell end; Supplementary Table 6 and the step-by-step protocol both assign S50X.GATE to this PCR.",
        "The source does not state whether the Methods sentence is a naming slip; this repository has not seen a correction notice."))
    graph.annotate(SourceDiscrepancy(
        "tagment", "Nextera kit catalogue number",
        (SourceClaim("protocols.io v1 resource list (PDF text line 105)",
                     "Nextera DNA kit FC-121-1030."),
         SourceClaim("protocols.io v1 ‘Perform Nextera tagmentation’ (PDF text lines 2580–2582) and published Methods",
                     "Nextera XT Library Preparation Kit FC-131-1096 (TD, ATM, NT, NPM).")),
        "The graph uses Nextera XT FC-131-1096.",
        "The tagmentation procedure and the defining article agree on XT and its ATM/NPM reagents.",
        "Whether the resource-list entry describes an alternate kit version remains unresolved."))
    beads = graph.input("indexed_cleanup_beads", "0.9× AMPure XP cleanup",
                        MaterialKind.SELECTION)
    library = graph.product("library", "Cleaned indexed asymmetric Light-Seq library",
                            MaterialKind.LIBRARY, state=spec.FINAL_LIBRARY)
    cleanup_rejected = graph.product("cleanup_rejected", "Non-retained AMPure fraction",
                                     MaterialKind.WASTE)
    graph.react("indexed_cleanup", "Clean the indexed PCR mixture before sequencing",
                StepKind.SELECTION, ((indexed, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (library, cleanup_rejected), changes_molecule=False,
                reason="The recovered library contains the represented PCR product. "
                       "The composition of the other cleanup fractions remains unassigned.")
    graph.discard(cleanup_rejected, "Physical cleanup fraction; molecular composition unassigned.")
    graph.sequence(library, SequencingPlan(
        library=library.state, primers=tuple(spec.SEQ_PRIMERS),
        acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        read_uses={"Read 1": "extract_then_include", "Read 2": "not_used"},
        limitation="The deposited retinal-layer run contains both mates. The sampled "
                   "deposited lengths do not establish original cycles or index acquisition."))
    graph.declare_reviewed_scope([
        "tissue_rna", "rt_primer", "reverse_transcriptase", "reverse_transcribe",
        "tdt", "tail", "barcode", "uv_mask", "photocrosslink", "rnase_h",
        "remove_rna", "gatc_20t", "bst", "stitch", "gate_primer", "gatc_primer",
        "pcr_polymerase", "gate_extension", "gatc_extension", "amplify", "tn5_adapter", "tn5", "tagment",
        "nt_buffer", "quench_tagmentation", "s5_gate", "n7_primer", "index_polymerase",
        "index_pcr", "indexed_cleanup_beads", "indexed_cleanup", "library"], source)
    return graph.require_publishable()


def get():
    final, primers = final_library()
    spec = SimpleNamespace(
        TITLE="Light-Seq — light-directed spatial transcriptome barcoding",
        NOTES="01_light_seq.html",
        SOURCE='<a href="https://doi.org/10.1038/s41592-022-01604-1">Kishi et al., <i>Nature Methods</i> (2022)</a>; detailed workflow and oligos in <a href="https://doi.org/10.17504/protocols.io.x54v9jno4g3e/v1">the authors\' protocol</a>.',
        SUMMARY="Read 1 reports a UMI, a region-of-interest barcode and transcript sequence. Before the displayed workflow, UV has crosslinked a cnvK-bearing barcode to the docking sequence on cDNA in the illuminated region. RNase H releases the linked material for cross-junction synthesis.",
        CAVEAT="The productive Bst strand and founding PCR copies are inferred from published oligos and reaction order. The transcript interval and tail junction remain symbolic. S502/N701 is the displayed index pair.",
        oligos=oligos, workflow=workflow,
        FINAL_LIBRARY=final,
        FINAL_CAPTION="Representative barcode-1 Light-Seq library with S502/N701 indexes. "
                      "Read 1 begins at the UMI. The exact cross-junction sequence and "
                      "the right-hand tagmentation boundary vary.",
        SEQ_PRIMERS=primers,
        READ_LENGTHS=None,
        SEQUENCING_INTRO="The custom P5.GATE primer reads UMI, ROI barcode, fixed cross-junction bases and transcript. Read 2 approaches from the tagmented end. The authors report weak acquisition with the custom GATE*.P5* i5 primer on NovaSeq and recommend unique i7 indexes there.",
        SEQUENCING_ENDING="", SEQUENCING_UNAVAILABLE="",
    )
    spec.protocol_graph = lambda: _graph(spec)
    return spec


SPEC = get()
globals().update(vars(SPEC))


def protocol_graph():
    return _graph(SPEC)
