"""CEL-Seq2 source-specific primers, read recipe and graph invocation."""
from __future__ import annotations

import sys
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "cel-seq__10.1016+j.celrep.2012.08.003" / "tools"))

import celseq as C
import seqprimers as sp
import illumina as il
from chemdraw import (Construct, Scene, Segment, complement_segments, duplex_rows, feature, iupac_complement,
                      oligo, panel, protocol_graph_panels, revcomp, strand_row)
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)

PROTOCOL = "CEL-Seq2"
SOURCE = ("10.1186/s13059-016-0938-8", "Genome Biology", "2016")
DESIGN = C.PrimerDesign(
    spacer="GCCGG", ra5="AGTTCTACAGTCCGACGATC",
    umi_nt=6, barcode_nt=6,
    randomhex_tail="GCCTTGGCACCCGAGAATTCCA", randomhex_nt=6,
)
# The author protocol specifies Illumina RP1 and RPIX but refers the reader to
# Illumina for their bases. Illumina Adapter Sequences, doc 1000000002694 v22,
# "TruSeq Small RNA" prints both oligos and the RPI1 index. The shortened
# CEL-Seq2 RA5 tract leaves a 16-base RP1 3' landing site; RPI1 has a 21-base
# 3' landing site on the randomhexRT tail (source text and geometry below).
VENDOR_SOURCE = "https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm"
RP1 = "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA"
RPI1_INDEX = "CGTGAT"
LIBRARY_INDEX = feature("celseq2_i7", "sample_index", "fixed",
                        note="RPI1 is the representative index in the illustrated library.")
RPI1 = il.P7 + RPI1_INDEX + "GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
SOURCE_OLIGO_EXCEPTIONS = {
    "pcr_reverse": ("Illumina doc 1000000002694 v22 prints the RPI family with a "
                    "[6 bases] slot and RPI1 CGTGAT in its index table, rather than "
                    "printing the assembled RPI1 oligo on one source line."),
}


def released_arna(template: Scene) -> Scene:
    coding = template.strands["top"]
    coding_parts = coding.segs
    promoter_index = next(i for i, part in enumerate(coding_parts) if part.name == "T7 promoter")
    initial = coding_parts[promoter_index].top[-len(C.T7_TRANSCRIBED_G):]
    if initial != C.T7_TRANSCRIBED_G:
        raise ValueError("The CEL-Seq2 transcription start no longer matches the coding promoter")
    parts = [Segment("Transcribed initial GGG", initial, "t7"), *(
        replace(part, name={"oligo-dT": "copied poly(U)", "cDNA": "antisense RNA insert"}.get(
                    part.name, part.name), top=part.top.replace("T", "U"), bottom=None)
        for part in coding_parts[promoter_index + 1:]
    )]
    view = Scene()
    view.strand("aRNA", parts, at=coding.span("T7 promoter")[1] - len(initial),
                label="Released aRNA in the transcribed register")
    return view


def library_pcr_template() -> Construct:
    """Representative plus-strand sequence after randomhexRT; insert stays unknown."""
    return Construct([
        Segment("T7-start/RA5 tag", C.T7_TRANSCRIBED_G + DESIGN.ra5),
        Segment("UMI", "N" * DESIGN.umi_nt, "umi", placeholder=True,
                feature=C.UMI_FEATURE),
        Segment("cell barcode", "N" * DESIGN.barcode_nt, "cbc",
                placeholder=True, feature=C.CELL_BARCODE),
        Segment("poly(T)/cDNA", "TTTXXXXXXXX...XX", placeholder=True),
        Segment("sequence at randomhexRT priming site", "N" * DESIGN.randomhex_nt, placeholder=True),
        Segment("randomhexRT tail reverse complement", revcomp(DESIGN.randomhex_tail)),
    ], name="CEL-Seq2 random-primed library PCR template")


def library_pcr_geometry(template: Construct | None = None) -> PCRGeometry:
    template = template or library_pcr_template()
    return PCRGeometry.exact(
        template, PCRPrimer("Illumina RP1", RP1, anneal_nt=16),
        PCRPrimer("Illumina RPI1", RPI1, anneal_nt=21),
        statement=("CEL-Seq2 detailed protocol calls for RP1 and an indexed RPIX; "
                   "Illumina doc 1000000002694 v22 prints the primer bases. "
                   "RPI1 is a representative of the indexed family."))


def final_library() -> Construct:
    """RP1/RPI1-defined ends around the source-declared CEL-Seq2 insert roles."""
    geom = library_pcr_geometry()
    template = geom.template.top()
    assert geom.forward_hit is not None and geom.reverse_hit is not None
    middle = template[geom.forward_hit.end:geom.reverse_hit.start]
    prefix = RP1 + middle[:len(il.TRUSEQ_SMALL_RNA_RA5) - len(RP1.removeprefix(il.P5))]
    if not prefix.endswith(il.TRUSEQ_SMALL_RNA_RA5):
        raise ValueError("RP1 extension fails to recover the CEL-Seq2 RA5 tract")
    if not RPI1.endswith(DESIGN.randomhex_tail[1:]):
        raise ValueError("RPI1 no longer lands on the randomhexRT tail")
    return Construct([
        Segment("Illumina P5", il.P5, "p5"),
        Segment("small-RNA RA5", il.TRUSEQ_SMALL_RNA_RA5, "r1"),
        Segment("UMI", "N" * DESIGN.umi_nt, "umi", placeholder=True,
                feature=C.UMI_FEATURE),
        Segment("cell barcode", "N" * DESIGN.barcode_nt, "cbc",
                placeholder=True, feature=C.CELL_BARCODE),
        Segment("poly(T)/cDNA", "TTTXXXXXXXX...XX", placeholder=True),
        Segment("sequence at randomhexRT priming site", "N" * DESIGN.randomhex_nt, placeholder=True),
        Segment("RPI1 arm reverse complement", revcomp(RPI1[len(il.P7) + len(RPI1_INDEX):]), "r2"),
        Segment("representative RPI1 index reverse complement", revcomp(RPI1_INDEX), "cbc",
                feature=LIBRARY_INDEX),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="CEL-Seq2 RPI1 library")


FINAL_LIBRARY = final_library()
READ1_T_NT = 3
READ1_CYCLES = DESIGN.umi_nt + DESIGN.barcode_nt + READ1_T_NT
INDEX1_CYCLES = 7
READ2_CYCLES = 36


PROTOCOL_FILE = "Additional file 4 (MOESM4, CEL-Seq2 Protocol)"


def native_randomhex_copy(primer):
    """Retain the supplied primer on the representative first DNA strand."""
    # The final two reference segments represent the randomhexRT priming site and tail.
    rna_derived = complement_segments(library_pcr_template().segments[:-2])
    parts = (*primer.strands["randomhexRT"].segs, *rna_derived)
    copy = Construct([replace(part, inferred=True) for part in parts],
                     name="randomhexRT single-stranded library precursor")
    if not copy.top().upper().startswith(DESIGN.randomhex_tail + "N" * DESIGN.randomhex_nt):
        raise ValueError("the randomhexRT tail must start the first DNA copy")
    return copy


def single_copy_scene(construct):
    sc = Scene()
    sc.strand("tracked copy", list(construct), label=construct.name)
    return sc


def establish_amplicon(graph, native, rp1, rpi1, polymerase):
    """Trace a productive lineage within the PCR, preserving both primer orders."""
    first = PrimerExtension(native.chemical_state, rp1.chemical_state, 16,
                            statement="RP1 primes the native randomhexRT strand at copied RA5.")
    rp1_copy = first.product("first RP1-derived copy")
    second = PrimerExtension(rp1_copy, rpi1.chemical_state, 21,
                             statement="RPI1 can now pair to the copied randomhexRT tail.")
    rpi_copy = second.product("RPI1 copy with both priming regions")
    third = PrimerExtension(rpi_copy, rp1.chemical_state, len(RP1),
                            statement="RP1 produces the representative opposite strand.")
    completed_top = third.product("completed top strand")
    if not PrimerExtension.matches_reference(completed_top, FINAL_LIBRARY):
        raise ValueError("staged PCR product disagrees with the declared CEL-Seq2 library")
    stages = (
        ("rp1_first", first, rp1_copy, single_copy_scene(rp1_copy),
         "RP1 copies the native randomhexRT strand"),
        ("rpi_copy", second, rpi_copy, single_copy_scene(rpi_copy),
         "RPI1 copies the new RP1-derived strand"),
        ("rp1_complete", third, completed_top, Scene.duplex(list(FINAL_LIBRARY)),
         "RP1 completes the representative duplex"),
    )
    pcr_source = "CEL-Seq2 Additional file 4, PCR amplification, lines 292–307"
    reagents = (rp1, rpi1, polymerase)
    for key, geometry, product, state, label in stages:
        copied = graph.product(key + "_product", product.name, MaterialKind.MOLECULAR,
                               state=state, chemical_state=product, inferred=True)
        carried = tuple(
            graph.product(key + "_carried_" + component, material.label,
                          material.kind, state=material.state,
                          chemical_state=material.chemical_state, source=pcr_source)
            for component, material in zip(("rp1", "rpi1", "polymerase"), reagents)
        )
        graph.react(key, "INFERRED within PCR — " + label, StepKind.EXTENSION,
                    ((native, InputRole.TEMPLATE),
                     (reagents[0], InputRole.STRUCTURAL),
                     (reagents[1], InputRole.STRUCTURAL),
                     (reagents[2], InputRole.CATALYST)), (copied, *carried), geometry=geometry,
                    source=pcr_source,
                    reason="Both primers and polymerase are present in the same PCR tube.")
        native = copied
        reagents = carried
    pcr = PCRGeometry.exact(
        native.chemical_state, PCRPrimer(rp1.chemical_state.name, RP1, anneal_nt=len(RP1)),
        PCRPrimer(rpi1.chemical_state.name, RPI1, anneal_nt=21),
        statement="Both primers face inward on the retained duplex produced by the staged "
                  "copies. RPI1 is the illustrative member of the index family.")
    return native, pcr, reagents, tuple(key for stage in stages for key in (stage[0], stage[0] + "_product"))


def protocol_graph() -> ProtocolGraph:
    """Manual tube/plate CEL-Seq2 workflow from the detailed author protocol.

    Steps, reagents and cleanups follow Additional file 4 (MOESM4 docx text lines
    166-328).  The graph is assembled locally rather than through the shared
    barcoded IVT helper so that the protocol's own heat inactivation, bead cleanups
    and post-IVT ExoSAP-IT treatment stay in their published order.
    """
    protocol, design, doi = PROTOCOL, DESIGN, SOURCE[0]
    source = f"https://doi.org/{doi}"
    graph = ProtocolGraph(protocol, authority=source)
    reviewed: list[str] = []

    def note(*ids: str) -> None:
        reviewed.extend(ids)

    primary = graph.input("mrna", "polyadenylated RNA from one frozen, 65 °C-lysed cell",
                          MaterialKind.BIOLOGICAL, state=C.rt_scene(protocol, design),
                          primary=True)
    rt_primer = graph.input("rt_primer", f"{protocol} RT primer (one barcode per cell, 25 ng/µL)",
                            MaterialKind.OLIGO, state=C.rt_scene(protocol, design))
    ercc = graph.input("ercc_spike_in", "ERCC RNA spike-in (1 µL of 1:1,000,000 per cell)",
                       MaterialKind.BIOLOGICAL)
    rt_enzyme = graph.input("reverse_transcriptase", "SuperScript II (42 °C, 1 h)",
                            MaterialKind.CATALYST)
    first_copy = Construct([
        replace(part, bottom=iupac_complement(part.top),
                note="V represents A, C or G. B is its complementary DNA code.")
        if part.name == "V anchor" else part
        for part in C.double_stranded_cdna(protocol, design)
    ], name=f"{protocol} first-strand cDNA")
    first_view = Scene()
    first_view.strand("barcoded cDNA", list(first_copy), label="First cDNA with uncopied T7 primer end")
    transcript = first_copy.segments[-1]
    first_view.anneal("retained RNA", [Segment("symbolic RNA template interval", transcript.bottom_text(),
                                               placeholder=True)], to="barcoded cDNA",
                      pair=("symbolic RNA template interval", transcript.name),
                      label="RNA template shown over the copied interval")
    first_view.strand("ERCC copies", [
        Segment("Independent ERCC-derived first-strand cDNA", "[ERCC cDNA and RNA template]",
                placeholder=True),
    ], label="Separate spike-in cDNA population")
    first = graph.product("first_strand", "Well-barcoded cellular and independent ERCC first-strand products",
                          MaterialKind.MOLECULAR, state=first_view, chemical_state=first_copy)
    free_primers = graph.product("free_rt_primers", "unincorporated RT primers",
                                 MaterialKind.MOLECULAR)
    graph.react("reverse_transcription",
                "Reverse-transcribe with the well-barcoded anchored oligo(dT) primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((primary, InputRole.TEMPLATE), (ercc, InputRole.TEMPLATE),
                 (rt_primer, InputRole.STRUCTURAL), (rt_enzyme, InputRole.CATALYST)),
                (first, free_primers))
    note("mrna", "rt_primer", "ercc_spike_in", "reverse_transcriptase",
         "reverse_transcription", "free_rt_primers")

    heat = graph.input("rt_heat_inactivation", "70 °C, 10 min", MaterialKind.CONDITION)
    inactivated = graph.product("inactivated_first_strand",
                                "first-strand cDNA after RT heat inactivation",
                                MaterialKind.MOLECULAR, state=first.state)
    graph.react("inactivate_rt", "Heat-inactivate the reverse transcriptase",
                StepKind.THERMAL_TREATMENT,
                ((first, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (inactivated,), changes_molecule=False)
    note("rt_heat_inactivation", "inactivate_rt")

    second_mix = graph.input(
        "second_strand_enzymes",
        "E. coli DNA polymerase I, E. coli DNA ligase and RNase H (16 °C, 2 h)",
        MaterialKind.CATALYST)
    duplex_view = Scene()
    coding_parts = list(first_copy)
    first_name = coding_parts[0].name
    duplex_view.strand("top", coding_parts, label="First-strand cDNA, T7 coding strand")
    duplex_view.anneal("bottom", complement_segments(coding_parts), to="top",
                       pair=(first_name + "'", first_name),
                       label="Second-strand cDNA, T7 template strand")
    duplex_view.strand("ERCC duplexes", [
        Segment("Independent ERCC-derived promoter-bearing duplexes", "[ERCC duplex population]",
                placeholder=True),
    ], label="Separate spike-in DNA population")
    duplex = graph.product("duplex", "Double-stranded barcoded cellular and ERCC templates",
                           MaterialKind.MOLECULAR, state=duplex_view, chemical_state=first_copy)
    graph.react("second_strand", "Synthesize the second cDNA strand",
                StepKind.EXTENSION,
                ((inactivated, InputRole.TEMPLATE), (second_mix, InputRole.CATALYST)),
                (duplex,))
    note("second_strand_enzymes", "second_strand")

    pool_scope = source + "; Additional file 4, second-strand synthesis and cDNA cleanup"
    peer_view = Scene()
    peer_view.strand("peer DNA", [
        Segment("Promoter-bearing duplexes from other wells", "[independently barcoded cDNA]",
                placeholder=True),
    ], label="Other wells' duplex cDNA population")
    peers = graph.input("peer_wells", "Independently barcoded duplex cDNA from other wells assigned to this IVT",
                        MaterialKind.MOLECULAR, source=pool_scope, state=peer_view)
    pooled_view = deepcopy(duplex.state)
    pooled_view.strand("peer DNA", peers.state.strands["peer DNA"].segs,
                       label=peers.state.strands["peer DNA"].label)
    pooled = graph.product("pooled", "Pooled independently barcoded duplex cDNA",
                           MaterialKind.MOLECULAR, state=pooled_view,
                           chemical_state=duplex.chemical_state)
    graph.react("pool", "Pool the separately barcoded wells assigned to one IVT", StepKind.POOL,
                ((duplex, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False, source=pool_scope)
    graph.declare_reviewed_scope(("peer_wells", "pool"), pool_scope)

    ampure = graph.input("cdna_ampure",
                         "AMPure XP beads plus 20% PEG8000/2.5 M NaCl bead buffer",
                         MaterialKind.SELECTION)
    clean_view = deepcopy(pooled.state)
    clean_view.strand("prior beads", [Segment("Carried cDNA cleanup beads", "[AMPure XP]", placeholder=True)])
    clean_duplex = graph.product("clean_duplex", "Pooled duplex cDNA resuspended with the cleanup beads",
                                 MaterialKind.MOLECULAR,
                                 state=clean_view, chemical_state=pooled.chemical_state)
    cdna_sup = graph.product("cdna_cleanup_supernatant",
                             "bead supernatant and 80% ethanol washes",
                             MaterialKind.WASTE)
    graph.react("cdna_cleanup", "Bead-purify pooled cDNA and resuspend without removing the beads",
                StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE), (free_primers, InputRole.TEMPLATE),
                 (ampure, InputRole.SELECTION)),
                (clean_duplex, cdna_sup))
    graph.discard(cdna_sup, "unbound material removed with the bead supernatant")
    note("cdna_ampure", "cdna_cleanup", "cdna_cleanup_supernatant")

    ivt_scope = source + "; Additional file 4, IVT (Ambion kit)"
    ivt_mix = graph.input("ivt_master_mix", "Prepared MEGAscript T7 master solution",
                          MaterialKind.MOLECULAR, source=ivt_scope)
    t7 = graph.product("t7_polymerase", "T7 polymerase fraction of the prepared mix",
                        MaterialKind.CATALYST)
    ntps = graph.product("ivt_ntps", "ATP, GTP, CTP and UTP from that same mix",
                          MaterialKind.MOLECULAR)
    buffer = graph.product("ivt_buffer", "T7 reaction buffer from that same mix",
                            MaterialKind.CONDITION)
    graph.react("identify_ivt_components", "Identify components of the prepared T7 mix",
                StepKind.GENERIC, ((ivt_mix, InputRole.TEMPLATE),), (t7, ntps, buffer),
                changes_molecule=False, source=ivt_scope)
    arna_view = released_arna(clean_duplex.state)
    arna_view.strand("ERCC aRNA", [Segment("Separate ERCC-derived amplified RNA population",
                                         "[ERCC antisense RNA]", placeholder=True)],
                     label="Independent spike-in RNA copies")
    arna_view.strand("peer aRNA", [
        Segment("Separate copies from other well barcodes", "[peer antisense RNA]",
                placeholder=True),
    ], label="Independent RNA copies of retained peer-well cDNA")
    arna = graph.product("arna", "Released amplified antisense RNA",
                         MaterialKind.MOLECULAR, state=arna_view)
    copied_templates = graph.product("ivt_retained_templates", "Co-present pooled duplex cDNA templates, prior beads and possible primer carryover",
                                     MaterialKind.MOLECULAR, state=clean_duplex.state)
    graph.react("ivt", "Linearly amplify pooled barcoded cDNA by T7 IVT",
                StepKind.TRANSCRIPTION,
                ((clean_duplex, InputRole.TEMPLATE), (t7, InputRole.CATALYST),
                 (ntps, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION)),
                (arna, copied_templates), source=ivt_scope)
    graph.declare_reviewed_scope(("ivt_master_mix", "identify_ivt_components", "ivt"), ivt_scope)
    aligned_view = deepcopy(copied_templates.state)
    for name, strand in arna.state.strands.items():
        aligned_view.strand(name, strand.segs, at=strand.col, label=strand.label)
    graph.annotate(DetailView("ivt", "T7 transcript register and retained DNA",
                              "The released RNA is aligned to the copied coding interval. "
                              "The polymerase reads the opposite DNA strand.",
                              state=aligned_view, slot=AnnotationSlot.BEFORE_WORKFLOW))
    exosap = graph.input("exosap_it", "ExoSAP-IT (37 °C, 15 min)", MaterialKind.CATALYST)
    treated_view = deepcopy(aligned_view)
    treated_view.strand("primer products", [Segment("Primer digestion products and possible remnants",
                                                   "[primer fragments]", placeholder=True)])
    treated = graph.product("exosap_arna", "aRNA, cDNA templates, primer digestion products and prior beads in the same reaction",
                            MaterialKind.MOLECULAR, state=treated_view)
    graph.react("exosap", "Digest carried-over primers with ExoSAP-IT",
                StepKind.DIGESTION,
                ((arna, InputRole.TEMPLATE), (copied_templates, InputRole.TEMPLATE),
                 (exosap, InputRole.CATALYST)), (treated,))
    note("exosap_it", "exosap", "exosap_arna")

    shear = graph.input("fragmentation_condition",
                        "200 mM Tris-acetate pH 8.1, 500 mM KOAc, 150 mM MgOAc; 94 °C, 3 min",
                        MaterialKind.CONDITION)
    stop = graph.input("fragmentation_stop", "0.5 M EDTA stop buffer",
                       MaterialKind.CONDITION)
    released = treated.state.strands["aRNA"]
    fragmented_view = Scene()
    fragmented_view.strand("aRNA", released.segs,
                           label="Representative tag-retaining aRNA fragment")
    fragmented_view.strand("other RNA fragments", [Segment("Other cellular and ERCC-derived RNA fragments",
                                                           "[other aRNA fragments]", placeholder=True)])
    fragmented_view.strand("carryover", [Segment("Possible DNA and primer products; physical state after heat unassigned",
                                                "[other material]", placeholder=True)])
    beads = treated.state.strands["prior beads"]
    fragmented_view.strand("prior beads", beads.segs, label=beads.label)
    fragmented = graph.product("fragmented_arna", "Fragmented amplified RNA with the carried beads",
                               MaterialKind.MOLECULAR, state=fragmented_view)
    graph.react("fragment_arna", "Heat-fragment amplified RNA",
                StepKind.FRAGMENTATION,
                ((treated, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (fragmented,))
    stopped_arna = graph.product("stopped_arna", "Fragmented aRNA and prior beads after stopping with EDTA",
                                 MaterialKind.MOLECULAR, state=fragmented.state)
    graph.react("stop_fragmentation", "Stop aRNA fragmentation on ice with EDTA",
                StepKind.QUENCHING,
                ((fragmented, InputRole.TEMPLATE), (stop, InputRole.CONDITION)), (stopped_arna,))
    magnet = graph.input("arna_transfer_magnet", "Magnetic stand before RNAClean cleanup",
                         MaterialKind.CONDITION)
    transferred_view = Scene()
    for name in ("aRNA", "other RNA fragments", "carryover"):
        strand = stopped_arna.state.strands[name]
        transferred_view.strand(name, strand.segs, label=strand.label)
    bead_strand = stopped_arna.state.strands["prior beads"]
    bead_view = Scene()
    bead_view.strand("prior beads", bead_strand.segs, label=bead_strand.label)
    transferred = graph.product("transferred_arna", "Transferred fragmented-aRNA supernatant",
                                MaterialKind.MOLECULAR, state=transferred_view)
    retained_beads = graph.product("arna_prior_beads", "Beads left behind during supernatant transfer",
                                   MaterialKind.WASTE, state=bead_view)
    graph.react("transfer_arna_supernatant", "Remove beads and transfer the supernatant",
                StepKind.CLEANUP, ((stopped_arna, InputRole.TEMPLATE), (magnet, InputRole.CONDITION)),
                (transferred, retained_beads), changes_molecule=False)
    graph.discard(retained_beads, "Source transfer leaves the prior beads and unassigned carryover behind.")
    note("fragmentation_condition", "fragmentation_stop", "fragment_arna", "stop_fragmentation",
         "arna_transfer_magnet", "transfer_arna_supernatant")

    rnaclean = graph.input("rnaclean_xp", "RNAClean XP beads, 1.8 volumes",
                           MaterialKind.SELECTION)
    clean_fragments = graph.product("clean_fragments", "bead-purified fragmented aRNA",
                                    MaterialKind.MOLECULAR, state=transferred.state)
    rna_sup = graph.product("arna_cleanup_supernatant",
                            "bead supernatant, unbound digestion products and 70% ethanol washes",
                            MaterialKind.WASTE)
    graph.react("arna_cleanup", "Bead-purify fragmented aRNA", StepKind.CLEANUP,
                ((transferred, InputRole.TEMPLATE), (rnaclean, InputRole.SELECTION)), (clean_fragments, rna_sup))
    graph.discard(rna_sup, "unbound material removed with the bead supernatant")
    note("rnaclean_xp", "arna_cleanup", "arna_cleanup_supernatant")

    arna_qc = graph.product("arna_sizing_aliquot", "1 µL sample for RNA Pico Bioanalyzer QC",
                            MaterialKind.QC, state=clean_fragments.state)
    rt_stock = graph.product("arna_retained_for_library_rt", "Fragmented aRNA retained for library RT",
                             MaterialKind.MOLECULAR, state=clean_fragments.state)
    graph.react("allocate_arna_qc", "With optional QC, sample the fragmented aRNA eluate",
                StepKind.SPLIT, ((clean_fragments, InputRole.TEMPLATE),), (arna_qc, rt_stock),
                changes_molecule=False)
    graph.mark_terminal(Terminal(arna_qc.id, Disposition.QC,
        "Heat the aliquot at 70 °C for 2 min before loading the RNA Pico chip. For very small inputs, "
        "the source allows skipping QC and resuspending in 5.5 µL instead of 7 µL."))
    note("allocate_arna_qc")

    randomhex = graph.input("randomhex_rt", "randomhexRT primer",
                            MaterialKind.OLIGO, state=C.random_rt_scene(design))
    rt_dntps = graph.input("randomhex_dntps", "Deoxynucleotides added with randomhexRT",
                           MaterialKind.MOLECULAR)
    rt_heat = graph.input("randomhex_heat", "65 °C incubation followed by a quick chill",
                          MaterialKind.CONDITION)
    rt_input = graph.product("randomhex_rt_input", "Fragmented aRNA with randomhexRT and dNTPs",
                             MaterialKind.MOLECULAR, state=rt_stock.state)
    carried_primer = graph.product("prepared_randomhex", "RandomhexRT already added to the RNA mixture",
                                   MaterialKind.OLIGO, state=randomhex.state)
    graph.react("prepare_randomhex_rt", "Heat and chill fragmented aRNA with randomhexRT and dNTPs",
                StepKind.THERMAL_TREATMENT,
                ((rt_stock, InputRole.TEMPLATE), (randomhex, InputRole.STRUCTURAL),
                 (rt_dntps, InputRole.STRUCTURAL), (rt_heat, InputRole.CONDITION)), (rt_input, carried_primer))
    library_rt = graph.input("library_reverse_transcriptase",
                             "SuperScript II (25 °C 10 min, then 42 °C 1 h)",
                             MaterialKind.CATALYST)
    native_copy = native_randomhex_copy(carried_primer.state)
    pcr_template = graph.product(
        "pcr_template", "random-primed library-PCR template",
        MaterialKind.MOLECULAR, state=single_copy_scene(native_copy),
        chemical_state=native_copy, inferred=True)
    retained_rna = graph.product("library_rt_copresent_rna",
                                 "RNA templates and other RNA species carried through RT",
                                 MaterialKind.MOLECULAR, state=rt_input.state)
    graph.react("library_reverse_transcription",
                "Reverse-transcribe fragmented aRNA with randomhexRT",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rt_input, InputRole.TEMPLATE), (carried_primer, InputRole.STRUCTURAL),
                 (library_rt, InputRole.CATALYST)), (pcr_template, retained_rna))
    note("randomhex_rt", "randomhex_dntps", "randomhex_heat", "prepare_randomhex_rt",
         "library_reverse_transcriptase",
         "library_reverse_transcription")
    forward = graph.input("pcr_forward", "Illumina RP1 library-PCR primer",
                          MaterialKind.OLIGO, state=RP1, source=VENDOR_SOURCE,
                          chemical_state=Construct([Segment("RP1", RP1)], name="Illumina RP1"))
    indexed_primer = Construct([
        Segment("P7", il.P7),
        Segment("RPI1 index", RPI1_INDEX, feature=LIBRARY_INDEX),
        Segment("RPI1 priming arm", RPI1[len(il.P7) + len(RPI1_INDEX):]),
    ], name="Illumina RPI1")
    reverse = graph.input("pcr_reverse", "Illumina indexed RPI1 library-PCR primer",
                          MaterialKind.OLIGO, state=indexed_primer, source=VENDOR_SOURCE,
                          chemical_state=indexed_primer)
    polymerase = graph.input(
        "pcr_polymerase",
        "Phusion High-Fidelity PCR Master Mix with HF buffer (11 cycles; up to 15)",
        MaterialKind.CATALYST)
    duplex, geometry, (forward_loaded, reverse_loaded, polymerase_loaded), staged_ids = establish_amplicon(
        graph, pcr_template, forward, reverse, polymerase)
    note(*staged_ids)
    amplified = graph.product("amplified_library", "amplified CEL-Seq2 library",
                              MaterialKind.MOLECULAR, state=duplex.state,
                              chemical_state=duplex.chemical_state, inferred=duplex.inferred)
    graph.react("library_pcr", "Amplify and index the sequencing library",
                StepKind.PCR,
                ((duplex, InputRole.TEMPLATE),
                 (retained_rna, InputRole.TEMPLATE),
                 (forward_loaded, InputRole.STRUCTURAL),
                 (reverse_loaded, InputRole.STRUCTURAL),
                 (polymerase_loaded, InputRole.CATALYST)), (amplified,),
                geometry=geometry,
                reason="PCR reagents are added to the RT reaction. The native RNA "
                       "remains co-present at setup, with its subsequent fate unassigned.")
    note("pcr_forward", "pcr_reverse", "pcr_polymerase", "library_pcr",
         "amplified_library")

    beads1 = graph.input("pcr_ampure_1", "AMPure XP beads, 1 volume (first cleanup)",
                         MaterialKind.SELECTION)
    once = graph.product("library_once_cleaned", "library after the first bead cleanup",
                         MaterialKind.MOLECULAR, state=amplified.state,
                         chemical_state=amplified.chemical_state, inferred=amplified.inferred)
    sup1 = graph.product("pcr_cleanup_1_supernatant",
                         "first-cleanup bead supernatant and ethanol washes",
                         MaterialKind.WASTE)
    graph.react("pcr_cleanup_1", "Bead-purify the PCR product (elute 25 µL)",
                StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads1, InputRole.SELECTION)),
                (once, sup1))
    graph.discard(sup1, "unbound material removed with the bead supernatant")
    beads2 = graph.input("pcr_ampure_2", "AMPure XP beads, 1 volume (second cleanup)",
                         MaterialKind.SELECTION)
    library = graph.product(
        "library", f"{protocol} sequencing library", MaterialKind.LIBRARY,
        state=once.state, chemical_state=once.chemical_state, inferred=once.inferred)
    sup2 = graph.product("pcr_cleanup_2_supernatant",
                         "second-cleanup bead supernatant and ethanol washes",
                         MaterialKind.WASTE)
    graph.react("pcr_cleanup_2", "Repeat the bead cleanup (elute 10 µL)",
                StepKind.CLEANUP,
                ((once, InputRole.TEMPLATE), (beads2, InputRole.SELECTION)),
                (library, sup2))
    graph.discard(sup2, "unbound material removed with the bead supernatant")
    note("pcr_ampure_1", "pcr_cleanup_1", "library_once_cleaned",
         "pcr_cleanup_1_supernatant", "pcr_ampure_2", "pcr_cleanup_2",
         "pcr_cleanup_2_supernatant", "library")
    qubit = graph.product("qubit_sample", "Qubit concentration aliquot, suggested 1 µL",
                          MaterialKind.QC)
    bioanalyzer = graph.product("bioanalyzer_sample", "Bioanalyzer fragment-size aliquot, 1 µL",
                                MaterialKind.QC)
    retained = graph.product("sequencing_stock", "Library stock remaining after QC sampling",
                              MaterialKind.LIBRARY, state=library.state,
                              chemical_state=library.chemical_state, inferred=library.inferred)
    graph.react("allocate_library_qc", "Sample the final library for Qubit and Bioanalyzer",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (qubit, bioanalyzer, retained),
                changes_molecule=False)
    qc_source = f"{PROTOCOL_FILE}, Check library amount and quality."
    for aliquot, assay_name, observation in (
        (qubit, "Qubit dsDNA HS assay", "Library concentration"),
        (bioanalyzer, "Bioanalyzer High Sensitivity DNA chip", "Library fragment-size distribution"),
    ):
        assay = graph.input(aliquot.id + "_assay", assay_name, MaterialKind.CONDITION,
                            source=qc_source)
        measured = graph.product(aliquot.id + "_assayed", f"Assayed aliquot for {observation.lower()}",
                                 MaterialKind.QC)
        measure = "measure_" + aliquot.id
        graph.react(measure, f"Measure {observation.lower()}", StepKind.GENERIC,
                    ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                    (measured,), changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Outside the retained library stock."))
        graph.declare_reviewed_scope((assay.id, measure), qc_source)
    note("allocate_library_qc", "sequencing_stock")
    acquisition_source = "Hashimshony et al. 2016, Sequencing Methods, defining PMC4848782 article."
    instrument = graph.input("hiseq_2500_rapid", "Illumina HiSeq 2500 in paired-end rapid mode",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("hiseq_input", "QC-retained CEL-Seq2 stock for the rapid-mode run",
                           MaterialKind.LIBRARY, state=retained.state,
                           chemical_state=retained.chemical_state, inferred=retained.inferred)
    graph.react("present_hiseq_stock", "Present the retained indexed library for acquisition",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("hiseq_2500_rapid", "present_hiseq_stock", "hiseq_input"),
                                  acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        library=loaded.chemical_state,
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": READ1_CYCLES, "Index 1 (i7)": INDEX1_CYCLES, "Read 2": READ2_CYCLES},
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"},
        limitation="Published Methods report paired-end HiSeq 2500 rapid mode. Exact loaded sequencing-primer sites remain unassigned."))
    graph.annotate(SourceDiscrepancy(
        "rt_primer", "Size of the CEL-Seq2 barcode set",
        (SourceClaim(f"{PROTOCOL_FILE}, Primers paragraph (docx text line 48)",
                     "\u201cIf not using all 48 primers, it is recommended to pool at least 10\u201d"),
         SourceClaim(f"{PROTOCOL_FILE}, primer list (docx text lines 51\u2013146)",
                     "96 barcoded primers, 1s\u201396s"),
         SourceClaim("Article Methods, Barcode design (PMC4848782 JATS)",
                     "168 unique barcodes matching the constraints were selected")),
        "The schematic draws one representative variable 6-nt barcode; it does not "
        "choose a set size.",
        "All three statements are in the published article package.",
        "The protocol does not say whether 48 refers to an earlier primer set or a "
        "typical IVT pool; Table S1 (C1) uses barcodes 1\u201348 twice."))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def readout() -> str:
    r1 = [Segment("UMI", "N" * DESIGN.umi_nt, "umi", placeholder=True),
          Segment("cell barcode", "N" * DESIGN.barcode_nt, "cbc", placeholder=True),
          Segment("poly(T)", "T" * READ1_T_NT)]
    r2 = [Segment("transcript", "XXXXXXXX...", placeholder=True)]
    return f"""<h2 id="sequencing-readout">Sequencing readout</h2>
<p><strong>Read 1</strong> supplies the UMI and cell barcode. <strong>Read 2</strong> reads
the transcript from the random-primed end. <strong>Index 1</strong> identifies the
indexed library.</p>
<p>The reported HiSeq 2500 recipe uses seven i7 cycles. The representative RPI1 oligo
contains a six-base index. The index member sequenced in the study remains unassigned.</p>
<details><summary>Read lengths, read structure and primer positions</summary>
{sp.read_spec_table([
    sp.read_spec("Read 1", READ1_CYCLES,
                 f"{DESIGN.umi_nt}-nt UMI, {DESIGN.barcode_nt}-nt cell barcode, then three T", "extract"),
    sp.read_spec("Index 1 (i7)", INDEX1_CYCLES, "indexed library identity", "demultiplex"),
    sp.read_spec("Read 2", READ2_CYCLES,
                 "transcript sequence from the random-primed end", "include"),
], "The reported HiSeq 2500 rapid-mode recipe includes seven i7 cycles. "
   "The representative RPI1 oligo has a six-base index; the exact index member "
   "and sequencing-primer positions remain open.")}
{sp.unavailable_diagram(FINAL_LIBRARY, "PCR primer positions are source-backed; exact sequencing-primer placement is not yet declared")}
{panel([strand_row(Construct(r1), prefix="Read 1  ", suffix="")],
       cls="small", caption="UMI and cell barcode")}
{panel([strand_row(Construct(r2), prefix="Read 2  ", suffix="")],
       cls="small", caption="Transcript sequence")}
</details>"""


def render_page() -> str:
    from page_parts import oligos as family_oligos
    from protocol_views import assemble_page

    graph = protocol_graph()
    plan = graph.sequencing["hiseq_input"]
    source = (f'Defining source: <a href="https://doi.org/{SOURCE[0]}">'
              f'Hashimshony et al., <i>{SOURCE[1]}</i> ({SOURCE[2]})</a>; '
              f'RP1/RPI oligos: <a href="{VENDOR_SOURCE}">Illumina TruSeq Small RNA '
              'adapter sequences</a>, doc 1000000002694 v22.')
    pcr_oligos = ("<h2>Library PCR primers</h2><seq>" +
                  oligo("Illumina RP1", [Segment("RP1", RP1)]) +
                  oligo("Illumina RPI1", [Segment("RPI1", RPI1)]) + "</seq>")
    return assemble_page(graph, (
        head(f"{PROTOCOL} library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{PROTOCOL} &mdash; barcoded 3′ RNA-seq by T7 linear amplification</h1>',
        info(source), '<p><a href="01_cel-seq2.html">Research notes</a></p>',
        readout(),
        panel(duplex_rows(plan.library, label="library"), cls="long",
              caption="INFERRED — productive library duplex using RPI1 as the index-family example"),
        '<h2>From the barcoded RT primer to the indexed cDNA library</h2>',
        '<p>The well primer adds the UMI, cell barcode and T7 promoter. '
        'Second-strand synthesis makes the promoter double-stranded. T7 copies '
        'the barcoded templates into antisense RNA. The tag-retaining aRNA '
        'fragment is copied with randomhexRT, then RP1 and RPI primers produce '
        'the indexed library.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("first_strand", "mrna"),
                        ("duplex", "inactivated_first_strand"),
                        ("arna", "clean_duplex"),
                        ("pcr_template", "randomhex_rt_input"),
                        ("rp1_first_product", "pcr_template"),
                        ("amplified_library", "rp1_complete_product")),
        ),
        '<details><summary>Manual and C1 scope, T7 register and oligo orders</summary>',
        info('This page follows the manual well workflow. Additional file 6 gives '
             'a separate Fluidigm C1 protocol. RPI1 represents the published Illumina '
             'RPI family; the study-specific index member is unassigned.'),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        family_oligos(PROTOCOL, DESIGN), pcr_oligos, '</details></div>',
    ), collapse_detail_views=True)
