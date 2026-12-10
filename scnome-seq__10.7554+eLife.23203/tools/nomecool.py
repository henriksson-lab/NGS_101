"""Constructors for scNOMe-seq and scCOOL-seq library molecules."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
import seqprimers as sp
from pcr import PCRGeometry
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal)
from protocol_model import molecule, role

SCNOME = "scNOMe-seq"
SCCOOL = "scCOOL-seq"

RANDOM_NT = 9
COOL_P1_HANDLE = il.TRUSEQ_READ1[-22:]
COOL_P2_HANDLE = il.TRUSEQ_READ2[-21:]
FORWARD_P5 = il.P5 + il.TRUSEQ_READ1[4:]
INDEX_NT_NOME = 6
INDEX_NT_COOL = 8       # standard indexed-primer-shaped model; exact NEB set not printed

SOURCE_FORWARD_P5 = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
SOURCE_COOL_P1 = "CTACACGACGCTCTTCCGATCTNNNNNNNNN"
NOME_GM3_INDEX16 = "GGACGG"  # Supplementary file 1, Tables 1 and 2, library GM_3.
PICO_MANUAL = "https://files.zymoresearch.com/protocols/_d5455_d5456_picomethylseq.pdf"
PICO_AUTHORITY = f"Zymo Pico Methyl-Seq D5455/D5456 v1.2.0, pp. 4–8, {PICO_MANUAL}"



def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def primer1_segments() -> list[Segment]:
    return [seg("Read 1 handle", COOL_P1_HANDLE, "r1"),
            seg("N9", "N" * RANDOM_NT, placeholder=True)]


def primer2_segments() -> list[Segment]:
    return [seg("Read 2 handle", COOL_P2_HANDLE, "r2"),
            seg("N9", "N" * RANDOM_NT, placeholder=True)]


SEQ_PRIMERS = (
    sp.custom("Read 1", "TruSeq Read 1", il.TRUSEQ_READ1,
              "Illumina adapter sequence"),
    sp.custom("Index 1 (i7)", "TruSeq Index 1", il.INDEX1_PRIMER,
              "Illumina adapter sequence"),
    sp.custom("Read 2", "TruSeq Read 2", il.TRUSEQ_READ2,
              "Illumina adapter sequence"),
)
SCNOME_READ_LENGTHS = {"Read 1": 100, "Read 2": 100}
SCNOME_READ_USES = {"Read 1": "include", "Read 2": "include"}
GM3_DEPOSIT = DepositedReadLayout(
    "SRR3729644", (("Read 1", 100), ("Read 2", 100)), "https://www.ncbi.nlm.nih.gov/sra/SRR3729644",
)


def nome_library(*, index_in_primer: str | None = None, junction: str = "?",
                 insert: Segment | None = None) -> Construct:
    """Outer published primer arms with one explicit unknown kit-derived junction each."""
    con = Construct([
        seg("P5", il.P5, "p5"), seg("Read 1 remainder", il.TRUSEQ_READ1[4:], "r1"),
        seg("kit remnant", junction, inferred=True, placeholder=True,
            note="Pico Methyl-Seq internal primer sequence and length unresolved in this source pass"),
        insert if insert is not None else seg("bisulfite insert", "XXXXXXXX...XXXXXXXX", placeholder=True),
        seg("kit remnant'", junction, inferred=True, placeholder=True,
            note="Pico Methyl-Seq internal primer sequence and length unresolved in this source pass"),
        seg("Read 2 arm'", revcomp(il.TRUSEQ_READ2), "r2"),
        seg("i7'", revcomp(index_in_primer) if index_in_primer else "I" * INDEX_NT_NOME,
            "cbc", placeholder=index_in_primer is None,
            feature=feature("sample_i7", "sample_index", "fixed" if index_in_primer else "unknown")),
        seg("P7'", il.P7_RC, "p7"),
    ], name="scNOMe-seq library")
    _validate(con)
    return con


def cool_library() -> Construct:
    arm = revcomp(il.TRUSEQ_READ2)
    known = revcomp(COOL_P2_HANDLE)
    if not arm.startswith(known):
        raise ValueError("primer-2 handle is not a suffix of TruSeq Read 2")
    con = Construct([
        seg("P5", il.P5, "p5", inferred=True),
        seg("Read 1 remainder", il.TRUSEQ_READ1[4:], "r1", inferred=True),
        seg("primer-1 N9", "N" * RANDOM_NT, placeholder=True),
        seg("bisulfite insert", "XXXXXXXX...XXXXXXXX", placeholder=True),
        seg("primer-2 N9'", "N" * RANDOM_NT, placeholder=True),
        seg("primer-2 handle'", known, "r2"),
        seg("reverse-primer extension", arm[len(known):], "r2", inferred=True,
            note="standard TruSeq-shaped NEB indexed primer; exact product not printed"),
        seg("i7'", "I" * INDEX_NT_COOL, "cbc", placeholder=True, inferred=True,
            feature=feature("sample_i7", "sample_index", "unknown")),
        seg("P7'", il.P7_RC, "p7", inferred=True),
    ], name="scCOOL-seq library")
    _validate(con)
    return con


def _validate(con: Construct) -> None:
    for primer in SEQ_PRIMERS:
        if sp.locate(con, primer) is None:
            raise ValueError(f"{con.name}: {primer.name} site is absent")


def library(protocol: str) -> Construct:
    if protocol == SCNOME: return nome_library()
    if protocol == SCCOOL: return cool_library()
    raise ValueError(protocol)


def accessibility_context(*, marked: bool, converted: bool = False) -> Scene:
    """Source-defined GpC and CpG contexts on an illustrative GM_3 strand."""
    gp_c = "M.CviPI-protected GpC" if marked else "accessible GpC before marking"
    cp_g = "unprotected CpG"
    regions = [
        role("unknown flank"),
        seg(gp_c, "GC"),
        role("non-G then intervening bases, ending in non-G"),
        seg(cp_g, "UG" if converted else "CG"),
        role("unknown flank"),
    ]
    if converted:
        scene = Scene()
        scene.strand("converted", regions, label="Converted strand, illustrative GpC and CpG sites")
        scene.mark("converted", gp_c, "retained GpC C")
        scene.mark("converted", cp_g, "unprotected CpG C became U")
        return scene
    unknown = tuple(part.name + "'" for part in regions if part.is_role_token())
    scene = Scene.duplex(regions, on=gp_c, label="Illustrative native duplex", unpaired=unknown)
    if marked:
        scene.mark("top", gp_c, "GpC methyl mark")
    return scene


def protocol_graph(protocol: str) -> ProtocolGraph:
    doi = "10.7554/eLife.23203" if protocol == SCNOME else "10.1038/cr.2017.82"
    source = f"Defining source: https://doi.org/{doi}"
    graph = ProtocolGraph(protocol, authority=source)
    if protocol == SCNOME:
        cells = graph.input("cells", "GM12878 cells; selected library GM_3", MaterialKind.BIOLOGICAL, primary=True)
        lysis = graph.input("bulk_lysis", "Cold lysis and Dounce homogenization", MaterialKind.CONDITION)
        genome = graph.product("genome", "Recovered population of intact nuclei",
                               MaterialKind.MOLECULAR, state=accessibility_context(marked=False))
        debris = graph.product("cell_lysis_removed", "Removed cell debris and supernatant", MaterialKind.WASTE)
        graph.react("isolate_nuclei", "Release and wash nuclei", StepKind.EXTRACTION,
                    ((cells, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (genome, debris))
        graph.discard(debris, "Nuclei are collected for GpC marking.")
    else:
        genome = graph.input("genome", "single-cell genomic DNA",
                             MaterialKind.BIOLOGICAL, primary=True)
    mcvi = graph.input("mcvi", "M.CviPI GpC methyltransferase", MaterialKind.CATALYST)
    marked = graph.product("gpc_marked_dna", "accessibility-marked genomic DNA", MaterialKind.MOLECULAR,
                           state=accessibility_context(marked=True) if protocol == SCNOME else None)
    graph.react("gpc_marking", "Methylate accessible GpC sites",
                StepKind.CHEMICAL_CONVERSION,
                ((genome, InputRole.TEMPLATE), (mcvi, InputRole.CATALYST)), (marked,))
    prefix_reviewed = ()
    if protocol == SCNOME:
        stop_buffer = graph.input("gpc_stop_buffer", "PBS to stop GpC marking by dilution",
                                  MaterialKind.CONDITION)
        pellet = graph.product("marked_nuclei_pellet", "Pellet of intact GpC-marked nuclei",
                               MaterialKind.MOLECULAR, state=marked.state)
        marking_supernatant = graph.product(
            "marking_supernatant", "Removed diluted GpC methylation supernatant", MaterialKind.WASTE)
        graph.react("recover_marked_nuclei", "Dilute with PBS and pellet marked nuclei",
                    StepKind.CLEANUP, ((marked, InputRole.TEMPLATE), (stop_buffer, InputRole.CONDITION)),
                    (pellet, marking_supernatant))
        graph.discard(marking_supernatant, "Remove the supernatant before resuspending the nuclear pellet.")
        stain = graph.input("nuclear_stain", "PBS containing Hoechst 33342", MaterialKind.CONDITION)
        stained = graph.product("stained_nuclei", "Hoechst-stained nuclei in suspension on ice",
                                MaterialKind.MOLECULAR, state=marked.state)
        graph.react("resuspend_marked_nuclei", "Resuspend the nuclear pellet in PBS with Hoechst",
                    StepKind.GENERIC, ((pellet, InputRole.TEMPLATE), (stain, InputRole.CONDITION)),
                    (stained,), changes_molecule=False)
        sorting_rule = graph.input("g1_gate", "Intact single-nucleus and G1 FACS gates", MaterialKind.SELECTION)
        selected = graph.product("sorted_nucleus", "One marked G1 nucleus in the selected well",
                                 MaterialKind.MOLECULAR, state=marked.state)
        outside = graph.product("unsorted_nuclei", "Nuclei outside the selected well", MaterialKind.MOLECULAR)
        graph.react("sort", "Sort single G1 nuclei",
                    StepKind.SELECTION, ((stained, InputRole.TEMPLATE), (sorting_rule, InputRole.SELECTION)),
                    (selected, outside))
        graph.mark_terminal(Terminal(outside.id, Disposition.UNRESOLVED,
                                     "Material outside the illustrated well has an independent fate."))
        proteinase = graph.input("proteinase", "Proteinase K in EZ DNA Methylation Direct digestion buffer",
                                 MaterialKind.CONDITION)
        marked = graph.product("lysed_nucleus", "Marked DNA released from the selected nucleus",
                               MaterialKind.MOLECULAR, state=selected.state)
        graph.react("lyse", "Lyse the single nucleus in its well", StepKind.EXTRACTION,
                    ((selected, InputRole.TEMPLATE), (proteinase, InputRole.CONDITION)), (marked,))
        prefix_reviewed = (
            "cells", "bulk_lysis", "isolate_nuclei", "gpc_stop_buffer", "recover_marked_nuclei",
            "nuclear_stain", "resuspend_marked_nuclei", "g1_gate", "sort", "proteinase", "lyse",
        )
    bisulfite = graph.input("bisulfite", "bisulfite-conversion conditions",
                            MaterialKind.CONDITION)
    converted = graph.product("converted_dna", "bisulfite-converted marked DNA",
                              MaterialKind.MOLECULAR,
                              state=accessibility_context(marked=True, converted=True)
                              if protocol == SCNOME else None)
    graph.react("bisulfite_conversion", "Bisulfite-convert marked DNA",
                StepKind.CHEMICAL_CONVERSION,
                ((marked, InputRole.TEMPLATE), (bisulfite, InputRole.CONDITION)),
                (converted,))

    if protocol == SCNOME:
        column = graph.input("conversion_column", "EZ DNA Methylation Direct isolation column",
                             MaterialKind.SELECTION)
        converted_clean = graph.product("converted_recovered", "Recovered converted DNA, 8 µL elution",
                                        MaterialKind.MOLECULAR, state=converted.state)
        discarded = graph.product("conversion_flowthrough", "Removed conversion-column flowthrough",
                                  MaterialKind.WASTE)
        graph.react("recover_converted", "Isolate the bisulfite-converted DNA", StepKind.CLEANUP,
                    ((converted, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                    (converted_clean, discarded))
        graph.discard(discarded, "Column flowthrough remains outside the recovered DNA.")
        kit = graph.input("pico_kit_primers", "Pico Methyl-Seq PrepAmp random primer, diluted 1:2",
                          MaterialKind.OLIGO, source="Published scNOMe-seq Methods "
                          "PMC5487215 line 444 (primer dilution); " + PICO_AUTHORITY)
        prepamp_mix = graph.input("prepamp_first_mix", "First PrepAmp mix: buffer, pre-mix and polymerase",
                                  MaterialKind.MOLECULAR, inferred=True, source=PICO_AUTHORITY)
        polymerase = graph.product("kit_polymerase", "Polymerase from the first PrepAmp mix",
                                   MaterialKind.CATALYST, inferred=True)
        other_mix = graph.product("prepamp_first_conditions", "Buffer and pre-mix from the same stock",
                                  MaterialKind.CONDITION, inferred=True)
        graph.react("prepamp_first_components", "INFERRED — identify the first PrepAmp mix contributions",
                    StepKind.GENERIC, ((prepamp_mix, InputRole.TEMPLATE),),
                    (polymerase, other_mix), changes_molecule=False, source=PICO_AUTHORITY)
        primed = graph.product("prepamp_first_products", "First random-primed PrepAmp products",
                               MaterialKind.MOLECULAR, state=molecule("PrepAmp products", (
                                   role("PrepAmp-derived region with unassigned sequence"),
                                   seg("Copied converted genomic interval", "XXX...XXX", placeholder=True))))
        graph.react("pico_library_generation", "INFERRED — first random-primed extension with PrepAmp mix",
                    StepKind.EXTENSION,
                    ((converted_clean, InputRole.TEMPLATE), (kit, InputRole.STRUCTURAL),
                     (polymerase, InputRole.CATALYST), (other_mix, InputRole.CONDITION)),
                    (primed,), source=PICO_AUTHORITY)
        fresh = graph.input("prepamp_second_polymerase", "Fresh PrepAmp polymerase for the second guide cycle",
                            MaterialKind.CATALYST, inferred=True, source=PICO_AUTHORITY)
        continued = graph.product("prepamp_products", "PrepAmp products after the second extension cycle",
                                  MaterialKind.MOLECULAR, state=primed.state, inferred=True)
        graph.react("prepamp_second_extension", "INFERRED — add fresh polymerase and continue PrepAmp",
                    StepKind.EXTENSION, ((primed, InputRole.TEMPLATE), (fresh, InputRole.CATALYST)),
                    (continued,), source=PICO_AUTHORITY)
        prep_column = graph.input("prepamp_column", "Pico DNA Clean & Concentrator column",
                                  MaterialKind.SELECTION)
        prepared = graph.product("prepamp_clean", "Purified PrepAmp products",
                                 MaterialKind.MOLECULAR, state=primed.state)
        prep_waste = graph.product("prepamp_waste", "Removed PrepAmp cleanup fractions", MaterialKind.WASTE)
        graph.react("prepamp_cleanup", "Purify the random-primed products", StepKind.CLEANUP,
                    ((continued, InputRole.TEMPLATE), (prep_column, InputRole.SELECTION)),
                    (prepared, prep_waste), source=PICO_AUTHORITY)
        graph.discard(prep_waste, "Column flowthrough stays outside recovered PrepAmp products.")
        libraryamp_stock = graph.input(
            "libraryamp_primers", "One supplied LibraryAmp Primers stock",
            MaterialKind.MOLECULAR, source=PICO_AUTHORITY)
        libraryamp_forward = graph.product(
            "libraryamp_forward", "Left-end priming component of the LibraryAmp stock",
            MaterialKind.OLIGO)
        libraryamp_reverse = graph.product(
            "libraryamp_reverse", "Right-end priming component of the same stock",
            MaterialKind.OLIGO)
        graph.react("libraryamp_components", "Identify co-present LibraryAmp primer contributions",
                    StepKind.GENERIC, ((libraryamp_stock, InputRole.TEMPLATE),),
                    (libraryamp_forward, libraryamp_reverse), changes_molecule=False,
                    source=PICO_AUTHORITY)
        libraryamp_mix = graph.input("libraryamp_polymerase", "Pico LibraryAmp Master Mix",
                                     MaterialKind.MOLECULAR, source=PICO_AUTHORITY)
        libraryamp_pol = graph.product("libraryamp_enzyme", "Polymerase in LibraryAmp Master Mix",
                                       MaterialKind.CATALYST, inferred=True)
        other_mix = graph.product("libraryamp_other_mix", "Other components of the same LibraryAmp Master Mix",
                                  MaterialKind.MOLECULAR, inferred=True)
        graph.react("libraryamp_mix_inventory", "Identify co-present LibraryAmp Master Mix contributions",
                    StepKind.GENERIC, ((libraryamp_mix, InputRole.TEMPLATE),),
                    (libraryamp_pol, other_mix), changes_molecule=False, source=PICO_AUTHORITY)
        graph.declare_reviewed_scope(("libraryamp_mix_inventory",), PICO_AUTHORITY)
        prep_copy = prepared.state.strands["molecule"].segs[-1]
        libraryamp_state = Scene.duplex([
            seg("LibraryAmp left end", "XXX...XXX", placeholder=True),
            prep_copy,
            seg("LibraryAmp right end", "XXX...XXX", placeholder=True),
        ], label="LibraryAmp precursor before sample indexing")
        preamp = graph.product("pico_products", "Pico Methyl-Seq LibraryAmp products",
                               MaterialKind.MOLECULAR, state=libraryamp_state)
        cycle_source = "Published scNOMe-seq Methods, PMC5487215 JATS line 444"
        libraryamp_program = graph.input(
            "libraryamp_cycles", "10 cycles for the first amplification in the selected low-input study",
            MaterialKind.CONDITION, source=cycle_source,
        )
        graph.declare_reviewed_scope((libraryamp_program.id,), cycle_source)
        graph.react("libraryamp", "First amplification with the LibraryAmp primer mix (10 cycles)",
                    StepKind.PCR, ((prepared, InputRole.TEMPLATE), (libraryamp_forward, InputRole.STRUCTURAL),
                                  (libraryamp_reverse, InputRole.STRUCTURAL),
                                  (libraryamp_pol, InputRole.CATALYST), (other_mix, InputRole.STRUCTURAL),
                                  (libraryamp_program, InputRole.CONDITION)), (preamp,),
                    geometry=PCRGeometry.unavailable(prepared.state,
                        reason="The guide places priming regions at both ends of this product. "
                               "Their ordered bodies and binding sites remain open."),
                    source=source + "; " + PICO_AUTHORITY + " (low-input Appendix and section 4)")
        library_column = graph.input("libraryamp_column", "Separate Pico DCC column for LibraryAmp recovery",
                                     MaterialKind.SELECTION, inferred=True, source=PICO_AUTHORITY)
        inner_clean = graph.product("libraryamp_clean", "Purified LibraryAmp DNA products",
                                    MaterialKind.MOLECULAR, state=libraryamp_state)
        inner_waste = graph.product("libraryamp_waste", "Removed LibraryAmp cleanup fractions",
                                    MaterialKind.WASTE)
        graph.react("libraryamp_cleanup", "Purify LibraryAmp products before indexing", StepKind.CLEANUP,
                    ((preamp, InputRole.TEMPLATE), (library_column, InputRole.SELECTION)),
                    (inner_clean, inner_waste), source=PICO_AUTHORITY)
        graph.discard(inner_waste, "The recovered LibraryAmp products carry forward.")
        forward = graph.input("forward_p5", "Published forward_p5 primer", MaterialKind.OLIGO,
                              state=Construct([seg("P5", FORWARD_P5[:len(il.P5)], "p5"),
                                               seg("Read 1 remainder", FORWARD_P5[len(il.P5):], "r1")],
                                              name="forward_p5"),
                              source=source + " (Supplementary file 1, Supplemental Table 2, forward_p5)")
        reverse = graph.input("indexed_p7", "Published INDEX16 reverse primer for GM_3", MaterialKind.OLIGO,
                              state=Construct([
                                  seg("P7", il.P7),
                                  seg("INDEX16", NOME_GM3_INDEX16, "cbc", feature=feature("sample_i7", "sample_index", "fixed")),
                                  seg("Read 2 arm", il.TRUSEQ_READ2),
                              ]), source=source + " (Supplementary file 1, Supplemental Table 1, GM_3, and Supplemental Table 2, INDEX16)")
        pcr_template = inner_clean
        pcr_id = "indexed_pcr"
        pcr_label = "Amplify with published forward_p5 and GM_3 INDEX16 primers"
        reviewed = (*prefix_reviewed, "genome", "mcvi", "gpc_marking", "bisulfite",
                    "bisulfite_conversion", "conversion_column", "recover_converted", "pico_kit_primers",
                    "prepamp_first_mix", "kit_polymerase", "prepamp_first_components", "pico_library_generation",
                    "prepamp_second_polymerase", "prepamp_second_extension", "prepamp_column", "prepamp_cleanup",
                    "libraryamp_primers", "libraryamp_components", "libraryamp_forward", "libraryamp_reverse", "libraryamp_polymerase", "libraryamp", "libraryamp_column", "libraryamp_cleanup",
                    "forward_p5", "indexed_p7")
    else:
        p1 = graph.input("random_primer1", "biotinylated random primer 1",
                         MaterialKind.OLIGO, state=tuple(primer1_segments()))
        polymerase = graph.input("extension_polymerase", "random-priming polymerase",
                                 MaterialKind.CATALYST)
        first = graph.product("first_strands", "biotinylated first-strand products",
                              MaterialKind.MOLECULAR)
        graph.react("first_priming", "Random-prime the first strand",
                    StepKind.EXTENSION,
                    ((converted, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
                     (polymerase, InputRole.CATALYST)), (first,))
        beads = graph.input("streptavidin_beads", "streptavidin capture beads",
                            MaterialKind.SELECTION)
        captured = graph.product("captured_strands", "bead-bound first strands",
                                 MaterialKind.MOLECULAR)
        waste = graph.product("uncaptured_material", "uncaptured material",
                              MaterialKind.WASTE)
        graph.react("capture", "Capture biotinylated first strands and wash",
                    StepKind.AFFINITY_CAPTURE,
                    ((first, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (captured, waste))
        graph.discard(waste, "unbound material and removed converted templates are washed away")
        p2 = graph.input("random_primer2", "random primer 2", MaterialKind.OLIGO,
                         state=tuple(primer2_segments()))
        preamp = graph.product("dual_handle_products", "dual-handle second-strand products",
                               MaterialKind.MOLECULAR)
        graph.react("second_priming", "Random-prime the captured second strand",
                    StepKind.EXTENSION,
                    ((captured, InputRole.TEMPLATE), (p2, InputRole.STRUCTURAL),
                     (polymerase, InputRole.CATALYST)), (preamp,))
        forward = graph.input("forward_pe1", "Forward PE1.0 PCR primer",
                              MaterialKind.OLIGO, inferred=True,
                              source=source + " (sequence inferred from reagent name)")
        reverse = graph.input("indexed_reverse", "NEB indexed reverse PCR primer",
                              MaterialKind.OLIGO, inferred=True,
                              source=source + " (exact primer sequence unavailable)")
        pcr_template = preamp
        pcr_id = "indexed_pcr"
        pcr_label = "Add flow-cell arms and index by PCR"
        reviewed = ("genome", "mcvi", "gpc_marking", "bisulfite",
                    "bisulfite_conversion", "random_primer1", "extension_polymerase",
                    "first_priming", "streptavidin_beads", "capture", "random_primer2",
                    "second_priming", "forward_pe1", "indexed_reverse")
    pcr_pol = graph.input("pcr_polymerase", "library PCR polymerase",
                          MaterialKind.CATALYST)
    if protocol == SCNOME:
        # These are the molecular contributions of the actual production primer and
        # retained LibraryAmp material. The two unresolved kit-to-insert intervals stay explicit.
        _, inherited_insert, _ = pcr_template.state.strands["top"].segs
        reference = nome_library(junction="XXX...XXX", insert=inherited_insert)
        final = Construct([
            *forward.state.segments,
            *reference.slice("kit remnant", "kit remnant'"),
            *complement_segments(reverse.state.segments),
        ], name=reference.name)
        _validate(final)
        graph_state = Scene.duplex(list(final), label="GM_3 indexed example")
    else:
        final = library(protocol)
        graph_state = final
    out = graph.product("library", final.name,
                        MaterialKind.MOLECULAR if protocol == SCNOME else MaterialKind.LIBRARY, state=graph_state,
                        inferred=protocol == SCCOOL,
                        source=(source + " (outer PCR arms inferred from named primers)"
                                if protocol == SCCOOL else source))
    graph.react(pcr_id, pcr_label, StepKind.PCR,
                ((pcr_template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST)),
                (out,), geometry=PCRGeometry.unavailable(
                    pcr_template.state,
                    reason=("The retained Pico LibraryAmp eluate precedes the source forward_p5 and "
                            "sample-index amplification. The guide identifies the commercial precursor stage. "
                            "The ordered INDEX16 reagent carries the GM_3 sample identifier. The precursor terminal sequences and first occupied primer sites remain open." if protocol == SCNOME else
                            "The dual-handle precursor does not establish both ordered primer contacts.")))
    extra_reviewed = ()
    if protocol == SCNOME:
        ampure = graph.input("ampure", "Agencourt AMPureXP beads, 1:1 beads:library ratio",
                             MaterialKind.SELECTION)
        cleaned = graph.product("cleaned_library", "AMPure-purified scNOMe-seq library",
                                MaterialKind.LIBRARY, state=graph_state)
        waste = graph.product("ampure_waste", "unrecovered material from AMPure library purification",
                              MaterialKind.WASTE)
        graph.react("ampure_cleanup", "Purify amplified libraries with AMPureXP before Bioanalyzer QC and pooling",
                    StepKind.CLEANUP,
                    ((out, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (cleaned, waste))
        graph.discard(waste, "not recovered in the library eluate; no exact composition assigned")
        qc_reagent = graph.input("bioanalyzer", "Bioanalyzer concentration and size-distribution assay",
                                 MaterialKind.CONDITION)
        retained = graph.product("library_stock", "Indexed library retained for pooling",
                                 MaterialKind.LIBRARY, state=graph_state)
        qc = graph.product("bioanalyzer_aliquot", "Separate analytical library allocation", MaterialKind.QC)
        graph.react("qc_allocate", "Measure concentration and fragment size on a library aliquot",
                    StepKind.SAMPLING, ((cleaned, InputRole.TEMPLATE), (qc_reagent, InputRole.CONDITION)),
                    (retained, qc), changes_molecule=False)
        graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Analytical material stays outside sequencing."))
        cutoff = graph.input("pool_size_gate", "Mean library fragment size above 150 bp",
                             MaterialKind.SELECTION)
        eligible = graph.product("eligible_library_stock", "Indexed library passing the mean-size gate",
                                 MaterialKind.LIBRARY, state=graph_state)
        excluded = graph.product("excluded_library_stock", "Library stock outside the pooling criterion",
                                 MaterialKind.LIBRARY)
        graph.react("select_libraries_for_pool", "Select whole libraries by their measured mean fragment size",
                    StepKind.SELECTION, ((retained, InputRole.TEMPLATE), (cutoff, InputRole.SELECTION)),
                    (eligible, excluded), changes_molecule=False)
        graph.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                                     "Excluded from the sequencing pool; physical fate unspecified."))
        peers = graph.input("peer_eligible_libraries", "Other indexed libraries passing the mean-size gate",
                            MaterialKind.LIBRARY)
        out = graph.product("sequencing_pool", "Multiplexed pool of eligible scNOMe-seq libraries",
                            MaterialKind.LIBRARY, state=graph_state)
        graph.react("pool_selected_libraries", "Pool the eligible indexed libraries",
                    StepKind.POOL, ((eligible, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                    (out,), changes_molecule=False)
        extra_reviewed = ("ampure", "ampure_cleanup", "cleaned_library", "bioanalyzer", "qc_allocate",
                          "library_stock", "pool_size_gate", "select_libraries_for_pool",
                          "peer_eligible_libraries", "pool_selected_libraries", "sequencing_pool")
    graph.sequence(out, SequencingPlan(
        library=final, primers=tuple(SEQ_PRIMERS),
        acquired_roles=(("Read 1", "Read 2") if protocol == SCNOME else
                        ("Read 1", "Index 1 (i7)", "Read 2")),
        unassigned_roles=("Index 1 (i7)",) if protocol == SCNOME else (),
        read_lengths=(SCNOME_READ_LENGTHS if protocol == SCNOME else
                      {"Read 1": 150, "Read 2": 150}),
        read_uses=(SCNOME_READ_USES if protocol == SCNOME else
                   {"Read 1": "include", "Index 1 (i7)": "demultiplex",
                    "Read 2": "include"}),
        limitation=("The internal Pico-kit junction sequences and the GM_3 index read cycles remain open."
                    if protocol == SCNOME else "Internal commercial-kit junction sequences are unavailable."),
        deposited_reads=(GM3_DEPOSIT,) if protocol == SCNOME else (),
    ))
    graph.declare_reviewed_scope((*reviewed, *extra_reviewed, "pcr_polymerase", pcr_id, "library"), source)
    return graph.require_publishable()


def mark_and_convert_graph(graph: ProtocolGraph):
    """The shared GpC marking and bisulfite conversion front end."""
    genome = graph.input("genome", "single-cell genomic DNA", MaterialKind.BIOLOGICAL,
                         primary=True)
    mcvi = graph.input("mcvi", "M.CviPI GpC methyltransferase", MaterialKind.CATALYST)
    marked = graph.product("gpc_marked_dna", "accessibility-marked genomic DNA",
                           MaterialKind.MOLECULAR)
    graph.react("gpc_marking", "Methylate accessible GpC sites", StepKind.CHEMICAL_CONVERSION,
                ((genome, InputRole.TEMPLATE), (mcvi, InputRole.CATALYST)), (marked,))
    bisulfite = graph.input("bisulfite", "bisulfite-conversion conditions",
                            MaterialKind.CONDITION)
    converted = graph.product("converted_dna", "bisulfite-converted marked DNA",
                              MaterialKind.MOLECULAR)
    graph.react("bisulfite_conversion", "Bisulfite-convert marked DNA",
                StepKind.CHEMICAL_CONVERSION,
                ((marked, InputRole.TEMPLATE), (bisulfite, InputRole.CONDITION)),
                (converted,))
    return converted


def finish_indexed_graph(graph: ProtocolGraph, template, forward, reverse,
                         *, source: str, reviewed: tuple[str, ...]):
    """Shared indexed PCR/readout boundary after a protocol's priming sequence."""
    polymerase = graph.input("pcr_polymerase", "library PCR polymerase",
                             MaterialKind.CATALYST)
    final = library(SCCOOL)
    out = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                        inferred=True,
                        source=source + " (outer PCR arms inferred from named primers)")
    graph.react("indexed_pcr", "Add flow-cell arms and index by PCR", StepKind.PCR,
                ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (out,), geometry=PCRGeometry.unavailable(
                    template.state, reason="The low-input intermediate leaves both PCR sites unresolved. The displayed final library is a separate reference."))
    graph.sequence(out, SequencingPlan(
        library=final, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 150, "Read 2": 150},
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex", "Read 2": "include"},
        limitation="Internal commercial-kit junction sequences are unavailable."))
    graph.declare_reviewed_scope((*reviewed, "pcr_polymerase", "indexed_pcr", "library"), source)
    return graph.require_publishable()
