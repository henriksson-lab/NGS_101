"""Multi-CUT&Tag bulk library and source-qualified single-cell preparation."""
from __future__ import annotations

import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, Scene, feature, revcomp
from tagmentation import loaded_tn5_adapter
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

TITLE = "Multi-CUT&Tag — antibody-coded targeted transposition"
NOTES = "01_multi-cut-tag.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1016/j.molcel.2021.09.019">'
          'Gopalan et al., <i>Molecular Cell</i> (2021)</a>, STAR Methods and '
          '<a href="https://ars.els-cdn.com/content/image/1-s2.0-S109727652100753X-mmc1.pdf">'
          'published Table S1</a>.')
SUMMARY = ("In both branches, each 72-base genomic read starts with an eight-base "
           "antibody code. The single-cell branch also reads a cell barcode in the "
           "16-cycle Index 2 slot, whereas bulk Index 2 has eight sample-index cycles. "
           "The opening fragments already carry the codes installed by antibody-coupled "
           "pA–Tn5. The full preparation shows that tagmentation. Study-specific cell "
           "and sample barcode assignments remain open.")
CAVEAT = ("The final library diagram shows the paper’s bulk Multi-CUT&Tag branch. The "
          "single-cell branch passes the same target-coded fragments into the 10x Chromium "
          "Single Cell ATAC workflow. The 10x CG000168 guide prints its invariant gel-bead "
          "arms, and vendor software distributes its barcode whitelist; the exact barcode "
          "acquired by a particular cell varies by experiment. INFERRED: the STAR Methods name "
          "the bulk \"barcoded i5 and i7 primers\" but neither the paper nor Table S1 prints "
          "them. They are drawn as standard Illumina Nextera S5xx/N7xx index primers, whose "
          "S5/S7 3′ arms match the 5′ ends of the Table S1 A/B oligos; the per-sample index "
          "pairs are not reported.")

# Table S1. The four entries in each family differ only in the antibody barcode.
READ1 = "TCGTCGGCAGCGTCTCCACGC"
READ2 = "GTCTCGTGGGCTCGGCTGTCCCTGTCC"
INDEX1 = "GGACAGGGACAGCCGAGCCCACGAGAC"
INDEX2 = "GCGTGGAGACGCTGCCGACGA"
CONNECTOR_A = "GCGATCGAGGACGGC"
CONNECTOR_B = "CACCGTCTCCGCCTC"
BARCODES_A = ("TATAGCCT", "ATAGAGGC", "CCTATCCT", "GGCTCTGA")
BARCODES_B = ("CGAGTAAT", "TCTCCGGA", "AATGAGCG", "GGAATCTC")
TN5_ME_REV = nx.ME_RC


def _target_feature(side: str):
    return feature(f"antibody_barcode_{side.lower()}", "feature_barcode", "fixed",
                   group="antibody_identity", part=side,
                   note="one of four Table S1 sequences")


def adapter_a(barcode: str = BARCODES_A[0]):
    if barcode not in BARCODES_A:
        raise ValueError("adapter A needs a published antibody barcode")
    return [seg("Read 1 priming site", READ1, "r1"),
            seg("A-side antibody barcode", barcode, "cbc",
                feature=_target_feature("A")),
            seg("connector A", CONNECTOR_A, "me"),
            seg("A mosaic end", nx.ME, "me")]


def adapter_b(barcode: str = BARCODES_B[1]):
    if barcode not in BARCODES_B:
        raise ValueError("adapter B needs a published antibody barcode")
    return [seg("Read 2 priming site", READ2, "r2"),
            seg("B-side antibody barcode", barcode, "cbc",
                feature=_target_feature("B")),
            seg("connector B", CONNECTOR_B, "me"),
            seg("B mosaic end", nx.ME, "me")]


def loaded_adapter_scene(parts, label: str) -> Scene:
    """A source-listed barcoded top oligo annealed to phosphorylated Tn5MErev."""
    sc = loaded_tn5_adapter(
        parts, mosaic_end=parts[-1].name, label=label,
        bottom_name="Tn5MErev", bottom_label="5′-phosphorylated Tn5MErev",
        bottom_sequence=TN5_ME_REV, mod5="p")
    barcode = next(s.name for s in parts if s.feature)
    sc.mark("Tn5 top", barcode, "8-nt antibody identity")
    return sc


def transferred_fragment() -> Construct:
    """Representative heterologous A/B product after gap fill.

    Different barcode choices at the two ends are deliberately independent: equal codes
    are homogeneous reads, while unequal codes are the paper's mixed reads.
    """
    left = adapter_a(BARCODES_A[0])
    right = adapter_b(BARCODES_B[1])
    right_rc = [seg(s.name + " reverse complement", revcomp(s.top), s.tag,
                    feature=s.feature) for s in reversed(right)]
    return Construct([*left, seg("target-proximal chromatin", "X" * 36,
                                 placeholder=True), *right_rc],
                     name="gap-filled antibody-coded fragment")


def staggered_fragment() -> Scene:
    """The two genomic 3′ ends stop nine bases short before gap filling."""
    overlap = "shared genomic sequence"
    genomic_gap = "genomic 5′ extension"
    strand_a = [*adapter_a(), seg(genomic_gap, "X" * 9, placeholder=True),
                seg(overlap, "X" * 18, placeholder=True)]
    strand_b = [*adapter_b(), seg(genomic_gap, "x" * 9, placeholder=True),
                seg(overlap, "x" * 18, placeholder=True)]
    scene = Scene()
    scene.strand("A-tagged strand", strand_a)
    scene.anneal("B-tagged strand", strand_b, to="A-tagged strand",
                 pair=(overlap, overlap))
    return scene


STAGGERED = staggered_fragment()
GAP_FILLED = transferred_fragment()

SC_GUIDE = (
    "https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/"
    "CG000168_ChromiumSingleCellATAC_ReagentKits_UserGuide_RevA.pdf"
)


def single_cell_gem_extension() -> Scene:
    """Illustrate an A-to-B extension in the single-cycle GEM product mixture."""
    if not READ1.startswith(nx.S5) or not READ2.startswith(nx.S7):
        raise ValueError("Table S1 A/B termini must match the CG000168 priming arms")
    cell_barcode = seg("10x cell barcode", "N" * 16, "cbc", placeholder=True, inferred=True,
                       feature=feature("tenx_cell_barcode", "cell_barcode", "whitelist",
                                       whitelist="737K-cratac-v1"))
    b_site = seg("copied B-side SI-PCR contact", nx.S7_RC, inferred=True)
    template = [
        seg("GEM primer P5 arm", il.P5, "p5", inferred=True), cell_barcode,
        *GAP_FILLED.segments[:-1],
        seg("remaining B-side read site", revcomp(READ2[len(nx.S7):]), inferred=True),
        b_site,
    ]
    reference = Scene()
    reference.strand("template", template, label="INFERRED — GEM extension (A-to-B class)")
    return reference


def single_cell_pcr_contact() -> Scene:
    """Conditional first reverse-primer contact on a GEM extension strand."""
    reference = single_cell_gem_extension()
    sample_index = seg("Single Index Plate N member", "N" * 8, "cbc", placeholder=True,
                       feature=feature("tenx_sample_index", "sample_index", "unknown"))
    primer_tip = seg("3′ SI-PCR reverse binding arm", nx.S7)
    reference.anneal("reverse primer", [seg("5′ P7 arm", il.P7, "p7"), sample_index, primer_tip],
                     to="template", pair=(primer_tip.name, "copied B-side SI-PCR contact"),
                     label="10x Single Index Plate N reverse primer")
    return reference


def _final_library() -> Construct:
    return Construct([
        seg("P5", il.P5, "p5", inferred=True),
        seg("i5", "J" * 8, "cbc", placeholder=True, inferred=True,
            feature=feature("sample_index_i5", "sample_index", "unknown")),
        *list(GAP_FILLED),
        seg("i7 reverse complement", "I" * 8, "cbc", placeholder=True, inferred=True,
            feature=feature("sample_index_i7", "sample_index", "unknown")),
        seg("P7 reverse complement", il.P7_RC, "p7", inferred=True),
    ], name="bulk Multi-CUT&Tag library")


FINAL_LIBRARY = _final_library()
SEQ_PRIMERS = (
    sp.custom("Read 1", "Multi-CUT&Tag Read1", READ1, "Gopalan et al. Table S1"),
    sp.custom("Index 1 (i7)", "Multi-CUT&Tag Index1", INDEX1,
              "Gopalan et al. Table S1"),
    sp.custom("Index 2 (i5)", "Multi-CUT&Tag Index2", INDEX2,
              "Gopalan et al. Table S1"),
    sp.custom("Read 2", "Multi-CUT&Tag Read2", READ2, "Gopalan et al. Table S1"),
)
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS)
if _problems:
    raise ValueError("Multi-CUT&Tag final library: " + "; ".join(_problems))

FINAL_CAPTION = ("Representative bulk A/B library. The independently chosen A- and B-side "
                 "codes may identify the same antibody (homogeneous) or two antibodies "
                 "occupying the same fragment (mixed).")
SEQUENCING_INTRO = ("The four custom Table S1 primers land by exact sequence. Each genomic "
                    "read first reports an 8-nt antibody barcode, 15-nt connector and 19-nt "
                    "mosaic end: the 42 bases removed before genomic alignment.")
READ_LENGTHS = {"Read 1": 72, "Index 1 (i7)": 8,
                "Index 2 (i5)": 8, "Read 2": 72}
READ_USES = {"Read 1": "extract_then_include", "Index 1 (i7)": "demultiplex",
             "Index 2 (i5)": "demultiplex", "Read 2": "extract_then_include"}


def oligos():
    rows = []
    for i, bc in enumerate(BARCODES_A, 1):
        rows.append(f"<b>P5_i5_{i}_Universal_Connector_A</b> — 5′-{READ1}{bc}{CONNECTOR_A}{nx.ME}-3′")
    for i, bc in enumerate(BARCODES_B, 1):
        rows.append(f"<b>P7_i7_{i}_Universal_Connector_B</b> — 5′-{READ2}{bc}{CONNECTOR_B}{nx.ME}-3′")
    rows.extend((
        f"<b>Tn5MErev</b> — 5′-/5Phos/{TN5_ME_REV}-3′",
        f"<b>Read1 / Read2</b> — 5′-{READ1}-3′ / 5′-{READ2}-3′",
        f"<b>Index1 / Index2</b> — 5′-{INDEX1}-3′ / 5′-{INDEX2}-3′",
    ))
    return rows


PUBLISHED = ("Gopalan et al. 2021 PMC8604773 STAR Methods (pA-Tn5 loading; bulk "
             "multi-CUT&Tag and library preparation; sequencing; single-cell multi-CUT&Tag)")
TABLE_S1 = ("Gopalan et al. 2021 published Table S1 (Cell Press mmc1.pdf; same sequences as "
            "bioRxiv 2021.04.27.441642 v1 Supplemental Table 1)")
BULK_I5_PRIMER = nx.n5xx_primer("N" * 8)
BULK_I7_PRIMER = nx.n7xx_primer("N" * 8)
BULK_PRIMER_BASIS = ("INFERRED. Published STAR Methods (Bulk multi-CUT&Tag) name \"barcoded i5 and i7 "
                     "primers\" without sequences; published Table S1 lists only loading and sequencing "
                     "oligos. Drawn as the standard Illumina Nextera S5xx/N7xx index primers because "
                     "the Table S1 A/B oligos begin with the Nextera S5/S7 sequences.")


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    adapters = graph.input(
        "loaded_ab_adapters", "Table S1 A/B barcoded oligos each annealed to /5Phos/Tn5MErev",
        MaterialKind.ADAPTER,
        source=TABLE_S1,
        state=(loaded_adapter_scene(adapter_a(), "adapter A"),
               loaded_adapter_scene(adapter_b(), "adapter B")))
    pa_tn5 = graph.input("pa_tn5", "6-His-tagged Protein A–Tn5 transposase", MaterialKind.CATALYST)
    antibodies = graph.input("coded_antibodies", "antibody of interest for each barcode pair",
                             MaterialKind.SELECTION)
    coupled = graph.product("ab_pa_tn5_crude", "adapter-loaded Ab·pA–Tn5 with free adapters "
                            "and uncomplexed antibody", MaterialKind.MOLECULAR,
                            state=adapters.state)
    loading = graph.input("loading_conditions", "adapters 45 µM, annealed 95 °C 5 min then "
                          "0.1 °C/min to 25 °C; loading in glycerol, RT 60 min; antibody "
                          "coupling ~2:1, 4 °C 4 h or overnight", MaterialKind.CONDITION,
                          source=PUBLISHED)
    graph.react("load_and_couple", "Load each A/B adapter pair onto pA–Tn5, then couple it "
                "to its antibody", StepKind.BINDING,
                ((adapters, InputRole.TEMPLATE), (pa_tn5, InputRole.CATALYST),
                 (antibodies, InputRole.SELECTION), (loading, InputRole.CONDITION)),
                (coupled,), changes_molecule=False)
    his_beads = graph.input("his_tag_beads", "Dynabeads His-Tag pulldown, 300 mM imidazole "
                            "elution, Amicon buffer exchange", MaterialKind.SELECTION)
    complexes = graph.product("ab_pa_tn5", "purified Ab·pA–Tn5 complexes", MaterialKind.MOLECULAR,
                              state=adapters.state)
    free = graph.product("free_adapters_antibody", "uncomplexed antibody and free adapters",
                         MaterialKind.WASTE)
    graph.react("purify_complexes", "His-tag purify Ab·pA–Tn5 complexes", StepKind.CLEANUP,
                ((coupled, InputRole.TEMPLATE), (his_beads, InputRole.SELECTION)),
                (complexes, free), changes_molecule=False)
    graph.discard(free, "is removed by His-tag pulldown before the complexes meet cells")
    nuclei = graph.input(
        "nuclei", "cells (bulk: 100,000 on concanavalin A beads; single-cell: 200,000 free)",
        MaterialKind.BIOLOGICAL,
        state=molecule("native chromatin", (role("multiple antibody-defined epitopes"),)),
        primary=True)
    bound = graph.product("bound_nuclei", "cells with bound and unbound Ab·pA–Tn5 complexes",
                          MaterialKind.MOLECULAR, state=nuclei.state)
    binding = graph.input("binding_conditions", "overnight at 4 °C in Dig-wash + 2 mM EDTA",
                          MaterialKind.CONDITION, source=PUBLISHED)
    graph.react("target_chromatin", "Bind complexes to their chromatin epitopes",
                StepKind.BINDING, ((nuclei, InputRole.TEMPLATE), (complexes, InputRole.STRUCTURAL),
                                   (binding, InputRole.CONDITION)),
                (bound,), changes_molecule=False)
    washes = graph.input("target_washes", "three washes (bulk: Dig-med on magnet; single-cell: "
                         "Dig-wash, 600 g pelleting)", MaterialKind.SELECTION)
    targeted = graph.product("targeted_nuclei", "washed cells with bound Ab·pA–Tn5 complexes",
                             MaterialKind.MOLECULAR, state=nuclei.state)
    wash = graph.product("unbound_targeting_reagents", "unbound Ab·pA–Tn5 complexes",
                         MaterialKind.WASTE)
    graph.react("wash_unbound", "Wash away unbound complexes", StepKind.CLEANUP,
                ((bound, InputRole.TEMPLATE), (washes, InputRole.SELECTION)),
                (targeted, wash), changes_molecule=False)
    graph.discard(wash, "is removed before magnesium activation")
    magnesium = graph.input("magnesium", "10 mM MgCl2 in Dig-med buffer, 37 °C 1 h",
                            MaterialKind.CONDITION)
    tagged = graph.product("target_coded_fragments", "tagmented antibody-coded fragments "
                           "(9-nt gaps unfilled)", MaterialKind.MOLECULAR, state=STAGGERED)
    graph.react("tagment", "Transfer antibody-coded adapters at target-proximal chromatin",
                StepKind.TAGMENTATION,
                ((targeted, InputRole.TEMPLATE), (complexes, InputRole.STRUCTURAL),
                 (pa_tn5, InputRole.CATALYST), (magnesium, InputRole.CONDITION)),
                (tagged,))
    bulk = graph.product("bulk_branch", "bulk tagmented fragments",
                         MaterialKind.MOLECULAR, state=STAGGERED)
    single_cell = graph.product("single_cell_branch", "single-cell tagmentation reaction",
                                MaterialKind.MOLECULAR, state=STAGGERED)
    graph.react("split_branches", "Bulk and single-cell experiments are separate preparations",
                StepKind.SPLIT, ((tagged, InputRole.TEMPLATE),), (bulk, single_cell),
                changes_molecule=False)

    extraction = graph.input("stop_extract", "EDTA/SDS/proteinase K 55 °C 1 h; phenol:chloroform, "
                             "ethanol precipitation", MaterialKind.SELECTION)
    extracted = graph.product("extracted_dna", "extracted tagmented DNA", MaterialKind.MOLECULAR,
                              state=STAGGERED)
    protein_waste = graph.product("extraction_waste", "digested protein, beads and phases",
                                  MaterialKind.WASTE)
    graph.react("extract_dna", "Stop tagmentation and extract DNA", StepKind.EXTRACTION,
                ((bulk, InputRole.TEMPLATE), (extraction, InputRole.SELECTION)),
                (extracted, protein_waste), changes_molecule=False)
    graph.discard(protein_waste, "phenol phase and supernatants are discarded")
    hifi = graph.input("nebnext_hifi", "NEBNext HiFi 2x PCR Master Mix", MaterialKind.CATALYST)
    bulk_forward = graph.input(
        "bulk_forward", "barcoded i5 PCR primer (inferred Nextera S5xx form)",
        MaterialKind.OLIGO, inferred=True,
        state=Construct([seg("P5 arm", il.P5, "p5", inferred=True),
                         seg("i5 sample index", "N" * 8, "cbc", placeholder=True, inferred=True,
                             feature=feature("sample_index_i5", "sample_index", "unknown")),
                         seg("S5 arm (Read1 5′ end)", nx.S5, "me", inferred=True)],
                        "barcoded i5 PCR primer (inferred)"),
        source=BULK_PRIMER_BASIS)
    bulk_reverse = graph.input(
        "bulk_reverse", "barcoded i7 PCR primer (inferred Nextera N7xx form)",
        MaterialKind.OLIGO, inferred=True,
        state=Construct([seg("P7 arm", il.P7, "p7", inferred=True),
                         seg("i7 sample index", "N" * 8, "cbc", placeholder=True, inferred=True,
                             feature=feature("sample_index_i7", "sample_index", "unknown")),
                         seg("S7 arm (Read2 5′ end)", nx.S7, "me", inferred=True)],
                        "barcoded i7 PCR primer (inferred)"),
        source=BULK_PRIMER_BASIS)
    filled = graph.product("gap_filled", "gap-filled antibody-coded fragments",
                           MaterialKind.MOLECULAR, state=GAP_FILLED)
    carried_forward = graph.product("bulk_forward_carried", bulk_forward.label, MaterialKind.OLIGO,
                                    inferred=True)
    carried_reverse = graph.product("bulk_reverse_carried", bulk_reverse.label, MaterialKind.OLIGO,
                                    inferred=True)
    carried_mix = graph.product("bulk_hifi_carried", "NEBNext HiFi mix in the same tube",
                                MaterialKind.CATALYST)
    gap_fill_heat = graph.input("gap_fill_heat", "72 °C 5 min before denaturation",
                                MaterialKind.CONDITION, source=PUBLISHED)
    graph.react("gap_fill", "Fill the 9-nt Tn5 gaps in the assembled PCR",
                StepKind.EXTENSION,
                ((extracted, InputRole.TEMPLATE), (bulk_forward, InputRole.STRUCTURAL),
                 (bulk_reverse, InputRole.STRUCTURAL), (hifi, InputRole.CATALYST),
                 (gap_fill_heat, InputRole.CONDITION)),
                (filled, carried_forward, carried_reverse, carried_mix))
    amplified = graph.product("bulk_amplified", FINAL_LIBRARY.name + " (in PCR mix)",
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    bulk_cycling = graph.input("bulk_pcr_cycling", "98 °C 30 s; 17 cycles of 98 °C 10 s and "
                               "63 °C 30 s; 72 °C 1 min", MaterialKind.CONDITION, source=PUBLISHED)
    graph.react("bulk_pcr", "INFERRED primer arms — add P5/i5 and i7/P7 by PCR",
                StepKind.PCR,
                ((filled, InputRole.TEMPLATE), (carried_forward, InputRole.STRUCTURAL),
                 (carried_reverse, InputRole.STRUCTURAL), (carried_mix, InputRole.CATALYST),
                 (bulk_cycling, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.exact(
                    GAP_FILLED,
                    PCRPrimer("barcoded i5 primer (inferred Nextera S5xx)", BULK_I5_PRIMER,
                              len(nx.S5), inferred=True),
                    PCRPrimer("barcoded i7 primer (inferred Nextera N7xx)", BULK_I7_PRIMER,
                              len(nx.S7), inferred=True),
                    statement="INFERRED. The STAR Methods amplify with \"barcoded i5 and i7 primers\" "
                              "but neither the paper nor published Table S1 prints them. Every Table S1 "
                              "A oligo begins with the Nextera S5 sequence and every B oligo with S7, so "
                              "the primers are drawn as the standard Illumina Nextera S5xx/N7xx index "
                              "primers (P5–i5–S5, P7–i7–S7); the per-sample index pairs are not reported."))
    ampure = graph.input("ampure_bulk", "1.1x AMPure XP, two 80% ethanol washes", MaterialKind.SELECTION)
    bulk_library = graph.product("bulk_library", FINAL_LIBRARY.name,
                                 MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    pcr_waste = graph.product("bulk_pcr_waste", "PCR mix and unbound primers", MaterialKind.WASTE)
    graph.react("bulk_cleanup", "Clean up the PCR with 1.1x AMPure XP", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                (bulk_library, pcr_waste), changes_molecule=False)
    graph.discard(pcr_waste, "bead supernatant and washes are discarded")
    qc_allocation = graph.input("bulk_qc_allocation", "Qubit assay portion; volume unreported",
                               MaterialKind.CONDITION)
    qc = graph.product("bulk_qubit_aliquot", "Bulk library material for Qubit quantification",
                       MaterialKind.QC, state=FINAL_LIBRARY)
    retained = graph.product("bulk_sequencing_library", "Quantified bulk library retained for sequencing",
                             MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("bulk_sample_qc", "Allocate bulk library material for Qubit quantification",
                StepKind.SAMPLING,
                ((bulk_library, InputRole.TEMPLATE), (qc_allocation, InputRole.CONDITION)),
                (retained, qc), changes_molecule=False)
    qc_source = "Gopalan et al. 2021, STAR Methods, Bulk multi-CUT&Tag"
    qubit = graph.input("bulk_qubit_assay", "Qubit dsDNA HS Assay Kit",
                        MaterialKind.CONDITION, source=qc_source)
    measured = graph.product("bulk_qubit_measurement", "Bulk library concentration",
                             MaterialKind.QC)
    graph.react("bulk_measure_qc", "Quantify the analytical aliquot by Qubit",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC,
        "Qubit measures a separate portion before sequencing."))
    graph.declare_reviewed_scope(("bulk_qubit_assay", "bulk_measure_qc"), qc_source)
    graph.sequence(retained, SequencingPlan(
        library=FINAL_LIBRARY, primers=tuple(SEQ_PRIMERS),
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS), read_lengths=READ_LENGTHS,
        read_uses=READ_USES))

    gel_bead = graph.input(
        "gel_bead_oligo", "10x scATAC gel-bead cell-barcode oligo",
        MaterialKind.OLIGO, inferred=True,
        source="10x CG000168 Rev A guide and Cell Ranger ATAC barcode whitelist; experiment-specific barcode assignment")
    sc_polymerase = graph.input("single_cell_polymerase", "Chromium barcoding master mix polymerase",
                                MaterialKind.CATALYST)
    gem_population = single_cell_gem_extension()
    gem_population.strand("other", [role("original templates and other GEM product classes")],
                          label="Possible copresent molecules; partition unassigned")
    cell_barcoded = graph.product(
        "cell_barcoded", "10x-cell-barcoded target-coded fragments",
        MaterialKind.MOLECULAR, state=gem_population,
        inferred=True, source="10x CG000168 Rev A guide; experiment-specific barcode assignment")
    graph.react("cell_barcode", "In GEMs: 72 °C 5 min, then only 1 cycle of 98/59/72 °C (vendor: >10)",
                StepKind.EXTENSION,
                ((single_cell, InputRole.TEMPLATE), (gel_bead, InputRole.STRUCTURAL),
                 (sc_polymerase, InputRole.CATALYST)), (cell_barcoded,))
    silane = graph.input("silane_ampure", "Dynabeads MyOne SILANE and AMPure XP (vendor protocol)",
                         MaterialKind.SELECTION)
    gem_reference = Construct(cell_barcoded.state.strands["template"].segs,
                              name="INFERRED selected A-to-B GEM product")
    gem_clean = graph.product("gem_cleaned", "post-GEM purified cell-barcoded fragments",
                              MaterialKind.MOLECULAR, state=single_cell_gem_extension(),
                              chemical_state=gem_reference, inferred=True,
                              source="10x CG000168 Rev A guide; experiment-specific barcode assignment")
    gem_waste = graph.product("gem_waste", "GEM oil, reagents and bead supernatants", MaterialKind.WASTE)
    graph.react("post_gem_cleanup", "Post-GEM cleanup", StepKind.CLEANUP,
                ((cell_barcoded, InputRole.TEMPLATE), (silane, InputRole.SELECTION)),
                (gem_clean, gem_waste), changes_molecule=False)
    graph.discard(gem_waste, "is discarded")
    sc_primer_source = "10x CG000168 Rev A, Appendix A, Sample Index PCR"
    sc_forward = graph.input("sc_forward", "10x scATAC SI-PCR Primer B",
                             MaterialKind.OLIGO,
                             state=Construct([seg("Partial P5", il.P5[:21], inferred=True)]),
                             inferred=True, source=sc_primer_source)
    contact = single_cell_pcr_contact()
    sc_reverse = graph.input("sc_reverse", "One representative Single Index Plate N oligo",
                             MaterialKind.OLIGO,
                             state=Construct(contact.strands["reverse primer"].segs),
                             inferred=True, source=sc_primer_source)
    sc_pcr_polymerase = graph.input("sc_pcr_polymerase", "single-cell library PCR polymerase",
                                    MaterialKind.CATALYST)
    extension = PrimerExtension(
        gem_clean.chemical_state, sc_reverse.state, len(nx.S7),
        "The vendor reverse primer binds the copied B-end prefix on the represented GEM strand.")
    copied_reference = extension.product("Representative indexed first copy")
    first_strand = Scene()
    first_strand.strand("first PCR copy", list(copied_reference))
    copied = graph.product("sc_index_first_copy", copied_reference.name, MaterialKind.MOLECULAR,
                           state=first_strand, chemical_state=copied_reference, inferred=True)
    graph.react("sc_index_copy", "INFERRED within Sample Index PCR — copy the selected GEM strand",
                StepKind.EXTENSION, ((gem_clean, InputRole.TEMPLATE), (sc_reverse, InputRole.STRUCTURAL),
                                     (sc_pcr_polymerase, InputRole.CATALYST)), (copied,),
                source=sc_primer_source, geometry=extension)
    graph.declare_reviewed_scope(("sc_index_copy", copied.id), sc_primer_source)
    forward_extension = PrimerExtension(
        copied_reference, sc_forward.state, len(sc_forward.state),
        "The first copy now carries the complementary P5 site for SI-PCR Primer B.")
    complete = forward_extension.product("Representative completed single-cell library strand")
    founding_pair = Scene()
    founding_pair.strand("second PCR copy", list(complete))
    founding_pair.anneal("first PCR copy", list(copied_reference), to="second PCR copy",
                        pair=(copied_reference.segments[0].name, complete.segments[-1].name))
    founded = graph.product("sc_index_second_copy", complete.name, MaterialKind.MOLECULAR,
                            state=founding_pair, chemical_state=complete, inferred=True)
    graph.react("sc_index_complete", "INFERRED within Sample Index PCR — copy from the new P5 site",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), (sc_forward, InputRole.STRUCTURAL),
                                     (sc_pcr_polymerase, InputRole.CATALYST)), (founded,),
                source=sc_primer_source, geometry=forward_extension)
    graph.declare_reviewed_scope(("sc_index_complete", founded.id), sc_primer_source)
    sc_amplified = graph.product(
        "single_cell_amplified", "amplified single-cell library before size selection",
        MaterialKind.MOLECULAR, state=complete, inferred=True,
        source="10x CG000168 Rev A guide, Appendix A; index and cell barcode vary by experiment")
    graph.react("single_cell_pcr", "Sample-index PCR, 14 cycles", StepKind.PCR,
                ((founded, InputRole.TEMPLATE), (sc_forward, InputRole.STRUCTURAL),
                 (sc_reverse, InputRole.STRUCTURAL),
                 (sc_pcr_polymerase, InputRole.CATALYST)), (sc_amplified,),
                geometry=PCRGeometry.exact(
                    complete, PCRPrimer("SI-PCR Primer B", sc_forward.state.top(), len(sc_forward.state)),
                    PCRPrimer("Single Index Plate N oligo", sc_reverse.state.top(), len(nx.S7)),
                    statement="After two modeled copies, both 3′ contacts are present on "
                              "the selected A-to-B product. Other GEM strand classes remain open."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    graph.annotate(DetailView(
        gem_clean.id, "Co-carried GEM products",
        "This preparation can also retain original templates and other barcoding products.",
        state=gem_population))
    graph.annotate(DetailView(
        gem_clean.id, "INFERRED — first SI-PCR reverse-primer contact",
        f'<a href="{SC_GUIDE}">CG000168 Rev A Appendix A</a> specifies the 10x primer arms. '
        "On the depicted A-to-B GEM "
        "extension, the reverse primer can pair to the copied B-end prefix. Its first extension "
        "would copy the P5-bearing strand before the forward primer has a complementary P5 site. "
        "This reference leaves the actual cell barcode, index, GEM products and full PCR geometry open.",
        state=single_cell_pcr_contact()))
    double_select = graph.input("ampure_double", "AMPure XP double size selection (vendor protocol)",
                                MaterialKind.SELECTION)
    sc_library = graph.product(
        "single_cell_library", "single-cell Multi-CUT&Tag sequencing library",
        MaterialKind.LIBRARY, state=sc_amplified.state, inferred=True,
        source="10x CG000168 Rev A guide, Appendix A; index and cell barcode vary by experiment")
    size_waste = graph.product("size_selection_waste", "fragments outside the double size window",
                               MaterialKind.WASTE)
    graph.react("single_cell_size_selection", "Double-sided AMPure size selection",
                StepKind.CLEANUP, ((sc_amplified, InputRole.TEMPLATE),
                                   (double_select, InputRole.SELECTION)),
                (sc_library, size_waste), changes_molecule=False)
    graph.discard(size_waste, "is discarded with the bead fractions")
    graph.sequence(sc_library, SequencingPlan(
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        read_lengths={"Read 1": 72, "Index 1 (i7)": 8, "Index 2 (i5)": 16, "Read 2": 72},
        read_uses={"Read 1": "extract_then_include", "Index 1 (i7)": "demultiplex",
                   "Index 2 (i5)": "extract", "Read 2": "extract_then_include"},
        limitation="The study uses the 16-cycle Index 2 read for the cell barcode. Exact study "
                   "sample indexes and other single-cell molecular classes remain open."))
    graph.declare_reviewed_scope((
        "loaded_ab_adapters", "pa_tn5", "coded_antibodies", "load_and_couple",
        "his_tag_beads", "purify_complexes", "nuclei", "target_chromatin", "target_washes",
        "wash_unbound", "magnesium", "loading_conditions", "binding_conditions",
        "gap_fill_heat", "bulk_pcr_cycling",
        "tagment", "split_branches", "stop_extract", "extract_dna", "nebnext_hifi",
        "gap_fill", "bulk_forward", "bulk_reverse", "bulk_pcr", "ampure_bulk", "bulk_cleanup",
        "bulk_qc_allocation", "bulk_sample_qc", "bulk_sequencing_library",
        "gel_bead_oligo", "single_cell_polymerase", "cell_barcode", "silane_ampure",
        "post_gem_cleanup", "sc_forward", "sc_reverse", "sc_pcr_polymerase", "single_cell_pcr", "ampure_double",
        "single_cell_size_selection", "single_cell_library"), PUBLISHED)
    return graph.require_publishable()
