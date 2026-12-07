"""Molecular construct model for Microwell-seq (Han et al., 2018)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import rt
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from assembly_geometry import pcr_product
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed")


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    if name == "UMI":
        kw.setdefault("feature", UMI_FEATURE)
    elif name == "i7 index read":
        kw.setdefault("feature", I7_FEATURE)
    return Segment(name=name, top=top, tag=tag, **kw)


BEAD_HEAD = "TTTAGGGATAACAGGGTAAT"
BEAD_END = "ACGT"
LINK1 = "CGACTCACTACAGGG"
LINK2 = "TCGGTGACACGATCG"
P5_SPACER = "GCCTGTCCGCGG"
I7_OLIGO_INDEX = "TAAGGCGA"
I7_INDEX_READ = revcomp(I7_OLIGO_INDEX)
TSO = rt.SMART_HANDLE + "GAAT" + "GGG"
P5_PRIMER = il.P5 + P5_SPACER + rt.SMART_HANDLE + "AC"
CUSTOM_R1 = P5_SPACER + rt.SMART_HANDLE + BEAD_END


def barcode(name: str) -> Segment:
    part = name.replace("barcode ", "round ")
    return seg(name, "B" * 6, "cbc", placeholder=True,
               feature=feature(name.replace(" ", "_"), "cell_barcode", "combinatorial",
                               group="cell_barcode", part=part))


def bead_oligo() -> Construct:
    """Published seqA bead architecture after three extension rounds."""
    return Construct([
        seg("bead head", BEAD_HEAD), seg("SMART handle", rt.SMART_HANDLE, "tso"),
        seg("seqA constant", BEAD_END), barcode("barcode 1"), seg("linker 1", LINK1),
        barcode("barcode 2"), seg("linker 2", LINK2), barcode("barcode 3"),
        seg("UMI", "N" * 6, "umi", placeholder=True), seg("poly(T)", "T" * 30),
    ], name="Microwell-seq seqA bead oligo")


def tso_oligo() -> list[Segment]:
    """Table S2 "TSO LNA": the three terminal G residues kept in source notation."""
    return [seg("SMART handle", rt.SMART_HANDLE, "tso"), seg("GAAT", "GAAT"),
            seg("source modified terminal G residues", "/rG/rG/iXNA_G", placeholder=True,
                length_bp=3)]


def barcode_oligo_sets() -> list[Construct]:
    """Table S1 split-pool oligo families A, B and C, one representative strand each.

    A is the bead-coupled round-1 strand; B and C are the extension templates, so
    their barcode windows are complements of the bead's barcode 2 and 3 and C's N6
    templates the UMI. Every variable window is an identifier placeholder.
    """
    def window(name: str, complement: bool = True) -> Segment:
        block = barcode(name)
        return Segment(name=f"{name} complement" if complement else name, top=block.top,
                       tag="cbc", placeholder=True, feature=block.feature)

    return [
        Construct([seg("bead head", BEAD_HEAD), seg("SMART handle", rt.SMART_HANDLE, "tso"),
                   seg("seqA constant", BEAD_END), window("barcode 1", complement=False),
                   seg("linker 1", LINK1)], name="Table S1 round A oligo"),
        Construct([seg("linker 2 complement", revcomp(LINK2)), window("barcode 2"),
                   seg("linker 1 complement", revcomp(LINK1))], name="Table S1 round B oligo"),
        Construct([seg("poly(A)", "A" * 30),
                   Segment(name="UMI complement", top="N" * 6, tag="umi", placeholder=True,
                           feature=UMI_FEATURE),
                   window("barcode 3"), seg("linker 2 complement", revcomp(LINK2))],
                  name="Table S1 round C oligo"),
    ]


def p7_primer(index: str | None = None) -> Construct:
    """Table S2 N7xx primer; a given index draws that row, otherwise an 8-nt window."""
    i7 = (Segment(name="i7 index", top=index, tag="cbc", feature=I7_FEATURE) if index
          else Segment(name="i7 index", top="N" * 8, tag="cbc", placeholder=True,
                       feature=I7_FEATURE))
    return Construct([seg("P7", il.P7, "p7"), i7, seg("s7", nx.S7, "s7")],
                     name="Microwell-seq N7xx library-PCR primer")


def rt_scene(insert_nt: int = 28) -> Scene:
    mrna = [seg("transcript", "X" * insert_nt, placeholder=True), seg("poly(A)", "A" * 30)]
    sc = Scene()
    sc.strand("mRNA", mrna, label="mRNA", mod3="poly(A)")
    sc.anneal("bead", list(bead_oligo()), to="mRNA", pair=("poly(T)", "poly(A)"),
              label="barcoded bead primer")
    sc.arrow("bead", "reverse transcription and template switching")
    return sc


def inferred_s7_end() -> list[Segment]:
    """The N7xx-selected s7-ME end.

    STAR Methods: a customized TruePrep V2 (Vazyme) transposase "carries two identical
    insertion sequences" and N7xx primers are used; the insertion-sequence bases are not
    printed, so s7-ME is inferred from the N7xx primer.
    """
    return [seg("mosaic end reverse complement", nx.ME_RC, "me", inferred=True),
            seg("s7 reverse complement", nx.S7_RC, "s7", inferred=True),
            seg("i7 index read", I7_INDEX_READ, "cbc", inferred=True),
            seg("P7 reverse complement", il.P7_RC, "p7", inferred=True)]


SEQ_PRIMERS = (
    sp.custom("Read 1", "Microwell-seq custom Read 1", CUSTOM_R1,
              "Han et al. 2018, Supplementary Table S2"),
    sp.NEXTERA["I1"], sp.NEXTERA["R2"],
)
RUN_ROLES = ("Read 1", "Read 2")
UNASSIGNED_INDEX_ROLES = ("Index 1 (i7)",)


def final_library(insert_nt: int = 28) -> Construct:
    bead = list(bead_oligo())
    lib = Construct([
        seg("P5", il.P5, "p5"), seg("custom spacer", P5_SPACER),
        *bead[1:], seg("cDNA", "X" * insert_nt, placeholder=True), *inferred_s7_end(),
    ], name="Microwell-seq sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS, required_roles=RUN_ROLES)
    if problems:
        raise ValueError("invalid final Microwell-seq construct: " + "; ".join(problems))
    return lib


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def read1_layout() -> list[tuple[str, str]]:
    spans = sp.feature_spans(final_library(), SEQ_PRIMERS, {"Read 1": 54})
    by_start = {x.cycle_start: (x.cycles, x.feature.label +
                (f" ({x.feature.part})" if x.feature.part else "")) for x in spans}
    return [by_start[1], ("7–21", "linker 1"), by_start[22],
            ("28–42", "linker 2"), by_start[43], by_start[49]]


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1016/j.cell.2018.02.001"
    star = ("Han et al. 2018 Cell 172:1091, STAR Methods (Method Details: synthesis of barcoded "
            "beads, cell collection and lysis, reverse transcription, exonuclease I treatment, "
            "cDNA amplification, transposase fragmentation and selective PCR)")
    krt = "Han et al. 2018 Cell, STAR Methods Key Resources Table and Supplementary Table S2"
    inferred_source = (star + ": customized TruePrep DNA Library Prep Kit V2 (Vazyme) transposase "
                       "carrying two identical insertion sequences, N5xx replaced by the P5 "
                       "primer; the insertion-sequence bases are not printed, so the s7-ME end "
                       "is inferred from the N7xx primer")
    graph = ProtocolGraph("Microwell-seq", authority=source)
    bead_seed = graph.input("bead_seed", "seqA bead oligo seed", MaterialKind.MOLECULAR,
                            primary=True)
    barcode_oligos = graph.input("barcode_oligos", "three split-pool barcode-extension oligo sets",
                                 MaterialKind.OLIGO,
                                 source="Han et al. 2018, Supplementary Table S1 (A-, B-, C-1..96)",
                                 state=barcode_oligo_sets())
    extension_polymerase = graph.input(
        "extension_polymerase",
        "EDC coupling of amino-modified round-A oligos to carboxyl magnetic beads; rounds B/C "
        "extended with 1× Phanta Master Mix (Vazyme), 48.8 °C annealing",
        MaterialKind.CATALYST, source=star)
    assembled = graph.product("assembled_beads", "Extended barcode beads with complementary strands",
                              MaterialKind.MOLECULAR, state=bead_oligo())
    graph.react("bead_assembly", "Build the bead barcode by three split-pool extension rounds",
                StepKind.EXTENSION,
                ((bead_seed, InputRole.TEMPLATE), (barcode_oligos, InputRole.STRUCTURAL),
                 (extension_polymerase, InputRole.CATALYST)), (assembled,))
    separation = graph.input("barcode_strip_condition", "Published heat and magnetic separation of complementary strands",
                             MaterialKind.CONDITION, source=star)
    bead = graph.product("barcoded_bead", bead_oligo().name, MaterialKind.MOLECULAR, state=bead_oligo())
    removed = graph.product("barcode_strip_supernatant", "Removed supernatants carrying complementary strands",
                            MaterialKind.WASTE)
    graph.react("strip_bead_complements", "Heat-strip complementary strands and collect the beads",
                StepKind.STRAND_SEPARATION, ((assembled, InputRole.TEMPLATE), (separation, InputRole.CONDITION)),
                (bead, removed), source=star)
    graph.discard(removed, "The publication explicitly removes the magnetic-separation supernatants.")
    graph.declare_reviewed_scope(("barcode_strip_condition", "strip_bead_complements"), star)
    rna = graph.input("rna", "RNA of single cells in agarose microwells, released by cold lysis buffer "
                      "(0.1 M Tris-HCl pH 7.5, 0.5 M LiCl, 1% SDS, 10 mM EDTA, 5 mM DTT; 12 min) "
                      "onto the co-loaded bead; beads then washed in 6× SSC and Tris",
                      MaterialKind.BIOLOGICAL, primary=True, source=star)
    reverse_transcriptase = graph.input(
        "reverse_transcriptase",
        "SuperScript II RT (200 U), 1 M betaine, 6 mM MgCl2, 2.5 mM DTT, 1 mM dNTP, 42 °C 90 min "
        "on pooled beads; TE-SDS wash inactivates the RT",
        MaterialKind.CATALYST, source=star)
    first_copy = Construct([*bead_oligo(), seg("transcript cDNA", "X" * 28, placeholder=True)],
                           name="Bead-anchored first-strand cDNA")
    first_view = Scene()
    first_view.strand("cDNA", list(first_copy), label=first_copy.name, mod3="OH")
    first_view.strand("RNA", [seg("Original RNA template; occupancy unassigned", "[RNA]",
                                  placeholder=True)])
    first_strand = graph.product("first_strand", "bead-primed first-strand cDNA",
                                 MaterialKind.MOLECULAR, state=first_view, chemical_state=first_copy)
    graph.react("reverse_transcription", "Capture microwell RNA and reverse-transcribe",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (first_strand,))
    # Han et al. 2018 Supplementary Table S2 "TSO LNA" (also the Guo-lab protocol
    # Table 1 TSO_RT primer); the SMART handle assignment rests on these printed rows.
    tso = graph.input("tso", "published template-switching oligo", MaterialKind.OLIGO,
                      source=krt + " (TSO LNA / 'Primer for Reverse transcription')",
                      state=Construct(tso_oligo(), name="Microwell-seq TSO"))
    tso_body = tso_oligo()
    switched_strand = Construct([
        *first_strand.chemical_state,
        seg("template-switch register", "X" * 4, placeholder=True, inferred=True),
        seg("copied TSO", revcomp("".join(part.top for part in tso_body[:-1])),
            "tso", inferred=True),
    ], name="Bead-anchored switched cDNA")
    switched_scene = Scene()
    switched_scene.strand("bead cDNA", list(switched_strand),
                          label="INFERRED — switched strand retained on the bead", mod3="OH")
    switched_scene.strand("RNA", first_strand.state.strands["RNA"].segs,
                          label="Possible original RNA before bead workup")
    switched = graph.product("switched_cdna", "SMART-handle-flanked cDNA",
                             MaterialKind.MOLECULAR, state=switched_scene, chemical_state=switched_strand, inferred=True)
    graph.react("template_switch", "INFERRED — copy the TSO at the first-strand cDNA 3′ end",
                StepKind.TEMPLATE_SWITCHING,
                ((first_strand, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (switched,))
    exonuclease = graph.input("exonuclease_i", "Exonuclease I (NEB) 1 U/µl, 37 °C 60 min",
                              MaterialKind.CATALYST, source=star)
    trimmed_view = Scene()
    trimmed_view.strand("cDNA", list(switched.chemical_state),
                        label="Retained bead-anchored switched cDNA", mod3="OH")
    trimmed = graph.product("exo_treated_cdna", "bead cDNA after Exo I and bead washes",
                            MaterialKind.MOLECULAR, state=trimmed_view,
                            chemical_state=switched.chemical_state)
    unused = graph.product("unused_bead_oligos", "digested bead oligos that captured no mRNA",
                           MaterialKind.WASTE, source=star)
    graph.react("exo_i", "Digest bead oligos that captured no mRNA", StepKind.DIGESTION,
                ((switched, InputRole.TEMPLATE), (exonuclease, InputRole.CATALYST)),
                (trimmed, unused), source=star)
    graph.discard(unused, "removed by the TE-SDS / TE-TW / Tris bead washes")
    smart_primer = graph.input("smart_primer", "single TSO-PCR primer", MaterialKind.OLIGO,
                               source=krt + " (TSO-PCR / 'Primer for cDNA amplification')",
                               state=Construct([seg("TSO_PCR primer", rt.SMART_HANDLE)]))
    polymerase = graph.input("pcr_polymerase",
                             "KAPA HiFi HotStart ReadyMix for WTA",
                             MaterialKind.CATALYST, source=star)
    primer_body = smart_primer.state
    initial_copy = PrimerExtension(
        trimmed.chemical_state, primer_body, len(rt.SMART_HANDLE),
        "The printed SMART primer first binds the TSO-derived cDNA end.", template_mod3="OH")
    daughter = initial_copy.product()
    complement = Construct(complement_segments(list(switched_strand)))
    if daughter.top().upper() != complement.top().upper():
        raise ValueError("The SMART first copy does not produce the depicted paired cDNA")
    paired_view = Scene.duplex(list(switched_strand),
                              label="INFERRED — representative first-copy duplex")
    geometry = PCRGeometry.symmetric(
        daughter, PCRPrimer("TSO_PCR primer", rt.SMART_HANDLE, len(rt.SMART_HANDLE)),
        statement="The copied TSO site and the copied bead SMART site face inward on the paired cDNA.")
    wta_product = pcr_product(geometry, primer_body, primer_body,
                             name="Microwell-seq WTA product", whole_placeholders=True)
    wta_state = Scene.duplex(complement_segments(wta_product.segments))
    tube_suffixes = ("", "_tube2", "_tube3", "_tube4")
    aliquots = tuple(
        graph.product("wta_beads" + suffix, f"cDNA-bearing beads for WTA tube {tube}",
                      MaterialKind.MOLECULAR, state=trimmed.state, chemical_state=trimmed.chemical_state)
        for tube, suffix in enumerate(tube_suffixes, start=1)
    )
    graph.react("allocate_wta", "Distribute washed beads among four WTA tubes", StepKind.SPLIT,
                ((trimmed, InputRole.TEMPLATE),), aliquots, changes_molecule=False, source=star)
    amplified_tubes = []
    for tube, (suffix, aliquot) in enumerate(zip(tube_suffixes, aliquots), start=1):
        paired = graph.product("paired_wta" + suffix, "paired cDNA within amplification",
                               MaterialKind.MOLECULAR, state=paired_view,
                               chemical_state=daughter, inferred=True)
        graph.react("wta_first_copy" + suffix, f"INFERRED — first complementary copy in WTA tube {tube}", StepKind.EXTENSION,
                    ((aliquot, InputRole.TEMPLATE), (smart_primer, InputRole.STRUCTURAL),
                     (polymerase, InputRole.CATALYST)), (paired,), geometry=initial_copy, source=star)
        wta = graph.product("wta_cdna" + suffix, f"Whole-transcriptome-amplified cDNA from tube {tube}", MaterialKind.MOLECULAR,
                            state=wta_state, chemical_state=wta_product, inferred=True)
        graph.react("wta_pcr" + suffix, f"Amplify WTA tube {tube} with the single SMART-handle primer", StepKind.PCR,
                    ((paired, InputRole.TEMPLATE), (smart_primer, InputRole.STRUCTURAL),
                     (polymerase, InputRole.CATALYST)), (wta,), geometry=geometry, source=star)
        graph.declare_reviewed_scope(("wta_first_copy" + suffix, "wta_pcr" + suffix), star)
        amplified_tubes.append(wta)
    pooled_wta = graph.product("pooled_wta", "Combined WTA products before cleanup",
                               MaterialKind.MOLECULAR, state=wta_state,
                               chemical_state=wta_product, source=star)
    graph.react("pool_wta", "Pool the WTA products from the four tubes", StepKind.POOL,
                tuple((wta, InputRole.TEMPLATE) for wta in amplified_tubes), (pooled_wta,),
                changes_molecule=False, source=star)
    wta_beads = graph.input("wta_cleanup_beads", "AMPure XP for pooled WTA cDNA",
                            MaterialKind.SELECTION, source=star)
    purified_wta = graph.product("purified_wta", "Purified WTA cDNA for tagmentation",
                                 MaterialKind.MOLECULAR, state=pooled_wta.state,
                                 chemical_state=pooled_wta.chemical_state, source=star)
    wta_excluded = graph.product("wta_cleanup_excluded", "Excluded WTA cleanup fraction",
                                 MaterialKind.WASTE, source=star)
    graph.react("wta_cleanup", "Purify pooled WTA cDNA with AMPure XP",
                StepKind.CLEANUP, ((pooled_wta, InputRole.TEMPLATE), (wta_beads, InputRole.SELECTION)),
                (purified_wta, wta_excluded), source=star)
    graph.discard(wta_excluded, "Excluded from the retained cDNA.")
    tn5_adapter = graph.input("tn5_adapter", "identical Tn5 insertion sequence at both ends (s7-ME inferred from N7xx)",
                              MaterialKind.ADAPTER, inferred=True, source=inferred_source)
    tn5 = graph.input("tn5", "customized transposase, TruePrep DNA Library Prep Kit V2 for Illumina (Vazyme)",
                      MaterialKind.CATALYST, source=star)
    tagged_preview = Scene()
    local_bead_contact = rt.SMART_HANDLE + BEAD_END[:2]
    tagged_preview.strand("bead-end fragment", [
        seg("retained P5 target", local_bead_contact),
        seg("rest of seqA constant", BEAD_END[2:]),
        *list(bead_oligo())[3:],
        seg("Transcript-derived sequence", "[fragment]", placeholder=True),
    ])
    tagged_preview.note("bead-end fragment", "Retained bead-derived interval. Native Tn5 junction remains unresolved.")
    tagged = graph.product("tagged_cdna", "tagmented WTA fragments", MaterialKind.MOLECULAR,
                           state=tagged_preview, inferred=True, source=inferred_source)
    graph.react("tagmentation", "INFERRED — Tagment WTA with a single-insertion-sequence TruePrep V2 transposase; the insertion-sequence bases are not printed (s7-ME inferred)",
                StepKind.TAGMENTATION,
                ((purified_wta, InputRole.TEMPLATE), (tn5_adapter, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged,), source=inferred_source)
    p5 = graph.input("p5_primer", "published bead-end-selective P5 primer (3′ *A*C)",
                     MaterialKind.OLIGO, source="Han et al. 2018, Supplementary Table S2 P5",
                     state=Construct([seg("P5 primer", P5_PRIMER)]))
    binding = Scene()
    binding.strand("complementary retained bead interval",
                   [seg("copied P5 target", revcomp(local_bead_contact), inferred=True)])
    footprint = len(local_bead_contact)
    binding.anneal("P5 primer", [seg("free P5 tail", P5_PRIMER[:-footprint]),
                                 seg("paired P5 suffix", P5_PRIMER[-footprint:])],
                   to="complementary retained bead interval",
                   pair=("paired P5 suffix", "copied P5 target"),
                   unpaired=("free P5 tail",))
    p7 = graph.input("p7_primer", "published N7xx indexed P7 primer (N701 drawn)",
                     MaterialKind.OLIGO, source="Han et al. 2018, Supplementary Table S2 N7xx",
                     state=p7_primer())
    library_mix = graph.input("library_pcr_mix", "Selective library PCR mix",
                                  MaterialKind.CATALYST, source=star)
    filled_view = Scene()
    copied = [seg("copied P5 target", revcomp(local_bead_contact), inferred=True)]
    filled_view.strand("retained bead-end candidate", tagged.state.strands["bead-end fragment"].segs,
                       label="Representative bead-end lineage after the opening hold")
    filled_view.strand("candidate copied bead interval", copied,
                       label="Local view of the opposite strand on the bead-end candidate")
    filled_view.strand("other tagmented fragments", [
        seg("off-target fragment context", "[ends unresolved]", placeholder=True),
    ], label="Other source fragment classes in the same reaction")
    filled = graph.product("extension_products", "Tagmented mixture after the initial PCR extension hold",
                           MaterialKind.MOLECULAR, state=filled_view, inferred=True)
    mixture = ((p5, InputRole.STRUCTURAL), (p7, InputRole.STRUCTURAL),
               (library_mix, InputRole.CATALYST))
    carried = tuple(
        (graph.product("after_extension_" + reagent.id, reagent.label, reagent.kind,
                       state=reagent.state, chemical_state=reagent.chemical_state), role_)
        for reagent, role_ in mixture
    )
    graph.react("initial_library_extension", "Initial 72 °C extension hold in the selected library PCR program",
                StepKind.EXTENSION, ((tagged, InputRole.TEMPLATE), *mixture),
                (filled, *(reagent for reagent, _ in carried)), source=star)
    final = final_library()
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                            inferred=True, source=inferred_source)
    amplified = graph.product("indexed_mixture",
                              "Indexed PCR products with co-carried internal fragments and other products",
                              MaterialKind.MOLECULAR, state=final, inferred=True, source=inferred_source)
    graph.react("library_pcr", "INFERRED — Select the bead end with P5 + N7xx and PCR-complete the library", StepKind.PCR,
                ((filled, InputRole.TEMPLATE), *carried), (amplified,),
                geometry=PCRGeometry.unavailable(
                    filled.state, reason="The published P5 bead-end contact can be registered locally. "
                                         "The retained candidate shows only that contact interval. "
                                         "The extension tract and the opposite N7xx contact remain unresolved."),
                source=inferred_source)
    graph.annotate(DetailView(
        "library_pcr", "INFERRED — P5 contact on the retained bead-end copy",
        "The printed P5 suffix matches the SMART handle and first two seqA bases. "
        "The opposite tagmentation boundary and occupied native register remain open.", state=binding))
    beads = graph.input("indexed_cleanup_beads", "AMPure XP for post-PCR cleanup",
                        MaterialKind.SELECTION, source=star)
    excluded = graph.product("indexed_cleanup_excluded", "Excluded size fractions from post-PCR cleanup",
                             MaterialKind.WASTE, source=star)
    eluate = graph.product("indexed_eluate", "Indexed library eluate before size analysis",
                           MaterialKind.MOLECULAR, state=library.state)
    graph.react("indexed_cleanup", "Recover indexed library with AMPure XP",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (eluate, excluded), source=star)
    graph.discard(excluded, "Cleanup targets primer dimers and large fragments; "
                            "recovery of each internal-fragment class remains unassigned.")
    size_sample = graph.product("indexed_size_sample", "Library aliquot for Agilent 2100 Bioanalyzer",
                                MaterialKind.QC, state=eluate.state, source=star)
    graph.react("allocate_size_qc", "Sample the eluate for Bioanalyzer size analysis",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (size_sample, library),
                changes_molecule=False, source=star)
    analyzer = graph.input("indexed_size_analyzer", "Agilent 2100 Bioanalyzer",
                           MaterialKind.CONDITION)
    assayed = graph.product("indexed_size_result", "Assayed fragment-size distribution",
                            MaterialKind.QC)
    graph.react("measure_size_qc", "Measure size distribution on the separate aliquot",
                StepKind.GENERIC, ((size_sample, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (assayed,), changes_molecule=False,source=star)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "STAR Methods library size assay."))
    hiseq = graph.input("protocol_hiseq", "Illumina HiSeq", MaterialKind.CONDITION, source=star)
    loaded = graph.product("hiseq_library", "Retained Microwell library submitted to the HiSeq",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_library", "Submit the retained indexed library for sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (hiseq, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=star)
    graph.declare_reviewed_scope((hiseq.id, "load_library", loaded.id), star)
    graph.sequence(loaded, SequencingPlan(
        library=final, primers=SEQ_PRIMERS, acquired_roles=RUN_ROLES,
        unassigned_roles=UNASSIGNED_INDEX_ROLES,
        read_uses={"Read 1": "extract", "Read 2": "include"},
        limitation=("The s7/ME and P7-side construct regions are inferred from the source "
                    "boundary. Acquired cycle counts are not declared: the 2018 STAR Methods "
                    "say only 'sequencing on an Illumina Hiseq system' and Tables S1/S2 print "
                    "none (the GEO GSE108097 samples name HiSeq 2500; the undated lab web "
                    "protocol names NextSeq 500). Read 1 needs at least 54 cycles to reach the UMI end and the "
                    "Table S2 i7 indices are 8 nt. The oligos establish these molecular spans. "
                    "The published HiSeq workflow leaves index acquisition and cycles unassigned.")))
    graph.declare_reviewed_scope((
        "bead_seed", "barcode_oligos", "extension_polymerase", "bead_assembly",
        "rna", "reverse_transcriptase", "reverse_transcription", "tso",
        "template_switch", "exonuclease_i", "exo_i", "smart_primer", "pcr_polymerase", "allocate_wta",
        "pool_wta", "wta_cleanup_beads", "wta_cleanup", "tn5_adapter", "tn5", "tagmentation", "p5_primer", "p7_primer",
        "library_pcr_mix", "initial_library_extension", "library_pcr", "indexed_cleanup_beads", "indexed_cleanup", "allocate_size_qc", "indexed_size_analyzer", "measure_size_qc", "library"), source)
    return graph.require_publishable()
