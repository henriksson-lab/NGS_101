"""Molecular construct model for FIPRESCI (Luo et al., 2023)."""
from __future__ import annotations

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

ROUND1_FEATURE = feature("cell_barcode_round1", "cell_barcode", "combinatorial",
                         group="cell_barcode", part="indexed Tn5 round")
DROPLET_FEATURE = feature("cell_barcode_droplet", "cell_barcode", "combinatorial",
                          group="cell_barcode", part="droplet")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed")
FEATURES = {"round-1 barcode": ROUND1_FEATURE,
            "round-1 barcode reverse complement": ROUND1_FEATURE,
            "droplet barcode": DROPLET_FEATURE, "UMI": UMI_FEATURE,
            "i7 sample index read": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


T5_HEAD = il.TRUSEQ_READ2[14:]
ROUND1_BARCODE = "AAAGAA"
S5R_TAIL = "TCTTTCCCTACACGACGCTC"
BEAD_HEAD = "CTACACGACGCTCTTCCGATCT"
BEAD_LINKER = "TTTCTTATAT"
SAMPLE_INDEX_OLIGO = "CGTGAT"
SAMPLE_INDEX_READ = revcomp(SAMPLE_INDEX_OLIGO)


def indexed_tn5_top() -> list[Segment]:
    return [seg("TruSeq Read-2 head", T5_HEAD, "r2"),
            seg("round-1 barcode", "B" * 6, "cbc", placeholder=True),
            seg("mosaic end", nx.ME, "me")]


def bead_tso() -> list[Segment]:
    return [seg("TruSeq Read-1 head", BEAD_HEAD, "r1"),
            seg("droplet barcode", "C" * 16, "cbc", placeholder=True),
            seg("UMI", "N" * 10, "umi", placeholder=True),
            seg("TSO linker", BEAD_LINKER), seg("rGrGrG", "rGrGrG", placeholder=True)]


def hybrid_tagment_scene(insert_nt: int = 28) -> Scene:
    top = [seg("cDNA", "X" * insert_nt, placeholder=True),
           *indexed_tn5_top()]
    sc = Scene()
    sc.strand("cDNA", top, label="RNA/cDNA hybrid, cDNA strand")
    sc.anneal("ME bottom", [seg("ME reverse complement", nx.ME_RC, "me")],
              to="cDNA", pair=("ME reverse complement", "mosaic end"),
              label="5'-phosphorylated, 3'-ddC")
    sc.mark("cDNA", "mosaic end", "round-1 indexed Tn5 end")
    return sc


def enrichment_template(insert_nt: int = 28) -> Construct:
    return Construct([
        *indexed_tn5_top(),
        seg("5′ transcript cDNA", "X" * insert_nt, placeholder=True),
        seg("cDNA terminal CCC", "CCC"),
        seg("copied TSO linker", revcomp(BEAD_LINKER)),
        seg("copied UMI", "N" * 10, "umi", placeholder=True, feature=UMI_FEATURE),
        seg("copied droplet barcode", "C" * 16, "cbc", placeholder=True, feature=DROPLET_FEATURE),
        seg("copied TSO Read-1 head", revcomp(BEAD_HEAD), "r1"),
    ], name="FIPRESCI selected switched strand for linear enrichment")


def enrichment_geometry(template: Construct, primer: Construct) -> PrimerExtension:
    matches = [n for n in range(1, len(BEAD_HEAD) + 1) if primer.top().endswith(BEAD_HEAD[:n])]
    if not matches:
        raise ValueError("S5R-P5 must overlap the source bead-TSO head")
    return PrimerExtension(template, primer, max(matches),
        "Published Methods names one biotinylated primer; Fig. S2 step 6 shows its "
        "annealing to the selected switched strand and extension through the Tn5 head.")


def enrichment_scene(reference: Construct, *, captured: bool = False) -> Scene:
    scene = Scene()
    scene.strand("biotinylated copy", list(reference), mod5="biotin",
                 label="streptavidin-bound enriched copy" if captured else "enriched copy")
    anchor = next(iter(reference)).name

    complementary = complement_segments(list(reference))
    scene.anneal("complementary strand", complementary, to="biotinylated copy",
                 pair=(anchor + "'", anchor),
                 unpaired=tuple(part.name for part in complementary if part.placeholder),
                 label="paired precursor class shown in Figure S2")
    return scene


SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
RUN_ROLES = ("Read 1", "Index 1 (i7)", "Read 2")


def final_library(insert_nt: int = 28) -> Construct:
    lib = Construct([
        seg("P5", il.P5, "p5"), seg("S5R-P5 tail", S5R_TAIL, "r1"),
        seg("remaining Read-1 site", BEAD_HEAD[-9:], "r1"),
        seg("droplet barcode", "C" * 16, "cbc", placeholder=True),
        seg("UMI", "N" * 10, "umi", placeholder=True),
        seg("TSO linker and GGG", BEAD_LINKER + "GGG"),
        seg("5-prime transcript", "X" * insert_nt, placeholder=True),
        seg("mosaic end reverse complement", nx.ME_RC, "me"),
        seg("round-1 barcode reverse complement", "B" * 6, "cbc", placeholder=True),
        seg("TruSeq Read-2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
        seg("i7 sample index read", SAMPLE_INDEX_READ, "cbc"),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="FIPRESCI sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS, required_roles=RUN_ROLES)
    if problems:
        raise ValueError("invalid final FIPRESCI construct: " + "; ".join(problems))
    return lib


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1186/s13059-023-02893-1"
    graph = ProtocolGraph("FIPRESCI", authority=source)
    cells = graph.input("cells", "fixed permeabilized cells containing RNA",
                        MaterialKind.BIOLOGICAL, primary=True)
    rt_primer = graph.input("rt_primer", "in-cell reverse-transcription primer",
                            MaterialKind.OLIGO, inferred=True,
                            source=source + " (primer sequence not represented on this page)")
    rt = graph.input("reverse_transcriptase", "reverse transcriptase",
                     MaterialKind.CATALYST)
    hybrids = graph.product("rna_cdna_hybrids", "RNA/cDNA hybrids with 3'-CCC cDNA tails",
                            MaterialKind.MOLECULAR)
    graph.react("reverse_transcription", "Reverse-transcribe RNA inside fixed cells",
                StepKind.REVERSE_TRANSCRIPTION,
                ((cells, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (hybrids,))
    indexed_adapter = graph.input("indexed_transposome", "round-1 indexed Tn5 adapter",
                                  MaterialKind.ADAPTER,
                                  state=tuple(indexed_tn5_top()))
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagged = graph.product("tagmented_cells", "cells containing indexed hybrid-tagmented cDNA",
                           MaterialKind.MOLECULAR, state=hybrid_tagment_scene())
    tagment_waste = graph.product("tagmentation_waste", "non-library tagmentation products",
                                  MaterialKind.WASTE)
    graph.react("hybrid_tagment", "Tagment RNA/cDNA hybrids in indexed wells",
                StepKind.TAGMENTATION,
                ((hybrids, InputRole.TEMPLATE), (indexed_adapter, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged, tagment_waste))
    graph.discard(tagment_waste,
                  "fragments lacking a usable indexed Tn5 end are not enriched")
    loading = graph.input("gem_loading", "overloaded 10x GEM partition condition",
                          MaterialKind.CONDITION)
    droplets = graph.product("productive_gems", "GEMs containing cells and gel-bead oligos",
                             MaterialKind.MOLECULAR)
    excluded = graph.product("excluded_gems", "other GEM occupancy outcomes with unresolved identities",
                             MaterialKind.MOLECULAR)
    graph.react("partition", "Overload a 10x 5-prime channel with tagmented cells",
                StepKind.PARTITION,
                ((tagged, InputRole.TEMPLATE), (loading, InputRole.CONDITION)),
                (droplets, excluded))
    graph.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED, "The protocol deliberately overloads GEMs; multiple-cell occupancy is not a physical discard rule. Recovery and computational identity filtering are separate."))
    bead = graph.input("bead_tso", "10x 5-prime gel-bead template-switch oligo",
                       MaterialKind.OLIGO, state=tuple(bead_tso()))
    switched_reference = enrichment_template()
    switched = graph.product("dual_index_cdna", "selected plate- and droplet-indexed switched strand",
                             MaterialKind.MOLECULAR, state=switched_reference)
    graph.react("template_switch", "Template-switch onto the released bead TSO",
                StepKind.TEMPLATE_SWITCHING,
                ((droplets, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (switched,))
    bio_primer = Construct([seg("S5R-P5-bio", il.P5 + S5R_TAIL)], name="5′-biotinylated S5R-P5")
    bio = graph.input("enrichment_forward", "S5R-P5-bio single enrichment primer",
                      MaterialKind.OLIGO, state=bio_primer)
    enrich_pol = graph.input("enrichment_polymerase", "NEBNext High-Fidelity PCR Master Mix",
                             MaterialKind.CATALYST)
    copying = enrichment_geometry(switched_reference, bio_primer)
    enriched_reference = copying.product("FIPRESCI biotinylated enriched copy")
    enriched = graph.product("enriched_products", "biotinylated linear enrichment product",
                             MaterialKind.MOLECULAR, state=enrichment_scene(enriched_reference),
                             chemical_state=enriched_reference)
    graph.react("linear_enrichment", "Linearly extend with 5′-biotinylated S5R-P5",
                StepKind.EXTENSION,
                ((switched, InputRole.TEMPLATE), (bio, InputRole.STRUCTURAL),
                 (enrich_pol, InputRole.CATALYST)), (enriched,), geometry=copying)
    finishing_source = "Published FIPRESCI Methods, PMC10078054, lines 223–229"
    enrichment_beads = graph.input("enrichment_cleanup_beads", "AMPure XP SPRI beads for enrichment cleanup",
                                   MaterialKind.SELECTION, source=finishing_source)
    cleaned = graph.product("cleaned_enrichment", "Enrichment cDNA recovered in EB",
                            MaterialKind.MOLECULAR, state=enriched.state,
                            chemical_state=enriched.chemical_state)
    enrichment_reject = graph.product("enrichment_cleanup_reject", "Excluded enrichment cleanup fraction",
                                      MaterialKind.WASTE)
    graph.react("enrichment_cleanup", "Recover the enriched cDNA by SPRI cleanup",
                StepKind.CLEANUP, ((enriched, InputRole.TEMPLATE), (enrichment_beads, InputRole.SELECTION)),
                (cleaned, enrichment_reject), changes_molecule=False, source=finishing_source)
    graph.discard(enrichment_reject, "Outside the recovered enrichment eluate.")
    beads = graph.input("streptavidin_beads", "streptavidin capture beads",
                        MaterialKind.SELECTION)
    captured = graph.product("captured_products", "biotin-selected enrichment products",
                             MaterialKind.MOLECULAR, state=enrichment_scene(enriched_reference, captured=True),
                             chemical_state=enriched_reference)
    uncaptured = graph.product("uncaptured_products", "uncaptured amplification products",
                               MaterialKind.WASTE)
    graph.react("capture", "Capture the biotin-bearing enrichment products",
                StepKind.AFFINITY_CAPTURE,
                ((cleaned, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, uncaptured))
    graph.discard(uncaptured, "unbound products are removed during capture washes")
    forward_primer = PCRPrimer("S5R-P5", bio_primer.top(), len(bio_primer))
    indexed_primer = PCRPrimer("S-P7 index1", il.P7 + SAMPLE_INDEX_OLIGO + il.TRUSEQ_READ2, len(T5_HEAD))
    forward = graph.input("library_forward", "unmodified S5R-P5 library PCR primer",
                          MaterialKind.OLIGO, state=Construct([seg(forward_primer.name, forward_primer.sequence)]))
    sample_primer = graph.input("sample_index_primer", "S-P7-index1 (terminal phosphorothioate bond)",
                                MaterialKind.OLIGO, state=Construct([seg(indexed_primer.name, indexed_primer.sequence)]))
    polymerase = graph.input("pcr_polymerase", "KAPA HiFi HotStart ReadyMix", MaterialKind.CATALYST)
    library = graph.product("library", final_library().name, MaterialKind.LIBRARY,
                            state=final_library())
    graph.react("library_pcr", "Complete adapters and sample index: 16 PCR cycles",
                StepKind.PCR,
                ((captured, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (sample_primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (library,),
                geometry=PCRGeometry.exact(
                    captured.chemical_state, forward_primer, indexed_primer,
                    statement="Figure S2 step 7 shows both primers on the captured enrichment duplex. "
                              "S-P7 anneals by 20 bases to the copied Tn5 head and supplies its 5′ extension."))
    library_beads = graph.input("library_cleanup_beads", "AMPure XP SPRI beads for library cleanup",
                                MaterialKind.SELECTION, source=finishing_source)
    retained = graph.product("cleaned_library", "Indexed library recovered in nuclease-free water",
                             MaterialKind.LIBRARY, state=library.state)
    library_reject = graph.product("library_cleanup_reject", "Excluded library cleanup fraction",
                                   MaterialKind.WASTE)
    graph.react("library_cleanup", "Recover the amplified library by SPRI cleanup",
                StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (library_beads, InputRole.SELECTION)),
                (retained, library_reject), changes_molecule=False, source=finishing_source)
    graph.discard(library_reject, "Outside the recovered library eluate.")
    graph.declare_reviewed_scope(
        ("enrichment_cleanup_beads", "enrichment_cleanup", cleaned.id,
         "library_cleanup_beads", "library_cleanup", retained.id), finishing_source)
    graph.sequence(retained, SequencingPlan(
        library=final_library(), primers=SEQ_PRIMERS, acquired_roles=RUN_ROLES,
        read_lengths={"Read 1": 150, "Index 1 (i7)": 6, "Read 2": 150},
        read_uses={"Read 1": "extract_then_include",
                   "Index 1 (i7)": "demultiplex",
                   "Read 2": "extract_then_include"}))
    graph.declare_reviewed_scope((
        "cells", "rt_primer", "reverse_transcriptase", "reverse_transcription",
        "indexed_transposome", "tn5", "hybrid_tagment", "gem_loading",
        "partition", "bead_tso", "template_switch", "enrichment_forward",
        "enrichment_polymerase", "linear_enrichment", "library_forward", "pcr_polymerase",
        "streptavidin_beads", "capture", "sample_index_primer", "library_pcr",
        "library"), source)
    return graph.require_publishable()
