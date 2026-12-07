"""Construct model for Chen et al. LIANTI (Science, 2017).

The defining paper establishes the architecture and reaction order (Fig. 1B/C legends:
a 19-bp double-stranded transposase binding site closed by a single-stranded T7-promoter
loop; gap extension to double-stranded promoters; overnight IVT; self-primed RT; RNase
digestion; UMI-bearing second strand), but prints no oligo.  Its Supplementary Materials
and Methods, which would, is a DOCX behind the PMC download gate.

Nothing here comes from the scg_lib_structs drawn page, which is inspiration only.  The
consequences, all visible in the model:

* the transposon's internal spacer between the mosaic end and the T7 promoter is an
  unverified placeholder -- neither its bases nor its length are established;
* the mosaic ends are the canonical Tn5 ME (``nextera``) and the promoter the canonical
  T7 class III promoter plus its GGG start, both inferred identifications of parts the
  paper names only by role;
* the UMI and index widths are drawing placeholders; the available main article does not give their lengths;
* the inventors' patent BJ-cell example identifies NEBNext Ultra. Its ligating
  boundary is a bounded inference from the vendor reference. The study supplement,
  kit revision and exact PCR geometry remain unresolved.
"""
from __future__ import annotations

from dataclasses import replace

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp

UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "unknown")
FEATURES = {"UMI": UMI_FEATURE, "i7": I7_FEATURE}
from endprep import dA_tailed_scene, repair_and_dA_tail
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry
from protocol_graph import (Disposition,Terminal,InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind)
from topology import HairpinTopology


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


# The paper gives the transposon's architecture, not its sequence.  The interval between
# the mosaic end and the T7 promoter is unverified in both bases and length: it is drawn
# as a placeholder of SPACER_NT positions purely so the loop has a drawable extent.
SPACER_NT = 10
SPACER = "N" * SPACER_NT
# Canonical T7 class III promoter and its first transcribed bases.  The paper names a
# "T7 promoter"; that this is the sequence used is an inference, so every segment built
# from it is created inferred.
T7_PROMOTER = "TAATACGACTCACTATA"
T7_START = "GGG"
TRANSPOSON = nx.ME_RC + SPACER + T7_PROMOTER + T7_START + nx.ME
TRANSPOSON_TOPOLOGY = HairpinTopology(
    "LIANTI hairpin transposon", TRANSPOSON,
    first_stem_start=0, second_stem_start=len(TRANSPOSON) - len(nx.ME),
    stem_length=len(nx.ME),
)
# Drawing widths for unverified identifier lengths.  The paper establishes that the
# second-strand primer carries a unique molecular barcode and that the library was
# indexed; neither width is published.
UMI_NT = 8
I7_NT = 6


def transposon_segments(*, inferred: bool = True) -> list[Segment]:
    """The single hairpin-forming transposon, written 5' to 3'.

    Its total length remains unverified because the spacer length is not given in the available main article.
    """
    return [
        seg("ME reverse complement", nx.ME_RC, "me", inferred=inferred),
        seg("unverified spacer", SPACER, placeholder=True, inferred=inferred,
            note="bases and length not verified from the available main article"),
        seg("T7 promoter", T7_PROMOTER, "t7", inferred=inferred),
        seg("T7 start", T7_START, "t7", inferred=inferred),
        seg("mosaic end", nx.ME, "me", inferred=inferred),
    ]


def second_strand_primer_segments() -> list[Segment]:
    return [
        seg("UMI", "N" * UMI_NT, "umi", placeholder=True, inferred=True),
        seg("T7 start", T7_START, "t7", inferred=True),
        seg("mosaic end", nx.ME, "me", inferred=True),
    ]


def gap_filled_fragment(insert_nt: int = 28) -> Construct:
    """A representative ds fragment after polymerase gap fill.

    The second end is the reverse complement of the first, so the two T7 promoters point
    inward.  All LIANTI-specific bases stay dotted because their exact sequence is not in
    the accessible defining paper.
    """
    insert = "X" * insert_nt if insert_nt <= 30 else "XXXXXXXXXXXX...XXXXXXXXXXXX"
    right = revcomp(TRANSPOSON)
    lib = Construct([
        *transposon_segments(),
        seg("genomic insert", insert, placeholder=True),
        seg("ME reverse complement, opposite", right[:len(nx.ME)], "me", inferred=True),
        seg("T7 start, opposite", right[len(nx.ME):len(nx.ME) + len(T7_START)],
            "t7", inferred=True),
        seg("T7 promoter, opposite",
            right[len(nx.ME) + len(T7_START):len(nx.ME) + len(T7_START) + len(T7_PROMOTER)],
            "t7", inferred=True),
        seg("unverified spacer, opposite",
            right[len(nx.ME) + len(T7_START) + len(T7_PROMOTER):
                  len(nx.ME) + len(T7_START) + len(T7_PROMOTER) + len(SPACER)],
            placeholder=True, inferred=True,
            note="bases and length not verified from the available main article"),
        seg("mosaic end, opposite", right[-len(nx.ME):], "me", inferred=True),
    ], name="gap-filled LIANTI fragment")
    return lib


def transcript(insert_nt: int = 28) -> Construct:
    """One IVT product in DNA letters (T represents U in the actual RNA)."""
    insert = "X" * insert_nt if insert_nt <= 30 else "XXXXXXXXXXXX...XXXXXXXXXXXX"
    return Construct([
        seg("5' GGG", T7_START, "t7", inferred=True),
        seg("5' mosaic end", nx.ME, "me", inferred=True),
        seg("genomic RNA", insert, placeholder=True),
        seg("self-primer site", nx.ME_RC, "me", inferred=True),
        seg("CCC", revcomp(T7_START), "t7", inferred=True),
        seg("promoter reverse complement", revcomp(T7_PROMOTER), "t7", inferred=True),
        seg("unverified spacer reverse complement", revcomp(SPACER),
            placeholder=True, inferred=True,
            note="bases and length not verified from the available main article"),
        seg("3' self-primer", nx.ME, "me", inferred=True),
    ], name="LIANTI RNA transcript")


def ivt_view(template: Construct) -> Scene:
    """Align the released RNA with the coding interval of the retained DNA."""
    start = template.span("T7 start")[0]
    coding = template.slice("T7 start").segments
    parts = [replace(part, top=part.top.replace("T", "U")) for part in coding]
    scene = Scene.duplex(list(template))
    scene.strands["top"].label = "DNA coding strand for the illustrated promoter"
    scene.strands["bottom"].label = "DNA template strand for the illustrated promoter"
    scene.strand("released RNA", parts, at=start, label="Separate released T7 RNA")
    return scene


def transcript_topology(insert_nt: int = 28) -> HairpinTopology:
    """Fold the terminal mosaic ends that self-prime reverse transcription."""
    tx = transcript(insert_nt)
    sequence = tx.top().replace("X", "N")
    first = len(T7_START) + len(nx.ME) + insert_nt
    return HairpinTopology(
        "self-priming LIANTI RNA", sequence,
        first_stem_start=first,
        second_stem_start=len(sequence) - len(nx.ME),
        stem_length=len(nx.ME),
        colour="var(--c-r2)",
    )


def umi_amplicon(insert_nt: int = 28) -> Construct:
    insert = "X" * insert_nt if insert_nt <= 30 else "XXXXXXXXXXXX...XXXXXXXXXXXX"
    return Construct([
        *second_strand_primer_segments(),
        seg("genomic copy", insert, placeholder=True),
    ], name="UMI-tagged LIANTI amplicon")


def end_prepared_amplicon(insert_nt: int = 28):
    """The standard NEBNext-polished, dA-tailed LIANTI amplicon."""
    return repair_and_dA_tail(umi_amplicon(insert_nt), inferred=True)


def end_prep_scene(insert_nt: int = 28):
    return dA_tailed_scene(end_prepared_amplicon(insert_nt), label="LIANTI amplicon")


BJ_EXAMPLE = "Inventors’ US10894980B2 Example XIII (BJ fibroblast LIANTI)"
BJ_EXAMPLE_URL = "https://patents.google.com/patent/US10894980B2/en"
NEB_GUIDE_URL = "https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7370.pdf?rev=6c6cfdc629034e509e51ad54719d22b4"


def example_ligated_junction():
    """Show inferred seals at one representative dsDNA amplicon end."""
    amplicon = umi_amplicon()
    bottom = complement_segments(amplicon.segments)
    sc = Scene()
    sc.strand("top", [
        *amplicon.segments,
        seg("dA tail", "A", inferred=True),
        seg("adapter 5′ side", "X" * 6, placeholder=True, inferred=True),
    ], label="BJ example amplicon end")
    sc.anneal("bottom", [
        seg("adapter 3′ side", "X" * 6, placeholder=True, inferred=True),
        seg("inferred dT end", "T", inferred=True),
        *bottom,
    ], to="top", pair=("inferred dT end", "dA tail"),
        label="opposite amplicon strand")
    sc.junction("top", "dA tail", "adapter 5′ side", "inferred seal")
    sc.junction("bottom", "inferred dT end", bottom[0].name, "inferred seal")
    return sc


SEQ_PRIMERS = [sp.TRUSEQ[k] for k in ("R1", "I1", "I2", "R2")]


def final_library(insert_nt: int = 28) -> Construct:
    """One of the two possible adapter-ligation orientations, P5 to P7'.

    The paper names no library-prep kit, so no adapter base here is established: the
    drawn arms are the canonical single-index Illumina/TruSeq parts, every one of them
    created inferred, and the index width is a placeholder.
    """
    insert = "X" * insert_nt if insert_nt <= 30 else "XXXXXXXXXXXX...XXXXXXXXXXXX"
    d_a = end_prepared_amplicon(insert_nt).three_prime_overhang
    lib = Construct([
        # P5 overlaps the first four bases of the Read 1 site (ACAC).
        seg("P5", il.P5[:-4], "p5", inferred=True),
        seg("Read 1 site", il.TRUSEQ_READ1, "r1", inferred=True),
        seg("UMI", "N" * UMI_NT, "umi", placeholder=True, inferred=True),
        seg("T7 start", T7_START, "t7", inferred=True),
        seg("mosaic end", nx.ME, "me", inferred=True),
        seg("genomic insert", insert, placeholder=True),
        seg("dA", d_a, inferred=True),
        seg("index-read site", il.INDEX1_PRIMER, "r2", inferred=True),
        seg("i7", "I" * I7_NT, "cbc", placeholder=True, inferred=True),
        seg("P7'", il.P7_RC, "p7", inferred=True),
    ], name="LIANTI sequencing library, UMI at P5 end")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid LIANTI final library: " + "; ".join(problems))
    return lib


def protocol_graph() -> ProtocolGraph:
    source=("Defining source: https://doi.org/10.1126/science.aak9787; "
            "the paper establishes the architecture but prints no oligo, and its "
            "Supplementary Materials and Methods is behind the PMC download gate")
    graph=ProtocolGraph("LIANTI",authority=source)
    genome=graph.input("genome","single-cell genomic DNA",MaterialKind.BIOLOGICAL,
                       primary=True)
    transposon=graph.input("hairpin_transposon","T7-promoter hairpin transposon",
                           MaterialKind.ADAPTER,state=tuple(transposon_segments()),
                           inferred=True,source=source)
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged=graph.product("tagmented_genome","hairpin-transposon-tagmented genomic fragments",
                         MaterialKind.MOLECULAR,inferred=True,source=source)
    tag_waste=graph.product("tagment_waste","non-library tagmentation products",
                            MaterialKind.WASTE)
    graph.react("tagment","INFERRED — insert inward-facing T7-promoter transposons",
                StepKind.TAGMENTATION,
                ((genome,InputRole.TEMPLATE),(transposon,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,tag_waste))
    graph.discard(tag_waste,"fragments without usable paired promoter ends do not yield the modelled library")
    fill_pol=graph.input("gap_fill_polymerase","gap-fill DNA polymerase",MaterialKind.CATALYST)
    dntps=graph.input("gap_fill_dntps","gap-fill dNTPs",MaterialKind.OLIGO)
    filled=graph.product("gap_filled",gap_filled_fragment().name,MaterialKind.MOLECULAR,
                         state=gap_filled_fragment(),inferred=True,source=source)
    graph.react("gap_fill","INFERRED — fill the 9-nt Tn5 gaps and complete both T7 promoters",
                StepKind.EXTENSION,
                ((tagged,InputRole.TEMPLATE),(dntps,InputRole.STRUCTURAL),
                 (fill_pol,InputRole.CATALYST)),(filled,))
    t7=graph.input("t7_polymerase","T7 RNA polymerase",MaterialKind.CATALYST)
    rna=graph.product("rna_transcript",transcript().name,MaterialKind.MOLECULAR,
                      state=ivt_view(filled.state),inferred=True,source=source)
    graph.react("ivt","INFERRED — linearly amplify each fragment by T7 transcription",
                StepKind.TRANSCRIPTION,
                ((filled,InputRole.TEMPLATE),(t7,InputRole.CATALYST)),(rna,))
    reverse_transcriptase=graph.input("reverse_transcriptase","reverse transcriptase",
                                     MaterialKind.CATALYST)
    self_primed=graph.product("self_primed_cdna","self-primed LIANTI first-strand cDNA",
                              MaterialKind.MOLECULAR,inferred=True,source=source)
    graph.react("self_primed_rt","Self-prime reverse transcription from the RNA 3-prime end",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna,InputRole.TEMPLATE),(rna,InputRole.SELF_PRIMER),
                 (reverse_transcriptase,InputRole.CATALYST)),(self_primed,))
    rna_removal=graph.input("rna_removal","RNase digestion reagent; exact study choice unassigned",MaterialKind.CATALYST)
    cleaned=graph.product("cleaned_cdna","Self-primed cDNA after digestion of its RNA template",MaterialKind.MOLECULAR,
                          inferred=True,source=source)
    rna_waste=graph.product("rna_waste","LIANTI RNA digestion products; recovery unassigned",MaterialKind.MOLECULAR)
    graph.react("remove_rna","Digest the RNA template",StepKind.DIGESTION,
                ((self_primed,InputRole.TEMPLATE),(rna_removal,InputRole.CATALYST)),
                (cleaned,rna_waste))
    graph.mark_terminal(Terminal(rna_waste.id,Disposition.UNRESOLVED,"Original Figure1C describes RNase digestion before second-strand synthesis. Individual digestion products and their recovery/removal are not assigned by this model."))
    umi_primer=graph.input("umi_primer","UMI-bearing second-strand primer",MaterialKind.OLIGO,
                           state=tuple(second_strand_primer_segments()),inferred=True,source=source)
    second_pol=graph.input("second_strand_polymerase","second-strand DNA polymerase",
                           MaterialKind.CATALYST)
    amplicon=graph.product("umi_amplicon",umi_amplicon().name,MaterialKind.MOLECULAR,
                           state=umi_amplicon(),inferred=True,source=source)
    graph.react("second_strand","INFERRED — synthesize the UMI-bearing second strand",StepKind.EXTENSION,
                ((cleaned,InputRole.TEMPLATE),(umi_primer,InputRole.STRUCTURAL),
                 (second_pol,InputRole.CATALYST)),(amplicon,))
    repair=graph.input("end_repair_mix","end-repair enzyme mix",MaterialKind.CATALYST)
    repaired=graph.product("repaired_amplicon","end-repaired LIANTI amplicon",
                           MaterialKind.MOLECULAR,state=umi_amplicon(),inferred=True,source=source)
    graph.react("end_repair","INFERRED — end-repair LIANTI amplicons",StepKind.END_REPAIR,
                ((amplicon,InputRole.TEMPLATE),(repair,InputRole.CATALYST)),(repaired,))
    tailing=graph.input("tailing_polymerase","dA-tailing polymerase",MaterialKind.CATALYST)
    datp=graph.input("datp","dATP",MaterialKind.OLIGO)
    prepared_scene=end_prep_scene()
    prepared=graph.product("da_tailed","dA-tailed LIANTI amplicon",MaterialKind.MOLECULAR,
                           state=prepared_scene,inferred=True,source=source)
    graph.react("da_tail","INFERRED — add 3-prime dA overhangs",StepKind.TAILING,
                ((repaired,InputRole.TEMPLATE),(datp,InputRole.STRUCTURAL),
                 (tailing,InputRole.CATALYST)),(prepared,))
    adapter=graph.input("indexed_adapter", "BJ example NEBNext Ultra-compatible adaptor",
                        MaterialKind.ADAPTER, inferred=True, source=BJ_EXAMPLE)
    ligase=graph.input("ligase","DNA ligase",MaterialKind.CATALYST)
    opened=graph.product("adapter_ligated", "adaptor-ligated LIANTI amplicon",
                         MaterialKind.MOLECULAR, state=example_ligated_junction(),
                         inferred=True, source=BJ_EXAMPLE)
    graph.react("adapter_ligation","INFERRED — seal cohesive adaptor junctions in the BJ example",
                StepKind.LIGATION,
                ((prepared,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(opened,),
                geometry=reported_adapter_end(
                    "NEBNext Ultra-compatible adaptor", kind="cohesive", polarity="3-prime",
                    terminal_sequence="T", inferred=True, substrate_scenes=(prepared.state,),
                    statement=(BJ_EXAMPLE + " names NEBNext Ultra DNA Library Prep. "
                               "The available E7370 v9.1 guide documents the dA-tailed "
                               "workflow as a kit-family reference. Complementary 3′ dT "
                               "is inferred for this example. The exact historical "
                               "revision, ordered oligos and exact USER substrate remain open.")))
    guide_scope = "NEBNext Ultra E7370 v9.1, Figure 1 and adaptor ligation/cleanup sections"
    user_enzyme = graph.input("user_enzyme", "Guide USER Enzyme", MaterialKind.CATALYST)
    opened_state = Scene()
    ligated_top = opened.state.strands["top"].segs
    retained_interval = ligated_top[:-1]
    core = retained_interval[:-1]
    left_end = Segment("left adaptor-derived end", "[opened adaptor end]",
                       placeholder=True, inferred=True)
    right_end = Segment("right adaptor-derived end", "[opened adaptor end]",
                        placeholder=True, inferred=True)
    opened_state.strand("retained DNA", [left_end, *retained_interval, right_end],
                        label="INFERRED — adapter-bearing DNA after guide-reference USER treatment")
    opposite = complement_segments(core)
    opened_state.anneal("retained complement", opposite, to="retained DNA",
                         pair=(opposite[-1].name, core[0].name))
    opened_state.junction("retained DNA", retained_interval[-1].name, right_end.name,
                          "Selected fragment–adaptor bond retained after loop opening")
    opened_state.note("retained DNA", "The guide treatment opens the adaptor. The amplicon interior "
                      "and the selected ligation junction carry through to PCR. Exact historical "
                      "adaptor ends and the USER substrate remain unresolved.")
    processed = graph.product("user_processed", "Guide-reference opened adaptor preparation",
                              MaterialKind.MOLECULAR, state=opened_state, inferred=True, source=guide_scope)
    graph.react("open_adapter_loop", "INFERRED — open the uracil-containing adaptor loop",
                StepKind.DIGESTION,
                ((opened, InputRole.TEMPLATE), (user_enzyme, InputRole.CATALYST)),
                (processed,), source=guide_scope)
    cleanup_supply = graph.input("post_ligation_cleanup", "Guide post-ligation bead cleanup supply",
                                 MaterialKind.SELECTION)
    pcr_input = graph.product("pcr_input", "Recovered adaptor-bearing DNA for library PCR",
                              MaterialKind.MOLECULAR, state=processed.state, inferred=True, source=guide_scope)
    waste = graph.product("post_ligation_removed", "Physically separated cleanup fractions",
                          MaterialKind.WASTE)
    graph.react("cleanup_opened_library", "INFERRED — recover opened adaptor-bearing DNA after cleanup",
                StepKind.CLEANUP,
                ((processed, InputRole.TEMPLATE), (cleanup_supply, InputRole.SELECTION)),
                (pcr_input, waste), source=guide_scope)
    graph.discard(waste, "Removed from the guide-reference PCR preparation; contents unassigned.")
    pcr_scope = "NEBNext Ultra E7370 v9.1, §4.1A separate-primer kit-family reference"
    forward = graph.input("pcr_forward", "Guide universal/i5 PCR primer",
                          MaterialKind.OLIGO, inferred=True, source=pcr_scope)
    reverse = graph.input("pcr_reverse", "Guide index/i7 PCR primer",
                          MaterialKind.OLIGO, inferred=True, source=pcr_scope)
    pcr_stock = graph.input("pcr_master_mix", "Guide NEBNext Q5 Hot Start HiFi PCR Master Mix",
                            MaterialKind.MOLECULAR, inferred=True, source=pcr_scope)
    pcr_pol = graph.product("pcr_polymerase", "Polymerase from that PCR master mix",
                            MaterialKind.CATALYST, inferred=True)
    pcr_other = graph.product("pcr_mix_components", "Remaining components of the same PCR master mix",
                              MaterialKind.MOLECULAR, inferred=True)
    graph.react("pcr_mix_inventory", "INFERRED — identify PCR master-mix contributions",
                StepKind.GENERIC, ((pcr_stock, InputRole.TEMPLATE),), (pcr_pol, pcr_other),
                changes_molecule=False, source=pcr_scope)
    final=final_library()
    amplified=graph.product("amplified_library",final.name,MaterialKind.MOLECULAR,state=final,
                          inferred=True,source=source)
    graph.react("library_pcr","INFERRED — amplify and complete the indexed library",StepKind.PCR,
                ((pcr_input,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                 (reverse,InputRole.STRUCTURAL),(pcr_pol,InputRole.CATALYST),
                 (pcr_other,InputRole.STRUCTURAL)),(amplified,), source=pcr_scope,
                geometry=PCRGeometry.unavailable(
                    pcr_input.state,reason="The guide-reference cleanup supplies this precursor. The separate-primer guide option does not assign historical packaging, ordered primers or template sites."))

    post_pcr_scope = 'NEBNext Ultra E7370 v9.1, §5 Cleanup of PCR Amplification; kit-family reference'
    beads = graph.input('pcr_cleanup_beads', 'Guide bead supply for post-PCR cleanup',
                        MaterialKind.SELECTION, source=post_pcr_scope)
    captured = graph.product('pcr_bead_fraction', 'Representative amplified library retained on beads',
                             MaterialKind.MOLECULAR, state=amplified.state, inferred=True)
    washes = graph.product('pcr_wash_fraction', 'Separated PCR cleanup supernatant and washes',
                           MaterialKind.WASTE)
    graph.react('capture_pcr_library', 'INFERRED — bind amplified DNA to beads and wash',
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, washes), source=post_pcr_scope)
    graph.discard(washes, 'Separated guide-reference fractions; recovery remains open.')
    buffer = graph.input('pcr_elution_buffer', 'Guide elution buffer', MaterialKind.CONDITION,
                         source=post_pcr_scope)
    library = graph.product('library', final.name, MaterialKind.LIBRARY, state=captured.state, inferred=True)
    residual = graph.product('pcr_residual_beads', 'Separated post-elution bead fraction',
                             MaterialKind.WASTE)
    graph.react('elute_pcr_library', 'INFERRED — recover the amplified library eluate',
                StepKind.EXTRACTION, ((captured, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
                (library, residual), source=post_pcr_scope)
    graph.discard(residual, 'Only the cleared eluate continues to sequencing.')
    graph.declare_reviewed_scope(('pcr_cleanup_beads', 'capture_pcr_library',
                                  'pcr_elution_buffer', 'elute_pcr_library'), post_pcr_scope)

    graph.sequence(library,SequencingPlan(
        acquisition="unspecified",
        limitation="The inspected main article and Figure1 establish amplified DNA ready for library preparation. The inventors’ BJ example names NEBNext Ultra and paired HiSeq 2500. Exact study-specific kit revision, indexing and acquisition remain unassigned pending the original SOM. Drawn TruSeq arms and identifier widths are reference assumptions, not source absence or an acquired run."))
    graph.declare_reviewed_scope((
        "genome","hairpin_transposon","tn5","tagment","gap_fill_polymerase",
        "gap_fill_dntps","gap_fill","t7_polymerase","ivt","reverse_transcriptase",
        "self_primed_rt","rna_removal","remove_rna","umi_primer","second_strand_polymerase",
        "second_strand","end_repair_mix","end_repair","tailing_polymerase","datp",
        "da_tail","indexed_adapter","ligase","adapter_ligation",
        "pcr_forward","pcr_reverse","pcr_polymerase","library_pcr","library"),source)
    graph.declare_reviewed_scope(("user_enzyme", "open_adapter_loop", "post_ligation_cleanup",
                                  "cleanup_opened_library"), guide_scope)
    graph.declare_reviewed_scope(("pcr_master_mix", "pcr_mix_inventory"), pcr_scope)
    return graph.require_publishable()
