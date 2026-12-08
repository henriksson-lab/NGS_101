"""Illumina Nextera Mate Pair library construction.

Authority: Illumina Nextera Mate Pair Library Prep Reference Guide 15035209 v02 (January 2016)
and the Nextera Mate Pair data-processing technical note (biotinylated junction adapter,
junction sequences, incomplete-enrichment products). Gel-free path drawn; gel-plus size
selection is a recorded branch, not drawn."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from circular import CircularizationGeometry
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Row
from chemdraw import Scene
import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import bases_pair, circle_rows, complement_segments, feature
from endprep import (ThreePrimeOverhangAdapter,
                     blunt_duplex_scene, dA_tail_only, dA_tailed_scene)
from chemdraw import Construct, Segment
from pcr import PCRGeometry
from protocol_graph import (Disposition, Terminal, Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

DUPLICATE_JUNCTION = nx.ME_RC + nx.ME
TRUSEQ_STEM_LENGTH = 12  # Paired interval in the published universal and index strands.
TRUSEQ_STEM = ThreePrimeOverhangAdapter(
    "TruSeq single-index adapter stem",
    il.TRUSEQ_P5_FULL[-(TRUSEQ_STEM_LENGTH + 1):],
    il.INDEX1_PRIMER[:TRUSEQ_STEM_LENGTH],
)
INDEX_FEATURE = feature("sample_index_i7", "sample_index", "unknown")


def long_molecule() -> Construct:
    """Use one strand orientation consistently from tagging through closure."""
    return Construct([
        seg("junction ME", nx.ME, "me"),
        seg("original left genomic end", "LLL...LLL", placeholder=True),
        seg("intervening genomic DNA", "XXX...XXX", placeholder=True),
        seg("original right genomic end", "RRR...RRR", placeholder=True),
        seg("junction ME reverse complement", nx.ME_RC, "me"),
    ], name="Long tagged genomic fragment")


def junction_insert(closed: Construct | None = None) -> Construct:
    """Take the terminal genomic intervals and tags across the circle closure."""
    if closed is None:
        closed = long_molecule()
    right = list(closed.slice("original right genomic end", "junction ME reverse complement"))
    left = list(closed.slice("junction ME", "original left genomic end"))
    return Construct([*right, *left], name="Junction-spanning shear product")


def recovered_truseq_library(insert: Construct | None = None) -> tuple[Construct, tuple]:
    """Single-index TruSeq library around a selected mate-pair junction."""
    if insert is None:
        insert = junction_insert()
    lib = Construct([
        # Single-index adapter: P5 and the Read 1 arm are one oligo, so their shared
        # ACAC occurs once (canonical universal adapter, illumina.TRUSEQ_P5_FULL).
        seg("P5", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5"), seg("Read 1 arm", il.TRUSEQ_READ1, "r1"),
        *insert, seg("dA junction", "A"),
        seg("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        seg("six-base i7 index reverse complement", "I" * 6, "cbc", placeholder=True,
            feature=INDEX_FEATURE),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="Nextera mate-pair junction library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("mate-pair library: " + "; ".join(problems))
    return lib, primers


def circularization_rows(long: Construct) -> list[Row]:
    """Long tagged molecule closed at the future mate-pair junction."""
    return circle_rows(long, "One strand of the duplex closed by blunt ligation")


def tagmentation_scene() -> Scene:
    """Long fragment with both transferred junctions anchored to named segments."""
    parts = long_molecule()
    sc = Scene()
    sc.strand("top", parts.segments, label="one strand of the tagmented fragment")
    sc.note("top", "Tag boundaries are schematic before gap filling.")
    sc.junction("top", parts.segments[0].name, parts.segments[1].name, "Tn5 transfer")
    sc.junction("top", parts.segments[-2].name, parts.segments[-1].name, "Tn5 transfer")
    sc.labels("top")
    return sc


def recovery_scene(con: Construct) -> Scene:
    """The short, junction-spanning product retained by streptavidin capture."""
    sc = Scene.duplex(list(con), label="junction-spanning shear product")
    sc.junction("top", "junction ME reverse complement", "junction ME",
                "circle-closing junction")
    sc.mark("top", "junction ME reverse complement", "biotin-bearing junction region",
            through="junction ME")
    sc.labels("top")
    return sc


TITLE = "Nextera Mate Pair — circular junction recovery"
NOTES = "01_nextera-mate-pair.html"
SOURCE = ('Commercial defining source: Illumina, <a href="https://support.illumina.com/'
          'content/dam/illumina-support/documents/documentation/chemistry_documentation/'
          'samplepreps_nextera/nexteramatepair/nextera-mate-pair-reference-guide-15035209-02.pdf">'
          '<i>Nextera Mate Pair Library Prep Reference Guide</i>, document 15035209 v02</a>; '
          '<a href="https://support.illumina.com/content/dam/illumina-marketing/documents/'
          'products/technotes/technote_nextera_matepair_data_processing.pdf">junction-sequence technical note</a>.')
FINAL_CAPTION = ("Single-index TruSeq library containing a selected duplicated mate-pair junction. "
                 "The two genomic pieces flanking it were distant ends of one long input fragment.")
SEQUENCING_INTRO = ("The final library supports TruSeq Read 1, a six-base physical i7 index "
                    "and Read 2. A read may reach the mate-pair junction depending on fragment "
                    "length, junction position and run settings. The kit defines no executed cycle recipe.")


def adapter_ligation_scene(captured_insert: Construct | None = None) -> Scene:
    insert = list(captured_insert) if captured_insert is not None else junction_insert()

    def joined_strand(body):
        return [
            Segment("universal fork arm", il.TRUSEQ_P5_FULL[:-len(TRUSEQ_STEM.top)]),
            Segment("universal stem and terminal T", TRUSEQ_STEM.top),
            *body, Segment("insert dA", "A"),
            Segment("index stem", TRUSEQ_STEM.bottom),
            Segment("index fork arm", il.INDEX1_PRIMER[TRUSEQ_STEM_LENGTH:]),
            Segment("six-base i7", "I" * 6, "cbc", placeholder=True, feature=INDEX_FEATURE),
            Segment("P7 complement", il.P7_RC, "p7"),
        ]

    opposite = complement_segments(insert)
    sc = Scene()
    sc.strand("top", joined_strand(insert), label="adapter-ligated captured strand")
    sc.anneal("bottom", joined_strand(opposite), to="top",
              pair=("insert dA", "universal stem and terminal T"),
              shift=TRUSEQ_STEM_LENGTH, label="opposite adapter-ligated strand",
              unpaired=("universal fork arm", "index fork arm", "six-base i7", "P7 complement"))
    for strand, body in (("top", insert), ("bottom", opposite)):
        sc.junction(strand, "universal stem and terminal T", body[0].name, "adapter ligation")
        sc.junction(strand, "insert dA", "index stem", "adapter ligation")
        sc.junction(strand, body[1].name, body[2].name, "Retained circle-closing bond")
    return sc


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    dna=graph.input("genomic_dna","long genomic DNA",MaterialKind.MOLECULAR,primary=True)
    transposome=graph.input("transposome","Mate Pair Tagment Enzyme biotinylated junction adapter",
                            MaterialKind.ADAPTER)
    tn5=graph.input("tn5","mate-pair Tn5 transposase",MaterialKind.CATALYST)
    tagged=graph.product("tagged","long Tn5-tagged genomic fragments",
                         MaterialKind.MOLECULAR,state=tagmentation_scene())
    graph.react("tagment","Tagment long genomic DNA (55 °C, 30 min; Zymo column purification)",StepKind.TAGMENTATION,
                ((dna,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,))
    fill_polymerase=graph.input("fill_polymerase","Strand Displacement Enzyme Mix with dNTPs (20 °C, 30 min)",
                                MaterialKind.CATALYST)
    repaired_long = Construct(tagged.state.strands["top"].segs, name="Gap-filled long tagged fragment")
    filled=graph.product("filled","gap-filled long tagged fragments",MaterialKind.MOLECULAR,
                         state=Scene.duplex(repaired_long.segments), chemical_state=repaired_long)
    graph.react("gap_fill","Repair the short single-stranded Tn5 gaps",StepKind.EXTENSION,
                ((tagged,InputRole.TEMPLATE),(fill_polymerase,InputRole.CATALYST)),
                (filled,))
    long_beads=graph.input("long_beads","AMPure XP beads, about 0.4x (gel-free 40 µl to 100 µl diluted reaction)",
                           MaterialKind.SELECTION)
    long_fragments=graph.product("long_fragments","purified long gap-filled tagged fragments",
                                 MaterialKind.MOLECULAR,state=filled.state, chemical_state=filled.chemical_state)
    short_waste=graph.product("short_waste","short tagmentation fragments (< 1500 bp) and reaction mix",
                              MaterialKind.WASTE)
    graph.react("remove_short","Remove short fragments with AMPure XP",StepKind.SELECTION,
                ((filled,InputRole.TEMPLATE),(long_beads,InputRole.SELECTION)),
                (long_fragments,short_waste),changes_molecule=False)
    graph.discard(short_waste,"the bead supernatant is discarded (guide: removes fragments < 1500 bp)")
    circle_ligase=graph.input("circle_ligase","Circularization Ligase, up to 600 ng DNA in 300 µl, 30 °C overnight",
                              MaterialKind.CATALYST)
    circles=graph.product("circles","circularized long mate-pair molecules",
                          MaterialKind.MOLECULAR,state=tuple(circularization_rows(long_fragments.chemical_state)),
                          chemical_state=long_fragments.chemical_state)
    residual_linear=graph.product("residual_linear","uncircularized long molecules",
                                  MaterialKind.MOLECULAR)
    graph.react("circularize","Close the distant tagged ends by blunt ligation",
                StepKind.CIRCULARIZATION,
                ((long_fragments,InputRole.TEMPLATE),(circle_ligase,InputRole.CATALYST)),
                (circles,residual_linear),geometry=CircularizationGeometry.known(
                    "double-strand intramolecular ligation",
                    statement="The vendor workflow blunt-ligates the two ends of each long tagged fragment."))
    exonuclease=graph.input("exonuclease","Exonuclease added directly to the circularization mix",MaterialKind.CATALYST)
    linear_waste=graph.product("linear_waste","Digestion products and possibly other linear DNA",
                               MaterialKind.MOLECULAR)
    surviving=graph.product("surviving_circles","Surviving circular DNA in the same reaction",
                             MaterialKind.MOLECULAR,state=circles.state, chemical_state=circles.chemical_state)
    graph.react("remove_linear","Treat the circularization mixture with exonuclease (37 °C, then 70 °C)",
                StepKind.DIGESTION,
                ((circles,InputRole.TEMPLATE),(residual_linear,InputRole.TEMPLATE),(exonuclease,InputRole.CATALYST)),
                (surviving,linear_waste))
    stop_source="Illumina Nextera Mate Pair 15035209 v02, Remove Linear DNA and Shear Circularized DNA, pp. 23–24"
    stop_buffer=graph.input("linear_removal_stop_buffer","Stop Ligation Buffer",MaterialKind.CONDITION)
    stopped=graph.product("linear_removal_stopped","Whole mixture after adding Stop Ligation Buffer",
                          MaterialKind.MOLECULAR,state=surviving.state, chemical_state=surviving.chemical_state)
    graph.react("stop_linear_removal","Add the stop buffer before transferring the complete sample",
                StepKind.QUENCHING,((surviving,InputRole.TEMPLATE),(linear_waste,InputRole.TEMPLATE),
                                     (stop_buffer,InputRole.CONDITION)),(stopped,),changes_molecule=False,
                source=stop_source)
    graph.declare_reviewed_scope((stop_buffer.id,"stop_linear_removal"),stop_source)
    shear=graph.input("shear_condition","Covaris S2/S220, 40 s at 6 °C (~300–1000 bp, 3′/5′ overhangs)",MaterialKind.CONDITION)
    insert = junction_insert(stopped.chemical_state)
    sheared=graph.product("sheared","sheared circle fragments, junction-spanning and non-junction",
                          MaterialKind.MOLECULAR,state=recovery_scene(insert), chemical_state=insert)
    graph.react("shear","Shearing makes a short fragment across the old closure",StepKind.FRAGMENTATION,
                ((stopped,InputRole.TEMPLATE),(shear,InputRole.CONDITION)),(sheared,))
    streptavidin=graph.input("streptavidin","Dynabeads M-280 Streptavidin (20 °C, 15 min; 4 Bead Wash Buffer and 2 RSB washes)",
                            MaterialKind.SELECTION)
    captured=graph.product("captured","captured biotin-marked junction fragments",
                           MaterialKind.MOLECULAR,state=sheared.state, chemical_state=sheared.chemical_state)
    uncaptured=graph.product("uncaptured","non-junction shear fragments lacking the biotinylated adapter",
                             MaterialKind.WASTE)
    graph.react("capture","Streptavidin retains fragments carrying the biotin-tagged junction",
                StepKind.AFFINITY_CAPTURE,
                ((sheared,InputRole.TEMPLATE),(streptavidin,InputRole.SELECTION)),
                (captured,uncaptured))
    graph.discard(uncaptured,"supernatant and washes are discarded; the technote notes that incomplete enrichment can carry some over")
    endrepair=graph.input("endrepair","End Repair Mix, on bead (30 °C, 30 min)",MaterialKind.CATALYST)
    insert = captured.chemical_state
    repaired=graph.product("repaired","end-repaired captured junction fragments",
                           MaterialKind.MOLECULAR,
                           state=blunt_duplex_scene(insert, label="Bead-associated blunt junction fragment"),
                           chemical_state=insert)
    graph.react("end_repair","End repair makes the captured fragment blunt",StepKind.END_REPAIR,
                ((captured,InputRole.TEMPLATE),(endrepair,InputRole.CATALYST)),(repaired,),
                reason="The guide describes blunt fragments before A-tailing. The 5′ terminal groups are unassigned here.")
    tailing=graph.input("tailing_polymerase","A-Tailing Mix, on bead (37 °C, 30 min)",MaterialKind.CATALYST)
    tailed_duplex = dA_tail_only(repaired.chemical_state, top_five_prime_phosphate=None,
                                bottom_five_prime_phosphate=None)
    tailed=graph.product("tailed","3-prime-dA-tailed junction fragments",
                         MaterialKind.MOLECULAR, state=dA_tailed_scene(tailed_duplex))
    graph.react("da_tail","A single 3′ dA projects from each end",StepKind.TAILING,
                ((repaired,InputRole.TEMPLATE),(tailing,InputRole.CATALYST)),(tailed,))
    adapter=graph.input("truseq_adapter","TruSeq DNA Adapter Index (one of 12)",
                        MaterialKind.ADAPTER, chemical_state=TRUSEQ_STEM,
                        source="Illumina Mate Pair 15035209 v02, Ligate Adapters")
    ligase=graph.input("adapter_ligase","Ligation Mix, on bead (30 °C, 10 min; Ligation Stop Buffer, bead washes)",MaterialKind.CATALYST)
    adapted=graph.product("adapted","TruSeq-adapted mate-pair junction fragments",
                          MaterialKind.MOLECULAR,state=adapter_ligation_scene(tailed_duplex.insert))
    if not bases_pair(adapter.chemical_state.overhang_3, tailed_duplex.three_prime_overhang):
        raise ValueError("The TruSeq stem must pair with the prepared mate-pair dA end")
    adapter_geometry=AdapterLigationGeometry.known(
        "cohesive", tailed.state, adapter.chemical_state.scene(),
        statement="Mate Pair v02 names the TruSeq DNA LT adapter; Illumina Adapter Sequences v22 gives the single-index strands and the complementary 3′ T tip.")
    graph.react("ligate_adapter","The TruSeq adapters join the dA-tailed fragment",StepKind.LIGATION,
                ((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(adapted,),geometry=adapter_geometry)
    pcr_source = "Illumina Mate Pair 15035209 v02, Amplify Libraries and Clean Up Libraries, pp. 32–34"
    primer_stock=graph.input("pcr_primer_stock","PCR Primer Cocktail",MaterialKind.MOLECULAR,
                             source=pcr_source)
    forward=graph.product("pcr_forward","P5-end primer function of the cocktail",MaterialKind.OLIGO)
    reverse=graph.product("pcr_reverse","P7-end primer function of the cocktail",MaterialKind.OLIGO)
    graph.react("pcr_primer_components","Identify two primer functions of the supplied cocktail",
                StepKind.GENERIC,((primer_stock,InputRole.TEMPLATE),),(forward,reverse),
                changes_molecule=False,source=pcr_source)
    pcr_polymerase=graph.input("pcr_polymerase","Enhanced PCR Mix, on bead; 10 or 15 cycles (98/60/72 °C)",
                               MaterialKind.CATALYST)
    adapted_strand = Construct(adapted.state.strands["top"].segs)
    copied_insert = adapted_strand.slice(insert.segments[0].name, insert.segments[-1].name)
    final_library, primers = recovered_truseq_library(copied_insert)
    pcr_tube=graph.product("pcr_tube","amplified mate-pair library and capture beads in the PCR tube",
                          MaterialKind.MOLECULAR,state=final_library)
    graph.react("library_pcr","PCR copies the adapter-flanked junction",StepKind.PCR,
                ((adapted,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                 (reverse,InputRole.STRUCTURAL),(pcr_polymerase,InputRole.CATALYST)),
                (pcr_tube,),source=pcr_source,geometry=PCRGeometry.unavailable(
                    adapted.state,reason="The vendor specifies PCR Primer Cocktail. The two forked strands identify the actual pre-PCR substrate; the exact cocktail strands remain unassigned."))
    amplified=graph.product("amplified","amplified mate-pair library in transferred PCR supernatant",
                           MaterialKind.LIBRARY,state=pcr_tube.state)
    retained=graph.product("pcr_bead_remainder","capture beads and untransferred PCR mixture",
                           MaterialKind.MOLECULAR)
    graph.react("transfer_pcr_supernatant","Magnetically separate the capture beads and transfer PCR supernatant",
                StepKind.CLEANUP,((pcr_tube,InputRole.TEMPLATE),),(amplified,retained),
                changes_molecule=False,source=pcr_source)
    graph.mark_terminal(Terminal(retained.id,Disposition.UNRESOLVED,
                                 "This fraction stays in the PCR tube. Its molecular recovery is unassigned."))
    cleanup_beads=graph.input("cleanup_beads","AMPure XP beads on the 45 µl PCR supernatant",MaterialKind.SELECTION)
    library=graph.product("library",amplified.state.name,MaterialKind.LIBRARY,state=amplified.state)
    short_library=graph.product("short_library","short library fragments (< 300 bp) and PCR reagents",MaterialKind.WASTE)
    graph.react("clean_up","Clean up libraries with AMPure XP",StepKind.CLEANUP,
                ((amplified,InputRole.TEMPLATE),(cleanup_beads,InputRole.SELECTION)),
                (library,short_library),changes_molecule=False)
    graph.discard(short_library,"bead supernatant is discarded (guide: removes library fragments < 300 bp)")
    graph.declare_reviewed_scope(("pcr_primer_stock","pcr_primer_components","transfer_pcr_supernatant"),
                                 pcr_source)
    graph.annotate(Highlight("capture","Incomplete enrichment and single-junction products",
        "The data-processing technical note states that non-junction fragments lack the biotinylated adapter and should be removed at enrichment, but incomplete enrichment leaves them as forward-reverse pairs with a < 1,000 bp insert peak. Shearing inside the junction adapter yields a fragment carrying only one original end; single-junction products (one adapter copy) also occur. The drawn duplicated junction is the common product."))
    graph.annotate(Highlight("remove_short","Gel-plus branch not drawn",
        "The gel-free path (1 µg input, 2–15 kb, median 2.5–4 kb) is drawn. The gel-plus path uses 4 µg input, a 100 µl bead addition to the 200 µl reaction, then Pippin Prep or agarose size selection with Zymo recovery before circularization; PCR is 10 or 15 cycles depending on recovered amount and size."))
    normalization_source = SOURCE + " Document 15035209 v02, Validate and Quantify Libraries, p. 35."
    analytical = graph.product("bioanalyzer_sample", "Separate gel-free library assay aliquot",
                               MaterialKind.QC, state=library.state)
    stock = graph.product("library_stock", "Cleaned mate-pair library stock for normalization",
                          MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_validation", "Separate the guide's 1 µL assay aliquot",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (stock, analytical),
                changes_molecule=False, source=normalization_source)
    analyzer = graph.input("bioanalyzer", "Bioanalyzer concentration assessment",
                           MaterialKind.CONDITION, source=normalization_source)
    estimate = graph.product("library_concentration", "Measured library concentration",
                             MaterialKind.CONDITION)
    measured = graph.product("measured_library_aliquot", "Separate analyzed library aliquot",
                             MaterialKind.QC)
    graph.react("measure_library", "Measure concentration using the selected Bioanalyzer option",
                StepKind.GENERIC, ((analytical, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (measured, estimate), changes_molecule=False, source=normalization_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical aliquot."))
    diluent = graph.input("normalization_buffer", "Guide normalization buffer",
                          MaterialKind.CONDITION, source=normalization_source)
    normalized = graph.product("normalized_library", "Retained mate-pair library normalized to 2 nM",
                               MaterialKind.LIBRARY, state=stock.state)
    graph.react("normalize_library", "Dilute the retained library for cluster-generation preparation",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (estimate, InputRole.CONDITION),
                                   (diluent, InputRole.CONDITION)), (normalized,),
                changes_molecule=False, source=normalization_source)
    graph.declare_reviewed_scope(("allocate_validation", analyzer.id, "measure_library",
                                  diluent.id, "normalize_library", normalized.id), normalization_source)
    graph.sequence(normalized, SequencingPlan(
        library=normalized.state,
        primers=primers,
        acquisition="unspecified",
        limitation="The kit guide supports a single-index Illumina workflow. The technical note "
                   "illustrates paired-end processing. This preparation defines no executed cycle recipe.",
    ))
    graph.declare_reviewed_scope((
        "genomic_dna","transposome","tn5","tagment","fill_polymerase","gap_fill",
        "long_beads","remove_short","cleanup_beads","clean_up",
        "circle_ligase","circularize","exonuclease","remove_linear","shear_condition",
        "shear","streptavidin","capture","endrepair","end_repair",
        "tailing_polymerase","da_tail","truseq_adapter","adapter_ligase",
        "ligate_adapter","pcr_forward","pcr_reverse","pcr_polymerase",
        "library_pcr","library"),SOURCE)
    return graph.require_publishable()
