"""STRT-C1 source-owned reaction graph."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "strt-seq__10.1101+gr.110882.110" / "tools"), str(HERE.parents[1] / "lib")]
import strt as S
import seqprimers as sp
from chemdraw import Construct, Scene, complement_segments
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind)
from page_parts import _front, _pool, _tagment, seg


READ1 = sp.custom("Read 1", "C1-P1-PCR-2", S.C1_PCR,
                  "Online Methods and Supplementary Table 2")
PRIMERS = (READ1, S.C1_INDEX1)
READ_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 8}


def protocol_graph() -> ProtocolGraph:
    source = "https://doi.org/10.1038/nmeth.2772"
    graph = ProtocolGraph("STRT-C1", authority=source)
    switched, reviewed = _front(graph, S.C1)
    primer = PCRPrimer("C1-P1-PCR-2", S.C1_PCR, anneal_nt=len(S.C1_HANDLE))
    preamp_oligo = graph.input("preamp_primer", "5′-biotinylated C1-P1-PCR-2",
                               MaterialKind.OLIGO,
                               state=Construct([seg(primer.name, primer.sequence)]))
    polymerase = graph.input("preamp_polymerase", "cDNA-PCR polymerase",
                             MaterialKind.CATALYST)
    preamp_state = S.c1_preamp_product()
    dilution_source = "Islam et al. 2014, Supplementary Text, comparison with original STRT."
    diluent = graph.input("preamp_diluent", "Diluent for the reported 1:10 cDNA dilution",
                          MaterialKind.CONDITION, source=dilution_source)
    diluted = graph.product("diluted_cdna", "Diluted switched cDNA in the carried reaction",
                            MaterialKind.MOLECULAR, state=switched.state, chemical_state=switched.chemical_state)
    graph.react("dilute_cdna_before_preamp", "Dilute the switched cDNA before C1 preamplification",
                StepKind.GENERIC, ((switched, InputRole.TEMPLATE), (diluent, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=dilution_source)
    graph.declare_reviewed_scope(("preamp_diluent", "dilute_cdna_before_preamp"), dilution_source)
    initial_copy = PrimerExtension(diluted.chemical_state, preamp_oligo.state, len(S.C1_HANDLE),
                                   "The primer's 3′ C1 handle pairs with the switched 3′ handle. "
                                   "The extra 5′ G belongs to the PCR primer.")
    founder_state = initial_copy.product("STRT-C1 first complementary preamplification strand")
    founder_view = Scene()
    founder_view.strand("first PCR copy", list(founder_state), label=founder_state.name, mod5="biotin")
    founder = graph.product("preamp_first_copy", founder_state.name, MaterialKind.MOLECULAR,
                            state=founder_view, chemical_state=founder_state)
    graph.react("make_preamp_first_copy", "INFERRED within preamplification — copy the switched cDNA",
                StepKind.EXTENSION, ((diluted, InputRole.TEMPLATE), (preamp_oligo, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (founder,), geometry=initial_copy,
                source=source)
    graph.declare_reviewed_scope(("make_preamp_first_copy",), source)
    reciprocal_copy = PrimerExtension(founder.chemical_state, preamp_oligo.state, len(S.C1_HANDLE),
                                      "Copy the first daughter from its opposite C1 handle. "
                                      "Both ends now incorporate the PCR primer's added G or its complement.")
    cycling_state = reciprocal_copy.product("STRT-C1 representative cycling strand")
    cycling_view = Scene()
    cycling_view.strand("reciprocal PCR copy", list(cycling_state), label=cycling_state.name, mod5="biotin")
    cycling_view.anneal("first daughter", list(founder_state), to="reciprocal PCR copy",
                        pair=(founder_state.segments[-1].name,cycling_state.segments[0].name),
                        label="First daughter retained in the representative duplex",mod5="biotin",
                        shift=1,unpaired=tuple(part.name for part in founder_state if part.is_role_token()))
    cycling = graph.product("preamp_cycling_template", cycling_state.name, MaterialKind.MOLECULAR,
                             state=cycling_view, chemical_state=cycling_state)
    graph.react("make_preamp_reciprocal_copy", "INFERRED within preamplification — copy the first daughter",
                StepKind.EXTENSION, ((founder, InputRole.TEMPLATE), (preamp_oligo, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (cycling,), geometry=reciprocal_copy,
                source=source)
    graph.declare_reviewed_scope(("make_preamp_reciprocal_copy",), source)
    amplified = graph.product("amplified_cdna", "amplified C1 cDNA",
                              MaterialKind.MOLECULAR, state=preamp_state)
    graph.react("preamp", "Amplify full-length C1 cDNA: 21 cycles", StepKind.PCR,
                ((cycling, InputRole.TEMPLATE),
                 (preamp_oligo, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.symmetric(
                    cycling_state, primer,
                    statement="The modeled reciprocal copy carries both C1 primer sites for later cycles."))
    reference = S.c1_library()
    tagged = _tagment(graph, amplified, reference, reviewed,
                      inferred=True, source=source)
    beads = graph.input("streptavidin", "MyOne Streptavidin C1 beads",
                        MaterialKind.SELECTION)
    captured = graph.product("chamber_capture", "bead capture mixture per chamber",
                            MaterialKind.MOLECULAR, state=reference)
    graph.react("capture_ends", "Capture both biotinylated cDNA end classes per chamber",
                StepKind.BINDING,
                ((tagged, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured,), changes_molecule=False)
    pooled, pool_reviewed = _pool(
        graph, captured, reference, identifier="pooled_capture",
        label="other indexed chamber bead-capture mixtures")
    reviewed.extend(pool_reviewed)

    terminal = graph.product("captured_ends", "bead-bound 5′ and 3′ cDNA fragments (5′ example)",
                            MaterialKind.MOLECULAR, state=reference)
    internal = graph.product("internal_fragments", "supernatant enriched for internal cDNA fragments",
                            MaterialKind.WASTE)
    graph.react("remove_internal", "Magnetically collect beads and remove internal-fragment supernatant",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE),),
                (terminal, internal), changes_molecule=False)
    graph.discard(internal, "Retain the magnetic bead fraction.")

    pre_digest_source = "Islam et al. 2014 Online Methods, Tagmentation and isolation of 5′ fragments"
    pre_digest_buffers = graph.input("pre_digest_wash_buffers", "TNT and QIAquick PB washes",
                                     MaterialKind.CONDITION, source=pre_digest_source)
    pre_digest_beads = graph.product("pre_digest_washed_beads",
                                     "Washed bead fraction with captured cDNA ends",
                                     MaterialKind.MOLECULAR, state=terminal.state)
    pre_digest_waste = graph.product("pre_digest_washes", "Removed pre-digestion washes",
                                     MaterialKind.WASTE)
    graph.react("wash_before_pvui", "Wash the captured ends before PvuI digestion",
                StepKind.CLEANUP,
                ((terminal, InputRole.TEMPLATE), (pre_digest_buffers, InputRole.CONDITION)),
                (pre_digest_beads, pre_digest_waste), changes_molecule=False,
                source=pre_digest_source)
    graph.discard(pre_digest_waste, "The source retains the beads for restriction digestion.")
    graph.declare_reviewed_scope((pre_digest_buffers.id, "wash_before_pvui"), pre_digest_source)

    enzyme = graph.input("pvui", "PvuI-HF", MaterialKind.CATALYST)
    digested = graph.product("digested_bound_mixture", "retained 5′ fragment and 3′ cleavage products",
                             MaterialKind.MOLECULAR, state=reference)
    graph.react("digest_three_prime", "Cut captured transcript-3′ fragments at the PvuI site",
                StepKind.DIGESTION,
                ((pre_digest_beads, InputRole.TEMPLATE), (enzyme, InputRole.CATALYST)), (digested,))
    washed = graph.product("washed_beads", "washed beads carrying selected transcript-5′ fragments",
                           MaterialKind.MOLECULAR, state=reference)
    cuts = graph.product("cleaved_fragments", "wash containing released cleavage products",
                         MaterialKind.WASTE)
    graph.react("wash_digest", "Wash away released PvuI cleavage products",
                StepKind.CLEANUP, ((digested, InputRole.TEMPLATE),),
                (washed, cuts), changes_molecule=False)
    graph.discard(cuts, "Retain the magnetic bead fraction.")

    strand = Scene()
    strand.strand("sequenced_strand", complement_segments(reference.segments),
                  label="released single-stranded library (reference orientation)")
    alkali = graph.input("alkali", "NaOH", MaterialKind.CONDITION)
    separated = graph.product("alkaline_bead_mixture", "Released single strands before magnetic clarification",
                              MaterialKind.MOLECULAR,state=strand)
    bound_strand = graph.product("alkaline_bound_strands", "Beads with retained strands",
                                  MaterialKind.MOLECULAR)
    graph.react("release_strand", "Use NaOH to release the single strands",
                StepKind.STRAND_SEPARATION,
                ((washed, InputRole.TEMPLATE),(alkali, InputRole.CONDITION)),(separated,bound_strand))
    magnet = graph.input("eluate_magnet", "Magnetic separation of residual beads",MaterialKind.SELECTION)
    released = graph.product("released_strand", "Cleared alkaline single-strand eluate",
                             MaterialKind.MOLECULAR,state=strand)
    residual = graph.product("residual_beads", "Bead residue after alkaline release",
                             MaterialKind.WASTE)
    graph.react("clear_alkaline_eluate", "Remove the beads and retain the single-strand eluate",
                StepKind.CLEANUP,((separated,InputRole.TEMPLATE),(bound_strand,InputRole.TEMPLATE),
                                  (magnet,InputRole.SELECTION)),
                (released,residual),changes_molecule=False)
    graph.discard(residual, "Collect the cleared single-strand eluate.")

    neutralizer = graph.input("neutralizer", "HCl and neutralization buffer", MaterialKind.CONDITION)
    library = graph.product("library", "neutralized STRT-C1 single-stranded library (187ss)",
                            MaterialKind.LIBRARY, state=strand)
    graph.react("neutralize_eluate", "Neutralize the eluate for direct sequencing",
                StepKind.QUENCHING,
                ((released, InputRole.TEMPLATE), (neutralizer, InputRole.CONDITION)),
                (library,), changes_molecule=False)
    acquisition_source = "Islam et al. 2014, published Supplementary Text, direct 187ss acquisition."
    instrument = graph.input("hiseq_2000", "Illumina HiSeq 2000 used for direct single-strand acquisition",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("hiseq_187ss", "Neutralized 187ss library presented directly to HiSeq",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("present_187ss_library", "Present the neutralized single-stranded library directly for sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("hiseq_2000", "present_187ss_library", "hiseq_187ss"), acquisition_source)
    graph.annotate(Highlight(
        "present_187ss_library", "Separate amplified comparison aliquot",
        "The published Supplementary Text reports direct sequencing of samples 187ss and 187ss-2. "
        "It also reports sequencing an amplified aliquot of the pooled tagmented libraries as sample 187ds. "
        "The comparison passage does not locate the aliquot relative to the single-strand preparation steps.",
    ))
    graph.sequence(loaded, SequencingPlan(library=reference, primers=PRIMERS,
                                          acquired_roles=("Read 1", "Index 1 (i7)"),
                                          read_lengths=READ_LENGTHS,
                                          read_uses={"Read 1": "extract_then_include",
                                                     "Index 1 (i7)": "extract"},
                                          limitation="Selected 187ss direct acquisition. The supplement reports "
                                                     "a separate amplified comparison aliquot, 187ds."))
    reviewed.extend(("preamp_primer", "preamp_polymerase", "preamp", "streptavidin",
                     "capture_ends", "remove_internal", "pvui", "digest_three_prime",
                     "wash_digest", "alkali", "release_strand", "eluate_magnet", "clear_alkaline_eluate", "neutralizer",
                     "neutralize_eluate", "library"))

    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
