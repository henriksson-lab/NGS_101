"""STRT-seq-2i source-owned reaction graph."""
from __future__ import annotations
import sys
from dataclasses import replace
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "strt-seq__10.1101+gr.110882.110" / "tools"), str(HERE.parents[1] / "lib")]
import strt as S
import illumina as il
from assembly_geometry import dna_window
from seqprimers import read_spec
from chemdraw import Construct, Scene, Segment, complement_segments
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind,
                            Terminal)
from page_parts import _front, _pool, _tagment, seg


def tagmented_reference() -> Construct:
    """Selected TSO-ended class, with the printed P7 stub still adjacent to its index."""
    final = S.two_i_library()
    return Construct([replace(part, inferred=True) for part in final.segments[:-1]],
                     name="INFERRED tagmented TSO-end class with partial P7")


def heat_eluted_reference(tagmented: Construct) -> Construct:
    return Construct(complement_segments(tagmented.segments),
                     name="INFERRED heat-eluted strand from the biotin-selected TSO-end class")



def protocol_graph() -> ProtocolGraph:
    source = "https://doi.org/10.1038/s41598-017-16546-4"
    graph = ProtocolGraph("STRT-seq-2i", authority=source)
    switched, reviewed = _front(graph, S.TWO_I)
    indexed_primer = Construct([seg("P5 arm", il.P5, "p5"),
                                S.variable("well index", S.WELL_INDEX_LEN, "N", "cbc"),
                                seg("P1B annealing arm", S.P1B[:-1], "r1")])
    indexed_view = Scene()
    indexed_view.strand("DI-P1A-index-P1B", list(indexed_primer), mod5="biotin")
    indexed = graph.input("indexed_p1b_primer", "DI-P1A-index-P1B primer",
                          MaterialKind.OLIGO, state=indexed_view, chemical_state=indexed_primer)
    polymerase = graph.input("indexed_pcr_polymerase", "KAPA HiFi ReadyMix for indexed PCR",
                             MaterialKind.CATALYST)
    template = Construct(switched.state.strands["switched cDNA"].segs)
    founding = PrimerExtension(template, indexed_primer, len(S.P1B) - 1,
                               "The indexed oligo first pairs to the copied P1B tract.")
    indexed_state = founding.product("Representative well-index graft")
    paired_view = Scene()
    paired_view.strand("indexed copy", list(indexed_state), mod5="biotin")
    paired_view.anneal("original cDNA", list(template), to="indexed copy",
                       pair=(template.segments[0].name, indexed_state.segments[-1].name),
                       unpaired=(template.segments[-1].name,), mod5="biotin")
    grafted = graph.product("well_indexed_cdna", "Well-indexed first copy with its source strand",
                            MaterialKind.MOLECULAR, state=paired_view, chemical_state=indexed_state)
    p1a_primer = PCRPrimer("DI-PCR-P1A", il.P5[:20])
    p1a_construct = Construct([seg("DI-PCR-P1A", il.P5[:20])])
    p1a_view = Scene()
    p1a_view.strand("DI-PCR-P1A", list(p1a_construct), mod5="biotin")
    p1a = graph.input("p1a_primer", "DI-PCR-P1A", MaterialKind.OLIGO,
                      state=p1a_view, chemical_state=p1a_construct)
    dntp = graph.input("indexed_pcr_dntp", "Supplemental dNTPs in the indexed PCR mix",
                       MaterialKind.MOLECULAR, source=source + " Methods, indexed PCR")
    reagents = (
        (indexed, InputRole.STRUCTURAL), (p1a, InputRole.STRUCTURAL),
        (polymerase, InputRole.CATALYST), (dntp, InputRole.STRUCTURAL),
    )
    carried_reagents = tuple(
        (graph.product("carried_"+material.id,material.label,material.kind,
                       state=material.state,chemical_state=material.chemical_state),role_)
        for material,role_ in reagents
    )
    graph.react("graft_well_index", "Graft P5 and the well index at the TSO end",
                StepKind.EXTENSION, ((switched, InputRole.TEMPLATE), *reagents),
                (grafted,*(material for material,_ in carried_reagents)),geometry=founding)
    amplified = graph.product("amplified_cdna", "well-indexed amplified cDNA",
                              MaterialKind.MOLECULAR, state=indexed_state)
    graph.react("indexed_pcr", "Amplify with P1A in the well-indexed primer mixture",
                StepKind.PCR,
                ((grafted, InputRole.TEMPLATE), *carried_reagents), (amplified,),
                geometry=StrandPCRGeometry(
                    grafted.state, (PCRStrandContact(
                        "indexed copy", "carried_p1a_primer", p1a_construct,
                        len(p1a_construct),
                    ),),
                    "The matching P1A window is on the indexed founding copy. The well-index "
                    "primer is a distinct species carried in the same PCR. The two P1A sites "
                    "on the reference duplex do not establish the whole multi-primer geometry.",
                ),
                source=source + " Methods, Indexed PCR and extraction")
    graph.annotate(DetailView("indexed_pcr", "INFERRED — P1A contacts after well-index grafting",
                              "P1A can pair at both ends of this grafted cDNA reference. The "
                              "well-index primer also remains in the reaction.",
                              state=PCRGeometry.symmetric(
                                  indexed_state, p1a_primer,
                                  statement="After index grafting, P1A has inward sites at both ends.").rows()))
    pooled, pool_reviewed = _pool(
        graph, amplified, indexed_state, identifier="subarray_pool",
        label="other well-indexed cDNA from the subarray")
    reviewed.extend(pool_reviewed)
    extraction_source = source + " Methods, Indexed PCR and extraction"
    extracted_sample = graph.product("extracted_cdna_qc", "Extracted cDNA for Bioanalyzer",
                                     MaterialKind.QC, state=pooled.state)
    extracted_stock = graph.product("assessed_cdna_stock", "Pooled cDNA retained for tagmentation",
                                    MaterialKind.MOLECULAR, state=pooled.state)
    graph.react("allocate_extracted_cdna", "Separate a cDNA sample for quality assessment",
                StepKind.SPLIT, ((pooled, InputRole.TEMPLATE),), (extracted_sample, extracted_stock),
                changes_molecule=False, source=extraction_source)
    instrument = graph.input("extracted_cdna_bioanalyzer", "Bioanalyzer cDNA quality assay",
                             MaterialKind.CONDITION, source=extraction_source)
    result = graph.product("extracted_cdna_qc_result", "Bioanalyzer cDNA assessment",
                           MaterialKind.QC)
    graph.react("assess_extracted_cdna", "Assess the extracted cDNA aliquot",
                StepKind.GENERIC, ((extracted_sample, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (result,), changes_molecule=False, source=extraction_source)
    graph.mark_terminal(Terminal(result.id, Disposition.QC, "Independent cDNA quality assessment."))
    graph.declare_reviewed_scope(("allocate_extracted_cdna", instrument.id, "assess_extracted_cdna"),
                                 extraction_source)
    tagmented = tagmented_reference()
    tagged = _tagment(graph, extracted_stock, tagmented, reviewed)
    capture = graph.input("streptavidin_beads", "Dynabeads MyOne Streptavidin C1 in BB buffer",
                          MaterialKind.SELECTION)
    captured = graph.product("captured_cdna", "Streptavidin capture mixture with bead-associated cDNA",
                             MaterialKind.MOLECULAR, state=tagmented)
    # Table 1 prints 5'Bio on STRT-P1-T31 and DI-PCR-P1A as well as on the
    # TSO-end primers, so oligo-dT-end terminal fragments are also candidates
    # for streptavidin capture.  No sequence state is claimed for them.
    dt_end = graph.product("captured_dt_end_fragments",
                           "candidate co-captured biotinylated oligo-dT-end fragments",
                           MaterialKind.MOLECULAR, inferred=True,
                           source=source + " Table 1 (5′Bio on STRT-P1-T31 and DI-PCR-P1A)")
    graph.react("capture", "Capture biotinylated tagmented cDNA (RT 15 min)",
                StepKind.AFFINITY_CAPTURE,
                ((tagged, InputRole.TEMPLATE),
                 (capture, InputRole.SELECTION)), (captured, dt_end))
    graph.mark_terminal(Terminal(dt_end.id, Disposition.UNRESOLVED,
        "Candidate only: both cDNA ends carry 5′ biotin in Table 1, and the inspected "
        "Methods describe no separation of oligo-dT-end fragments at capture. P1_2nd_PCR "
        "differs from the oligo-dT-end AATGATACGGCGACCACCGATCG sequence in its last four "
        "3′ bases, and analysis discards reads ending in poly(A) with <25 remaining bases; "
        "neither establishes physical removal or carryover."))
    pooled_capture, capture_pool_reviewed = _pool(
        graph, captured, captured.state, identifier="pooled_capture",
        label="other indexed subarray cDNA captured on streptavidin beads")
    reviewed.extend(capture_pool_reviewed)
    tnt = graph.input("capture_tnt", "TNT buffer for two washes of pooled beads", MaterialKind.CONDITION)
    washed = graph.product("capture_washed", "Washed pooled streptavidin beads carrying cDNA",
                           MaterialKind.MOLECULAR, state=tagmented)
    wash_waste = graph.product("capture_wash_waste", "Excluded pre-digestion TNT washes and unbound material",
                               MaterialKind.WASTE)
    graph.react("wash_capture", "Wash pooled beads before ExoSAP-IT", StepKind.CLEANUP,
                ((pooled_capture, InputRole.TEMPLATE), (tnt, InputRole.CONDITION)),
                (washed, wash_waste))
    graph.discard(wash_waste, "Removed from the pooled capture; exact carryover open.")
    exosap = graph.input("exosap", "ExoSAP-IT", MaterialKind.CATALYST)
    digest = graph.product("adapter_digest", "Bead-associated cDNA with treated residual adapter material",
                           MaterialKind.MOLECULAR, state=tagmented)
    graph.react("remove_adapters", "Treat residual adapters with ExoSAP-IT", StepKind.DIGESTION,
                ((washed, InputRole.TEMPLATE), (exosap, InputRole.CATALYST)), (digest,))
    buffers = graph.input("post_digest_buffers", "TNT and EB washes after ExoSAP-IT",
                          MaterialKind.CONDITION)
    cleaned = graph.product("adapter_cleaned_cdna", "Washed captured cDNA for heat elution",
                            MaterialKind.MOLECULAR, state=tagmented)
    cleanup_waste = graph.product("adapter_cleanup_waste",
                                  "Excluded post-digestion TNT and EB washes", MaterialKind.WASTE)
    graph.react("wash_after_digest", "Wash the treated beads before heat elution", StepKind.CLEANUP,
                ((digest, InputRole.TEMPLATE), (buffers, InputRole.CONDITION)),
                (cleaned, cleanup_waste))
    graph.discard(cleanup_waste, "Removed by the source washes; digestion product carryover open.")
    heat = graph.input("heat_elution", "70 °C strand-elution condition",
                       MaterialKind.CONDITION)
    eluted = heat_eluted_reference(tagmented)
    eluted_scene = Scene()
    eluted_scene.strand("eluted strand", list(eluted), label=eluted.name)
    ss_template = graph.product("single_strand_template",
                                "eluted single-stranded library template",
                                MaterialKind.MOLECULAR, state=eluted_scene, chemical_state=eluted,
                                inferred=True,
                                source=source + " (P2/barcode junction unresolved)")
    strand_waste = graph.product("captured_strand_waste", "bead-retained strand",
                                 MaterialKind.WASTE)
    graph.react("strand_elution", "Elute the single-stranded library template",
                StepKind.STRAND_SEPARATION,
                ((cleaned, InputRole.TEMPLATE),
                 (heat, InputRole.CONDITION)), (ss_template, strand_waste))
    graph.discard(strand_waste, "remains bead-associated after heat elution")
    bind_beads = graph.input("ampure_binding_beads", "1.5X AMPure beads",
                             MaterialKind.SELECTION)
    bound_template = graph.product("bead_bound_template",
                                   "AMPure-bound single-stranded library template",
                                   MaterialKind.MOLECULAR, state=eluted_scene, chemical_state=eluted,
                                   inferred=True,
                                   source=source + " (P2/barcode junction unresolved)")
    bind_waste = graph.product("ampure_binding_supernatant",
                               "unbound supernatant", MaterialKind.WASTE)
    graph.react("ampure_bind", "Bind the eluate to 1.5X AMPure beads; PCR on beads",
                StepKind.CLEANUP,
                ((ss_template, InputRole.TEMPLATE),
                 (bind_beads, InputRole.SELECTION)), (bound_template, bind_waste))
    graph.discard(bind_waste, "supernatant removed before resuspending beads in second-PCR mix")
    final = S.two_i_library()
    p1_primer = PCRPrimer("P1 second-PCR", il.P5[:24], anneal_nt=24)
    p2_primer = PCRPrimer("P2 second-PCR", il.P7)
    p1 = graph.input("p1_second_pcr", p1_primer.name, MaterialKind.OLIGO,
                     state=Construct([seg(p1_primer.name, p1_primer.sequence)]))
    p2 = graph.input("p2_second_pcr", p2_primer.name, MaterialKind.OLIGO,
                     state=Construct([seg(p2_primer.name, p2_primer.sequence)]))
    second_polymerase = graph.input("second_pcr_polymerase", "KAPA HiFi ReadyMix for indexed PCR",
                                   MaterialKind.CATALYST)
    extension = PrimerExtension(bound_template.chemical_state, p1.state, len(p1_primer.sequence),
                                "INFERRED P1 first copy of the heat-eluted TSO-end strand on beads.")
    copied_reference = extension.product("INFERRED first P1 copy retaining the partial-P7 junction")
    site_start, site_end = extension.site()
    contact = dna_window(eluted, site_start, site_end, prefix="P1 contact / ",
                         whole_placeholders=True)
    paired_first_copy = Scene()
    paired_first_copy.strand(
        "eluted parent", [
            *dna_window(eluted, 0, site_start, prefix="5′ / ", whole_placeholders=True),
            *contact,
            *dna_window(eluted, site_end, len(eluted), prefix="3′ / ", whole_placeholders=True),
        ],
        label="INFERRED — heat-eluted parent retained in the on-bead PCR",
    )
    paired_first_copy.anneal(
        "first P1 copy", copied_reference.segments, to="eluted parent",
        pair=(p1.state.segments[0].name, contact[0].name),
        label="INFERRED — first P1 copy retaining the partial-P7 junction",
    )
    first_copy = graph.product("p1_first_copy", "Representative P1 copy in the same on-bead PCR",
                               MaterialKind.MOLECULAR, state=paired_first_copy,
                               chemical_state=copied_reference, inferred=True)
    graph.react("copy_p1", "INFERRED — make the first P1 copy in the same on-bead PCR",
                StepKind.EXTENSION,
                ((bound_template, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
                 (second_polymerase, InputRole.CATALYST)), (first_copy,), geometry=extension)
    unselected_library = graph.product(
        "unselected_library", "amplified STRT-seq-2i library",
        MaterialKind.MOLECULAR, state=final, inferred=True,
        source=source + " (P2/barcode junction unresolved)")
    graph.react("second_pcr", "Amplify the selected strand with P1/P2 (8 cycles)",
                StepKind.PCR,
                ((first_copy, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
                 (p2, InputRole.STRUCTURAL),
                 (second_polymerase, InputRole.CATALYST)), (unselected_library,),
                geometry=PCRGeometry.regional(
                    first_copy.chemical_state, p1_primer,
                    reverse_pool=p2_primer.name, reverse_region=first_copy.chemical_state.segments[-1].name,
                    statement="Table 1 prints a 21-nt P7 stub followed by the subarray barcode. "
                              "The full P2 primer would extend its contact three bases into the barcode. "
                              "The complete physical P2 contact and its consequence remain unresolved."))
    pcr_supernatant = graph.product("pcr_supernatant", "Transferred on-bead PCR supernatant",
                                    MaterialKind.MOLECULAR, state=unselected_library.state)
    pcr_residual = graph.product("pcr_residual_beads", "Beads left after supernatant transfer",
                                 MaterialKind.MOLECULAR)
    graph.react("transfer_pcr_supernatant", "Transfer the supernatant from the second PCR",
                StepKind.SPLIT, ((unselected_library, InputRole.TEMPLATE),),
                (pcr_supernatant, pcr_residual), changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(pcr_residual.id, Disposition.UNRESOLVED,
                                 "Residual bead-associated material remains unassigned."))
    cleanup_beads = graph.input("pcr_cleanup_beads", "0.7X AMPure beads",
                                MaterialKind.SELECTION)
    cleaned_library = graph.product(
        "pcr_cleaned_library", "0.7X-cleaned STRT-seq-2i library",
        MaterialKind.MOLECULAR, state=final, inferred=True,
        source=source + " (P2/barcode junction unresolved)")
    pcr_cleanup_waste = graph.product("pcr_cleanup_waste",
                                      "unbound primers and short products",
                                      MaterialKind.WASTE)
    graph.react("pcr_cleanup", "Clean the transferred PCR supernatant with 0.7X AMPure",
                StepKind.CLEANUP,
                ((pcr_supernatant, InputRole.TEMPLATE),
                 (cleanup_beads, InputRole.SELECTION)), (cleaned_library, pcr_cleanup_waste))
    graph.discard(pcr_cleanup_waste, "not retained by 0.7X AMPure binding")
    first_beads = graph.input("first_size_selection_beads", "0.5X AMPure beads",
                              MaterialKind.SELECTION)
    upper_pass = graph.product("size_selection_supernatant", "Transferred 0.5X supernatant",
                               MaterialKind.MOLECULAR, state=final, inferred=True, source=source)
    first_reject = graph.product("first_size_waste", "DNA bound in the 0.5X fraction",
                                 MaterialKind.WASTE)
    graph.react("remove_first_bound_fraction", "Bind at 0.5X AMPure and transfer the supernatant",
                StepKind.SELECTION,
                ((cleaned_library, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
                (upper_pass, first_reject))
    graph.discard(first_reject, "The first bound fraction stays outside the transferred supernatant.")
    beads = graph.input("size_selection_beads", "1X AMPure beads for the transferred supernatant",
                        MaterialKind.SELECTION)
    library = graph.product("library", "Size-selected STRT-seq-2i library eluted in EB",
                            MaterialKind.LIBRARY, state=final, inferred=True,
                            source=source + " (P2/barcode junction unresolved)")
    size_waste = graph.product("size_waste", "Unbound fraction after 1X AMPure capture",
                               MaterialKind.WASTE)
    graph.react("size_select", "Capture library DNA with 1X AMPure and elute in EB",
                StepKind.SELECTION,
                ((upper_pass, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (library, size_waste))
    graph.discard(size_waste, "The library is recovered from the second bound fraction; exact fragment recovery is unassigned.")
    qc = graph.product("final_bioanalyzer_sample", "Bioanalyzer quality and molarity sample",
                       MaterialKind.QC)
    retained = graph.product("sequencing_stock", "Size-selected library retained after assessment",
                             MaterialKind.LIBRARY,state=final,inferred=True,source=source)
    graph.react("allocate_final_qc", "Reserve a library aliquot for Bioanalyzer assessment",
                StepKind.SPLIT,((library, InputRole.TEMPLATE),),(qc,retained),changes_molecule=False)
    bioanalyzer = graph.input("library_bioanalyzer", "Bioanalyzer library assay", MaterialKind.CONDITION)
    assessment = graph.product("final_bioanalyzer_result", "Library quality and molar concentration",
                               MaterialKind.QC)
    graph.react("assess_final_library", "Assess the reserved library aliquot on the Bioanalyzer",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
                (assessment,), changes_molecule=False)
    graph.mark_terminal(Terminal(assessment.id, Disposition.QC, "Published pre-sequencing assessment."))
    acquisition_source = source + " Table 1 and High-throughput sequencing"
    instrument = graph.input("hiseq_sequencing", "HiSeq 2000 or 2500 with nominal single-end 50-cycle kit",
                             MaterialKind.CONDITION, source=acquisition_source)
    read1_order = Construct([
        Segment("DI-Read1-Seq upstream flank", "ATGATACGGCGACCACCGAGATCTACAC"),
        Segment("Printed six-base degenerate interval", "N" * 6, placeholder=True),
        Segment("DI-Read1-Seq downstream flank", "CTACACGACGCTCTTCCGATCT"),
    ])
    read1_primer = graph.input("di_read1_seq", "DI-Read1-Seq, published Table 1 pattern",
                              MaterialKind.OLIGO, state=read1_order, source=acquisition_source)
    loaded = graph.product("sequencing_stock_on_instrument", "Retained size-selected library at acquisition",
                           MaterialKind.LIBRARY, state=retained.state, inferred=retained.inferred)
    graph.react("submit_sequencing_stock", "Submit the retained STRT-seq-2i library with the named Read 1 primer",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (read1_primer, InputRole.STRUCTURAL),
                                   (instrument, InputRole.CONDITION)), (loaded,), changes_molecule=False,
                source=acquisition_source)
    graph.declare_reviewed_scope((instrument.id, read1_primer.id, "submit_sequencing_stock", loaded.id),
                                 acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        library=final, primers=S.TWO_I_INDEX_PRIMERS,
        acquired_roles=tuple(p.role for p in S.TWO_I_INDEX_PRIMERS),
        read_lengths={"Index 1 (i7)":8,"Index 2 (i5)":5},
        unplaced_reads=(read_spec("Read 1",45,"6-base UMI, 3 G bases and transcript",
                                  "extract_then_include"),),
        limitation="The published High-throughput sequencing Methods report 45 acquired Read 1 bases "
                   "with a nominal single-end 50-cycle kit. Table 1 prints a degenerate DI-Read1-Seq "
                   "pattern; the occupied sequencing site remains unassigned."))
    reviewed.extend([
        "indexed_p1b_primer", "indexed_pcr_polymerase", "indexed_pcr_dntp", "graft_well_index",
        "p1a_primer", "indexed_pcr", "streptavidin_beads", "capture", "capture_tnt", "wash_capture", "exosap",
        "remove_adapters", "post_digest_buffers", "wash_after_digest", "heat_elution", "strand_elution", "p1_second_pcr",
        "p2_second_pcr", "second_pcr_polymerase", "copy_p1", "second_pcr",
        "first_size_selection_beads", "remove_first_bound_fraction",
        "size_selection_beads", "size_select", "library", "allocate_final_qc", "library_bioanalyzer", "assess_final_library", retained.id,
        "captured_dt_end_fragments", "ampure_binding_beads", "ampure_bind",
        "transfer_pcr_supernatant", "pcr_cleanup_beads", "pcr_cleanup",
    ])
    graph.annotate(SourceDiscrepancy(
        "p1_second_pcr", "Second-PCR primer names and concentration",
        (SourceClaim("Sci Rep 2017 Table 1, PCR 2",
                     "P1_2nd_PCR AATGATACGGCGACCACCGAGATC and P2_2nd_PCR CAAGCAGAAGACGGCATACGAGAT."),
         SourceClaim("Sci Rep 2017 Methods, 'Tagmentation and isolation of 5′ fragments'",
                     "Second PCR mix with '200 mM 4K-P1_2ndPCR, 200 nM P2_4K_2ndPCR'.")),
        "The model uses the Table 1 sequences for both second-PCR primers and does not draw a concentration.",
        "Table 1 is the paper's only printed sequence for each primer, and the Methods state that primer sequences for these steps are given in Table 1.",
        "The paper does not define the '4K' names; that they denote the Table 1 oligos and that '200 mM' means 200 nM are readings, not printed facts."))


    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
