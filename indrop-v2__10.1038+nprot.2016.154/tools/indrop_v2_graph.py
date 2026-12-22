"""Zilionis et al. inDrop v2 reaction path and source-owned oligo inputs."""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "indrop-v1__10.1016+j.cell.2015.04.044" / "tools"),
                str(HERE.parents[1] / "lib")]

import illumina as il
import indrop as I
from chemdraw import Construct, Scene, Segment, complement_segments, duplex_rows, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from assembly_geometry import pcr_product
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind,
                            Terminal)
from protocol_model import role

SOURCE = "Zilionis et al. 2017, doi:10.1038/nprot.2016.154; Supplementary Table 1"
MAIN = ("Zilionis et al. 2017 Nature Protocols main text (publisher PDF), Reagent "
        "Setup and Procedure Steps 30-166, Fig. 3 and Table 1")
QC_SOURCE = ("Zilionis et al. 2017 Supplementary Method 2 (MOESM454), procedure step 9 "
             "and Anticipated result")
# Main text Table 1 lists instrument-specific cycle examples (Read 1 / index / Read 2);
# Step 166 requires Read 2 (cell barcode + UMI) of at least 50 bp.
TABLE1_CYCLES = (
    ("MiSeq, multiplexed", "MiSeq Reagent Kit v3 (150 cycles)", 89, 6, 55),
    ("NextSeq, multiplexed", "NextSeq 500/550 High-Output v2 (75 cycles)", 37, 6, 51),
    ("NextSeq, not multiplexed", "NextSeq 500/550 High-Output v2 (75 cycles)", 43, 0, 51),
    ("HiSeq 2500, multiplexed", "HiSeq SBS Kit v4 (2 x 50 cycles)", 61, 6, 51),
)
READ_LIMITATION = ("Acquired cycles are instrument-dependent: main text Table 1 gives four "
                   "examples and Step 166 requires a Read 2 of at least 50 bp. "
                   "The graph selects the multiplexed NextSeq example.")
PE2_N6 = I.PE2 + "N" * 6
PE2_PCR = il.P5 + "GGTC" + I.PE2[:18]
PE1_INDEX1 = il.P7 + "CGTGAT" + I.PE1[:16]


def protocol_graph() -> ProtocolGraph:
    """Trace v2 through bead synthesis, droplets, IVT, conversion and indexed PCR."""
    graph = ProtocolGraph(I.V2, authority=SOURCE)
    seed = graph.input("bead_seed", "acrydite photocleavable bead primer",
                       MaterialKind.OLIGO, state=I.SOURCE_ACRYDITE_BASES, source=SOURCE)
    plate = graph.input("barcode_plate_oligos", "two split-pool barcode plate oligo sets",
                        MaterialKind.OLIGO, source=SOURCE)
    bead_pol = graph.input("bead_polymerase", "Bst 2.0 DNA polymerase (60 °C; Steps 43-47)",
                           MaterialKind.CATALYST, source=MAIN)
    extended = graph.product("extended_beads", "bead primers after two split-pool extensions "
                             "(full-length plus round-1-only and unextended species)",
                             MaterialKind.MOLECULAR, source=QC_SOURCE)
    graph.react("bead_synthesis", "Build the bead barcode in two split-pool Bst 2.0 "
                "extensions, each stopped (STOP-25) and denatured with NaOH (Steps 30-63)",
                StepKind.EXTENSION,
                ((seed, InputRole.TEMPLATE), (plate, InputRole.STRUCTURAL),
                 (bead_pol, InputRole.CATALYST)), (extended,), source=MAIN)
    qc_before = graph.product("beads_before_exoi_sample", "Pre-ExoI bead aliquot for comparative QC",
                              MaterialKind.MOLECULAR)
    production_before = graph.product("pre_exoi_production_beads", "Remaining synthesized beads for processing",
                                       MaterialKind.MOLECULAR, state=extended.state)
    graph.react("sample_before_exoi", "Reserve a representative pre-ExoI bead aliquot",
                StepKind.SPLIT, ((extended, InputRole.TEMPLATE),), (qc_before, production_before),
                changes_molecule=False, source=QC_SOURCE)
    hinfi_bead = graph.input("bead_hinfi", "FastDigest HinfI (37 °C, 2 h; Step 66)",
                             MaterialKind.CATALYST, source=MAIN)
    digested = graph.product("hinfi_treated_beads", "HinfI-treated bead primers",
                             MaterialKind.MOLECULAR, source=MAIN)
    graph.react("bead_hinfi_digest", "HinfI digestion of barcoded beads (purpose not stated "
                "for this step)", StepKind.DIGESTION,
                ((production_before, InputRole.TEMPLATE), (hinfi_bead, InputRole.CATALYST)),
                (digested,), source=MAIN)
    ba19 = graph.input("ba19_oligo", "BA19 oligo 5'-BAAAAAAAAAAAAAAAAAAA-3'",
                       MaterialKind.OLIGO, state="B" + "A" * 19, source=MAIN)
    protected = graph.product("ba19_protected_beads",
                              "bead primers with BA19 annealed to full-length T19V tails",
                              MaterialKind.MOLECULAR, source=MAIN)
    graph.react("ba19_hybridization", "Hybridize BA19 to bead primers (RT, 30 min; Steps 70-72)",
                StepKind.HYBRIDIZATION,
                ((digested, InputRole.TEMPLATE), (ba19, InputRole.STRUCTURAL)),
                (protected,), source=MAIN)
    exo = graph.input("exonuclease_i", "Exonuclease I (0.27 U/µl, RT, 2 h; Step 74)",
                      MaterialKind.CATALYST, source=MAIN)
    trimmed = graph.product("exo_treated_beads",
                            "BA19-protected full-length bead primers after ExoI",
                            MaterialKind.MOLECULAR, source=MAIN)
    incomplete = graph.product("incomplete_bead_primers",
                               "ExoI hydrolysis products of shorter bead primers "
                               "(~102/101 and 65 nt precursor bands)",
                               MaterialKind.MOLECULAR, source=QC_SOURCE)
    graph.react("bead_cleanup", "Exonuclease I removes primers missing poly-T tails; "
                "stopped with STOP-25 (Steps 74-75)",
                StepKind.DIGESTION,
                ((protected, InputRole.TEMPLATE), (exo, InputRole.CATALYST)),
                (trimmed, incomplete), source=MAIN)
    graph.mark_terminal(Terminal(incomplete.id, Disposition.UNRESOLVED,
        "Step 74 states ExoI is added 'to remove primers missing poly-T tails' and the "
        "Fig. 6 legend calls the lower bands synthesis intermediates hydrolysed by ExoI; "
        "Step 76 subsequently washes the beads, but this graph does not resolve "
        "the soluble hydrolysis products versus bead-attached residual fragments. "
        "Hydrolysis is not itself physical discard."))
    cleaned_bead = graph.product("cleaned_bead_batch", "Finished barcoded bead stock before QC allocation",
                                  MaterialKind.OLIGO, state=I.bead_primer(), source=SOURCE)
    bead = graph.product("barcoded_bead", "finished split-pool barcode bead primer",
                         MaterialKind.OLIGO, state=I.bead_primer(), source=SOURCE)
    removed_ba19 = graph.product("removed_ba19", "BA19 oligo stripped from the beads",
                                 MaterialKind.WASTE, source=MAIN)
    alkali = graph.input("bead_denaturation", "NaOH denaturation solution, then "
                         "neutralization buffer (Steps 57-60, repeated at Step 76)",
                         MaterialKind.CONDITION, source=MAIN)
    graph.react("ba19_removal", "STOP-10 washes and alkaline denaturation remove BA19 "
                "(Steps 76-79)", StepKind.STRAND_SEPARATION,
                ((trimmed, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)),
                (cleaned_bead, removed_ba19), source=MAIN)
    qc_after = graph.product("beads_after_exoi_sample", "Post-ExoI bead aliquot for comparative QC",
                             MaterialKind.MOLECULAR)
    graph.react("sample_after_exoi", "Reserve a post-cleanup aliquot from the finished bead stock",
                StepKind.SPLIT, ((cleaned_bead, InputRole.TEMPLATE),), (bead, qc_after),
                changes_molecule=False, source=QC_SOURCE)
    qc_probe = graph.input("bead_qc_assay", "Original before/after assay: three barcode-region fluorescence probes",
                           MaterialKind.CONDITION, source=QC_SOURCE)
    qc_result = graph.product("bead_comparison_qc", "Comparison of barcode-probe signals before and after ExoI",
                              MaterialKind.QC)
    graph.react("compare_bead_qc_samples", "Assess pre- and post-cleanup bead aliquots in parallel",
                StepKind.GENERIC, ((qc_before, InputRole.TEMPLATE), (qc_after, InputRole.TEMPLATE),
                                   (qc_probe, InputRole.CONDITION)),
                (qc_result,), changes_molecule=False, source=QC_SOURCE)
    graph.mark_terminal(Terminal(qc_result.id, Disposition.QC, "Analytical samples outside bead preparation."))
    graph.declare_reviewed_scope(("sample_before_exoi", "sample_after_exoi", "bead_qc_assay",
                                  "compare_bead_qc_samples"), QC_SOURCE)
    graph.mark_terminal(Terminal(removed_ba19.id, Disposition.DISCARD,
        "Removed with the wash supernatants (Steps 76 and 53-60)."))
    graph.annotate(SourceDiscrepancy(
        "bead_cleanup", "Published bead-QC intermediate band size differs",
        (SourceClaim("Supplementary Method 2, procedure step 9",
                     "bands at 135, 102 and 65 nt before clean-up"),
         SourceClaim("Supplementary Method 2, Anticipated result",
                     "expected sizes 135, 101 and 65 nt before ExoI treatment")),
        "No single intermediate length is asserted; the bead primer keeps the published "
        "variable 8-11 nt barcode 1, so the round-1-only species varies in length.",
        "Both values are printed in the same publisher supplement (MOESM454). The main "
        "text (Fig. 6 legend) gives the full-length primer as 134-136 nt and no "
        "intermediate size.",
        "Which value the authors intended is unresolved."))

    cells = graph.input("cells", "single-cell suspension", MaterialKind.BIOLOGICAL,
                        primary=True)
    loading = graph.input("droplet_loading", "one-cell/one-bead droplet loading condition",
                          MaterialKind.CONDITION)
    droplets = graph.product("productive_droplets", "one-cell/one-bead droplets",
                             MaterialKind.MOLECULAR)
    excluded = graph.product("excluded_droplets", "empty or multiplet droplets",
                             MaterialKind.WASTE)
    graph.react("partition", "Co-encapsulate cells and beads and photorelease primers",
                StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (bead, InputRole.SPIKE_IN),
                 (loading, InputRole.CONDITION)), (droplets, excluded))
    graph.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
        "Physical fate not stated in the main text or inspected supplements; the published "
        "pipeline (MOESM460 README step 2) separates cell barcodes from low-abundance background "
        "computationally by a read-count threshold."))
    rt = graph.input("reverse_transcriptase", "SuperScript III reverse transcriptase "
                     "(in-drop, after 365 nm UV primer release; 50 °C 2 h, 70 °C 15 min; "
                     "Steps 127-128)", MaterialKind.CATALYST, source=MAIN)
    first = graph.product("barcoded_cdna", "bead-barcoded first-strand cDNA:mRNA hybrid "
                          "with single-stranded T7 promoter", MaterialKind.MOLECULAR,
                          source=MAIN)
    graph.react("reverse_transcription", "Reverse-transcribe from released T19V primers",
                StepKind.REVERSE_TRANSCRIPTION,
                ((droplets, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (first,), source=MAIN)
    demulsifier = graph.input("rt_demulsifier", "PFO followed by HFE-7500 oil",
                              MaterialKind.CONDITION, source=MAIN)
    upper = graph.product("post_rt_top_phase", "Upper aqueous post-RT fraction", MaterialKind.MOLECULAR)
    tube = graph.product("original_rt_tube", "Original tube with oil, pellet and residual sample",
                         MaterialKind.MOLECULAR)
    graph.react("recover_post_rt_aqueous", "Break the emulsion, centrifuge and transfer the upper phase",
                StepKind.EXTRACTION, ((first, InputRole.TEMPLATE), (demulsifier, InputRole.CONDITION)),
                (upper, tube), source=MAIN)
    filter_stock = graph.input("post_rt_filter", "0.45 µm Spin-X filter", MaterialKind.SELECTION)
    filtrate = graph.product("post_rt_filtrate", "First post-RT filter flow-through", MaterialKind.MOLECULAR)
    retained_filter = graph.product("retained_filter", "Filter with hydrogel beads retained",
                                    MaterialKind.MOLECULAR)
    graph.react("filter_post_rt", "Collect the first flow-through and keep the filter in the tube",
                StepKind.CLEANUP, ((upper, InputRole.TEMPLATE), (filter_stock, InputRole.SELECTION)),
                (filtrate, retained_filter), source=MAIN)
    digest = graph.input("exo_hinfi_mix", "Digestion mix containing ExoI and FastDigest HinfI",
                         MaterialKind.CATALYST, source=MAIN)
    rinse = graph.product("post_rt_rinse", "Residual post-RT material recovered in digestion mix",
                          MaterialKind.MOLECULAR)
    original_waste = graph.product("post_rt_oil_waste", "Original tube with oil and debris",
                                   MaterialKind.WASTE)
    graph.react("rinse_rt_tube", "Use the digestion mix to recover residual material from the original tube",
                StepKind.CLEANUP, ((tube, InputRole.TEMPLATE), (digest, InputRole.CATALYST)),
                (rinse, original_waste), source=MAIN)
    graph.discard(original_waste, "Outside the transferred digestion mix")
    combined = graph.product("post_rt_combined", "Combined flow-throughs with digestion mix",
                             MaterialKind.MOLECULAR)
    spent_beads = graph.product("spent_hydrogel_beads", "Discarded filter with retained hydrogel beads",
                                MaterialKind.WASTE)
    graph.react("filter_digest_mix", "Pass the rinse through the retained filter into the first flow-through",
                StepKind.CLEANUP, ((rinse, InputRole.TEMPLATE), (retained_filter, InputRole.TEMPLATE),
                                   (filtrate, InputRole.TEMPLATE)), (combined, spent_beads), source=MAIN)
    graph.discard(spent_beads, "Step 136 removes the membrane and retained hydrogel beads.")
    treated = graph.product("post_rt_treated", "cDNA:mRNA hybrids and digestion products in one mixture",
                            MaterialKind.MOLECULAR)
    graph.react("post_rt_digest", "Digest free primers and primer dimers in the collected fraction",
                StepKind.DIGESTION, ((combined, InputRole.TEMPLATE), (digest, InputRole.CATALYST)),
                (treated,), source=MAIN)
    beads_post_rt = graph.input("post_rt_ampure", "AMPure beads for the 1.2× recovery", MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_cdna", "Purified cDNA:mRNA hybrid",
                            MaterialKind.MOLECULAR, source=MAIN)
    rejected = graph.product("post_rt_ampure_waste", "Excluded bead cleanup fractions", MaterialKind.WASTE)
    graph.react("purify_post_rt", "Recover cDNA:mRNA hybrids by AMPure cleanup",
                StepKind.CLEANUP, ((treated, InputRole.TEMPLATE), (beads_post_rt, InputRole.SELECTION)),
                (cleaned, rejected), source=MAIN)
    graph.discard(rejected, "Separated during AMPure cleanup; exact species recovery remains open.")
    second_pol = graph.input("second_strand_polymerase", "NEBNext mRNA Second Strand "
                             "Synthesis Module (16 °C 2.5 h, 65 °C 20 min; Steps 139-140)",
                             MaterialKind.CATALYST, source=MAIN)
    coding = Construct((*bead.state.segments, I.var("antisense cDNA", 19, "X", "r1")),
                       name="Representative v2 barcoded cDNA coding strand")
    ds = graph.product("t7_templates", "double-stranded T7-bearing cDNA",
                       MaterialKind.MOLECULAR, source=MAIN, state=I.ivt_template_view(coding))
    graph.react("second_strand", "Second-strand synthesis makes the T7 promoter "
                "double-stranded", StepKind.EXTENSION,
                ((cleaned, InputRole.TEMPLATE), (second_pol, InputRole.CATALYST)), (ds,),
                source=MAIN)
    t7 = graph.input("t7_polymerase", "HiScribe T7 High Yield kit (37 °C 13-15 h; "
                     "Steps 141-142)", MaterialKind.CATALYST, source=MAIN)
    arna = graph.product("arna", "Released linearly amplified antisense RNA",
                         MaterialKind.MOLECULAR, source=MAIN,
                         state=I.released_arna_view(Construct(ds.state.strands["top"].segs)))
    template_carryover = graph.product("ivt_template_carryover", "Co-present IVT DNA templates",
                                       MaterialKind.MOLECULAR, state=ds.state, source=MAIN)
    graph.react("ivt", "Transcribe pooled cDNA from the T7 promoter",
                StepKind.TRANSCRIPTION,
                ((ds, InputRole.TEMPLATE), (t7, InputRole.CATALYST)),
                (arna, template_carryover), source=MAIN)
    ivt_beads = graph.input("ivt_cleanup_beads", "AMPure beads for post-IVT recovery",
                            MaterialKind.SELECTION, source=MAIN)
    ivt_eluate = graph.product("ivt_eluate", "Purified post-IVT RNA eluate", MaterialKind.MOLECULAR,
                               state=arna.state)
    ivt_waste = graph.product("ivt_cleanup_waste", "Removed post-IVT supernatant and washes",
                             MaterialKind.WASTE)
    graph.react("clean_ivt", "Bead-purify the IVT product and recover the RNA eluate",
                StepKind.CLEANUP, ((arna, InputRole.TEMPLATE), (template_carryover, InputRole.TEMPLATE),
                                   (ivt_beads, InputRole.SELECTION)),
                (ivt_eluate, ivt_waste), source=MAIN, changes_molecule=False)
    graph.discard(ivt_waste, "Removed while recovering the RNA. Template DNA partition remains unassigned.")
    backup = graph.product("ivt_backup", "Post-IVT backup aliquot", MaterialKind.MOLECULAR,
                           state=ivt_eluate.state)
    processing = graph.product("ivt_processing_aliquot", "Purified RNA for fragmentation",
                              MaterialKind.MOLECULAR, state=ivt_eluate.state)
    graph.react("allocate_ivt_backup", "Separate the post-IVT backup from the processing aliquot",
                StepKind.SPLIT, ((ivt_eluate, InputRole.TEMPLATE),), (backup, processing),
                source=MAIN, changes_molecule=False)
    ivt_qc = graph.product("ivt_bioanalyzer_sample", "RNA Pico sample from the backup", MaterialKind.QC)
    stored = graph.product("stored_ivt_backup", "Remaining post-IVT backup", MaterialKind.MOLECULAR,
                           state=backup.state)
    graph.react("sample_ivt_backup", "Withdraw a BioAnalyzer sample from the backup",
                StepKind.SPLIT, ((backup, InputRole.TEMPLATE),), (ivt_qc, stored),
                source=MAIN, changes_molecule=False)
    graph.mark_terminal(Terminal(ivt_qc.id, Disposition.QC, "Used for the post-IVT RNA Pico assay."))
    graph.mark_terminal(Terminal(stored.id, Disposition.STORED, "The remaining backup is frozen."))
    graph.declare_reviewed_scope((template_carryover.id, ivt_beads.id, "clean_ivt", "allocate_ivt_backup",
                                  "sample_ivt_backup"), MAIN + ", steps 143–148")
    frag = graph.input("zinc_fragmentation", "Ambion RNA Fragmentation Reagents "
                       "(zinc ion; 70 °C for 3 min, Step 148)",
                       MaterialKind.CATALYST, source=MAIN)
    transcribed = Construct(processing.state.strands["aRNA"].segs)
    barcode_retaining = Scene()
    barcode_retaining.strand("aRNA", [
        role("unassigned 5′ extent before PE1"),
        *transcribed.slice("PE1", "V"),
        replace(transcribed.segments[-1], name="retained antisense RNA interval"),
    ], label="INFERRED — fragment retaining the bead-derived sites")
    frag_arna = graph.product("fragmented_arna", "Fragmented aRNA before cleanup",
                              MaterialKind.MOLECULAR, state=barcode_retaining, source=MAIN, inferred=True)
    graph.react("arna_fragmentation", "Fragment aRNA by zinc-ion hydrolysis",
                StepKind.FRAGMENTATION,
                ((processing, InputRole.TEMPLATE), (frag, InputRole.CATALYST)), (frag_arna,),
                source=MAIN)
    stop_mix = graph.input("arna_stop_mix", "Prepared STOP mix containing AMPure beads, added on ice",
                           MaterialKind.CONDITION, source=MAIN)
    stopped = graph.product("arna_stopped", "Stopped fragmentation mixture with purification beads",
                            MaterialKind.MOLECULAR, state=frag_arna.state)
    graph.react("stop_arna_fragmentation", "Stop aRNA fragmentation", StepKind.QUENCHING,
                ((frag_arna, InputRole.TEMPLATE), (stop_mix, InputRole.CONDITION)),
                (stopped,), source=MAIN, changes_molecule=False)
    magnet = graph.input("arna_cleanup_magnet", "Magnetic capture, washing and elution",
                         MaterialKind.SELECTION, source=MAIN)
    purified = graph.product("purified_fragmented_arna", "Fragmented aRNA recovered in RNA elution buffer",
                             MaterialKind.MOLECULAR, state=stopped.state)
    waste = graph.product("arna_cleanup_waste", "Excluded supernatant and wash fractions",
                          MaterialKind.WASTE)
    graph.react("recover_fragmented_arna", "Recover fragmented RNA on the carried AMPure beads",
                StepKind.CLEANUP, ((stopped, InputRole.TEMPLATE), (magnet, InputRole.SELECTION)),
                (purified, waste), source=MAIN, changes_molecule=False)
    graph.discard(waste, "Excluded before second reverse transcription")

    pe2n6 = graph.input("pe2_n6", "PE2-N6 random primer", MaterialKind.OLIGO,
                        state=PE2_N6, source=SOURCE)
    rt2 = graph.input("primescript_rt", "PrimeScript reverse transcriptase (primer "
                      "annealing 70 °C 3 min; 30 °C 10 min, 42 °C 1 h, 70 °C 15 min; "
                      "Steps 151-154)", MaterialKind.CATALYST, source=MAIN)
    final = I.v2_library()
    library_parts = list(final)
    segment_names = [part.name for part in library_parts]
    bead_derived = library_parts[segment_names.index("A19"):segment_names.index("i7 read")]
    sense = Construct([
        Segment("PE2 RT primer handle", I.PE2),
        Segment("incorporated N6 randomer", "X" * 6, placeholder=True),
        Segment("sense transcript copy", "X" * 13, placeholder=True),
        *bead_derived,
    ], name="Representative unindexed PE2-N6 cDNA")
    sense_view = Scene()
    sense_view.strand("sense cDNA", list(sense), mod3="OH",
                      label="INFERRED — tag-retaining PE2-N6 reverse-transcription product")
    copied = graph.product("sense_cdna_rt", "PE2-tagged sense cDNA in the RT mixture",
                           MaterialKind.MOLECULAR, source=MAIN,
                           state=sense_view, chemical_state=sense, inferred=True)
    graph.react("second_rt", "INFERRED — PE2-N6 copy of a barcode-retaining fragment",
                StepKind.REVERSE_TRANSCRIPTION,
                ((purified, InputRole.TEMPLATE), (pe2n6, InputRole.STRUCTURAL),
                 (rt2, InputRole.CATALYST)), (copied,), source=MAIN)
    recovery_source = "Zilionis et al. 2017 Nature Protocols, Steps 155–156"
    water = graph.input("pre_pcr_water", "Nuclease-free water for RT mixture dilution",
                        MaterialKind.CONDITION, source=recovery_source)
    diluted_rt = graph.product("diluted_second_rt", "Diluted RT mixture",
                               MaterialKind.MOLECULAR, state=sense_view, inferred=True)
    graph.react("dilute_second_rt", "Dilute the second RT mixture before dividing it",
                StepKind.GENERIC, ((copied, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (diluted_rt,), changes_molecule=False, source=recovery_source)
    pre_pcr_backup = graph.product("pre_pcr_backup", "Pre-PCR backup aliquot",
                                   MaterialKind.MOLECULAR, state=sense_view, inferred=True)
    pre_pcr_process = graph.product("pre_pcr_process", "Remaining diluted RT mixture",
                                    MaterialKind.MOLECULAR, state=sense_view, inferred=True)
    graph.react("allocate_pre_pcr", "Reserve half of the diluted RT mixture as pre-PCR backup",
                StepKind.SPLIT, ((diluted_rt, InputRole.TEMPLATE),),
                (pre_pcr_backup, pre_pcr_process), changes_molecule=False, source=recovery_source)
    graph.mark_terminal(Terminal(pre_pcr_backup.id, Disposition.STORED,
                                 "Pre-PCR backup, stored at −80 °C."))
    cleanup_beads = graph.input("pre_pcr_ampure", "1.2× AMPure beads", MaterialKind.SELECTION,
                                source=recovery_source)
    converted = graph.product("sense_cdna", "Purified PE2-tagged sense cDNA",
                               MaterialKind.MOLECULAR, source=recovery_source,
                               state=sense_view, chemical_state=sense, inferred=True)
    cleanup_waste = graph.product("pre_pcr_waste", "Excluded pre-PCR cleanup fractions",
                                  MaterialKind.WASTE)
    graph.react("purify_second_rt", "Purify the remaining RT mixture and elute cDNA",
                StepKind.CLEANUP, ((pre_pcr_process, InputRole.TEMPLATE),
                                   (cleanup_beads, InputRole.SELECTION)),
                (converted, cleanup_waste), changes_molecule=False, source=recovery_source)
    graph.discard(cleanup_waste, "Removed during AMPure recovery. Molecular carryover remains open.")
    graph.declare_reviewed_scope(("pre_pcr_water", "dilute_second_rt", "allocate_pre_pcr",
                                  "pre_pcr_ampure", "purify_second_rt"), recovery_source)
    diagnostic_source = "Zilionis et al. 2017, main protocol Steps 157–161 and Fig. 7"
    diagnostic = graph.product("diagnostic_aliquot", "0.5 µL purified cDNA for diagnostic qPCR",
                               MaterialKind.MOLECULAR, state=converted.state, chemical_state=sense,
                               inferred=True)
    production = graph.product("production_aliquot", "9.5 µL purified cDNA for production PCR",
                               MaterialKind.MOLECULAR, state=converted.state, chemical_state=sense,
                               inferred=True)
    graph.react("allocate_diagnostic_qpcr", "Separate diagnostic and production PCR inputs",
                StepKind.SPLIT, ((converted, InputRole.TEMPLATE),), (diagnostic, production),
                changes_molecule=False, source=diagnostic_source)
    forward_oligo = Construct([Segment("PE2 primer", PE2_PCR)])
    reverse_oligo = Construct([Segment("PE1 index 1 primer", PE1_INDEX1)])
    forward = graph.input("pcr_forward", "PE2 primer (P5 side)",
                          MaterialKind.OLIGO, state=forward_oligo, source=SOURCE)
    reverse = graph.input("pcr_reverse", "PE1 primer index 1 (P7 side)",
                          MaterialKind.OLIGO, state=reverse_oligo, source=SOURCE)
    pcr_pol = graph.input("pcr_polymerase", "Kapa HiFi HotStart (2 cycles at 55 °C "
                          "annealing, then qPCR-determined 65 °C cycles, typically 8-12; "
                          "Steps 157-161)", MaterialKind.CATALYST, source=MAIN)
    copy = PrimerExtension(sense, reverse_oligo, 16,
                           "The representative PE1 primer pairs with the copied PE1 end.", template_mod3="OH")
    daughter = copy.product("First P7-indexed daughter")
    paired_view = Scene()
    paired_view.strand("sense strand", list(sense), label="INFERRED — paired sense cDNA during PCR")
    daughter_parts = [Segment("free P7 and index tail", PE1_INDEX1[:-16]),
                      *complement_segments(list(sense))]
    if daughter.top().upper() != Construct(daughter_parts).top().upper():
        raise ValueError("The first PE1 copy does not match the paired precursor")
    paired_view.anneal("first daughter", daughter_parts, to="sense strand", pair=("PE2 RT primer handle'", "PE2 RT primer handle"),
       label="first daughter with P7 and sample index", unpaired=("free P7 and index tail",))
    paired = graph.product("paired_index_input", "representative paired cDNA within enrichment PCR",
                           MaterialKind.MOLECULAR, state=tuple(paired_view.rows()), chemical_state=daughter, inferred=True)
    graph.react("first_index_copy", "INFERRED — first PE1-indexed copy within the source PCR",
                StepKind.EXTENSION, ((production, InputRole.TEMPLATE), (reverse, InputRole.STRUCTURAL),
                                     (forward, InputRole.STRUCTURAL),
                                     (pcr_pol, InputRole.CATALYST)), (paired,), geometry=copy, source=MAIN)
    sense_for_indexing = Construct(paired_view.strands["sense strand"].segs)
    geometry = PCRGeometry.exact(
        sense_for_indexing, PCRPrimer("PE2", PE2_PCR, anneal_nt=18),
        PCRPrimer("PE1 index 1", PE1_INDEX1, anneal_nt=16),
        statement="The two local contacts project the sense strand of the paired diagnostic cDNA. "
                  "They face inward on the representative paired product within the analytical PCR.")
    amplicon = pcr_product(geometry, forward_oligo, reverse_oligo,
                           name="Representative inDrop v2 index 1 library", whole_placeholders=True)
    dye = graph.input("diagnostic_evagreen", "EvaGreen reporter for the diagnostic reaction",
                      MaterialKind.MOLECULAR, source=diagnostic_source)
    diagnostic_pair = graph.product("diagnostic_paired_cdna", "Representative paired diagnostic cDNA",
                                    MaterialKind.MOLECULAR, state=paired.state,
                                    chemical_state=paired.chemical_state, inferred=True)
    graph.react("diagnostic_first_copy", "INFERRED — first copy in the separate diagnostic reaction",
                StepKind.EXTENSION, ((diagnostic, InputRole.TEMPLATE), (reverse, InputRole.STRUCTURAL),
                                     (forward, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST),
                                     (dye, InputRole.STRUCTURAL)),
                (diagnostic_pair,), geometry=copy, source=diagnostic_source)
    trace = graph.product("diagnostic_amplified", "Amplified analytical aliquot",
                          MaterialKind.MOLECULAR, state=final, chemical_state=amplicon, inferred=True)
    graph.react("diagnostic_qpcr", "Amplify the diagnostic aliquot and record the fluorescence trace",
                StepKind.PCR, ((diagnostic_pair, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                               (reverse, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST),
                               (dye, InputRole.STRUCTURAL)),
                (trace,), geometry=geometry, source=diagnostic_source)
    cycles = graph.product("production_cycle_choice", "Production cycle count from the adjusted qPCR threshold",
                           MaterialKind.CONDITION)
    assayed = graph.product("diagnostic_assayed", "Assayed diagnostic DNA", MaterialKind.QC,
                            state=trace.state)
    graph.react("interpret_diagnostic_qpcr", "Adjust the diagnostic threshold for unequal PCR inputs",
                StepKind.GENERIC, ((trace, InputRole.TEMPLATE),), (assayed, cycles),
                changes_molecule=False, source=diagnostic_source)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent analytical material."))
    graph.declare_reviewed_scope(("allocate_diagnostic_qpcr", dye.id, "diagnostic_first_copy",
                                  "diagnostic_qpcr", "interpret_diagnostic_qpcr"), diagnostic_source)
    next_copy = PrimerExtension(daughter, forward_oligo, 18,
                               "PE2 binds the complementary site created by the first PE1 copy.")
    if not PrimerExtension.matches_reference(next_copy.product(), amplicon):
        raise ValueError("The PE2 extension must recover the same indexed representative library")
    indexed_pair = graph.product("paired_library_input", "Representative fully indexed duplex",
                                 MaterialKind.MOLECULAR, state=final,
                                 chemical_state=amplicon, inferred=True)
    graph.react("second_index_copy", "INFERRED — PE2 copy in the same enrichment PCR",
                StepKind.EXTENSION, ((paired, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                                     (pcr_pol, InputRole.CATALYST)),
                (indexed_pair,), geometry=next_copy, source=MAIN)
    graph.declare_reviewed_scope(("second_index_copy",), MAIN)
    amplified = graph.product("indexed_product", "Indexed PCR product before purification",
                              MaterialKind.MOLECULAR, state=final, chemical_state=amplicon, source=MAIN)
    graph.react("library_pcr", "Add P5, P7 and sample index by enrichment PCR",
                StepKind.PCR,
                ((indexed_pair, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST),
                 (cycles, InputRole.CONDITION)),
                (amplified,), geometry=PCRGeometry.exact(
                    indexed_pair.chemical_state, PCRPrimer("PE2", PE2_PCR),
                    PCRPrimer("PE1 index 1", PE1_INDEX1),
                    statement="Both full primers face inward after the founding copies."), source=MAIN)
    dilution = graph.input("final_elution_buffer", "25 µL DNA elution buffer added to PCR product",
                           MaterialKind.CONDITION, source=MAIN)
    diluted = graph.product("cleanup_input", "Indexed PCR product adjusted for bead cleanup",
                            MaterialKind.MOLECULAR, state=final, chemical_state=amplicon)
    graph.react("adjust_pcr_volume", "Add DNA elution buffer before cleanup", StepKind.GENERIC,
                ((amplified, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)), (diluted,),
                changes_molecule=False, source=MAIN)
    beads = graph.input("final_ampure", "0.7× AMPure bead allocation", MaterialKind.SELECTION, source=MAIN)
    eluate = graph.product("cleaned_indexed_eluate", "Recovered 20 µL indexed library eluate",
                           MaterialKind.MOLECULAR, state=final, chemical_state=amplicon)
    waste = graph.product("final_cleanup_waste", "Excluded bead cleanup fractions", MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify PCR product by 0.7× AMPure and elute in 20 µL",
                StepKind.CLEANUP, ((diluted, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (eluate, waste), changes_molecule=False, source=MAIN)
    graph.discard(waste, "Material outside the retained eluate; species recovery unassigned.")
    retained = graph.product("retained_library", "Indexed library retained for sequencing preparation",
                             MaterialKind.LIBRARY, state=final, chemical_state=amplicon, source=MAIN)
    qc = graph.product("final_qc", "1 µL eluate for BioAnalyzer DNA HS", MaterialKind.QC)
    graph.react("allocate_final_qc", "Reserve a separate library QC aliquot", StepKind.SPLIT,
                ((eluate, InputRole.TEMPLATE),), (retained, qc), changes_molecule=False, source=MAIN)
    qc_source = MAIN + " Procedure steps 164–165."
    analyzer = graph.input("final_qc_assay", "BioAnalyzer DNA HS assay", MaterialKind.CONDITION,
                           source=qc_source)
    profile = graph.product("final_qc_profile", "Measured library size distribution", MaterialKind.QC)
    graph.react("measure_final_library", "Check the library size distribution",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (profile,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(profile.id, Disposition.QC, "Independent analytical material."))
    preparation = graph.input("sequencing_preparation", "Source quantification and dilution guidance; "
                              "pooling only if multiplexed", MaterialKind.CONDITION, source=qc_source)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                            chemical_state=amplicon, source=qc_source)
    graph.react("prepare_sequencing_library", "Prepare retained library for sequencing",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (preparation, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=qc_source)
    graph.declare_reviewed_scope((analyzer.id, "measure_final_library", preparation.id,
                                  "prepare_sequencing_library"), qc_source)
    graph.annotate(SourceDiscrepancy(
        "library_pcr", "Indexed PCR primer named PE1 and PE2 in the same passage",
        (SourceClaim("Main text Reagent Setup, 'PE1/PE2 primer mix'",
                     "'PE1 primer: 5'-CAAGCAGAAGACGGCATACGAGATXXXXXXCTCTTTCCCTACACGA' ... "
                     "'See Supplementary Table 2 for a list of 24 PE2 primer variants'"),
         SourceClaim("Supplementary Table 2 (MOESM455)",
                     "indexed rows are 'PE1 primer index 1-24'; 'PE2 primer' is the "
                     "unindexed P5 primer")),
        "The model indexes the PE1 (P7-side) primer, matching the printed bases and "
        "Supplementary Table 2.",
        "The printed sequences agree; only the name in one sentence differs.",
        "None for the bases; the sentence is read as a naming slip."))
    acquisition_source = "Zilionis et al. 2017, Table 1 and Steps 165–166."
    configuration, kit, read1, index, read2 = TABLE1_CYCLES[1]
    pool_source = "Zilionis et al. 2017, steps 160 and 165 and Supplementary Table 2."
    peer_state = Scene()
    sample_index = next(part for part in library.state if part.name == "i7 read")
    p7_end = next(part for part in library.state if part.name == "P7'")
    for member, read_index in ((6, "GCCAAT"), (12, "CTTGTA")):
        interval = Construct([
            Segment(f"Index {member} sequenced word", read_index, feature=sample_index.feature),
            p7_end,
        ])
        peer_state.strand(f"Index {member}", list(interval),
                          label=f"Index {member} window of an independent library")
    peers = graph.input("other_indexed_libraries", "Separately indexed inDrop libraries, including required members 6 and 12",
                        MaterialKind.LIBRARY, state=peer_state, source=pool_source)
    index_1 = revcomp(PE1_INDEX1[len(il.P7):-len(I.PE1[:16])])
    selected = Construct([
        replace(part, top=index_1, placeholder=False) if part is sample_index else part
        for part in library.state
    ])
    selected_rows = duplex_rows(selected, label="Selected inDrop index 1 library duplex",
                               unpaired=tuple(p.name + "'" for p in selected if p.is_role_token()))
    pooled = graph.product("multiplexed_nextseq_pool", f"Indexed library pool for {configuration}",
                           MaterialKind.LIBRARY, state=(*selected_rows, *peer_state.rows()))
    graph.react("pool_sequencing_libraries", f"Pool separately indexed libraries for {kit}",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False, source=pool_source)
    graph.declare_reviewed_scope(("other_indexed_libraries", "pool_sequencing_libraries",
                                  "multiplexed_nextseq_pool"), acquisition_source)
    read_primer_inputs = [
        graph.input(f"read_primer_{position}", primer.name, MaterialKind.OLIGO,
                    state=Construct([Segment(primer.name, primer.seq)]),
                    source=primer.source)
        for position, primer in enumerate(I.V2_PRIMERS, start=1)
    ]
    loaded = graph.product("loaded_nextseq_pool", "Multiplexed pool submitted with custom sequencing primers",
                           MaterialKind.LIBRARY, state=pooled.state, source=acquisition_source)
    graph.react("load_pool", "Submit the retained pool with the documented custom sequencing primers",
                StepKind.GENERIC, ((pooled, InputRole.TEMPLATE),
                                   *((primer, InputRole.STRUCTURAL) for primer in read_primer_inputs)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("load_pool", loaded.id, *(primer.id for primer in read_primer_inputs)),
                                 acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        library=final, primers=I.V2_PRIMERS,
        acquired_roles=tuple(p.role for p in I.V2_PRIMERS),
        read_lengths={"Read 1": read1, "Index 1 (i7)": index, "Read 2": read2},
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex",
                   "Read 2": "extract"},
        limitation=READ_LIMITATION))
    graph.declare_reviewed_scope((
        "bead_seed", "barcode_plate_oligos", "bead_polymerase", "bead_synthesis",
        "extended_beads", "bead_hinfi", "bead_hinfi_digest", "ba19_oligo",
        "ba19_hybridization", "exonuclease_i", "bead_cleanup", "bead_denaturation",
        "ba19_removal",
        "cells", "droplet_loading", "partition", "reverse_transcriptase",
        "reverse_transcription", "rt_demulsifier", "recover_post_rt_aqueous", "post_rt_filter",
        "filter_post_rt", "exo_hinfi_mix", "rinse_rt_tube", "filter_digest_mix",
        "post_rt_digest", "post_rt_ampure", "purify_post_rt",
        "second_strand_polymerase", "second_strand", "t7_polymerase", "ivt",
        "zinc_fragmentation", "arna_fragmentation", "arna_stop_mix", "stop_arna_fragmentation",
        "arna_cleanup_magnet", "recover_fragmented_arna", "pe2_n6", "primescript_rt",
        "second_rt", "pcr_forward", "pcr_reverse", "pcr_polymerase",
        "first_index_copy", "library_pcr", "final_elution_buffer", "adjust_pcr_volume",
        "final_ampure", "final_cleanup", "allocate_final_qc", "final_qc", "library"), MAIN)
    return graph.require_publishable()
