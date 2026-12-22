"""Source-backed models for named isothermal-amplification sequencing protocols."""
from __future__ import annotations

from types import SimpleNamespace

import illumina as il
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind,
                            Terminal)
from protocol_model import molecule, role
import seqprimers as sp
from proximity_topology import ProximityExtensionTopology



OLINK_FBC = feature("olink_forward_assay_barcode", "feature_barcode", "whitelist",
                    group="olink_assay", part="forward",
                    whitelist="proprietary Olink Explore assay barcode pairs")
OLINK_RBC = feature("olink_reverse_assay_barcode", "feature_barcode", "whitelist",
                    group="olink_assay", part="reverse",
                    whitelist="proprietary Olink Explore assay barcode pairs")
OLINK_SAMPLE = feature("olink_sample_index", "sample_index", "whitelist",
                       whitelist="proprietary Olink Explore sample indexes")

# Olink's WO2021191442A1 sequence listing publishes the adapter portions carried by
# its PCR primers (SEQ ID 1 and 2), but not the complete primers.  Validate them
# against the independently sourced Illumina constants rather than silently treating
# a similarly named adapter as identical.
OLINK_P5_ADAPTER = "AATGATACGGCGACCACCGA"
OLINK_P7_ADAPTER = "CAAGCAGAAGACGGCATACGAGAT"
if not il.TRUSEQ_P5_FULL.startswith(OLINK_P5_ADAPTER):
    raise ValueError("Olink patent P5 sequence is inconsistent with canonical Illumina end")
if OLINK_P7_ADAPTER != il.P7:
    raise ValueError("Olink patent P7 sequence is inconsistent with canonical Illumina end")

# Wik et al. report a 148-bp product and a 66-cycle Read 1 covering FBC, RBC and the
# sample index (JATS lines 168, 176); they do not say where Read 1 starts or ends.
# The complete canonical Illumina P5/Rd1SP end is 58 nt; with the patent's 24-nt P7
# end it leaves exactly 66 nt for the inline region (148 - 58 - 24), equal to the
# read length.  This is a consistency check on the inferred end, not a derivation.  Keep this arithmetic beside construction so a future adapter
# revision cannot silently turn the labelled 148-bp molecule into a different length.
OLINK_PRODUCT_BP = 148
OLINK_READ_CYCLES = 66
OLINK_P5_TO_RD1_LINKER = il.TRUSEQ_P5_FULL[
    len(OLINK_P5_ADAPTER):-len(il.TRUSEQ_READ1)]
if not OLINK_P5_TO_RD1_LINKER:
    raise ValueError("canonical Olink P5/Rd1SP end has no intervening sequence")
OLINK_INLINE_BP = OLINK_PRODUCT_BP - len(il.TRUSEQ_P5_FULL) - len(OLINK_P7_ADAPTER)
if OLINK_INLINE_BP != OLINK_READ_CYCLES:
    raise ValueError("published Olink product length and Read 1 length are inconsistent")


# PCR1/PCR2 common forward primer.  The patent states the primer comprises SEQ ID 1 and
# the final library starts with P5, so SEQ ID 1 is the primer's 5' end.  The rest of the
# primer is INFERRED as Illumina's standard PE PCR Primer 1.0 continuation through Rd1SP
# (the same inferred 58-nt end drawn on the library); Olink does not print it.
COMMON_FORWARD_PRIMER = Construct([
    Segment("P5 portion (patent SEQ ID 1)", OLINK_P5_ADAPTER, "p5"),
    Segment("Illumina PE PCR Primer 1.0 continuation through Rd1SP (inferred)",
            il.TRUSEQ_P5_FULL[len(OLINK_P5_ADAPTER):], "r1", inferred=True),
], name="common forward primer (P5 portion printed; continuation inferred)")
# PCR2 reverse primers: the patent prints the 24-nt P7 portion (SEQ ID 2) and says each
# primer adds a sample-index barcode.  Olink does not publish the index sequences or the
# 3' region that anneals to the common reverse probe sequence.
SAMPLE_INDEX_REVERSE_PRIMER = Construct([
    Segment("P7 portion (patent SEQ ID 2)", OLINK_P7_ADAPTER, "p7"),
    role("sample index; Olink does not publish the 96 index sequences", tag="cbc",
         molecular_feature=OLINK_SAMPLE),
    role("3′ region annealing to the common reverse probe sequence; not printed by Olink"),
], name="sample-indexed P7 reverse primer")
PCR_PRIMER_EXCEPTIONS = {
    "pcr1": ("Olink's article, its four supplements and patent WO2021191442A1 do not print the "
             "universal PCR1 reverse primer or the common reverse probe region it anneals to; the "
             "forward primer carries the patent's SEQ ID 1 P5 portion with an inferred Illumina "
             "continuation."),
    "pcr2": ("The patent prints only the 24-nt P7 portion (SEQ ID 2) of the 96 sample-indexed "
             "reverse primers; Olink does not publish their index or common-region annealing bases. "
             "The forward primer is the PCR1 forward species."),
}


def preindex_parts():
    """The reporter has both assay barcodes before a sample index is introduced."""
    return (
        Segment("P5 portion (patent SEQ ID 1)", OLINK_P5_ADAPTER, "p5"),
        role("Read 1 primer-binding region", tag="r1"),
        role("forward assay barcode", tag="cbc", molecular_feature=OLINK_FBC),
        role("copied probe-arm junction"),
        role("reverse assay barcode", tag="cbc", molecular_feature=OLINK_RBC),
        role("common reverse-side amplification region"),
    )


def reporter_precursor() -> Scene:
    scene = molecule("extended reporter before PCR1", preindex_parts())
    scene.mark("molecule", "P5 portion (patent SEQ ID 1)",
               "Common forward end; a complementary copy supplies a primer template")
    scene.mark("molecule", "common reverse-side amplification region",
               "PCR1 reverse primer targets the common region of the connected oligo")
    return scene


def pcr1_duplex(reporter: Scene) -> Scene:
    parts = reporter.strands["molecule"].segs
    scene = Scene.duplex(parts, label="PCR1 product before sample indexing",
                         unpaired=tuple(part.name + "'" for part in parts if part.is_role_token()))
    scene.mark("bottom", "P5 portion (patent SEQ ID 1)'",
               "Common forward area reused in PCR2")
    scene.mark("top", "common reverse-side amplification region",
               "Reverse-side target area for the sample-indexed primer")
    return scene

OLINK_LIBRARY = Construct([
    Segment("P5 adapter (patent SEQ ID 1)", OLINK_P5_ADAPTER, "p5"),
    # Neither Olink original prints the bases after SEQ ID 1: the linker and Rd1SP are
    # inferred as the standard Illumina TruSeq P5 end, consistent with (not determined
    # by) the 148-bp/66-cycle arithmetic above.
    Segment("canonical Illumina sequence between P5 and Rd1SP",
            OLINK_P5_TO_RD1_LINKER, "p5", inferred=True),
    Segment("Read 1 sequencing-primer site", il.TRUSEQ_READ1, "r1", inferred=True),
    role("forward assay barcode", tag="cbc", molecular_feature=OLINK_FBC),
    role("probe-arm hybridization junction"),
    role("reverse assay barcode", tag="cbc", molecular_feature=OLINK_RBC),
    role("inline sample index", tag="cbc", molecular_feature=OLINK_SAMPLE),
    Segment("P7 reverse complement (patent SEQ ID 2)",
            revcomp(OLINK_P7_ADAPTER), "p7"),
], name="148-bp Olink Explore PEA library")
OLINK_SEQ_PRIMERS = (sp.TRUSEQ["R1"],)


def _olink_graph(source: str) -> ProtocolGraph:
    g = ProtocolGraph("Olink Explore / NGS-PEA", authority=source)
    sample = g.input("sample", "plasma sample, undiluted or diluted 1:10, 1:100 or 1:1000",
                     MaterialKind.BIOLOGICAL,
                     state=molecule("sample", (role("target proteins"),)), primary=True)
    antibodies = g.input("antibody_probes", "matched antibody probe pair",
                         MaterialKind.SELECTION)
    probe_oligos = g.input("probe_oligos", "conjugated forward and reverse PEA oligos",
                           MaterialKind.OLIGO)
    forward = g.product("bound_forward", "Target-bound forward antibody and probe oligo",
                        MaterialKind.MOLECULAR, state=molecule("forward probe", (
                            role("forward probe oligo with assay barcode",
                                 molecular_feature=OLINK_FBC),)))
    reverse = g.product("bound_reverse", "Target-bound reverse antibody and probe oligo",
                        MaterialKind.MOLECULAR, state=molecule("reverse probe", (
                            role("reverse probe oligo with assay barcode",
                                 molecular_feature=OLINK_RBC),)))
    unbound = g.product("unbound_probes", "Free or non-proximal probes in the same well",
                        MaterialKind.MOLECULAR, inferred=True)
    incubation = g.input("immuno_incubation",
                         "Block incubation mixture and plasma sample", MaterialKind.CONDITION)
    g.react("bind", "Bind matched oligo-antibody probes to the same protein",
            StepKind.BINDING,
            ((sample, InputRole.TEMPLATE), (antibodies, InputRole.SELECTION),
             (probe_oligos, InputRole.STRUCTURAL), (incubation, InputRole.CONDITION)),
            (forward, reverse, unbound))
    apposed = Scene()
    for key, probe in (("forward", forward), ("reverse", reverse)):
        apposed.strand(key, probe.state.strands["molecule"].segs, label=probe.label)
    apposed.note("forward", "Apposed probe arms hybridize; Olink does not publish the hybridization-arm sequences.")
    bound = g.product("bound_pair", "Hybridization of the two target-bound probe arms",
                      MaterialKind.MOLECULAR, state=apposed)
    g.react("hybridize_probes", "Bring the forward and reverse probe arms into register",
            StepKind.HYBRIDIZATION, ((forward, InputRole.TEMPLATE), (reverse, InputRole.TEMPLATE)),
            (bound,), changes_molecule=False)

    # The source adds a single mixture before extension and the subsequent PCR1 cycles.
    pcr1_mix = g.input("pcr1_mix", "Combined Olink PCR1 mix", MaterialKind.MOLECULAR)
    polymerase = g.product("extension_polymerase", "Polymerase in the Olink PCR1 mix",
                           MaterialKind.CATALYST)
    pcr1_f = g.product("pcr1_f", "Common forward primer: P5 portion (patent SEQ ID 1) + inferred Illumina continuation",
                         MaterialKind.OLIGO, state=COMMON_FORWARD_PRIMER, inferred=True)
    pcr1_r = g.product("pcr1_r", "Universal PCR1 reverse primer (sequence not published by Olink)", MaterialKind.OLIGO)
    components = g.product("pcr1_components", "PCR1 solution, enhancer and water in the same mix",
                           MaterialKind.MOLECULAR)
    g.react("pcr1_mix_inventory", "Identify co-present PCR1 mix contributions",
            StepKind.GENERIC, ((pcr1_mix, InputRole.TEMPLATE),),
            (polymerase, pcr1_f, pcr1_r, components), changes_molecule=False, source=source)
    reporter = g.product("reporter", "Proximity-extension reporter",
                         MaterialKind.MOLECULAR, state=reporter_precursor())
    carried_f = g.product("pcr1_carried_f", "Forward primer already present in the PCR1 reaction",
                          MaterialKind.OLIGO, state=COMMON_FORWARD_PRIMER, inferred=True)
    carried_r = g.product("pcr1_carried_r", "Reverse primer already present in the PCR1 reaction",
                          MaterialKind.OLIGO)
    carried_pol = g.product("pcr1_carried_polymerase", "PCR1 enzyme already present after extension",
                            MaterialKind.CATALYST)
    carried_components = g.product("pcr1_carried_components", components.label, components.kind)
    background = g.product("extension_background", "Possible free or nonproductive probe material",
                           MaterialKind.MOLECULAR, inferred=True)
    g.react("extend", "Extend across the hybridized probe arms",
            StepKind.EXTENSION,
            ((bound, InputRole.TEMPLATE), (unbound, InputRole.TEMPLATE),
             (pcr1_f, InputRole.STRUCTURAL), (pcr1_r, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST), (components, InputRole.STRUCTURAL)),
            (reporter, carried_f, carried_r, carried_pol, carried_components, background))

    preamp = g.product("preamp", "25-cycle preamplified PEA reporters",
                       MaterialKind.MOLECULAR, state=pcr1_duplex(reporter.state))
    residual = g.product("pcr1_background", "Nonproductive probe material after PCR1",
                         MaterialKind.MOLECULAR, inferred=True)
    g.react("pcr1", "Preamplify every extended reporter with universal primers",
            StepKind.PCR,
            ((reporter, InputRole.TEMPLATE), (background, InputRole.TEMPLATE),
             (carried_f, InputRole.STRUCTURAL), (carried_r, InputRole.STRUCTURAL),
             (carried_pol, InputRole.CATALYST), (carried_components, InputRole.STRUCTURAL)),
            (preamp, residual), geometry=PCRGeometry.unavailable(
                reporter.state, reason="The original specifies the common forward and reverse regions. "
                                       "The first template is the retained proximity-extension reporter amid background probes. "
                                       "The patent P5 fragment does not establish a complete PCR1 footprint."),
            source=source)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             "Later recovery of this probe population is unassigned."))

    pool_rule = g.input("block_pooling", "equal-volume abundance-block pooling rule",
                        MaterialKind.CONDITION)
    pooled = g.product("pooled_preamp", "sample-level pool of four abundance blocks",
                       MaterialKind.MOLECULAR, state=preamp.state)
    block_peers = g.input("other_block_products", "Independent PCR1 products from the other blocks",
                          MaterialKind.MOLECULAR, source=source)
    g.react("pool_blocks", "Pool PCR1 products from abundance blocks A–D",
            StepKind.POOL,
            ((preamp, InputRole.TEMPLATE), (block_peers, InputRole.TEMPLATE),
             (pool_rule, InputRole.CONDITION)), (pooled,),
            changes_molecule=False)

    pcr2_source = "Published Olink Explore Methods and Results, PCR2 (PMC8633680 lines 168 and 248)"
    dilution = g.input("pcr2_dilution", "Dilution of the sample-level PCR1 pool",
                       MaterialKind.CONDITION, source=pcr2_source)
    diluted = g.product("diluted_preamp", "Diluted pool of PCR1 reporters entering PCR2",
                        MaterialKind.MOLECULAR, state=pooled.state)
    g.react("dilute_pcr2_input", "Dilute the combined PCR1 pool before indexing",
            StepKind.GENERIC, ((pooled, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
            (diluted,), changes_molecule=False, source=pcr2_source)
    pcr2_f = g.input("pcr2_f", "PCR2 forward primer (same species as PCR1)",
                     MaterialKind.OLIGO, state=COMMON_FORWARD_PRIMER, inferred=True)
    pcr2_r = g.input("pcr2_r", "sample-indexed P7 reverse primer (P7 portion patent SEQ ID 2)", MaterialKind.OLIGO,
                     state=SAMPLE_INDEX_REVERSE_PRIMER)
    pcr2_mix = g.input("pcr2_mix", "Olink PCR2 solution and enzyme supplied in the reaction mix",
                       MaterialKind.MOLECULAR, source=pcr2_source)
    pcr2_enzyme = g.product("pcr2_enzyme", "Enzyme component of the Olink PCR2 mix",
                            MaterialKind.CATALYST)
    pcr2_solution = g.product("pcr2_solution", "PCR2 solution in the same reaction mix",
                              MaterialKind.CONDITION)
    g.react("identify_pcr2_mix", "Identify components of the PCR2 mix",
            StepKind.GENERIC, ((pcr2_mix, InputRole.TEMPLATE),), (pcr2_enzyme, pcr2_solution),
            changes_molecule=False, source=pcr2_source)
    g.declare_reviewed_scope((dilution.id, "dilute_pcr2_input", pcr2_mix.id, "identify_pcr2_mix"),
                             pcr2_source)
    library = g.product("library", "148-bp PCR2 amplicons of one sample",
                        MaterialKind.MOLECULAR, state=OLINK_LIBRARY)
    g.react("pcr2", "Add the inline sample index and P7 end in ten PCR cycles",
            StepKind.PCR,
            ((diluted, InputRole.TEMPLATE), (pcr2_f, InputRole.STRUCTURAL),
             (pcr2_r, InputRole.STRUCTURAL), (pcr2_enzyme, InputRole.CATALYST),
             (pcr2_solution, InputRole.CONDITION)),
            (library,), geometry=PCRGeometry.unavailable(
                diluted.state, reason="The diluted PCR1 reporter pool is the input. PCR2 uses the same forward "
                                     "primer species and a separate index/P7 reverse primer. "
                                     "Exact annealing boundaries and full primer bodies remain open."),
            source=source)
    panel_rule = g.input("panel_pooling", "pool all PCR2 samples of one panel (epMotion)",
                         MaterialKind.CONDITION)
    panel_pool = g.product("panel_pool", "unpurified panel library pool",
                           MaterialKind.MOLECULAR, state=library.state)
    indexed_peers = g.input("other_indexed_samples", "Independent indexed PCR2 products from the other samples",
                            MaterialKind.MOLECULAR, source=source)
    g.react("pool_panel", "Pool every PCR2 sample of a panel into one of four libraries",
            StepKind.POOL,
            ((library, InputRole.TEMPLATE), (indexed_peers, InputRole.TEMPLATE),
             (panel_rule, InputRole.CONDITION)), (panel_pool,),
            changes_molecule=False)
    # JATS line 172: 50 ul unpurified library with 80 ul AMPure XP beads, eluted in 50 ul.
    ampure = g.input("ampure", "AMPure XP beads, 80 µl per 50 µl library",
                     MaterialKind.SELECTION)
    purified = g.product("purified_library", "bead-purified 148-bp Olink Explore library",
                         MaterialKind.LIBRARY, state=panel_pool.state)
    bead_waste = g.product("bead_supernatant",
                           "primers, primer dimers, dNTPs and other unbound contaminants",
                           MaterialKind.WASTE)
    g.react("bead_cleanup", "Purify each panel library with AMPure XP beads",
            StepKind.CLEANUP,
            ((panel_pool, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
            (purified, bead_waste))
    g.discard(bead_waste, "Removed in the bead supernatant before sequencing.")
    run_source = "Wik et al. 2021, Bead Purification and Sample QC; NGS (PMC8633680 JATS lines 172, 176)"
    bioanalyzer = g.input("bioanalyzer", "Bioanalyzer High Sensitivity DNA sizing", MaterialKind.CONDITION)
    measured = g.product("measured_library", "Panel library sizing assay", MaterialKind.QC)
    retained = g.product("retained_library", "Panel library retained for loading",
                         MaterialKind.LIBRARY, state=purified.state)
    g.react("library_qc", "Check the purified library size on a separate analytical portion",
            StepKind.SPLIT, ((purified, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
            (retained, measured), changes_molecule=False, source=run_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, "Analytical sizing is separate from loading."))
    phix = g.input("phix", "Independent PhiX Control v3 library", MaterialKind.MOLECULAR)
    loading_view = Scene.duplex(
        list(retained.state), label="Representative sample library before denaturation",
        unpaired=tuple(part.name + "'" for part in retained.state if part.is_role_token()),
    )
    loading_view.strand("phix", [role("independent PhiX library molecules")],
                        label="Independent PhiX control")
    loaded = g.product("loaded_library", "Pre-denaturation Olink panel library and PhiX mixture",
                       MaterialKind.LIBRARY, state=loading_view)
    g.react("prepare_loading", "Mix the retained panel library with independent PhiX",
            StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (phix, InputRole.SPIKE_IN)),
            (loaded,), changes_molecule=False, source=run_source)
    g.sequence(loaded, SequencingPlan(
        retained.state, OLINK_SEQ_PRIMERS, ("Read 1",), {"Read 1": OLINK_READ_CYCLES},
        {"Read 1": "extract_and_demultiplex"}))
    g.declare_reviewed_scope(("bioanalyzer", "measured_library", "retained_library", "library_qc",
                              "phix", "loaded_library", "prepare_loading"), run_source)
    g.declare_reviewed_scope((
        "sample", "antibody_probes", "probe_oligos", "bind", "hybridize_probes",
        "pcr1_mix", "pcr1_mix_inventory", "extend",
        "pcr1", "block_pooling", "other_block_products", "pool_blocks", "pcr2_f", "pcr2_r",
        "pcr2_enzyme", "pcr2", "library", "immuno_incubation", "panel_pooling",
        "panel_pool", "other_indexed_samples", "pool_panel", "ampure", "purified_library", "bead_supernatant",
        "bead_cleanup", "unbound_probes"), source)
    g.annotate(SourceDiscrepancy(
        "pcr1", "Wording of the common forward-primer identity differs",
        (SourceClaim("Wik et al. 2021, Experimental Procedures, PCR Amplification "
                     "(PMC8633680 JATS line 168)",
                     "forward PCR1 primer \"complementary to Illumina's P5 adapter sequence\""),
         SourceClaim("Olink patent WO2021191442A1, worked PCR1/PCR2 example "
                     "(Google Patents text lines 4135–4171)",
                     "forward common primer \"comprises the Illumina P5 sequencing adapter "
                     "sequence (SEQ ID NO: 1)\"")),
        "The model gives the forward primer the P5 sense sequence, as the patent states "
        "and as the article's probe design requires (the forward probe itself carries P5 "
        "and Rd1SP).",
        "Both statements come from Olink originals; the article also calls the reverse "
        "primer \"complementary\" to a common probe sequence, suggesting loose wording.",
        "Neither source prints the complete forward primer. The model draws the patent's "
        "20-nt P5 portion at its 5' end and infers the continuation through Rd1SP from "
        "Illumina's standard PE PCR Primer 1.0; a shorter Olink primer would not change the library."))
    return g.require_publishable()




source = ('<a href="https://doi.org/10.1016/j.mcpro.2021.100168">'
          'Wik et al., <i>Molecular &amp; Cellular Proteomics</i> (2021)</a>.')
spec = SimpleNamespace(
    TITLE="Olink Explore — proximity extension assay with NGS readout",
    NOTES="01_olink-explore.html", SOURCE=source,
    SUMMARY=("Matched antibody–oligo pairs co-bind a protein, hybridize in "
             "proximity and template polymerase extension. Two PCR stages retain "
             "the paired assay barcodes and add an inline sample index for counting."),
    CAVEAT=("Olink publishes the 148-bp element order and run layout. Complete "
            "probe, assay-barcode, hybridization-arm, sample-index and PCR-primer "
            "sequences remain unverified in the source audit. Only the Illumina "
            "end is rendered base by base: the 20-nt P5 and 24-nt P7 portions are "
            "printed in Olink's patent, while the linker and Rd1SP bases following P5 "
            "are INFERRED as the standard Illumina TruSeq P5 end (consistent with the "
            "published 148-bp length and 66-cycle read, but not printed by Olink). The "
            "other regions remain structured roles. The PCR1 view shows the extended reporter; "
            "the PCR2 view shows its preamplified duplex before the P7 and sample-index addition."),
    TOPOLOGY_PANELS=ProximityExtensionTopology().panels(),
    oligos=lambda: (), FINAL_LIBRARY=OLINK_LIBRARY,
    FINAL_CAPTION=("INFERRED — linker and Rd1SP bases taken from Illumina's standard "
                   "P5 end, not printed by Olink; the 66-nt inline length follows from that "
                   "inferred 58-nt end. Published 148-bp element order: P5, the "
                   "Read 1 site, a proprietary inline region containing both "
                   "assay barcodes, the copied probe junction and sample index, then "
                   "P7."),
    SEQ_PRIMERS=OLINK_SEQ_PRIMERS, ACQUIRED_ROLES=("Read 1",),
    READ_LENGTHS={"Read 1": OLINK_READ_CYCLES},
    READ_USES={"Read 1": "extract_and_demultiplex"},
    SHOW_READ_CONTENT=False,
    READ_SPECS=(sp.read_spec(
        "Read 1", OLINK_READ_CYCLES,
        "forward assay barcode + reverse assay barcode + inline sample index",
        "extract_and_demultiplex"),),
    SEQUENCING_INTRO=("A Read 1 primer binds the published Rd1SP site (bases inferred "
                      "as Illumina's standard Read 1 site). "
                      "The NovaSeq 6000 S1 run acquires a 66-cycle Read 1 covering all three "
                      "inline identifiers. The bead-purified panel libraries receive an "
                      "independent PhiX control before denaturation and loading. Individual barcode lengths "
                      "and first and last base positions remain unassigned. The paired diagram shows "
                      "the sample library before denaturation."))


def protocol_graph() -> ProtocolGraph:
    return _olink_graph(source)

spec.protocol_graph = protocol_graph
globals().update(vars(spec))
