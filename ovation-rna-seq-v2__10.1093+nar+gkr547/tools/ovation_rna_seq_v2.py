"""Source-backed models for named isothermal-amplification sequencing protocols."""
from __future__ import annotations

from copy import deepcopy

from chemdraw import Construct, Scene, Segment, complement_segments, feature
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (DetailView, Disposition, Terminal, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import molecule, role


HISTORICAL_GUIDE = (
    "NuGEN Ovation RNA-Seq System 7100-08, M01139 v2 (2009), "
    "§ I.B and §§ IV.F–K. The study lot is unassigned."
)
COVARIS_SOURCE = ("Covaris S-series User Manual for S1 and S2, 010025-D (October 2008), "
                  "§3.4.2, printed pp. 13–15. The study does not identify its manual revision.")

# The unindexed paired-end comparator named in the guide's Appendix F.
# O’Geen et al. (2011), §2.8, p. 270, doi:10.1007/978-1-61779-316-5_20.
REFERENCE_PE_PHOSPHORYLATED = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"
REFERENCE_PE_DT_PARTNER = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
REFERENCE_PE_STEM_LENGTH = 13

PCR_PRIMER_EXCEPTIONS = {
    "library_pcr": (
        "Tariq et al., Library preparation for cDNA, gives 15 cycles and names NEB "
        "preparation reagents. The study leaves both PCR primer orders unassigned. "
        "The contemporaneous NEB reagent sets do not identify their oligo stock."
    ),
}


def _duplex(name):
    return Scene.duplex([Segment(name, "X" * 24, placeholder=True)], label=name)


def _population(*names):
    sc = Scene()
    for i, name in enumerate(names):
        sc.strand("component_" + str(i), [role(name)], label=name)
    return sc


def _first_strand_poly_a_view():
    """Display a window of the reported poly(dT) class on an mRNA tail."""
    transcript = Segment("unassigned mRNA body", "X" * 24, placeholder=True)
    tail = Segment("window into RNA poly(A) tail", "AAAAAA")
    copied = Segment("copied cDNA body", "X" * 24, placeholder=True)
    primer = Segment("window into primer poly(dT) tract", "TTTTTT")
    rna_region = Segment("chimeric primer 5′ RNA region", "X" * 10, placeholder=True,
                         note="Schematic width. The RNA sequence and length are unassigned.")
    sc = Scene()
    sc.strand("rna", [transcript, tail], label="mRNA, poly(A)-primed class")
    sc.anneal("cdna", [rna_region, primer, copied],
              to="rna", pair=(primer.name, tail.name), label="First-strand cDNA")
    sc.note("rna", "The A/T window shows pairing only. Total tail and primer-tract lengths "
                   "are unassigned. Random-hexamer-primed products are a separate class.")
    return sc


def _tailed(blunt):
    body, = blunt.strands["top"].segs
    bottom, = blunt.strands["bottom"].segs
    sc = Scene()
    sc.strand("top", [body, Segment("top 3-prime dA", "A")])
    sc.anneal("bottom", [bottom, Segment("bottom 3-prime dA", "A")],
              to="top", pair=(bottom.name, body.name))
    sc.overhang("top", "top 3-prime dA", polarity="3-prime", owner="substrate")
    sc.overhang("bottom", "bottom 3-prime dA", polarity="3-prime", owner="substrate")
    return sc


def _conditional_adapter_contact(substrate):
    scene = deepcopy(substrate)
    stem_start = -(REFERENCE_PE_STEM_LENGTH + 1)
    arm = Segment("reference adapter 5′ arm", REFERENCE_PE_DT_PARTNER[:stem_start])
    core = Segment("reference adapter stem", REFERENCE_PE_DT_PARTNER[stem_start:-1])
    adapter = Segment("reference adapter dT", REFERENCE_PE_DT_PARTNER[-1:])
    opposite_core = Segment("reference donor stem", REFERENCE_PE_PHOSPHORYLATED[:REFERENCE_PE_STEM_LENGTH])
    opposite_arm = Segment("reference donor 3′ arm", REFERENCE_PE_PHOSPHORYLATED[REFERENCE_PE_STEM_LENGTH:])
    scene.anneal("reference adapter", [arm, core, adapter], to="top",
                 pair=(adapter.name, "top 3-prime dA"), unpaired=(arm.name,),
                 label="PE-102-1003 reference dT strand")
    scene.anneal("reference adapter donor", [opposite_core, opposite_arm],
                 to="reference adapter", pair=(opposite_core.name, core.name),
                 unpaired=(opposite_arm.name,), mod5="P",
                 label="PE-102-1003 reference 5′-phosphorylated strand")
    scene.overhang("reference adapter", adapter.name, polarity="3-prime", owner="adapter",
                   text="Reference 3′ dT pairs to cDNA 3′ dA")
    return scene


OVATION_LIBRARY = Construct([
    role("native barcoded adapter region: placement unassigned", inferred=True,
         molecular_feature=feature("ovation_sample_barcode", "sample_index", "unknown",
             note="Bar-coded adapter is source-positive; represented region does not assign physical side, barcode width or read.")),
    role("fragment of Ribo-SPIA amplified cDNA"),
    role("opposite native adapter end: architecture unassigned", inferred=True)
], name="Ovation-derived Illumina library")

def _ovation_graph(source: str) -> ProtocolGraph:
    g = ProtocolGraph("Ovation RNA-Seq System / Ribo-SPIA", authority=source)
    rna = g.input("rna", "50 ng total RNA from mouse testis", MaterialKind.BIOLOGICAL,
                  state=molecule("total RNA", (role("RNA transcript"),)), primary=True)
    first_primer = g.input(
        "first_primer", "random-hexamer and poly-T chimeric first-strand primer mix",
        MaterialKind.OLIGO, inferred=True,
        source=source + " (Introduction and Methods name the primer classes; full oligo orders remain open)")
    rt = g.input("reverse_transcriptase", "reverse transcriptase", MaterialKind.CATALYST)
    first = g.product("first_strand", "first-strand cDNA/RNA hybrid",
                      MaterialKind.MOLECULAR,
                      state=_first_strand_poly_a_view())
    g.react("first_strand_rt", "A chimeric primer leaves a 5′ RNA region on first-strand cDNA",
            StepKind.REVERSE_TRANSCRIPTION,
            ((rna, InputRole.TEMPLATE), (first_primer, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST)), (first,))
    heat = g.input("template_heating", "heating step that partially degrades the RNA template",
                   MaterialKind.CONDITION)
    polymerase = g.input("dna_polymerase", "DNA polymerase (not named in the paper)",
                         MaterialKind.CATALYST)
    second_strand = Scene.duplex(first.state.strands["cdna"].segs,
                                 label="INFERRED — cDNA duplex with a terminal RNA/DNA region")
    duplex = g.product("cdna_duplex", "double-stranded cDNA with a DNA/RNA heteroduplex end",
                       MaterialKind.MOLECULAR, state=second_strand, inferred=True)
    heat_products = g.product("heat_rna_fragments", "RNA products of partial heat degradation",
                              MaterialKind.MOLECULAR,
                              state=_population("partially degraded RNA products"))
    g.react("second_strand", "The second DNA strand pairs through the primer-derived RNA region",
            StepKind.EXTENSION,
            ((first, InputRole.TEMPLATE), (heat, InputRole.CONDITION),
             (polymerase, InputRole.CATALYST)), (duplex, heat_products))
    rnaclean = g.input("rnaclean_xp", "Agencourt RNAClean XP beads", MaterialKind.SELECTION)
    purified = g.product("purified_duplex", "bead-purified double-stranded cDNA retained on RNAClean beads",
                         MaterialKind.MOLECULAR, state=duplex.state)
    bead_waste = g.product("rnaclean_supernatant", "RNAClean XP supernatant and washes",
                           MaterialKind.WASTE)
    g.react("purify_duplex", "RNAClean beads retain the duplex cDNA",
            StepKind.CLEANUP,
            ((duplex, InputRole.TEMPLATE), (heat_products, InputRole.TEMPLATE),
             (rnaclean, InputRole.SELECTION)),
            (purified, bead_waste))
    g.discard(bead_waste, "Bead-cleanup supernatant and washes. Partition of individual heat products remains unassigned.")
    guide = HISTORICAL_GUIDE
    spia_primer = g.input("spia_primer", "SPIA primer", MaterialKind.OLIGO,
                          inferred=True, source=source + " (primer bases not printed)")
    spia_buffer = g.input("spia_buffer", "Reference SPIA buffer and master-mix addition",
                          MaterialKind.CONDITION, inferred=True, source=guide)
    eluate = g.product("spia_eluted_template", "cDNA eluted into the SPIA mix with beads still present",
                       MaterialKind.MOLECULAR, state=duplex.state, inferred=True)
    g.react("release_spia_template", "INFERRED — Release cDNA from RNAClean beads into the SPIA mix",
            StepKind.EXTRACTION, ((purified, InputRole.TEMPLATE), (spia_buffer, InputRole.CONDITION)),
            (eluate,), source=guide)
    rnase_h = g.input("rnase_h", "RNase H activity of the SPIA mixture", MaterialKind.CATALYST)
    spia_polymerase = g.input("spia_polymerase", "Strand-displacing polymerase for SPIA",
                              MaterialKind.CATALYST)
    first_cdna = first.state.strands["cdna"].segs
    poly_t, copied_body = first_cdna[1:]
    priming_site = role("SPIA primer-derived region", inferred=True)
    amplified_view = _population("residual SPIA templates", "RNA hydrolysis products")
    amplified_view.strand("copy", [priming_site, poly_t, copied_body],
                          label="Displaced antisense cDNA, poly(dT)-primed class")
    amplified = g.product("spia_cdna", "Linearly amplified cDNA with beads and reaction companions",
                          MaterialKind.MOLECULAR, state=amplified_view)

    g.react("spia", "RNase H exposes sites for SPIA priming and strand displacement",
            StepKind.EXTENSION,
            ((eluate, InputRole.TEMPLATE), (spia_primer, InputRole.STRUCTURAL),
             (rnase_h, InputRole.CATALYST), (spia_polymerase, InputRole.CATALYST)), (amplified,))
    spia_heat = g.input("spia_final_heat", "Guide-reference 95 °C for five minutes, then cool to 4 °C",
                       MaterialKind.CONDITION, source=guide)
    stopped = g.product("spia_heat_finished", "Amplified cDNA mixture after heating and cooling",
                        MaterialKind.MOLECULAR, state=amplified.state, inferred=True)
    g.react("finish_spia_heating", "INFERRED — heat and cool the amplified cDNA before magnetic clearing",
            StepKind.THERMAL_TREATMENT, ((amplified, InputRole.TEMPLATE), (spia_heat, InputRole.CONDITION)),
            (stopped,), changes_molecule=False, source=guide)
    recovered_view = Scene()
    recovered_view.strand("copy", amplified_view.strands["copy"].segs,
                          label="Collected soluble antisense cDNA")
    recovered_view.note("copy", "Other soluble reaction components remain unassigned.")
    recovered = g.product("recovered_spia_cdna", "Cleared supernatant containing amplified cDNA",
                          MaterialKind.MOLECULAR, state=recovered_view, inferred=True)
    residual = g.product("spia_residual_beads", "Beads outside the recovered cDNA supernatant",
                         MaterialKind.WASTE, inferred=True, source=guide)
    g.react("recover_spia_cdna", "INFERRED — Transfer the SPIA cDNA supernatant after magnetic clearing",
            StepKind.CLEANUP, ((stopped, InputRole.TEMPLATE),), (recovered, residual),
            source=guide)
    g.discard(residual, "The guide permits discarding the beads after the cleared supernatant is transferred.")
    hexamers = g.input("second_strand_hexamers", "random hexamers for linear second-strand amplification",
                       MaterialKind.OLIGO, inferred=True,
                       source=source + " (primer class named; bases and modifications not printed)")
    e1_anneal = g.input("post_spia_e1_anneal", "Guide-reference E1 priming program, 98 °C then 4 °C",
                       MaterialKind.CONDITION, source=guide)
    # The source identifies random priming. This interior window shows one possible
    # binding site with no assignment of the copied sequence or site coordinates.
    primer_window = Segment("representative random primer", "X" * 6, placeholder=True)
    interior_window = Segment("one variable priming site", "X" * 6, placeholder=True)
    upstream_window = Segment("cDNA toward the template 5′ side", "X" * 12, placeholder=True)
    downstream_flank = Segment("cDNA beyond the primer toward the template 3′ side", "X" * 6,
                               placeholder=True)
    template = [priming_site, poly_t, upstream_window, interior_window, downstream_flank]
    primed_view = Scene()
    primed_view.strand("copy", template, label="SPIA antisense cDNA")
    primed_view.anneal("random primer", [primer_window], to="copy",
                       pair=(primer_window.name, interior_window.name),
                       label="Random primer, variable site")
    primed = g.product("primed_spia_cdna", "Randomly primed SPIA cDNA",
                       MaterialKind.MOLECULAR, state=primed_view, inferred=True)
    g.react("prime_spia_cdna", "INFERRED — Random primers bind the recovered antisense cDNA",
            StepKind.HYBRIDIZATION, ((recovered, InputRole.TEMPLATE), (hexamers, InputRole.STRUCTURAL),
                                    (e1_anneal, InputRole.CONDITION)),
            (primed,), source=guide)
    e2_buffer = g.input("post_spia_e2_buffer", "Guide-reference Post-SPIA Modification II buffer mix E2",
                        MaterialKind.CONDITION, source=guide)
    e3_enzyme = g.input("post_spia_e3_enzyme", "Guide-reference Post-SPIA Modification II enzyme mix E3",
                        MaterialKind.CATALYST, inferred=True, source=guide)
    extended_view = Scene()
    extended_view.strand("copy", template, label="SPIA antisense cDNA")
    extended_view.anneal("extended cDNA", [primer_window, *complement_segments([poly_t, upstream_window])],
                         to="copy", pair=(primer_window.name, interior_window.name),
                         label="Complementary cDNA extended from the random primer")
    extended_view.note("extended cDNA", "One illustrative priming event. The retained primer is the 5′ "
                       "start of the new strand. The copied tract and exact DNA ends vary.")
    ds_spia = g.product("ds_spia_cdna", "double-stranded amplified cDNA",
                        MaterialKind.MOLECULAR, state=extended_view, inferred=True)
    g.react("hexamer_second_strand", "Extension of random primers produces double-stranded cDNA",
            StepKind.EXTENSION,
            ((primed, InputRole.TEMPLATE), (e2_buffer, InputRole.CONDITION),
             (e3_enzyme, InputRole.CATALYST)), (ds_spia,), source=guide)
    spia_cleanup = g.input("spia_cleanup", "Guide-reference amplified-cDNA purification",
                           MaterialKind.SELECTION, inferred=True, source=guide)
    recovered_duplex = g.product("recovered_spia_duplex", "Double-stranded cDNA recovered for library construction",
                                 MaterialKind.MOLECULAR, state=ds_spia.state, inferred=True)
    cleanup_waste = g.product("spia_duplex_cleanup_waste", "Material excluded from the purified cDNA",
                              MaterialKind.WASTE, inferred=True)
    g.react("recover_spia_duplex", "INFERRED — purify the amplified cDNA before shearing",
            StepKind.CLEANUP, ((ds_spia, InputRole.TEMPLATE), (spia_cleanup, InputRole.SELECTION)),
            (recovered_duplex, cleanup_waste), changes_molecule=False, source=guide)
    g.discard(cleanup_waste, "Excluded by the guide-based cDNA purification. The study method and recoveries are unknown.")
    comparison_source = source + " Sensitivity analysis Results and Figure 4A."
    shear_input = g.product("shear_input", "Portion of the common cDNA sample for shearing",
                            MaterialKind.MOLECULAR, state=recovered_duplex.state, inferred=True)
    unsheared = g.product("unsheared_comparison_portion", "Unfragmented cDNA for the comparison preparations",
                          MaterialKind.MOLECULAR, state=recovered_duplex.state, inferred=True)
    g.react("allocate_shearing_comparison", "Allocate cDNA from the common 50-ng RNA preparation",
            StepKind.SPLIT, ((recovered_duplex, InputRole.TEMPLATE),), (shear_input, unsheared),
            changes_molecule=False, source=comparison_source,
            reason="The study reports a shared cDNA sample for all three preparations. Aliquot volumes are unassigned.")
    g.mark_terminal(Terminal(unsheared.id, Disposition.UNRESOLVED,
                             "Supplies the unsheared comparison and the unfragmented component of the mixed comparison."))
    shearing_source = f"{source} Library preparation for cDNA. {COVARIS_SOURCE}"
    shear = g.input("shear_condition", "Covaris S1 sonication, 5% duty cycle, intensity 3, "
                    "200 cycles per burst and 180 s total",
                    MaterialKind.CONDITION, source=shearing_source)
    fragmented = g.product("fragmented_cdna", "sheared amplified cDNA (100–360 bp)", MaterialKind.MOLECULAR,
                           state=_duplex("transcript-derived cDNA fragment"))
    g.react("fragment", "Shearing shortens the amplified cDNA",
            StepKind.FRAGMENTATION,
            ((shear_input, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (fragmented,),
            source=shearing_source)
    selected_sheared = g.product("selected_sheared_portion", "Sheared cDNA for the selected Illumina library",
                                 MaterialKind.MOLECULAR, state=fragmented.state, inferred=True)
    mixed_input = g.product("sheared_comparison_portion", "Fragmented cDNA contribution to the mixed comparison",
                            MaterialKind.MOLECULAR, state=fragmented.state, inferred=True)
    g.react("allocate_sheared_portion", "Keep the sheared-library input separate from the mixed comparison",
            StepKind.SPLIT, ((fragmented, InputRole.TEMPLATE),), (selected_sheared, mixed_input),
            changes_molecule=False, source=comparison_source,
            reason="The mixed comparator uses both cDNA forms. The point and amount of transfer are modeled at the material-class level.")
    g.mark_terminal(Terminal(mixed_input.id, Disposition.UNRESOLVED,
                             "The separate mixed comparison combines sheared and unsheared cDNA at equal concentrations."))
    g.declare_reviewed_scope(("allocate_shearing_comparison", "allocate_sheared_portion"), comparison_source)
    gel = g.input("agarose_gel", "2.5% agarose gel, 250–350 bp excision for Illumina",
                  MaterialKind.SELECTION)
    gel_slice = g.product("gel_cdna", "250–350 bp cDNA fragments excised in agarose",
                          MaterialKind.MOLECULAR, state=fragmented.state)
    gel_rest = g.product("gel_rejected", "cDNA outside the excised size range", MaterialKind.WASTE)
    g.react("size_select", "The Illumina branch retains 250–350 bp fragments", StepKind.SELECTION,
            ((selected_sheared, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (gel_slice, gel_rest))
    g.discard(gel_rest, "left in the gel outside the excised size range")
    automation_source = source + " Library preparation for cDNA (PMC3185437 JATS line 60)"
    gel_cleanup = g.input("gel_cleanup", "Manual gel purification; extraction method unassigned",
                          MaterialKind.SELECTION, source=automation_source)
    sized = g.product("sized_cdna", "250–350 bp cDNA recovered from the gel",
                      MaterialKind.MOLECULAR, state=gel_slice.state)
    gel_residue = g.product("gel_extraction_waste", "Agarose and material excluded from the recovered cDNA",
                            MaterialKind.WASTE)
    g.react("recover_gel_cdna", "Recover the selected fragments from the gel before end repair",
            StepKind.EXTRACTION, ((gel_slice, InputRole.TEMPLATE), (gel_cleanup, InputRole.SELECTION)),
            (sized, gel_residue), changes_molecule=False, source=automation_source)
    g.discard(gel_residue, "Material outside the retained cDNA fraction.")
    liquid_handler = g.input("library_liquid_handler", "NorDiag Magnatrix 8000 plus",
                             MaterialKind.CONDITION, source=automation_source)
    end_repair = g.input("end_repair_enzymes", "NEB library-kit end-repair enzymes",
                         MaterialKind.CATALYST, source=source + " (kit and enzyme mix not named)")
    blunt = g.product("blunt_cdna", "blunt-ended cDNA fragments", MaterialKind.MOLECULAR,
                      state=Scene.duplex(sized.state.strands["top"].segs,
                                         label="End-repaired transcript-derived cDNA"))
    g.react("end_repair", "End repair makes the cDNA fragments blunt", StepKind.END_REPAIR,
            ((sized, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST), (liquid_handler, InputRole.CONDITION)), (blunt,))
    tailing = g.input("da_tailing_enzyme", "NEB library-kit dA-tailing enzyme",
                      MaterialKind.CATALYST, source=source + " (kit and enzyme not named)")
    tailed = g.product("da_tailed_cdna", "dA-tailed cDNA fragments", MaterialKind.MOLECULAR,
                       state=_tailed(blunt.state))
    g.react("da_tail", "Both 3′ ends gain a dA for adapter ligation", StepKind.TAILING,
            ((blunt, InputRole.TEMPLATE), (tailing, InputRole.CATALYST), (liquid_handler, InputRole.CONDITION)), (tailed,))
    adapters = g.input("library_adapters", "platform-specific double-stranded bar-coded adapters",
                       MaterialKind.ADAPTER,
                       state=_duplex("Adapter paired region; stock and termini unassigned"),
                       source=source + " (kit reagents supplied by NEB; exact adapter stock unresolved)")
    ligase = g.input("adapter_ligase", "NEB library-kit ligase", MaterialKind.CATALYST,
                     source=source + " (kit and ligase not named)")
    insert, retained_tail = tailed.state.strands["top"].segs
    opposite, other_tail = tailed.state.strands["bottom"].segs
    ligated_view = Scene()
    ligated_view.strand("adapter-bearing DNA",
                        [OVATION_LIBRARY.segments[0], insert, retained_tail, OVATION_LIBRARY.segments[-1]],
                        label="Representative native ligation product")
    ligated_view.anneal("retained insert complement", [opposite, other_tail], to="adapter-bearing DNA",
                         pair=(opposite.name, insert.name), unpaired=(other_tail.name,))
    ligated_view.junction("adapter-bearing DNA", retained_tail.name, OVATION_LIBRARY.segments[-1].name,
                          "Carried cDNA 3′ dA at an unresolved native adapter boundary")
    ligated_view.note("adapter-bearing DNA", "The model retains both end-prep-derived dA bases "
                       "without assigning the opposing adapter strands, barcode position or sealed nicks.")
    ligated = g.product("adapter_ligated", "adapter-ligated cDNA fragments",
                        MaterialKind.MOLECULAR, state=ligated_view)
    g.react("ligate_adapters", "Barcoded adapters flank the cDNA insert", StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST), (liquid_handler, InputRole.CONDITION)), (ligated,),
            source=source + " Materials and methods, Library preparation for cDNA (PMC3185437 JATS line 60)",
            geometry=AdapterLigationGeometry.unavailable(
                "The study describes dA-tailed Illumina fragments and double-stranded bar-coded "
                "adapters ligated using NEB reagents. Kit and adapter stock identities remain open.",
                tailed.state, adapters.state))
    donor_window = _conditional_adapter_contact(tailed.state)
    g.annotate(DetailView(
        tailed.id, "Reference — historical unindexed adapter contact",
        "NuGEN 7100-08 Appendix F names the Illumina PE-102-1003 option. O’Geen et al. "
        "§2.8 prints its paired-end reference oligos. The 13-base stem positions the 3′ dT "
        "against the cDNA dA and the opposing 5′ phosphate at the junction. The study's "
        "barcoded stocks and contacts remain unassigned.",
        state=donor_window))
    arm, core, dt = donor_window.strands["reference adapter"].segs
    donor_stem, donor_arm = donor_window.strands["reference adapter donor"].segs
    conditional_product = Scene()
    conditional_product.strand("ligated reference", [insert, retained_tail, donor_stem, donor_arm],
                               label="Reference cDNA end with one modeled adapter seal")
    conditional_product.anneal("reference opposite", [arm, core, dt, opposite], to="ligated reference",
                               pair=(dt.name, retained_tail.name), unpaired=(arm.name,),
                               label="Opposing reference adapter and insert complement")
    conditional_product.junction("ligated reference", retained_tail.name, donor_stem.name,
                                 "Conditional insert 3′ dA to adapter 5′ phosphate seal")
    g.annotate(DetailView("ligate_adapters", "Reference — modeled unindexed adapter seal",
                          "The unindexed reference shows one possible 3′ dA to 5′ phosphate seal. "
                          "The study's barcoded adapter sequences and native seals remain unresolved.",
                          state=conditional_product))
    purification = g.input("ligation_purification", "automated post-reaction purification (method not named)",
                           MaterialKind.SELECTION)
    cleaned = g.product("purified_ligation", "purified adapter-ligated fragments", MaterialKind.MOLECULAR,
                        state=ligated.state)
    cleaned_waste = g.product("purification_waste", "Nonretained fraction from automated purification",
                              MaterialKind.WASTE)
    g.react("purify_ligation", "Purification retains the adapter-bearing fragments", StepKind.CLEANUP,
            ((ligated, InputRole.TEMPLATE), (purification, InputRole.SELECTION), (liquid_handler, InputRole.CONDITION)),
            (cleaned, cleaned_waste))
    g.discard(cleaned_waste, "The study reports automated purification and leaves the composition of the removed fraction open.")
    forward = g.input("pcr_forward", "library PCR forward primer", MaterialKind.OLIGO, inferred=True,
                      source=source + " (primer not named or printed)")
    reverse = g.input("pcr_reverse", "library PCR reverse primer", MaterialKind.OLIGO, inferred=True,
                      source=source + " (primer not named or printed)")
    pcr_polymerase = g.input("pcr_polymerase", "library PCR polymerase (not named)", MaterialKind.CATALYST)
    pcr_program = g.input("pcr_program", "Manual 15-cycle library amplification",
                          MaterialKind.CONDITION, source=source)
    amplified_view = deepcopy(cleaned.state)
    amplified_view.strands["adapter-bearing DNA"].label = "INFERRED — representative library PCR daughter"
    amplified_view.note("adapter-bearing DNA",
                        "The interior remains paired. The adapter-derived PCR endpoints and "
                        "copied barcode position remain unassigned.")
    amplified = g.product("amplified_library", "PCR-amplified adapter-bearing cDNA",
                          MaterialKind.MOLECULAR, state=amplified_view, inferred=True,
                          source=source + " (native adapter strands and index position unassigned)")
    g.react("library_pcr", "PCR copies the adapter-bearing library", StepKind.PCR,
            ((cleaned, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
             (reverse, InputRole.STRUCTURAL), (pcr_polymerase, InputRole.CATALYST),
             (pcr_program, InputRole.CONDITION)), (amplified,),
            geometry=PCRGeometry.unavailable(
                cleaned.state,
                reason="The representative PCR input retains the paired cDNA insert. The "
                       "Ovation library uses NEB preparation reagents. The study's named "
                       "TruSeq kit covers its comparison libraries. Exact historical "
                       "primer stock and native adapter contacts remain unresolved."))
    shearing_readout = source + " Library preparation for cDNA, Figure 4A and shearing comparison Results."
    library = g.product("library", "Sheared Ovation cDNA library for Illumina sequencing",
                        MaterialKind.LIBRARY, state=amplified.state, inferred=True,
                        source=shearing_readout)
    g.react("sequence_sheared_library", "The amplified sheared library goes to Illumina sequencing",
            StepKind.GENERIC, ((amplified, InputRole.TEMPLATE),), (library,),
            changes_molecule=False, source=shearing_readout)
    g.sequence(library, SequencingPlan(
        acquired_roles=("Sequencing output",),
        limitation="The shearing comparison does not assign read lengths, primer "
                   "entries or barcode acquisition to this branch. Paired 50-base "
                   "reads are reported in the study’s separate mouse comparisons."))
    g.annotate(SourceDiscrepancy(
        "second_strand", "The article describes second-strand synthesis in two ways",
        (SourceClaim("Introduction, Ovation paragraph (PMC3185437 JATS line 26)",
                     "the RNA template is partially degraded in a heating step and the second "
                     "strand is synthesized along the first-strand cDNA using DNA polymerase"),
         SourceClaim("Materials and methods, cDNA synthesis (PMC3185437 JATS line 56)",
                     "double-stranded DNA is generated by fragmentation of the mRNA template "
                     "strand using RNA-dependant DNA polymerase")),
        "The model follows the Introduction: heat-fragmented RNA template, then an unnamed "
        "DNA polymerase copies the first-strand cDNA. No second-strand primer is drawn.",
        "The 2009 NuGEN guide § I.B says fragmented template RNA supplies priming "
        "sites. Kurn et al. describe a polymerase that copies the first cDNA and then its "
        "5′ RNA primer segment, explaining how RNA-dependent activity fits this step.",
        "The historical kit enzyme identity and the exact positions of the RNA priming "
        "fragments remain open."))
    g.annotate(Highlight(
        "library_pcr", "Gel selection and library amplification",
        "Methods report manual gel purification and amplification. The explicit gel sizing "
        "takes place before end repair; the text does not assign a second gel purification "
        "to the ligated material. Barcodes are reported, with position, width and acquisition open."))
    g.annotate(Highlight(
        "fragment", "Unsheared and mixed branches are not drawn",
        "The study also prepared libraries from unsheared cDNA (100–550 bp) and an equal "
        "mix of sheared and unsheared cDNA (100–500 bp). The separate enrichment-method "
        "comparison tested DNase treatment of the input RNA before cDNA synthesis."))
    g.annotate(Highlight(
        "fragment", "Covaris S1 treatment timing",
        "The period Covaris manual defines duty cycle as a percentage and reports a 60-second "
        "limit per configured treatment. The paper's 180 seconds is shown as total treatment time. "
        "The exact cycle subdivision, sample vessel, and bath setting remain unassigned."))
    g.annotate(Highlight(
        "release_spia_template", "The guide keeps RNAClean beads in the SPIA tube",
        "The historic 7100-08 guide shows bead-bound cDNA passing into SPIA and "
        "soluble amplified cDNA entering random-primer annealing after magnetic clearing. "
        "The study does not identify its kit lot or final cDNA purification method."))
    g.declare_reviewed_scope(("spia_buffer", "release_spia_template", spia_heat.id, "finish_spia_heating",
                              "recover_spia_cdna", e1_anneal.id, "prime_spia_cdna", e2_buffer.id,
                              e3_enzyme.id, "spia_cleanup", "recover_spia_duplex"), guide)
    g.declare_reviewed_scope(("spia_polymerase",), source)
    g.declare_reviewed_scope((
        "rna", "first_primer", "reverse_transcriptase", "first_strand_rt",
        "template_heating", "dna_polymerase", "second_strand", "rnaclean_xp",
        "purify_duplex", "spia_primer", "rnase_h", "spia", "second_strand_hexamers",
        "hexamer_second_strand", "shear_condition", "fragment", "agarose_gel",
        "size_select", "gel_cleanup", "recover_gel_cdna", "library_liquid_handler",
        "end_repair_enzymes", "end_repair", "da_tailing_enzyme", "da_tail",
        "library_adapters", "adapter_ligase", "ligate_adapters", "ligation_purification",
        "purify_ligation", "pcr_forward", "pcr_reverse",
        "pcr_polymerase", "pcr_program", "library_pcr", "amplified_library"), source)
    g.declare_reviewed_scope(("sequence_sheared_library", "library"), shearing_readout)
    return g.require_publishable()


TITLE = "Ovation RNA-Seq System — Ribo-SPIA whole-transcriptome amplification"
SOURCE = ('<a href="https://doi.org/10.1093/nar/gkr547">'
          'Tariq et al., <i>Nucleic Acids Research</i> (2011)</a>, Introduction and Methods.')


def protocol_graph() -> ProtocolGraph:
    return _ovation_graph(SOURCE)
