"""Source-backed models for named isothermal-amplification sequencing protocols."""
from __future__ import annotations

from copy import deepcopy
from types import SimpleNamespace

from chemdraw import Construct, Scene, Segment, complement_segments, feature
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (DetailView, Disposition, Terminal, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import molecule, role
import seqprimers as sp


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
    sc = Scene()
    sc.strand("rna", [transcript, tail], label="mRNA, poly(A)-primed class")
    sc.anneal("cdna", [role("chimeric primer 5′ RNA region"), primer, copied],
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
    adapter = Segment("representative adapter dT", "T", inferred=True)
    core = Segment("unassigned adapter duplex window", "X" * 8, placeholder=True)
    opposite_core = complement_segments([core])[0]
    arm = role("conditional adapter arm")
    opposite_arm = role("conditional opposite adapter arm")
    scene.anneal("reference adapter", [arm, core, adapter], to="top",
                 pair=(adapter.name, "top 3-prime dA"), unpaired=(arm.name,),
                 label="Conditional 3′ dT adapter contact")
    scene.anneal("reference adapter donor", [opposite_core, opposite_arm],
                 to="reference adapter", pair=(opposite_core.name, core.name),
                 unpaired=(opposite_arm.name,), mod5="P",
                 label="Conditional phosphorylated donor")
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
OVATION_PRIMERS = ()


def _ovation_graph(source: str) -> ProtocolGraph:
    g = ProtocolGraph("Ovation RNA-Seq V2 / Ribo-SPIA", authority=source)
    rna = g.input("rna", "total RNA", MaterialKind.BIOLOGICAL,
                  state=molecule("total RNA", (role("RNA transcript"),)), primary=True)
    first_primer = g.input(
        "first_primer", "random-hexamer and poly-T chimeric first-strand primer mix",
        MaterialKind.OLIGO, inferred=True,
        source=source + " (Introduction and Methods name the primer classes; full oligo orders remain open)")
    rt = g.input("reverse_transcriptase", "reverse transcriptase", MaterialKind.CATALYST)
    first = g.product("first_strand", "first-strand cDNA/RNA hybrid",
                      MaterialKind.MOLECULAR,
                      state=_first_strand_poly_a_view())
    g.react("first_strand_rt", "Prime RNA with random hexamers and poly-T chimeric primer; reverse transcribe",
            StepKind.REVERSE_TRANSCRIPTION,
            ((rna, InputRole.TEMPLATE), (first_primer, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST)), (first,))
    heat = g.input("template_heating", "heating step that partially degrades the RNA template",
                   MaterialKind.CONDITION)
    polymerase = g.input("dna_polymerase", "DNA polymerase (not named in the paper)",
                         MaterialKind.CATALYST)
    duplex = g.product("cdna_duplex", "double-stranded cDNA with a DNA/RNA heteroduplex end",
                       MaterialKind.MOLECULAR,
                       state=_population("first cDNA strand with primer-derived terminal RNA region",
                                         "opposite DNA strand (heteroduplex geometry unassigned)"))
    heat_products = g.product("heat_rna_fragments", "RNA products of partial heat degradation",
                              MaterialKind.MOLECULAR,
                              state=_population("partially degraded RNA products"))
    g.react("second_strand", "Partially degrade the RNA template by heating; synthesize the second strand",
            StepKind.EXTENSION,
            ((first, InputRole.TEMPLATE), (heat, InputRole.CONDITION),
             (polymerase, InputRole.CATALYST)), (duplex, heat_products))
    rnaclean = g.input("rnaclean_xp", "Agencourt RNAClean XP beads", MaterialKind.SELECTION)
    purified = g.product("purified_duplex", "bead-purified double-stranded cDNA retained on RNAClean beads",
                         MaterialKind.MOLECULAR, state=duplex.state)
    bead_waste = g.product("rnaclean_supernatant", "RNAClean XP supernatant and washes",
                           MaterialKind.WASTE)
    g.react("purify_duplex", "Purify double-stranded cDNA with RNAClean XP beads",
            StepKind.CLEANUP,
            ((duplex, InputRole.TEMPLATE), (heat_products, InputRole.TEMPLATE),
             (rnaclean, InputRole.SELECTION)),
            (purified, bead_waste))
    g.discard(bead_waste, "Bead-cleanup supernatant and washes. Partition of individual heat products remains unassigned.")
    guide = "NuGEN Ovation RNA-Seq V2 guide M01206 v9, §§ IV.D–E; historical study revision unassigned"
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
    amplified = g.product("spia_cdna", "Linearly amplified cDNA with beads and reaction companions",
                          MaterialKind.MOLECULAR, state=_population("retained SPIA template population",
                              "displaced single-strand cDNA copies", "RNA hydrolysis products"))
    g.react("spia", "RNase H exposes sites for SPIA priming and strand displacement",
            StepKind.EXTENSION,
            ((eluate, InputRole.TEMPLATE), (spia_primer, InputRole.STRUCTURAL),
             (rnase_h, InputRole.CATALYST), (spia_polymerase, InputRole.CATALYST)), (amplified,))
    recovered = g.product("recovered_spia_cdna", "Cleared supernatant containing amplified cDNA",
                          MaterialKind.MOLECULAR, state=amplified.state, inferred=True)
    residual = g.product("spia_residual_beads", "Beads and residual liquid after supernatant transfer",
                         MaterialKind.MOLECULAR)
    g.react("recover_spia_cdna", "INFERRED — Transfer the SPIA cDNA supernatant after magnetic clearing",
            StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),), (recovered, residual),
            source=guide)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             "Fraction outside the collected SPIA cDNA supernatant."))
    hexamers = g.input("second_strand_hexamers", "random hexamers for linear second-strand amplification",
                       MaterialKind.OLIGO, inferred=True,
                       source=source + " (primer class named; bases and modifications not printed)")
    ds_spia = g.product("ds_spia_cdna", "double-stranded amplified cDNA",
                        MaterialKind.MOLECULAR,
                        state=_duplex("random-hexamer-copied SPIA cDNA"))
    g.react("hexamer_second_strand", "Amplify the second-strand cDNA linearly with random hexamers",
            StepKind.EXTENSION,
            ((recovered, InputRole.TEMPLATE), (hexamers, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (ds_spia,))
    shear = g.input("shear_condition", "Covaris S1 sonication: duty cycle 5, intensity 3, 200 cycles/burst, 180 s",
                    MaterialKind.CONDITION)
    fragmented = g.product("fragmented_cdna", "sheared amplified cDNA (100–360 bp)", MaterialKind.MOLECULAR,
                           state=_duplex("transcript-derived cDNA fragment"))
    g.react("fragment", "Shear ~0.5–1 µg double-stranded cDNA (sheared branch)",
            StepKind.FRAGMENTATION,
            ((ds_spia, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (fragmented,))
    gel = g.input("agarose_gel", "2.5% agarose gel, 250–350 bp excision for Illumina",
                  MaterialKind.SELECTION)
    sized = g.product("sized_cdna", "250–350 bp cDNA fragments", MaterialKind.MOLECULAR,
                      state=fragmented.state)
    gel_rest = g.product("gel_rejected", "cDNA outside the excised size range", MaterialKind.WASTE)
    g.react("size_select", "Gel size-select 250–350 bp fragments", StepKind.SELECTION,
            ((fragmented, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (sized, gel_rest))
    g.discard(gel_rest, "left in the gel outside the excised size range")
    automation_source = source + " Library preparation for cDNA (PMC3185437 JATS line 60)"
    liquid_handler = g.input("library_liquid_handler", "NorDiag Magnatrix 8000 plus",
                             MaterialKind.CONDITION, source=automation_source)
    end_repair = g.input("end_repair_enzymes", "NEB library-kit end-repair enzymes",
                         MaterialKind.CATALYST, source=source + " (kit and enzyme mix not named)")
    blunt = g.product("blunt_cdna", "blunt-ended cDNA fragments", MaterialKind.MOLECULAR,
                      state=Scene.duplex(sized.state.strands["top"].segs,
                                         label="End-repaired transcript-derived cDNA"))
    g.react("end_repair", "Blunt the fragments by end repair", StepKind.END_REPAIR,
            ((sized, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST), (liquid_handler, InputRole.CONDITION)), (blunt,))
    tailing = g.input("da_tailing_enzyme", "NEB library-kit dA-tailing enzyme",
                      MaterialKind.CATALYST, source=source + " (kit and enzyme not named)")
    tailed = g.product("da_tailed_cdna", "dA-tailed cDNA fragments", MaterialKind.MOLECULAR,
                       state=_tailed(blunt.state))
    g.react("da_tail", "dA-tail the fragments (Illumina libraries)", StepKind.TAILING,
            ((blunt, InputRole.TEMPLATE), (tailing, InputRole.CATALYST), (liquid_handler, InputRole.CONDITION)), (tailed,))
    adapters = g.input("library_adapters", "platform-specific double-stranded bar-coded adapters",
                       MaterialKind.ADAPTER,
                       state=_duplex("NEB adapter stock duplex region; ends unassigned"),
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
    g.react("ligate_adapters", "Ligate bar-coded adapters", StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST), (liquid_handler, InputRole.CONDITION)), (ligated,),
            source=source + " Materials and methods, Library preparation for cDNA (PMC3185437 JATS line 60)",
            geometry=AdapterLigationGeometry.unavailable(
                "The study describes dA-tailed Illumina fragments and double-stranded bar-coded "
                "adapters ligated using NEB reagents. Kit and adapter stock identities remain open.",
                tailed.state, adapters.state))
    donor_window = _conditional_adapter_contact(tailed.state)
    g.annotate(DetailView(
        tailed.id, "INFERRED — conditional dA/dT adapter contact",
        "This reference view illustrates the cohesive contact in Quail et al., "
        "Improved Protocols for Illumina Sequencing, including the paired adapter end and "
        "the opposing 5′ phosphate. The Ovation study does not identify "
        "its adapter stock or demonstrate this specific contact.",
        state=donor_window))
    _, core, dt = donor_window.strands["reference adapter"].segs
    p_strand = donor_window.strands["reference adapter donor"].segs[0]
    conditional_product = Scene()
    conditional_product.strand("ligated reference", [insert, retained_tail, p_strand],
                               label="INFERRED retained cDNA with one conditional adapter seal")
    conditional_product.anneal("reference opposite", [core, dt, opposite], to="ligated reference",
                               pair=(dt.name, retained_tail.name), label="INFERRED opposing reference strand")
    conditional_product.junction("ligated reference", retained_tail.name, p_strand.name,
                                 "Conditional insert 3′ dA to adapter 5′ phosphate seal")
    g.annotate(DetailView("ligate_adapters", "INFERRED — conditional dA-end product",
                          "The compatible reference preserves the actual modeled cDNA dA end "
                          "and depicts one possible seal. The study stock and native seals are unresolved.",
                          state=conditional_product))
    purification = g.input("ligation_purification", "automated post-reaction purification (method not named)",
                           MaterialKind.SELECTION)
    cleaned = g.product("purified_ligation", "purified adapter-ligated fragments", MaterialKind.MOLECULAR,
                        state=ligated.state)
    cleaned_waste = g.product("purification_waste", "unligated adapters and reaction components",
                              MaterialKind.WASTE)
    g.react("purify_ligation", "Purify the ligation (automated)", StepKind.CLEANUP,
            ((ligated, InputRole.TEMPLATE), (purification, InputRole.SELECTION), (liquid_handler, InputRole.CONDITION)),
            (cleaned, cleaned_waste))
    g.discard(cleaned_waste, "removed by the automated purification")
    gel2 = g.input("library_gel", "manual gel purification (size range not stated)",
                   MaterialKind.SELECTION)
    gel_library = g.product("gel_purified_ligation", "gel-purified adapter-ligated fragments",
                            MaterialKind.MOLECULAR, state=cleaned.state)
    gel2_rest = g.product("library_gel_rejected", "material outside the excised band", MaterialKind.WASTE)
    manual_source = source + " Materials and methods, Library preparation for cDNA (PMC3185437 JATS line 60)"
    g.react("gel_purify", "INFERRED order — manually gel-purify the ligated library", StepKind.SELECTION,
            ((cleaned, InputRole.TEMPLATE), (gel2, InputRole.SELECTION)), (gel_library, gel2_rest),
            source=manual_source, reason="The article lists manual gel purification and manual "
                   "amplification. The exact ordering of those manual workups remains unassigned.")
    g.discard(gel2_rest, "left in the gel outside the excised band")
    forward = g.input("pcr_forward", "library PCR forward primer", MaterialKind.OLIGO, inferred=True,
                      source=source + " (primer not named or printed)")
    reverse = g.input("pcr_reverse", "library PCR reverse primer", MaterialKind.OLIGO, inferred=True,
                      source=source + " (primer not named or printed)")
    pcr_polymerase = g.input("pcr_polymerase", "library PCR polymerase (not named)", MaterialKind.CATALYST)
    pcr_program = g.input("pcr_program", "Manual 15-cycle library amplification",
                          MaterialKind.CONDITION, source=source)
    amplified_view = deepcopy(gel_library.state)
    amplified_view.strands["adapter-bearing DNA"].label = "INFERRED — representative library PCR daughter"
    amplified_view.note("adapter-bearing DNA",
                        "The interior remains paired. The adapter-derived PCR endpoints and "
                        "copied barcode position remain unassigned.")
    library = g.product("library", "Illumina library from Ribo-SPIA cDNA",
                        MaterialKind.LIBRARY, state=amplified_view, inferred=True,
                        source=source + " (native adapter strands and index position unassigned)")
    g.react("library_pcr", "Amplify the library (15 cycles, manual)", StepKind.PCR,
            ((gel_library, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
             (reverse, InputRole.STRUCTURAL), (pcr_polymerase, InputRole.CATALYST),
             (pcr_program, InputRole.CONDITION)), (library,),
            geometry=PCRGeometry.unavailable(
                gel_library.state,
                reason="The representative PCR input retains the paired cDNA insert. The "
                       "Ovation library uses NEB preparation reagents. The study's named "
                       "TruSeq kit covers its comparison libraries. Exact historical "
                       "primer stock and native adapter contacts remain unresolved."))
    sequencing_source = source + " Materials and methods, Sequencing (PMC3185437 JATS line 64)"
    other = g.input("other_ovation_libraries", "Other Ovation-system cDNA libraries from the same series",
                    MaterialKind.LIBRARY, source=sequencing_source)
    ovation_contribution = g.product("selected_ovation_contribution",
                                    "Selected contribution from the recovered Ovation library",
                                    MaterialKind.LIBRARY, state=library.state)
    residual_stock = g.product("ovation_library_outside_pool", "Ovation library stock outside the pool, if any",
                               MaterialKind.LIBRARY, state=library.state)
    g.react("select_ovation_contribution", "Allocate the recovered study library contribution to the Ovation pool",
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (ovation_contribution, residual_stock),
            changes_molecule=False, source=sequencing_source)
    g.mark_terminal(Terminal(residual_stock.id, Disposition.UNRESOLVED,
                             "Amounts and fate of stock outside the reported pool are unassigned."))
    pooled = g.product("ovation_pool", "Ovation library pool for Genome Analyzer IIx",
                       MaterialKind.LIBRARY, state=library.state)
    g.react("pool_ovation_libraries", "Pool Ovation libraries at the reported equal concentrations",
            StepKind.POOL, ((ovation_contribution, InputRole.TEMPLATE), (other, InputRole.TEMPLATE)),
            (pooled,), changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((other.id, "select_ovation_contribution", "pool_ovation_libraries", pooled.id), sequencing_source)
    g.sequence(pooled, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 50, "Read 2": 50},
        read_uses={"Read 1": "include", "Read 2": "include"},
        limitation="Published paired 2×50; native primer sites and barcode acquisition unassigned."))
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
        "The NuGEN V2 guide Appendix VI.A says fragmented template RNA supplies priming "
        "sites. Kurn et al. describe a polymerase that copies the first cDNA and then its "
        "5′ RNA primer segment, explaining how RNA-dependent activity fits this step.",
        "The historical kit enzyme identity and the exact positions of the RNA priming "
        "fragments remain open."))
    g.annotate(Highlight(
        "gel_purify", "Manual gel/PCR order is a selected schematic order",
        "Methods list manual gel purification and 15-cycle library amplification together. "
        "The graph places the gel first as a declared model ordering; their experimental "
        "relative order is not established by the inspected article. Barcodes are source-positive, "
        "but position, width and acquisition are unassigned; no default index is appended."))
    g.annotate(Highlight(
        "fragment", "Unsheared and mixed branches are not drawn",
        "The study also prepared libraries from unsheared cDNA (100–550 bp) and an equal "
        "mix of sheared and unsheared cDNA (100–500 bp). Optional DNase treatment of the "
        "amplified material in the comparison series is not drawn either."))
    g.annotate(Highlight(
        "release_spia_template", "The guide keeps RNAClean beads in the SPIA tube",
        "In M01206 v9, the SPIA mix releases the bead-bound cDNA. "
        "Magnetic clearing follows amplification and supplies the transferred supernatant. "
        "The schematic uses this as a reference handoff. The article does not name its guide revision "
        "or specify the cleanup method used after amplification."))
    g.declare_reviewed_scope(("spia_buffer", "release_spia_template", "recover_spia_cdna"),
                             guide)
    g.declare_reviewed_scope(("spia_polymerase",), source)
    g.declare_reviewed_scope((
        "rna", "first_primer", "reverse_transcriptase", "first_strand_rt",
        "template_heating", "dna_polymerase", "second_strand", "rnaclean_xp",
        "purify_duplex", "spia_primer", "rnase_h", "spia", "second_strand_hexamers",
        "hexamer_second_strand", "shear_condition", "fragment", "agarose_gel",
        "size_select", "library_liquid_handler", "end_repair_enzymes", "end_repair", "da_tailing_enzyme", "da_tail",
        "library_adapters", "adapter_ligase", "ligate_adapters", "ligation_purification",
        "purify_ligation", "library_gel", "gel_purify", "pcr_forward", "pcr_reverse",
        "pcr_polymerase", "pcr_program", "library_pcr", "library"), source)
    return g.require_publishable()



source = ('<a href="https://doi.org/10.1093/nar/gkr547">'
          'Tariq et al., <i>Nucleic Acids Research</i> (2011)</a>, Introduction and Methods. ')
spec = SimpleNamespace(
    TITLE="Ovation RNA-Seq V2 — Ribo-SPIA whole-transcriptome amplification",
    NOTES="01_ovation-rna-seq-v2.html", SOURCE=source,
    SUMMARY=("Random hexamers and a poly-T chimeric primer initiate first-strand cDNA. "
             "After heat-mediated partial RNA degradation and second-strand synthesis, "
             "RNase H repeatedly exposes the SPIA priming site and a strand-displacing "
             "polymerase releases linear cDNA copies; random hexamers then copy the "
             "second strand before conventional Illumina library construction."),
    CAVEAT=("The reverse-transcription drawing shows a short A/T pairing window for the "
            "reported poly(dT) primer class. Its full length, the rest of the chimeric "
            "primer and the SPIA primer order remain unassigned. The currently available "
            "V2 guide describes the same general mechanism. The article does not identify "
            "its exact kit revision or NEB library kit. Native adapter strands, barcode "
            "position and PCR/sequencing primers remain open. The dA/dT contact is a conditional reference."),
    oligos=lambda: (), FINAL_LIBRARY=OVATION_LIBRARY,
    FINAL_CAPTION=("INFERRED native end roles — sequencing library made from sheared Ribo-SPIA cDNA. "
                   "The transcript-derived insert is source-established; exact commercial "
                   "adapter/index oligos are not printed in the defining paper."),
    SEQ_PRIMERS=OVATION_PRIMERS,
    ACQUIRED_ROLES=("Read 1", "Read 2"),
    READ_LENGTHS={"Read 1": 50, "Read 2": 50},
    READ_USES={"Read 1": "include", "Read 2": "include"},
    SHOW_READ_CONTENT=False,
    READ_SPECS=(
        sp.read_spec("Read 1", 50, "cDNA fragment; exact entry site unassigned", "include"),
        sp.read_spec("Read 2", 50, "opposite cDNA end; exact entry site unassigned", "include"),
        sp.read_spec("Index 1 (i7)", "unassigned", "Barcode acquisition/position unassigned", "undetermined"),
        sp.read_spec("Index 2 (i5)", "unassigned", "Barcode acquisition/position unassigned", "undetermined")),
    SEQUENCING_INTRO=("Published results describe paired 2 × 50-base reads on Genome Analyzer IIx. "
                      "Bar-coded libraries are established; index acquisition and cycle counts "
                      "are unassigned here. This is not a finding that index reads were absent."))



def protocol_graph() -> ProtocolGraph:
    return _ovation_graph(source)

spec.SEQUENCING_ENDING = spec.SEQUENCING_INTRO
spec.protocol_graph = protocol_graph
globals().update(vars(spec))
