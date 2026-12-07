"""Version declaration for 10x GEM-X Single Cell 5' V(D)J v3."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "10x-chromium-single-cell-5-vdj" / "tools"),
                str(HERE.parents[1] / "lib"), str(HERE.parents[1])]

from dataclasses import replace

from vdj_common import VDJChemistry
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import illumina
import rt

# The current guide names PN-2000089; its sequence original is a predecessor guide
# in a separate source bundle. The local suite checks that original directly.
SOURCE_OLIGO_EXCEPTIONS = {
    "cdna_pcr_reverse": "PN-2000089 reverse primer is printed in CG000331 Rev E Appendix p.72 (separate predecessor bundle), checked against that original by tools/selftest.py."
}

ADAPTER_CAVEAT = (
    "CG000734 Rev A adds the V(D)J Read 2 adaptor as part of Ligation Mix PN-2001109 "
    "(Step 4.2 Adaptor Ligation Mix, p.74); the inspected kit tables, Step 4.2 and "
    "Appendix pp.111-113 print no adaptor oligo, only the Read 2 sequence after the "
    "dA junction in the library product (p.111). The drawn half adaptor is the CG000331 Rev E Adaptor Oligos PN-2000094 "
    "structure (Protocol Step 4.2, Appendix p.74); its use in CG000734, including the 3'-T end implied by "
    "Step 4.1 A-tailing, is inferred.")

RT_PRIMER_CAVEAT = (
    "CG000734 Rev A uses Poly-dT RT Primer B (PN-2001110, kit tables pp.8-9), not the "
    "v2 Poly-dT RT Primer PN-2000007, and its Appendix (pp.111-113) prints no RT-primer "
    "sequence. The drawn handle-AC-dT30-VN sequence is the v2 PN-2000007 sequence printed "
    "in CG000331 Rev E Appendix p.72; its use for Primer B is inferred.")


class GemXV3Chemistry(VDJChemistry):
    """GEM-X v3 provenance: which printed source each reagent sequence comes from.

    CG000734 Rev A prints the gel-bead primer and Sample Index PCR products
    (Appendix pp.111-112) and, on the image-only Additional Sequences page p.113,
    the V(D)J forward primer and every outer/inner Mix 1/2 v2 reverse primer.
    It names cDNA Primers by the same PN-2000089 as v2 (sequence printed in CG000331
    Rev E p.72) and a new Poly-dT RT Primer B whose sequence is not printed there.
    """

    def polydt_segments(self):
        return [replace(s, inferred=True) for s in super().polydt_segments()]

    def adapter_top(self):
        return [replace(s, inferred=True) for s in super().adapter_top()]

    def adapter_bottom(self):
        return [replace(s, inferred=True) for s in super().adapter_bottom()]

    def adapter_scene(self) -> Scene:
        """Predecessor half adaptor, inferred for the premixed Ligation Mix PN-2001109."""
        sc = Scene()
        sc.strand("long oligo", self.adapter_top(), label="long adaptor oligo (inferred)")
        sc.anneal("short oligo", self.adapter_bottom(), to="long oligo",
                  pair=("12-bp stem complement", "Read 2 adapter"),
                  label="short adaptor oligo (inferred)")
        sc.ligation_end("short oligo", "3' T", kind="cohesive", polarity="3-prime",
                        owner="adapter", text="inferred 3'-T ligation overhang")
        return sc


CHEM = GemXV3Chemistry(
    version="v3", umi_nt=12, guide="CG000734 Rev A",
    cdna_pcr_statement=("CG000734 Rev A uses cDNA Primers PN-2000089 (kit tables pp.8-9); "
                        "the forward and reverse sequences of that PN are printed in "
                        "CG000331 Rev E Appendix p.72, not in CG000734."),
    vdj_pcr_statement=("CG000734 Rev A Appendix p.113 (image-only page) prints the "
                       "forward primer and every {stage} reverse primer, identical to "
                       "CG000331 Rev E pp.73-74; neither guide maps each oligo to a "
                       "transcript coordinate."),
    index_pcr_statement=("CG000734 Rev A prints the V(D)J Sample Index PCR product "
                         "(Appendix p.111), not the Dual Index TT Set A primers; the "
                         "drawn primer 3' ends inside Read 1/Read 2 are derived."))


# PN-2000089 is identified in CG000734 Rev A kit tables. Both primer
# sequences are printed under that PN in CG000331 Rev E Appendix p.72.
CDNA_PRIMERS = (PCRPrimer("cDNA Forward", illumina.TRUSEQ_READ1[11:], anneal_nt=18),
                PCRPrimer("cDNA Reverse", rt.SMART_HANDLE[:22], anneal_nt=18))


def first_strand_state():
    """RT product before the barcoded gel-bead TSO has been copied.

    Primer B is a named, unassigned molecular end; the predecessor's exact
    PN-2000007 sequence is not silently installed in PN-2001110.
    """
    return molecule("first-strand cDNA before template switching", (
        role("Poly-dT RT Primer B end (sequence unassigned)"),
        role("antisense transcript cDNA"),
        role("RT-added terminal bases (not reconstructed)"),
    ))


def switched_first_strand_state():
    """One first-strand DNA, in its native 5′→3′ orientation after switching.

    CG000734 Rev A p.17 names the bead oligo as the TSO; Appendix p.111
    prints its sequence and the final library. Copy its known sequence while
    preserving barcode/UMI identity. The original RT-primer end remains unknown.
    """
    copied = [replace(s, name="copied " + s.name,
                      top=s.top if s.placeholder else revcomp(s.top), bottom=None)
              for s in reversed(CHEM.gel_bead_segments())]
    return molecule("template-switched first-strand cDNA (not amplified)", (
        role("Poly-dT RT Primer B end (sequence unassigned)"),
        role("antisense transcript cDNA"), *copied,
    ))


def cdna_pcr_geometry(template):
    return PCRGeometry.unavailable(template,
        reason="Both PN-2000089 PCR primers (CG000331 Rev E Appendix p.72) are identified by the cited original, but "
               "the Poly-dT RT Primer B-derived end of this incoming first strand is "
               "unassigned. Its reverse-primer site cannot be established by inserting "
               "the expected amplified product as the pre-PCR substrate.")


def _source_pcr(g, prefix, template, product_state, reviewed, *, label, geometry,
                library=False, primers=None, conditions=()):
    """Declare the primers of this guide's PCR from its source-qualified geometry.

    The regional V(D)J reverse pool has no invented exact transcript coordinate.
    The index primer termini remain inferred from the printed library product.
    """
    inferred = prefix == "index_pcr"
    def primer_input(suffix, primer, pool_label):
        state = (Construct([Segment(primer.name, primer.sequence, inferred=inferred)])
                 if primer is not None else None)
        return g.input(prefix+suffix, primer.name if primer else pool_label,
                       MaterialKind.OLIGO, state=state, inferred=inferred,
                       source=geometry.statement)
    forward_primer, reverse_primer = primers or (geometry.forward, geometry.reverse)
    forward=primer_input("_forward",forward_primer, "forward primer")
    reverse=primer_input("_reverse",reverse_primer,geometry.reverse_pool)
    polymerase=g.input(prefix+"_polymerase",label+" polymerase",MaterialKind.CATALYST)
    product=g.product(prefix+"_product",label+" product",
                      MaterialKind.LIBRARY if library else MaterialKind.MOLECULAR,
                      state=product_state)
    g.react(prefix,label,StepKind.PCR,
            ((template,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
             (reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
             *((condition, InputRole.CONDITION) for condition in conditions)),
            (product,),geometry=geometry)
    reviewed.extend((forward.id,reverse.id,polymerase.id,prefix))
    return product


def cell_rna_populations():
    """Representative independent transcript populations within cells/GEMs."""
    scene = Scene()
    for name, label in (("receptor", "V(D)J transcripts"),
                        ("other_rna", "other poly(A) RNA")):
        scene.strand(name, [role(label)], label=label)
        scene.labels(name)
    return scene


def protocol_graph() -> ProtocolGraph:
    authority=(f'Primary source: <a href="https://www.10xgenomics.com/support">'
               f'10x Genomics User Guide {CHEM.guide}</a>.')
    g=ProtocolGraph(f"10x Chromium Single Cell 5-prime V(D)J {CHEM.version}",
                    authority=authority)
    cells=g.input("cells","cells containing receptor and poly(A) transcripts",
                  MaterialKind.BIOLOGICAL,
                  state=cell_rna_populations(),
                  primary=True)
    reviewed=["cells"]
    gems=g.input("gems", "GEM-X partitioning condition", MaterialKind.CONDITION)
    occupied=g.product("occupied", "occupied GEMs containing cells", MaterialKind.MOLECULAR,
                       state=cells.state)
    failed=g.product("failed", "empty, multiplet or unresolved GEM products", MaterialKind.MOLECULAR)
    g.react("partition", "Partition cells with barcoded gel beads", StepKind.PARTITION,
            ((cells,InputRole.TEMPLATE),(gems,InputRole.CONDITION)),(occupied,failed),
            changes_molecule=False)
    g.mark_terminal(Terminal(failed.id,Disposition.UNRESOLVED,
        "GEM contents are pooled. Cell-barcode resolution is an analysis criterion, "
        "not evidence of physical removal of empty or multiplet GEM products."))
    reviewed.extend(("gems","partition"))
    rt_primer=g.input("rt_primer","Poly-dT RT Primer B (PN-2001110; sequence not printed in CG000734)",MaterialKind.OLIGO)
    rt_enzyme=g.input("rt","template-switching reverse transcriptase",MaterialKind.CATALYST)
    first=g.product("first","first-strand full-length cDNA",MaterialKind.MOLECULAR,
                    state=first_strand_state())
    g.react("reverse_transcribe","Reverse-transcribe poly(A) transcripts",
            StepKind.REVERSE_TRANSCRIPTION,
            ((occupied,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),
             (rt_enzyme,InputRole.CATALYST)),(first,))
    tso=g.input("tso","barcoded gel-bead template-switch oligo (terminal rGrGrG)",MaterialKind.OLIGO,
                state=molecule("GEM-X gel-bead TSO", tuple(CHEM.gel_bead_segments())),
                source=authority+" Appendix p.111 gel-bead primer")
    switched=g.product("switched","cell-barcoded full-length cDNA",MaterialKind.MOLECULAR,
                       state=switched_first_strand_state())
    g.react("template_switch","Template-switch onto the barcoded gel-bead oligo",
            StepKind.TEMPLATE_SWITCHING,
            ((first,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),
             (rt_enzyme,InputRole.CATALYST)),(switched,))
    reviewed.extend(("rt_primer","rt","reverse_transcribe","tso","template_switch"))
    amplified=_source_pcr(g,"cdna_pcr",switched,CHEM.cdna_template(),reviewed,
                           label="Amplify full-length cDNA", geometry=cdna_pcr_geometry(switched.state),
                           primers=CDNA_PRIMERS)
    forward = CDNA_PRIMERS[0]
    reference = PrimerExtension(
        Construct(switched.state.strands["molecule"].segs, name="Template-switched first strand"),
        Construct([Segment(forward.name, forward.sequence, inferred=True)]),
        len(forward.sequence),
        "The catalog-linked PN-2000089 forward primer pairs to the copied gel-bead TSO end. "
        "The opposite RT-primer-derived contact remains unassigned.",
    )
    g.annotate(DetailView("cdna_pcr", "INFERRED — first PCR copy at the bead-derived end",
                          reference.statement, state=reference.rows()))
    outer=_source_pcr(g,"outer_vdj_pcr",amplified,CHEM.vdj_template(inner=True),reviewed,
                       label="Outer V(D)J PCR with Mix 1",geometry=CHEM.vdj_pcr(inner=False))
    inner=_source_pcr(g,"inner_vdj_pcr",outer,CHEM.vdj_amplicon(),reviewed,
                       label="Inner V(D)J PCR with Mix 2",geometry=CHEM.vdj_pcr(inner=True))
    workup = "CG000734 Rev A §§3.4–3.5 and 4.1, V(D)J aliquots and QC"
    selection = g.input("amplicon_selection_beads", "SPRIselect two-cut workup",
                        MaterialKind.SELECTION, source=workup)
    purified_amplicons = g.product("purified_vdj_amplicons", "40 µL recovered V(D)J amplicon stock",
                                    MaterialKind.MOLECULAR, state=inner.state)
    removed_amplicons = g.product("removed_amplicon_fractions", "Excluded size-selection fractions",
                                   MaterialKind.WASTE)
    g.react("recover_vdj_amplicons", "Recover the guide-selected V(D)J size fraction",
            StepKind.SELECTION, ((inner, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
            (purified_amplicons, removed_amplicons), changes_molecule=False, source=workup)
    g.discard(removed_amplicons, "Excluded by the two-cut size selection.")
    assay_input = g.product("amplicon_qc_input", "1 µL V(D)J amplicon assay aliquot",
                            MaterialKind.QC, state=purified_amplicons.state)
    production = g.product("vdj_production_input", "10 µL V(D)J amplicons for fragmentation",
                           MaterialKind.MOLECULAR, state=purified_amplicons.state)
    reserve = g.product("vdj_amplicon_reserve", "Remaining purified V(D)J stock",
                        MaterialKind.MOLECULAR, state=purified_amplicons.state)
    g.react("allocate_vdj_amplicons", "Allocate separate V(D)J assay and production aliquots",
            StepKind.SPLIT, ((purified_amplicons, InputRole.TEMPLATE),),
            (assay_input, production, reserve), changes_molecule=False, source=workup)
    g.mark_terminal(Terminal(reserve.id, Disposition.STORED,
                             "Guide permits storage for additional V(D)J library construction."))
    assay_chip = g.input("amplicon_qc_chip", "Agilent Bioanalyzer High Sensitivity chip",
                         MaterialKind.CONDITION, source=workup)
    assayed = g.product("vdj_amplicon_trace", "Analytical V(D)J sample and electropherogram",
                        MaterialKind.QC)
    cycle_basis = g.product("vdj_index_cycle_basis", "Estimated V(D)J mass in the 10 µL production input",
                            MaterialKind.CONDITION)
    g.react("measure_vdj_amplicons", "Estimate the carried-forward amplicon mass for index-PCR cycles",
            StepKind.GENERIC, ((assay_input, InputRole.TEMPLATE), (assay_chip, InputRole.CONDITION)),
            (assayed, cycle_basis), changes_molecule=False, source=workup)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent analytical aliquot."))
    g.declare_reviewed_scope((selection.id, "recover_vdj_amplicons", "allocate_vdj_amplicons",
                              assay_chip.id, "measure_vdj_amplicons"), workup)
    fragmentase=g.input("fragmentase","V(D)J amplicon fragmentation enzyme",
                        MaterialKind.CATALYST)
    fragments=g.product("fragments","fragmented barcode-bearing V(D)J amplicons",
                        MaterialKind.MOLECULAR)
    g.react("fragment","Fragment nested V(D)J amplicons",StepKind.FRAGMENTATION,
            ((production,InputRole.TEMPLATE),(fragmentase,InputRole.CATALYST)),(fragments,))
    end_mix=g.input("end_mix","end-repair and dA-tailing enzymes",MaterialKind.CATALYST)
    end_view = Scene()
    end_view.strand("fragment", (role("V(D)J fragment body"), Segment("3′ dA", "A")),
                    mod3="OH", label="Selected A-tailed fragment")
    end_view.overhang("fragment", "3′ dA", polarity="3-prime", owner="substrate")
    tailed=g.product("tailed","end-repaired dA-tailed V(D)J fragments",
                     MaterialKind.MOLECULAR,state=end_view)
    g.react("end_prep","End-repair and dA-tail V(D)J fragments",StepKind.END_REPAIR,
            ((fragments,InputRole.TEMPLATE),(end_mix,InputRole.CATALYST)),(tailed,))
    adapter=g.input("read2_adapter","Read 2 adaptor in Ligation Mix PN-2001109 (not printed)",
                    MaterialKind.ADAPTER,state=CHEM.adapter_scene(),inferred=True,
                    source=authority+" (adaptor structure inferred from CG000331 Rev E PN-2000094)")
    ligase=g.input("ligase","adapter ligase",MaterialKind.CATALYST)
    linked = CHEM.pre_index_library()
    sealed = Scene()
    sealed.strand("selected ligated strand",
                  tuple(replace(s, inferred=True) if s.name == "Index 1 / Read 2 arm" else s
                        for s in linked),
                  label="INFERRED — representative adaptor-ligated strand")
    sealed.junction("selected ligated strand", "dA junction", "Index 1 / Read 2 arm",
                    "Fragment–adaptor bond in the conditional reference")
    adapted=g.product("adapted","adapter-ligated barcode-bearing V(D)J fragments",
                      MaterialKind.MOLECULAR,state=sealed,chemical_state=linked,inferred=True)
    ready = Scene()
    ready.strand("fragment", [role("V(D)J fragment body"), Segment("3′ dA", "A")])
    ready.anneal("adaptor", [role("Read 2 adaptor body"),
                            Segment("inferred 3′ dT", "T", inferred=True)],
                 to="fragment", pair=("inferred 3′ dT", "3′ dA"),
                 label="INFERRED complementary adaptor end")
    recipient_end = ready.ligation_end("fragment", "3′ dA", kind="cohesive",
                                       polarity="3-prime", owner="substrate")
    donor_end = ready.ligation_end("adaptor", "inferred 3′ dT", kind="cohesive",
                                   polarity="3-prime")
    g.react("ligate", "INFERRED local A:T pairing for Read 2 adaptor ligation", StepKind.LIGATION,
            ((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
             (ligase,InputRole.CATALYST)),(adapted,),geometry=AdapterLigationGeometry.known(
                 "cohesive", tailed.state, ready, contact_pairs=((donor_end, recipient_end),),
                 statement="Steps 4.1 and 4.2 specify A-tailing followed by ligation. "
                           "Only the aligned ends in the conditional Read 2 adaptor "
                           "view enter this check. Exact PN-2001109 adaptor geometry "
                           "and native seals remain open."))
    beads = g.input("post_ligation_beads", "SPRIselect cleanup stock", MaterialKind.SELECTION)
    cleaned = g.product("cleaned_adapted", "30 μl post-ligation eluate entering index PCR",
                        MaterialKind.MOLECULAR, state=adapted.state,
                        chemical_state=adapted.chemical_state, inferred=adapted.inferred)
    removed = g.product("post_ligation_removed", "Removed supernatant, washes and residual beads",
                        MaterialKind.WASTE)
    g.react("post_ligation_cleanup", "Clean the ligation mixture and transfer the eluate",
            StepKind.CLEANUP, ((adapted, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (cleaned, removed))
    g.discard(removed, "Physical fractions excluded from the guide's eluate transfer.")
    reviewed.extend(("fragmentase","fragment","end_mix","end_prep",
                     "read2_adapter","ligase","ligate", beads.id, "post_ligation_cleanup"))
    library=_source_pcr(g,"index_pcr",cleaned,CHEM.final_library(),reviewed,
                         label="Select the barcode-bearing fragment by dual-index PCR",
                         library=True, geometry=CHEM.index_pcr(), conditions=(cycle_basis,))
    reviewed.append(library.id)
    final = CHEM.final_library()
    cleanup_source = "CG000734 Rev A §4.5, Post Sample Index PCR Cleanup."
    beads = g.input("final_beads", "SPRIselect cleanup stock, 0.8×", MaterialKind.SELECTION,
                    source=cleanup_source)
    eluate = g.product("final_eluate", "35 µL indexed library eluate in Buffer EB",
                       MaterialKind.LIBRARY, state=final)
    excluded = g.product("final_cleanup_waste", "Removed supernatant, washes and residual beads",
                         MaterialKind.WASTE)
    g.react("final_cleanup", "Clean up the indexed library and transfer the eluate",
            StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (eluate, excluded), source=cleanup_source)
    g.discard(excluded, "Excluded physical workup fractions.")
    g.declare_reviewed_scope((beads.id, "final_cleanup"), cleanup_source)
    library = eluate
    qc_source = "CG000734 Rev A §4.6 and Appendix, Post Library Construction Quantification using KAPA qPCR."
    sizing = g.product("sizing_aliquot", "Diluted 1 µL sample for fragment sizing", MaterialKind.QC)
    quantification = g.product("quantification_aliquot", "Separate 2 µL library stock for qPCR dilution",
                                   MaterialKind.MOLECULAR, state=final)
    retained = g.product("retained_library", "Indexed library retained for sequencing",
                             MaterialKind.LIBRARY, state=final)
    g.react("allocate_final_qc", "Withdraw size and concentration samples from the indexed library",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (retained, sizing, quantification),
                changes_molecule=False, source=qc_source)
    chip = g.input("sizing_chip", "Agilent Bioanalyzer High Sensitivity chip",
                       MaterialKind.CONDITION, source=qc_source)
    profile = g.product("size_profile", "Average fragment size within 200–2,000 bp", MaterialKind.CONDITION)
    measured_sizing = g.product("measured_sizing", "Assayed sizing material", MaterialKind.QC)
    g.react("measure_size", "Measure the average fragment size", StepKind.GENERIC,
                ((sizing, InputRole.TEMPLATE), (chip, InputRole.CONDITION)), (measured_sizing, profile),
                changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured_sizing.id, Disposition.QC, "Independent analytical material."))
    kapa_source = "KAPA KR0405 v11.20 (November 2020), pp. 1–2, complete Illumina kit family."
    p5_sequence, p7_sequence = illumina.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    premix = g.input("kapa_primer_premix", "KAPA Library Quantification Primer Premix",
                     MaterialKind.MOLECULAR, source=kapa_source)
    p5_primer = g.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                          state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7_primer = g.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                          state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    g.react("inventory_kapa_primers", "Identify the two oligos in the supplied primer premix",
            StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5_primer, p7_primer),
            changes_molecule=False, source=kapa_source)
    assay = g.input("quantification_assay", "KAPA SYBR FAST qPCR Master Mix, formulation unassigned",
                      MaterialKind.CATALYST, source=kapa_source)
    diluent = g.input("vdj_qpcr_diluent", "Deionized water for analytical dilution",
                       MaterialKind.CONDITION, source=qc_source)
    diluted = g.product("diluted_vdj_quantification", "Prepared analytical V(D)J library dilution",
                        MaterialKind.MOLECULAR,state=quantification.state)
    g.react("dilute_vdj_qpcr", "Dilute the analytical aliquot to the KAPA assay range",
            StepKind.GENERIC, ((quantification,InputRole.TEMPLATE),(diluent,InputRole.CONDITION)),
            (diluted,),changes_molecule=False,source=qc_source)
    g.declare_reviewed_scope((diluent.id,"dilute_vdj_qpcr"),qc_source)
    amplified_qc = g.product("amplified_kapa_sample", "Amplified analytical aliquot",
                             MaterialKind.MOLECULAR, state=quantification.state)
    g.react("kapa_quantification_pcr", "Amplify the separate library aliquot for quantification",
            StepKind.PCR, ((diluted, InputRole.TEMPLATE), (p5_primer, InputRole.STRUCTURAL),
                           (p7_primer, InputRole.STRUCTURAL), (assay, InputRole.CATALYST)),
            (amplified_qc,), geometry=PCRGeometry.exact(
                quantification.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                PCRPrimer("KAPA Primer 2", p7_sequence),
                statement="Both primer components match the represented P5 and P7 ends."),
            relations=(MolecularRelation.PCR_PRODUCT,), source=qc_source)
    standards = g.input("kapa_standards", "KAPA DNA standards for independent reference wells",
                        MaterialKind.MOLECULAR, source=kapa_source)
    standard_curve = g.product("kapa_standard_curve", "Calibration curve from independent standards",
                               MaterialKind.CONDITION)
    reference_wells = g.product("kapa_assayed_standards", "Assayed KAPA reference wells", MaterialKind.QC)
    g.react("calibrate_kapa_qpcr", "Obtain the standard curve from the separate reference wells",
            StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, reference_wells),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(reference_wells.id, Disposition.QC, "Independent reference wells."))
    g.declare_reviewed_scope((premix.id, p5_primer.id, p7_primer.id, assay.id, standards.id,
                              "inventory_kapa_primers"), kapa_source)
    g.declare_reviewed_scope(("kapa_quantification_pcr", "calibrate_kapa_qpcr"), qc_source)
    estimate = g.product("clustering_concentration", "Library concentration estimated for clustering",
                             MaterialKind.CONDITION)
    measured_qpcr = g.product("measured_qpcr", "Assayed qPCR material", MaterialKind.QC)
    g.react("quantify_library", "Estimate the clustering concentration using qPCR and fragment size",
                StepKind.GENERIC, ((amplified_qc, InputRole.TEMPLATE), (standard_curve, InputRole.CONDITION),
                                   (profile, InputRole.CONDITION)), (measured_qpcr, estimate),
                changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured_qpcr.id, Disposition.QC, "Independent analytical material."))
    library = g.product("library", "Quantified dual-index V(D)J library for sequencing",
                            MaterialKind.LIBRARY, state=final)
    g.react("prepare_acquisition", "Allocate retained DNA using the clustering concentration estimate",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (estimate, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope(("allocate_final_qc", chip.id, "measure_size",
                                  "quantify_library", "prepare_acquisition", library.id), qc_source)
    lengths={"Read 1":26 if CHEM.umi_nt==10 else 28,
             "Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":90}
    g.sequence(library,SequencingPlan(library=CHEM.final_library(),
        primers=CHEM.seq_primers,acquired_roles=tuple(p.role for p in CHEM.seq_primers),
        read_lengths=lengths, read_length_basis="recommended",
        read_uses={"Read 1": "extract", "Read 2": "include",
                   "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex"},
        limitation="CG000734 Rev A Step 7 recommends this run configuration. No executed run is assigned."))
    g.declare_reviewed_scope(reviewed,authority)
    return g.require_publishable()
