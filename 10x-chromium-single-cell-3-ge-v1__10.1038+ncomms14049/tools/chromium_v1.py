"""Architecture model for 10x Chromium Single Cell 3' Gene Expression v1."""
from __future__ import annotations

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

CELL_BARCODE = feature("cell_barcode", "cell_barcode", "whitelist",
                       whitelist="10x-chromium-3prime-v1")
UMI = feature("umi", "umi", "random")
PCR_PRIMER_EXCEPTIONS = {
    "preamp": "CG00026 Rev B §3.5 supplies the Chromium v1 cDNA Primer Mix as a kit "
              "reagent without printing its two oligos; Zheng et al. (PMC5241818 Methods) "
              "do not print them either.",
    "index_pcr": "CG00026 Rev B §4.7 names one common SI-PCR Primer and a Single Cell 3' "
                 "Sample Index well of four oligos; neither the primer nor the well oligos "
                 "are printed in the guide or the paper.",
}
I5 = feature("sample_index_i5", "sample_index", "unknown")
FEATURES = {"cell barcode": CELL_BARCODE, "cell barcode reverse complement": CELL_BARCODE,
            "UMI": UMI, "i5 sample index": I5}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


def inferred(name: str, sequence: str, tag: str | None = None, **kw) -> Segment:
    """Mark reconstructed adapter constants as inferred from the v1 architecture."""
    return seg(name, sequence, tag, inferred=True, **kw)


def bead_oligo() -> Construct:
    return Construct([
        inferred("P7", il.P7, "p7"),
        seg("cell barcode", "B" * 14, "cbc", placeholder=True),
        inferred("TruSeq Read 2", il.TRUSEQ_READ2, "r2"),
        seg("UMI", "N" * 10, "umi", placeholder=True), seg("poly(T)", "T" * 30),
    ], name="10x 3-prime v1 bead oligo architecture")


def rt_scene(insert_nt: int = 28) -> Scene:
    mrna = [seg("transcript", "X" * insert_nt, placeholder=True), seg("poly(A)", "A" * 30)]
    sc = Scene()
    sc.strand("mRNA", mrna, label="mRNA", mod3="poly(A)")
    sc.anneal("bead", list(bead_oligo()), to="mRNA", pair=("poly(T)", "poly(A)"),
              label="released gel-bead primer")
    sc.arrow("bead", "reverse transcription and template switching")
    return sc


def first_strand(insert_nt: int = 28) -> Construct:
    return Construct([*bead_oligo(), seg("antisense cDNA", "X" * insert_nt,
                                        placeholder=True),
                      inferred("template-switch end", "N" * 18, "tso",
                               placeholder=True)],
                     name="10x 3-prime v1 first-strand architecture")


SEQ_PRIMERS = tuple(sp.TRUSEQ[k] for k in ("R1", "I1", "I2", "R2"))


def final_library(insert_nt: int = 28) -> Construct:
    lib = Construct([
        inferred("P5", il.P5, "p5"), seg("i5 sample index", "I" * 8, "cbc", placeholder=True),
        inferred("TruSeq Read 1", il.TRUSEQ_READ1, "r1"),
        seg("3-prime cDNA", "X" * insert_nt, placeholder=True),
        seg("poly(A)", "A" * 30), seg("UMI", "N" * 10, "umi", placeholder=True),
        inferred("TruSeq Read-2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
        seg("cell barcode reverse complement", "B" * 14, "cbc", placeholder=True),
        inferred("P7 reverse complement", il.P7_RC, "p7"),
    ], name="10x Chromium 3-prime v1 library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid 10x 3-prime v1 library: " + "; ".join(problems))
    return lib


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def _cleanup(graph, substrate, step_id, label, kept_id, kept_label, waste_label, *,
             kind=MaterialKind.MOLECULAR, state=None):
    """One bead cleanup: retained eluate plus the discarded supernatant/wash fraction."""
    beads = graph.input(step_id + "_beads", label, MaterialKind.SELECTION)
    kept = graph.product(kept_id, kept_label, kind,
                         state=substrate.state if state is None else state,
                         inferred=substrate.inferred, source=substrate.source)
    waste = graph.product(step_id + "_waste", waste_label, MaterialKind.WASTE)
    graph.react(step_id, label, StepKind.CLEANUP,
                ((substrate, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (kept, waste))
    graph.discard(waste, "removed with the supernatant and ethanol washes")
    return kept


def protocol_graph():
    """Local v1 route (paper Methods; CG00026 Rev B Steps 1–4).

    Physical Covaris shearing, not enzymatic fragmentation, and ligation of the
    R1 Adaptor Mix (Read 1 side), not a Read 2 adapter: the bead supplies P7/Read 2.
    """
    authority = ('Defining source: <a href="https://doi.org/10.1038/ncomms14049">'
                 'Zheng et al., <i>Nature Communications</i> (2017)</a>; protocol '
                 'authority: 10x Genomics CG00026 Rev B.')
    graph = ProtocolGraph("10x Chromium Single Cell 3-prime Gene Expression v1", authority=authority)
    inferred_src = authority + " (intermediate structure inferred)"
    switched_reference = first_strand()
    first_state = Scene()
    first_state.strand("cDNA", switched_reference.segments[:-1], label="first-strand cDNA")
    switched_state = Scene()
    switched_state.strand("cDNA", switched_reference.segments, label="switched first-strand cDNA")
    final = final_library()
    cells = graph.input("cells", "cells containing poly(A) RNA", MaterialKind.BIOLOGICAL,
                        state=molecule("cells", (role("poly(A) RNA"),)), primary=True)
    gems = graph.input("gems", "Chromium GEM partitioning condition", MaterialKind.CONDITION)
    occupied = graph.product("occupied", "occupied GEMs containing cells", MaterialKind.MOLECULAR,
                             state=cells.state)
    failed = graph.product("failed", "empty, multiplet or unresolved GEM products",
                           MaterialKind.WASTE)
    graph.react("partition", "Partition cells with gel beads", StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (gems, InputRole.CONDITION)), (occupied, failed),
                changes_molecule=False)
    graph.discard(failed, "does not retain a resolvable single-cell barcode")
    bead = graph.input("rt_primer", "cell-barcode/UMI oligo(dT) gel-bead primer",
                       MaterialKind.OLIGO, inferred=True,
                       source=authority + " (architecture only; complete bead oligo unresolved)")
    rt_primer_mix = graph.input("rt_primer_mix", "kit RT Primer (lyophilized; sequence and role not given in CG00026 Rev B)",
                                MaterialKind.OLIGO, inferred=True,
                                source="CG00026 Rev B GEM master mix; role and sequence not given")
    rt = graph.input("rt", "RT Enzyme (enzyme not named in CG00026 Rev B)", MaterialKind.CATALYST)
    first = graph.product("first_strand", "first-strand transcript cDNA", MaterialKind.MOLECULAR,
                          state=first_state, inferred=True, source=inferred_src)
    graph.react("reverse_transcribe", "Copy RNA from the barcoded bead primer", StepKind.REVERSE_TRANSCRIPTION,
                ((occupied, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (rt_primer_mix, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (first,))
    tso = graph.input("tso", "template-switch oligo (v1 TSO bases not printed by 10x or the paper)", MaterialKind.OLIGO,
                      inferred=True, source=authority + " (TSO bases not asserted)")
    switched = graph.product("switched", "template-switched cell-barcoded cDNA",
                             MaterialKind.MOLECULAR, state=switched_state, inferred=True,
                             source=inferred_src)
    graph.react("template_switch", "INFERRED — install the template-switch handle",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (switched,))
    recovery = graph.input("gem_recovery", "Recovery Agent (GEM break)", MaterialKind.CONDITION)
    broken = graph.product("broken_gems", "aqueous post-GEM-RT phase", MaterialKind.MOLECULAR,
                           state=switched_state, inferred=True, source=inferred_src)
    oil = graph.product("recovery_oil", "Recovery Agent/Partitioning Oil phase", MaterialKind.WASTE)
    graph.react("recover", "Break GEMs with Recovery Agent; remove the oil phase",
                StepKind.EXTRACTION, ((switched, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (broken, oil), changes_molecule=False)
    graph.discard(oil, "Recovery Agent/Partitioning Oil removed from the tube bottom")
    silane = _cleanup(graph, broken, "silane_cleanup", "DynaBeads MyOne Silane cleanup",
                      "silane_cdna", "silane-purified first-strand cDNA",
                      "leftover GEM-RT reagents and primers")
    recovered = _cleanup(graph, silane, "post_rt_spri", "SPRIselect 0.6x cleanup",
                         "recovered", "recovered cell-barcoded cDNA",
                         "unbound short species in the 0.6x supernatant")
    paper_primers = ("Zheng et al. PMC5241818 Results, Fig. 1e; CG00026 Rev B Step 3, "
                     "cDNA Amplification Reaction")
    primer_stock = graph.input("preamp_primer_mix", "2 µL Chromium v1 cDNA Primer Mix",
                               MaterialKind.MOLECULAR, source=paper_primers)
    pre_tso = graph.product("preamp_forward", "Switch-oligo-side primer role from this mix",
                            MaterialKind.OLIGO, inferred=True, source=paper_primers)
    pre_adapter = graph.product("preamp_reverse", "Sequencing-adapter-side primer role from this mix",
                                MaterialKind.OLIGO, inferred=True, source=paper_primers)
    graph.react("preamp_primer_components", "Identify the two primer roles in the same source mix",
                StepKind.GENERIC, ((primer_stock, InputRole.TEMPLATE),),
                (pre_tso, pre_adapter), changes_molecule=False, source=paper_primers)
    preamp_source = "CG00026 Rev B §3.5 cDNA Amplification Reaction"
    pre_pol = graph.input("preamp_polymerase", "50 µL Amplification Master Mix",
                          MaterialKind.CATALYST, source=preamp_source)
    pre_water = graph.input("preamp_water", "8 µL nuclease-free water in the cDNA amplification mix",
                            MaterialKind.CONDITION, source=preamp_source)
    recovered_strand = recovered.state.strands["cDNA"]
    retained_interval = Construct(recovered_strand.segs).slice("P7", "antisense cDNA")
    copied_interval = complement_segments(list(retained_interval))
    copied_view = Scene()
    copied_view.strand("retained first strand", recovered_strand.segs,
                       label="Retained switched first-strand cDNA")
    copied_view.anneal("representative complementary copy", copied_interval,
                       to="retained first strand",
                       pair=(copied_interval[-1].name, retained_interval.segments[0].name),
                       label="INFERRED — complementary sequence through the tracked adapter-side interval")
    copied_view.note("representative complementary copy",
                     "10x does not print the switch-side cDNA primer, so its tract on this copy is not drawn.")
    copied = graph.product("complementary_copy", "Representative cDNA after copying from the switch end",
                           MaterialKind.MOLECULAR, state=copied_view, inferred=True,
                           source=inferred_src)
    pre_additive = graph.input("preamp_additive", "5 µL cDNA Additive",
                               MaterialKind.MOLECULAR, source=preamp_source)
    preamp_components = ((pre_tso, InputRole.STRUCTURAL), (pre_adapter, InputRole.STRUCTURAL),
                         (pre_pol, InputRole.CATALYST), (pre_additive, InputRole.STRUCTURAL),
                         (pre_water, InputRole.CONDITION))
    preamp_carried = tuple(
        (graph.product("after_copy_" + reagent.id, reagent.label, reagent.kind,
                       state=reagent.state), role)
        for reagent, role in preamp_components
    )
    graph.react("copy_from_switch", "INFERRED — make a complementary copy within the cDNA PCR",
                StepKind.EXTENSION, ((recovered, InputRole.TEMPLATE), *preamp_components),
                (copied, *(reagent for reagent, _ in preamp_carried)), source=paper_primers,
                reason="The switch-side initiation follows the selected first-strand orientation. "
                       "The cDNA Primer Mix oligos are not printed, so their contact and any primer tail are not drawn.")
    amplified = graph.product("amplified", "amplified cell-barcoded cDNA", MaterialKind.MOLECULAR,
                              state=copied.state, inferred=True, source=inferred_src)
    preamp_program = graph.input("preamp_program",
                                 "98 °C 3 min; 10–14 × (98/67/72 °C) by targeted recovery",
                                 MaterialKind.CONDITION, source=preamp_source)
    graph.react("preamp", "Amplify the switched cDNA",
                StepKind.PCR, ((copied, InputRole.TEMPLATE), *preamp_carried,
                               (preamp_program, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.unavailable(copied.state,
                    reason="A copied adapter-side region is shown as a representative duplex. "
                           "Neither CG00026 Rev B nor Zheng et al. print the two cDNA Primer Mix oligos, "
                           "so their contacts on the copied adapter-side region cannot be placed."))
    graph.declare_reviewed_scope(("preamp_primer_mix", "preamp_primer_components", "copy_from_switch"),
                                 paper_primers)
    graph.declare_reviewed_scope((pre_additive.id, pre_water.id, preamp_program.id), preamp_source)
    cleaned = _cleanup(graph, amplified, "cdna_spri", "SPRIselect 0.6x cDNA cleanup",
                       "cleaned_cdna", "purified amplified cDNA",
                       "short products and PCR reagents in the 0.6x supernatant")
    shear_input = graph.product("shear_input", "51 µl purified amplified cDNA for Covaris",
                                MaterialKind.MOLECULAR, state=cleaned.state)
    cdna_qc = graph.product("cdna_qc", "1 µl amplified cDNA for Bioanalyzer QC",
                             MaterialKind.QC, state=cleaned.state)
    unused_cdna = graph.product("unused_cdna", "purified cDNA remaining after both transfers",
                                MaterialKind.MOLECULAR, state=cleaned.state)
    graph.react("allocate_cdna", "Allocate the cDNA eluate to QC and Covaris shearing",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),),
                (cdna_qc, shear_input, unused_cdna), changes_molecule=False)
    sizing_source = "CG00026 Rev B §§3.5 and 4.1, cDNA QC and Covaris input"
    sizing_chip = graph.input("cdna_sizing_chip", "Agilent Bioanalyzer High Sensitivity chip",
                             MaterialKind.CONDITION, source=sizing_source)
    trace = graph.product("cdna_quality_trace", "Qualitative amplified-cDNA trace",
                          MaterialKind.QC)
    graph.react("assess_cdna_quality", "Assess the separate amplified-cDNA aliquot",
                StepKind.GENERIC, ((cdna_qc, InputRole.TEMPLATE), (sizing_chip, InputRole.CONDITION)),
                (trace,), changes_molecule=False, source=sizing_source)
    graph.mark_terminal(Terminal(trace.id, Disposition.QC,
                                 "Qualitative cDNA check. Covaris uses the separately specified production transfer."))
    graph.declare_reviewed_scope((sizing_chip.id, "assess_cdna_quality"), sizing_source)
    graph.mark_terminal(Terminal(unused_cdna.id, Disposition.UNRESOLVED,
                                 "CG00026 Rev B gives no further transfer for this remainder."))
    shearing = graph.input("covaris", "Covaris M220 acoustic shearing (~200 bp target)",
                           MaterialKind.CONDITION)
    insert = Construct([Segment("sheared cDNA insert (sample-specific sequence)", "XXXXXXXX", placeholder=True)])
    fragment_view = Scene.duplex(list(insert), label="Representative sheared duplex interval")
    fragment_view.note("top", "Insert sequence and break points are sample-specific.")
    fragments = graph.product("fragments", "sheared cDNA fragments", MaterialKind.MOLECULAR,
                              state=fragment_view)
    graph.react("fragment", "Shear the amplified cDNA (Covaris)", StepKind.FRAGMENTATION,
                ((shear_input, InputRole.TEMPLATE), (shearing, InputRole.CONDITION)), (fragments,))
    first_beads = graph.input("shear_first_cut_beads", "SPRIselect for the first cut",
                              MaterialKind.SELECTION)
    transferred = graph.product("shear_first_supernatant", "Transferred first-cut supernatant",
                                MaterialKind.MOLECULAR, state=fragments.state)
    large = graph.product("shear_size_selection_large", "First-cut beads left behind",
                          MaterialKind.WASTE)
    graph.react("shear_first_cut", "Transfer the first-cut supernatant after shearing",
                StepKind.SELECTION, ((fragments, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
                (transferred, large), changes_molecule=False)
    graph.discard(large, "Left behind during the first supernatant transfer.")
    size_beads = graph.input("shear_size_selection_beads", "Fresh SPRIselect for the second cut",
                             MaterialKind.SELECTION)
    sized = graph.product("sized_fragments", "Size-selected sheared fragments", MaterialKind.MOLECULAR,
                          state=transferred.state)
    small = graph.product("shear_size_selection_small", "Second-cut supernatant and washes",
                          MaterialKind.WASTE)
    graph.react("shear_size_selection", "Recover the sheared cDNA from the second bead cut",
                StepKind.SELECTION, ((transferred, InputRole.TEMPLATE), (size_beads, InputRole.SELECTION)),
                (sized, small), changes_molecule=False)
    graph.discard(small, "Removed while the retained beads are washed and the cDNA is eluted.")
    end_mix = graph.input("end_mix", "End Repair & A-tailing enzyme", MaterialKind.CATALYST)
    end_buffer = graph.input("end_buffer", "End Repair and A-tailing Buffer", MaterialKind.CONDITION)
    tailed_view = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphates=(None, None)),
                                 label="Selected dA-tailed cDNA duplex")
    tailed = graph.product("tailed", "End-repaired dA-tailed cDNA fragments",
                           MaterialKind.MOLECULAR, state=tailed_view)
    graph.react("end_prep", "End-repair and dA-tail the selected cDNA fragments",
                StepKind.END_REPAIR, ((sized, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST),
                                     (end_buffer, InputRole.CONDITION)),
                (tailed,))
    adapter = graph.input("r1_adaptor", "R1 Adaptor Mix (Read 1 side; strands not printed in CG00026 Rev B)",
                          MaterialKind.ADAPTER, inferred=True,
                          source="CG00026 Rev B Adaptor Ligation Mix; P5/R1/sample index added in library construction")
    ligase = graph.input("ligase", "DNA Ligase + Ligation Buffer", MaterialKind.CATALYST)
    ready = Scene()
    ready.strand("cDNA fragment", [role("fragment DNA"), Segment("3′ dA", "A")])
    # CG00026 Rev B: R1 (read 1 primer sequence) is added by adaptor ligation and PCR and
    # Read 1 is a standard Illumina primer site that reads the cDNA. The site's 3' end must
    # therefore abut the insert on the ligated adaptor strand; its final T is the ligating dT.
    # How much of the 5' part the adaptor rather than the SI-PCR oligo supplies is not printed.
    ready.anneal("R1 adapter", [role("adaptor 5′ part (not printed by 10x)"),
                                Segment("TruSeq Read 1 3′ tract", il.TRUSEQ_READ1[-12:-1],
                                        "r1", inferred=True),
                                Segment("inferred 3′ dT", il.TRUSEQ_READ1[-1], inferred=True)],
                 to="cDNA fragment", pair=("inferred 3′ dT", "3′ dA"),
                 label="INFERRED — Read 1 site 3′ end on the ligating R1 adaptor strand")
    substrate_end = ready.ligation_end("cDNA fragment", "3′ dA", kind="cohesive",
                                       polarity="3-prime", owner="substrate")
    adapter_end = ready.ligation_end("R1 adapter", "inferred 3′ dT", kind="cohesive",
                                     polarity="3-prime")
    precursor = molecule("Representative pre-index ligated fragment", (
        role("ligated R1 adapter region"), role("cDNA fragment"),
        role("bead-derived sequencing adapter region"),
    ))
    adapted = graph.product("adapted", "R1-adaptor-ligated cDNA fragments",
                            MaterialKind.MOLECULAR, state=precursor, inferred=True, source=inferred_src)
    graph.react("ligate", "INFERRED local A:T end — ligate the R1 Adaptor Mix", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", ready, tailed.state, contact_pairs=((adapter_end, substrate_end),),
                    statement="The source identifies dA tailing followed by R1 adaptor ligation. "
                              "The check covers the aligned ends in the representative contact. "
                              "The R1 Adaptor Mix strands are not printed, so only the ligating 3′ end is drawn."))
    lig1 = _cleanup(graph, adapted, "ligation_cleanup_1", "Post-ligation SPRIselect cleanup 1 (88 µl)",
                    "ligated_1", "purified ligated fragments",
                    "unligated adaptor and ligation reagents in the supernatant")
    ligated = _cleanup(graph, lig1, "ligation_cleanup_2", "Post-ligation SPRIselect cleanup 2 (50 µl)",
                       "ligated", "twice-purified ligated fragments",
                       "residual adaptor in the supernatant")
    si_primer = graph.input("index_forward", "SI-PCR Primer (common; sequence not printed in CG00026 Rev B)",
                            MaterialKind.OLIGO, inferred=True,
                            source="CG00026 Rev B Sample Index PCR Mix")
    indexing_source = "CG00026 Rev B §4.7 Sample Index PCR and §5 Sequencing"
    si_stock = graph.input("index_well_stock", "One selected Single Cell 3′ Sample Index well",
                           MaterialKind.MOLECULAR, source=indexing_source)
    si_plate = graph.product("index_reverse", "Four co-present index oligo species in the selected well",
                             MaterialKind.OLIGO, inferred=True, source=indexing_source)
    graph.react("index_well_components", "Identify the four-species contribution from the selected well",
                StepKind.GENERIC, ((si_stock, InputRole.TEMPLATE),), (si_plate,),
                changes_molecule=False, source=indexing_source,
                reason="CG00026 Rev B states that each well combines four index sequences but does not "
                       "print the four oligos or their primer bodies.")
    water = graph.input("index_pcr_water", "Nuclease-free water in the Sample Index PCR Mix",
                        MaterialKind.CONDITION, source=indexing_source)
    graph.declare_reviewed_scope((si_stock.id, "index_well_components", water.id), indexing_source)
    index_pol = graph.input("index_polymerase", "Amplification Master Mix", MaterialKind.CATALYST)
    indexed = graph.product("indexed", "sample-index PCR product", MaterialKind.LIBRARY, state=final)
    graph.react("index_pcr", "Add the sample index by PCR", StepKind.PCR,
                ((ligated, InputRole.TEMPLATE), (si_primer, InputRole.STRUCTURAL),
                 (si_plate, InputRole.STRUCTURAL), (index_pol, InputRole.CATALYST),
                 (water, InputRole.CONDITION)), (indexed,),
                geometry=PCRGeometry.unavailable(ligated.state,
                    reason="CG00026 Rev B names a common SI-PCR Primer and a well of four index oligos but prints "
                           "neither, so their contacts on the post-ligation precursor cannot be placed."))
    si1 = _cleanup(graph, indexed, "si_cleanup_1", "Post-SI-PCR SPRIselect cleanup 1 (100 µl)",
                   "si_clean_1", "purified indexed library", "PCR reagents and primers in the supernatant",
                   kind=MaterialKind.LIBRARY, state=final)
    library = _cleanup(graph, si1, "si_cleanup_2", "Post-SI-PCR SPRIselect cleanup 2 (50 µl)",
                       "post_index_library", "indexed Chromium 3' v1 library", "residual primers in the supernatant",
                       kind=MaterialKind.LIBRARY, state=final)
    qc_source = "10x CG00026 Rev B §4.11, Post Library Construction Quantification."
    kapa_source = "Roche KR0405 v8.17 (January 2017), pp. 1–2 and 6–7, KK4824."
    sample = graph.product(
        "kapa_library_sample", "Dilutions prepared from a 1 µL completed-library aliquot",
        MaterialKind.MOLECULAR, state=final, source=qc_source)
    retained = graph.product("library", "Indexed library retained for sequencing",
                             MaterialKind.LIBRARY, state=final)
    graph.react("allocate_kapa_sample", "Set aside 1 µL of the completed library for the dilution series",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (sample, retained),
                changes_molecule=False, source=qc_source)
    premix = graph.input("kapa_primer_premix", "KK4824 Library Quantification Primer Premix",
                         MaterialKind.MOLECULAR, source=kapa_source)
    p5_sequence, p7_sequence = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    p5 = graph.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                       state=Construct([seg("KAPA Primer 1", p5_sequence)]))
    p7 = graph.product("kapa_p7", "Primer 2 in the same premix", MaterialKind.OLIGO,
                       state=Construct([seg("KAPA Primer 2", p7_sequence)]))
    graph.react("inventory_kapa_primers", "Identify the two supplied KAPA primer components",
                StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5, p7),
                changes_molecule=False, source=kapa_source)
    qmix = graph.input("kapa_qpcr_master_mix", "KK4824 Universal SYBR FAST qPCR Master Mix",
                       MaterialKind.CATALYST, source=kapa_source)
    standards = graph.input("kapa_dna_standards", "KK4824 DNA standards for independent reference wells",
                            MaterialKind.MOLECULAR, source=kapa_source)
    curve = graph.product("kapa_calibration_curve", "Calibration curve from independent standards",
                          MaterialKind.CONDITION)
    measured_standards = graph.product("kapa_measured_standards", "Assayed KAPA DNA standards",
                                       MaterialKind.QC)
    graph.react("kapa_calibration", "Obtain the calibration curve in separate reference wells",
                StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (curve, measured_standards),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_standards.id, Disposition.QC, "Independent reference wells."))
    assayed = graph.product("kapa_amplified_sample", "Amplified analytical aliquot",
                            MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react("kapa_qpcr", "Amplify the representative library aliquot for quantification",
                StepKind.PCR, ((sample, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                               (p7, InputRole.STRUCTURAL), (qmix, InputRole.CATALYST)),
                (assayed,), geometry=PCRGeometry.exact(
                    sample.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                    PCRPrimer("KAPA Primer 2", p7_sequence),
                    statement="Contacts match the representative canonical P5 and P7 ends. "
                              "CG00026 Rev B §5 identifies the end architecture and the exact "
                              "commercial first-cycle library indexing chemistry remains open."),
                relations=(MolecularRelation.PCR_PRODUCT,), source=qc_source)
    result = graph.product("kapa_qc_result", "Library aliquot after qPCR quantification", MaterialKind.QC)
    graph.react("measure_kapa_sample", "Measure library concentration against the reference curve",
                StepKind.GENERIC, ((assayed, InputRole.TEMPLATE), (curve, InputRole.CONDITION)),
                (result,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(result.id, Disposition.QC, "Outside the sequencing library."))
    graph.declare_reviewed_scope(("allocate_kapa_sample", "kapa_calibration", "kapa_qpcr",
                                  "measure_kapa_sample", retained.id), qc_source)
    graph.declare_reviewed_scope((premix.id, "inventory_kapa_primers", qmix.id, standards.id),
                                 kapa_source)
    graph.sequence(retained, SequencingPlan(library=retained.state, primers=SEQ_PRIMERS,
                   acquired_roles=tuple(p.role for p in SEQ_PRIMERS),
                   read_lengths={"Read 1": 98, "Index 1 (i7)": 14, "Index 2 (i5)": 8, "Read 2": 10}))
    # Checked 2026-10-17 against paper Methods (JATS line 252) and CG00026 Rev B Steps 1–4.
    graph.declare_reviewed_scope([
        "cells", "gems", "partition", "rt_primer", "rt_primer_mix", "rt", "reverse_transcribe",
        "tso", "template_switch", "gem_recovery", "recover", "silane_cleanup",
        "silane_cleanup_beads", "post_rt_spri", "post_rt_spri_beads", "preamp_forward", "preamp_reverse",
        "preamp_polymerase", "preamp", "cdna_spri", "cdna_spri_beads", "allocate_cdna", "covaris", "fragment",
        "shear_first_cut_beads", "shear_first_cut", "shear_size_selection_beads", "shear_size_selection", "end_mix", "end_buffer", "end_prep",
        "r1_adaptor", "ligase", "ligate", "ligation_cleanup_1", "ligation_cleanup_1_beads",
        "ligation_cleanup_2", "ligation_cleanup_2_beads", "index_forward", "index_reverse",
        "index_polymerase", "index_pcr", "si_cleanup_1", "si_cleanup_1_beads", "si_cleanup_2",
        "si_cleanup_2_beads", "post_index_library"], authority)
    return graph.require_publishable()
