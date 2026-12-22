"""Protocol-owned ATAC variant declaration and reaction graph."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import nextera as nx
from types import SimpleNamespace
from dataclasses import replace
from chemdraw import Construct, Scene, Segment, complement_segments, feature
import seqprimers as sp
import illumina as il
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role

VARIANT = SimpleNamespace(
        key="omni-atac",
        title="Omni-ATAC — low-background chromatin accessibility sequencing",
        source='<a href="https://doi.org/10.1038/nmeth.4396">Corces et al., Nature Methods (2017)</a> and Supplementary Protocol 1.',
        summary="NP-40, digitonin and Tween permeabilize cells, a Tween wash removes mitochondria, and PBS is retained during Tn5 transposition; the resulting accessible-DNA fragments enter the original single-index ATAC-seq amplification.",
        caveat="This page follows the defining 2017 Omni-ATAC implementation: an in-house Tn5 transposase (produced by an author for all experiments \"as described previously\", citing Picelli et al. 2014) in a home-made DMF-containing TD buffer, and the original Ad1/Ad2 single-index primers. The article itself does not print the Tn5 loading oligos; the loaded adapters are drawn as the Tn5ME-A, Tn5ME-B and Tn5MErev oligos printed in the cited Picelli et al. 2014 production method (INFERRED to apply to this preparation; consistent with the Ad1/Ad2 primer 3' ends). Later commercial-TDE1 or dual-index implementations are not folded into this construct.",
        first_step="Lyse 50,000 cells in multi-detergent ATAC-RSB",
        first_state="washed, permeabilized nuclei",
        first_note="The defining recipe uses 0.1% NP-40, 0.1% Tween-20 and 0.01% digitonin for 3 minutes on ice, followed by a 0.1% Tween-20 wash before pelleting.",
        transposition_action="Transpose accessible chromatin in the PBS-containing Omni mix",
        transposition_note="The 50-microlitre reaction contains 25 microlitres home-made 2x TD buffer, 2.5 microlitres in-house Tn5 (100 nM final), 16.5 microlitres PBS, 0.01% digitonin and 0.1% Tween-20; incubate 30 minutes at 37 degrees C with 1,000-rpm mixing.",
        cleanup_note="A Zymo DNA Clean & Concentrator-5 column stops transposition. NEBNext 2x Master Mix with Ad1/Ad2 fills the nine-base Tn5 gaps (72 degrees C, 5 min) and pre-amplifies for five cycles; qPCR on a 10% aliquot determines the minimum additional cycles.",
        sequencing_intro="All deep sequencing in the defining article used 2 x 75-bp paired-end reads on a HiSeq4000 (low-depth runs: 2 x 75 bp on a MiSeq), so the two reads enter accessible genomic DNA from opposite mosaic ends. The eight-base Ad2 sample index is molecular content; the Methods do not state the Index 1 cycle count used to read it.",
        read_lengths={"Read 1": 75, "Read 2": 75},
    )
TITLE = VARIANT.title
NOTES = "01_omni_atac.html"
SOURCE = VARIANT.source
SUMMARY = ("The selected deep and low-depth runs each use paired 75-base reads that enter "
           "accessible genomic DNA from opposite mosaic ends. The physical Ad2 index is "
           "eight bases; the article does not state its Index 1 cycle count. The opening tagmented "
           "DNA carries the inferred S5/S7 geometry from the earlier Tn5 transfer, shown "
           "in the full preparation.")
CAVEAT = VARIANT.caveat
# Original Ad1_noMX/Ad2 geometry is an explicitly scoped predecessor
# reference for the SupplementaryProtocol1 Ad1/Ad2 reagents.
ATAC_AD1_NOMX=il.P5+nx.S5+nx.ME[:7]
ATAC_AD2_1=il.P7+"TCGCCTTA"+nx.S7+nx.ME[:6]
ATAC_INDEX_1="TAAGGCGA"
# Corces 2017 Online Methods: transposase "produced and prepared as described
# previously" (ref. 26, Picelli et al. 2014, doi:10.1101/gr.177881.114).  Picelli 2014
# Methods (PMC4248319) print the Illumina-system loading oligos below; they are
# inherited for the in-house Tn5 of this study (applicability inferred).
TN5ME_A = nx.S5 + nx.ME
TN5ME_B = nx.S7 + nx.ME
PICELLI_SOURCE = ('Picelli et al., Genome Res 2014 (doi:10.1101/gr.177881.114), Methods, '
                  'Tn5 transposome assembly: Tn5ME-A, Tn5ME-B and Tn5MErev')


def loaded_adapters():
    """INFERRED in-house Tn5 loading duplexes, inherited from the cited Picelli 2014 oligos."""
    sc = Scene()
    for key, handle, tag, name in (("A", nx.S5, "s5", "S5"), ("B", nx.S7, "s7", "S7")):
        top = f"Tn5ME-{key}"
        me = Segment(f"Tn5ME-{key} mosaic end", nx.ME, "me", inferred=True)
        rev = Segment(f"Tn5MErev ({key})", nx.ME_RC, "me", inferred=True)
        if sc.strands:
            sc.blank(next(reversed(sc.strands)))
        sc.strand(top, [Segment(f"{name} handle of Tn5ME-{key}", handle, tag, inferred=True), me],
                  label=f"INFERRED — Tn5ME-{key} (Picelli 2014)")
        sc.anneal(f"Tn5MErev {key}", [rev], to=top, pair=(rev.name, me.name),
                  label="INFERRED — 5′-phosphorylated Tn5MErev", mod5="p")
    return sc


def final_library():
    lib=Construct([Segment("P5",il.P5,"p5"),Segment("S5",nx.S5,"s5"),
        Segment("left mosaic end",nx.ME,"me",inferred=True),role("accessible genomic DNA"),
        Segment("right mosaic end reverse complement",nx.ME_RC,"me",inferred=True),Segment("S7 reverse complement",nx.S7_RC,"s7"),
        Segment("i7 reverse complement","N"*8,"cbc",placeholder=True,feature=feature("sample_index_i7","sample_index","unknown")),
        Segment("P7 reverse complement",il.P7_RC,"p7")],name="Omni-ATAC original-Ad1/Ad2 reference")
    primers=(sp.NEXTERA["R1"],sp.NEXTERA["I1"],sp.NEXTERA["R2"])
    problems=sp.verify(lib,primers,required_roles=tuple(p.role for p in primers))
    if problems:raise ValueError("Omni-ATAC library: "+"; ".join(problems))
    return lib,primers


def primer_states():
    return (Construct([Segment("Ad1_noMX",ATAC_AD1_NOMX,inferred=True)]),
            Construct([Segment("P7",il.P7,inferred=True),Segment("i7 oligo","N"*8,placeholder=True,inferred=True,feature=feature("sample_index_i7","sample_index","unknown")),
                       Segment("S7 and6ME bases",nx.S7+nx.ME[:6],inferred=True)]))


def gap_filled_template():
    con=Construct([Segment("S5",nx.S5,"s5"),Segment("left mosaic end",nx.ME,"me"),
        role("accessible genomic DNA"),Segment("right mosaic end reverse complement",nx.ME_RC,"me"),
        Segment("S7 reverse complement",nx.S7_RC,"s7")],name="gap-filled heterologous transposition template")
    return Construct([replace(seg,inferred=True) for seg in con],name=con.name)


def staggered_template():
    left, left_me, insert, right_me, right = gap_filled_template().segments
    genomic_gap = Segment("gap-facing genomic sequence", "X" * nx.TAGMENTATION_GAP,
                          placeholder=True, inferred=True)
    genomic_complement, = complement_segments([insert])
    scene = Scene()
    scene.strand("S5 transfer", [left, left_me, genomic_gap, insert],
                 label="INFERRED — S5-bearing transferred strand")
    scene.anneal("S7 transfer",
                 [*complement_segments([right_me, right]), genomic_gap, genomic_complement],
                 to="S5 transfer", pair=(genomic_complement.name, insert.name),
                 unpaired=(genomic_complement.name,), label="INFERRED — S7-bearing transferred strand")
    for strand in ("S5 transfer", "S7 transfer"):
        scene.mark(strand, genomic_gap.name, "9-nt tagmentation gap on the opposite strand")
    return scene

FINAL_LIBRARY,SEQ_PRIMERS=final_library()
FINAL_CAPTION = "INFERRED — complete Tn5 loading-end assignment; The original Ad1_noMX and Ad2 architecture is shown: no i5 index is present. Tn5 supplies the complete 19-bp mosaic ends, while PCR appends P5 on the S5 side and P7 plus one eight-base i7 sample index on the S7 side."
READ_LENGTHS = VARIANT.read_lengths
SEQUENCING_INTRO = VARIANT.sequencing_intro
SEQUENCING_ENDING = ""
SEQUENCING_UNAVAILABLE = ""


def oligos():
    """Displayed oligos; Tn5 loading oligos come from the cited Picelli et al. 2014 method."""
    return (
        f"Ad1_noMX — 5′-{ATAC_AD1_NOMX}-3′",
        f"Ad2.1_TAAGGCGA (example Ad2 member) — 5′-{ATAC_AD2_1}-3′",
        f"Ad2.1 sample-sheet Index 1 value — 5′-{ATAC_INDEX_1}-3′",
        f"Tn5ME-A (inherited from cited Picelli et al. 2014) — 5′-{TN5ME_A}-3′",
        f"Tn5ME-B (inherited from cited Picelli et al. 2014) — 5′-{TN5ME_B}-3′",
        f"Tn5MErev (inherited from cited Picelli et al. 2014) — 5′-[phos]{nx.ME_RC}-3′",
    )

def protocol_graph():
    variant = VARIANT
    source = SOURCE
    graph = ProtocolGraph(TITLE, authority=source)
    cells = graph.input("cells", "fresh input cells", MaterialKind.BIOLOGICAL,
                        state=molecule("fresh cells", (role("nuclear and mitochondrial DNA"),)),
                        primary=True)
    permeabilization = graph.input("permeabilization_mix",
                                   "NP-40, Tween-20 and digitonin in ATAC-RSB",
                                   MaterialKind.CONDITION)
    lysate = graph.product("nuclei_lysate", "Permeabilized nuclei and released material",
                           MaterialKind.MOLECULAR, state=cells.state)
    graph.react("permeabilize", variant.first_step, StepKind.PERMEABILIZATION,
                ((cells, InputRole.TEMPLATE), (permeabilization, InputRole.CONDITION)),
                (lysate,))
    wash_buffer = graph.input("nuclei_wash_buffer", "ATAC-RSB with Tween-20",
                              MaterialKind.CONDITION)
    nuclei = graph.product("nuclei", variant.first_state, MaterialKind.MOLECULAR,
                           state=molecule(variant.first_state, (role("accessible chromatin"),)))
    supernatant = graph.product("nuclei_wash_supernatant", "Removed nuclear wash supernatant",
                                MaterialKind.WASTE)
    graph.react("wash_nuclei", "Wash, pellet and recover the nuclei", StepKind.CLEANUP,
                ((lysate, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)),
                (nuclei, supernatant))
    graph.discard(supernatant, "Removed before nuclei enter the transposition mix.")
    # Corces 2017 Online Methods (PMC5623106 JATS lines 307-313) cite Picelli 2014
    # (ref 26) for the transposase; Author Contributions (line 898) state that S.W.C.
    # produced the Tn5 used in all experiments.  2x TD buffer is the home-made
    # Tris/MgCl2/20% DMF recipe of Supplementary Protocol 1.
    transposome = graph.input("transposome", "In-house Tn5 loaded with Tn5ME-A/B:Tn5MErev duplexes",
                              MaterialKind.MOLECULAR, source=PICELLI_SOURCE)
    tde1 = graph.product("tde1_adapter",
                         "Tn5ME-A and Tn5ME-B loading duplexes of the same preparation (inherited from Picelli 2014)",
                         MaterialKind.ADAPTER, inferred=True, state=loaded_adapters(), source=PICELLI_SOURCE)
    tn5 = graph.product("tn5", "Tn5 activity of the same preparation (100 nM in the transposition reaction)",
                        MaterialKind.CATALYST)
    graph.react("transposome_roles", "Identify adapter and catalyst roles of the transposome",
                StepKind.GENERIC, ((transposome, InputRole.TEMPLATE),), (tde1, tn5),
                changes_molecule=False)
    mix=graph.input("transposition_mix","50µl mix:25µl home-made2×TD,16.5µl PBS,0.01%digitonin,0.1%Tween20;37°C30min1000rpm",MaterialKind.CONDITION)
    tagged = graph.product("tagged", "INFERRED — heterologously tagmented accessible-DNA end reference",
                           MaterialKind.MOLECULAR, state=staggered_template())
    non_library = graph.product("non_library", "S5/S5, S7/S7 and other unusable products",
                                MaterialKind.MOLECULAR)
    graph.react("tagment", variant.transposition_action, StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE), (tde1, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST),(mix,InputRole.CONDITION)), (tagged, non_library))
    cleanup = graph.input("cleanup_beads", "Zymo DNA Clean & Concentrator-5 column (21 µl elution)",
                          MaterialKind.SELECTION)
    purified = graph.product("purified", "purified tagmented accessible-DNA fragments",
                             MaterialKind.MOLECULAR, state=tagged.state)
    cleanup_waste = graph.product("cleanup_waste", "removed transposition reagents and short products",
                                  MaterialKind.WASTE)
    possible_other = graph.product("possible_other_purified", "Possible recovered material with other end combinations",
                                    MaterialKind.MOLECULAR)
    graph.react("cleanup", "Stop transposition and purify tagged DNA", StepKind.CLEANUP,
                ((tagged, InputRole.TEMPLATE), (non_library, InputRole.TEMPLATE),
                 (cleanup, InputRole.SELECTION)),
                (purified, possible_other, cleanup_waste))
    graph.discard(cleanup_waste, "is removed during the post-transposition cleanup")
    graph.mark_terminal(Terminal(possible_other.id, Disposition.UNRESOLVED,
                                 "Class-specific column recovery and later amplification remain open."))
    ad1 = graph.input("ad1_primer", "Ad1_noMX amplification primer reference", MaterialKind.OLIGO,state=primer_states()[0],inferred=True)
    ad2 = graph.input("ad2_primer", "indexed Ad2 amplification primer reference", MaterialKind.OLIGO,state=primer_states()[1],inferred=True)
    polymerase = graph.input("polymerase", "NEBNext 2x Master Mix",
                            MaterialKind.CATALYST)
    gap_fill_condition = graph.input("gap_fill_condition", "72 °C, 5 min", MaterialKind.CONDITION)
    preamp_condition = graph.input("preamp_condition", "98 °C, then 5 cycles of 98 °C, 63 °C, 72 °C",
                                   MaterialKind.CONDITION)
    production_mix = ((ad1, InputRole.STRUCTURAL), (ad2, InputRole.STRUCTURAL),
                      (polymerase, InputRole.CATALYST))
    extended=graph.product("gap_filled","gap-filled accessible-DNA template",MaterialKind.MOLECULAR,state=gap_filled_template(),inferred=True)
    graph.react("gap_fill","INFERRED — extension fills the nine-base gaps opposite each transferred strand",StepKind.EXTENSION,
        ((purified,InputRole.TEMPLATE), *production_mix,(gap_fill_condition,InputRole.CONDITION)),(extended,))
    forward,reverse=("".join(x.top for x in con) for con in primer_states())
    preamp = graph.product("preamp", "five-cycle pre-amplified ATAC library",
                           MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("pre_amplify", "INFERRED — five-cycle preamplification of the end-reference template", StepKind.PCR,
                ((extended, InputRole.TEMPLATE), *production_mix, (preamp_condition, InputRole.CONDITION)),
                (preamp,), geometry=PCRGeometry.exact(extended.state,PCRPrimer("Ad1",forward),PCRPrimer("Ad2",reverse),
                    statement="Source-qualified primer-family footprints are checked on the gap-filled precursor; this relation does not validate transposition or gap filling."), relations=(MolecularRelation.PCR_PRODUCT,))
    remainder = graph.product("preamp_remainder", "remaining 45 µl pre-amplified reaction",
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    qc_template = graph.product("qpcr_aliquot", "5 µl aliquot of the pre-amplified reaction",
                                MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("split_qpcr", "Reserve a 5 µl aliquot for analytical qPCR", StepKind.SPLIT,
                ((preamp, InputRole.TEMPLATE),), (remainder, qc_template))
    qpcr_ad1 = graph.input("qpcr_ad1", "Analytical Ad1 addition", MaterialKind.OLIGO,
                           state=ad1.state, inferred=True)
    qpcr_ad2 = graph.input("qpcr_ad2", "Analytical Ad2 addition", MaterialKind.OLIGO,
                           state=ad2.state, inferred=True)
    qpcr_polymerase = graph.input("qpcr_polymerase", "Analytical NEBNext 2× Master Mix",
                                  MaterialKind.CATALYST)
    qpcr_dye = graph.input("qpcr_dye", "Analytical SYBR Green and water",
                           MaterialKind.CONDITION)
    qc = graph.product("qpcr_product", "Amplified analytical aliquot retained for fluorescence QC",
                       MaterialKind.QC, state=FINAL_LIBRARY)
    extra_cycles = graph.product("extra_cycles",
                                 "Additional cycle decision calculated from the analytical qPCR profile",
                                 MaterialKind.CONDITION)
    graph.react("choose_cycles", "Amplify the separate SYBR aliquot and interpret its fluorescence profile",
                StepKind.PCR,
                ((qc_template, InputRole.TEMPLATE), (qpcr_ad1, InputRole.STRUCTURAL),
                 (qpcr_ad2, InputRole.STRUCTURAL), (qpcr_polymerase, InputRole.CATALYST),
                 (qpcr_dye, InputRole.CONDITION)), (qc, extra_cycles),
                geometry=PCRGeometry.exact(qc_template.state, PCRPrimer("Ad1", forward),
                                           PCRPrimer("Ad2", reverse),
                    statement="Supplementary Protocol 1 specifies separate analytical Ad1 and Ad2 additions. "
                              "Both primer-family sites are computed on the pre-amplified aliquot."), relations=(MolecularRelation.PCR_PRODUCT,))
    graph.mark_terminal(Terminal(qc.id, Disposition.QC,
                                 "The aliquot's fluorescent DNA stays in the analytical branch."))
    # Supplementary Protocol 1 returns the remaining 45 µl to the cycler with
    # its original reagent allocations when the fluorescence decision requires more cycles.
    amplified = graph.product("amplified", "final-amplified ATAC library",
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("final_amplify", "Resume amplification if qPCR indicates additional cycles", StepKind.PCR,
                ((remainder, InputRole.TEMPLATE), (ad1, InputRole.STRUCTURAL),
                 (ad2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (extra_cycles, InputRole.CONDITION)),
                (amplified,), geometry=PCRGeometry.exact(remainder.state,PCRPrimer("Ad1",forward),PCRPrimer("Ad2",reverse),
                    statement="Continued PCR uses the actual preamplified remainder with the same Ad1 and indexed Ad2 primers. The study does not report which Ad2 index member each library received."), relations=(MolecularRelation.PCR_PRODUCT,))
    final_column = graph.input("final_column", "second Zymo DCC-5 column (20 µl water elution)",
                               MaterialKind.SELECTION)
    final = graph.product("library", "column-purified Omni-ATAC library",
                          MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    final_waste = graph.product("final_column_waste", "PCR reagents removed by the column",
                                MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify the final PCR on a Zymo column", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (final_column, InputRole.SELECTION)),
                (final, final_waste))
    graph.discard(final_waste, "is removed in the column flow-through and washes")
    quant_source = "Published Omni-ATAC Supplementary Protocol 1, Quantify library concentration."
    quant_aliquot = graph.product("final_qpcr_sample", "Aliquot for KAPA library quantification",
                                  MaterialKind.MOLECULAR, state=final.state)
    retained = graph.product("quantified_library", "Indexed library retained for pooling", MaterialKind.LIBRARY,
                             state=final.state)
    graph.react("allocate_final_qpcr", "Reserve a dilution aliquot for final library quantification",
                StepKind.SPLIT, ((final, InputRole.TEMPLATE),), (quant_aliquot, retained),
                changes_molecule=False, source=quant_source)
    kapa_source = "KAPA Library Quantification Kit KR0405 v8.17 (January 2017), pp. 1–2, KK4854."
    kapa_p5, kapa_p7 = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    premix = graph.input("kapa_primer_premix", "KK4854 Library Quantification Primer Premix",
                         MaterialKind.MOLECULAR, source=kapa_source)
    kapa_forward = graph.product("kapa_p5", "Primer 1 in the shared KAPA premix", MaterialKind.OLIGO,
                                 state=Construct([Segment("KAPA Primer 1", kapa_p5)]), source=kapa_source)
    kapa_reverse = graph.product("kapa_p7", "Primer 2 in the shared KAPA premix", MaterialKind.OLIGO,
                                 state=Construct([Segment("KAPA Primer 2", kapa_p7)]), source=kapa_source)
    graph.react("inventory_kapa_primers", "Identify the two primer components of the KAPA premix",
                StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (kapa_forward, kapa_reverse),
                changes_molecule=False, source=kapa_source)
    quantification = graph.input("final_quantification_assay", "KK4854 SYBR FAST qPCR Master Mix",
                                 MaterialKind.CATALYST, source=kapa_source)
    measured = graph.product("assayed_final_qpcr_sample", "Amplified analytical aliquot",
                             MaterialKind.QC, state=final.state)
    graph.react("measure_final_qpcr", "Amplify the separate library aliquot for KAPA quantification",
                StepKind.PCR, ((quant_aliquot, InputRole.TEMPLATE), (kapa_forward, InputRole.STRUCTURAL),
                               (kapa_reverse, InputRole.STRUCTURAL), (quantification, InputRole.CATALYST)),
                (measured,), source=quant_source,
                geometry=PCRGeometry.exact(
                    quant_aliquot.state, PCRPrimer("KAPA Primer 1", kapa_p5), PCRPrimer("KAPA Primer 2", kapa_p7),
                    statement="The January 2017 KK4854 primer pair binds the terminal P5 and P7 ends. "
                              "The calibration standards are run separately."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    standards = graph.input("kapa_standards", "Independent KAPA calibration standards",
                            MaterialKind.MOLECULAR, source=quant_source)
    curve = graph.product("kapa_standard_curve", "Concentration calibration curve", MaterialKind.CONDITION)
    reference_wells = graph.product("kapa_run_standards", "Assayed reference wells", MaterialKind.QC)
    graph.react("calibrate_quantification", "Run independent standards to establish the calibration curve",
                StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (reference_wells, curve),
                source=quant_source, changes_molecule=False)
    graph.mark_terminal(Terminal(reference_wells.id, Disposition.QC, "Independent standards."))
    concentration = graph.product("final_concentration", "Library concentration estimated from the qPCR",
                                  MaterialKind.QC)
    graph.react("interpret_quantification", "Read the sample against the standard curve",
                StepKind.GENERIC, ((measured, InputRole.TEMPLATE), (curve, InputRole.CONDITION)),
                (concentration,), source=quant_source, changes_molecule=False)
    graph.mark_terminal(Terminal(concentration.id, Disposition.QC, "Independent analytical reactions."))
    graph.declare_reviewed_scope(("allocate_final_qpcr", "measure_final_qpcr", standards.id,
                                  "calibrate_quantification", "interpret_quantification"), quant_source)
    graph.declare_reviewed_scope((premix.id, "inventory_kapa_primers", kapa_forward.id,
                                  kapa_reverse.id, quantification.id), kapa_source)
    sequencing_source = 'Published Omni-ATAC Online Methods, Sequencing, JATS lines 265–272.'
    other_libraries = graph.input("other_indexed_libraries",
                                  "Other separately prepared libraries in the deep sequencing pool",
                                  MaterialKind.LIBRARY, source=sequencing_source)
    pooled = graph.product("deep_library_pool", "Pooled Omni-ATAC libraries before PAGE",
                           MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("pool_libraries", "Pool the indexed libraries before preparative PAGE", StepKind.POOL,
                ((retained, InputRole.TEMPLATE), (other_libraries, InputRole.TEMPLATE)), (pooled,),
                changes_molecule=False, source=sequencing_source)
    page_gel = graph.input("page_gel", "PAGE gel size selection of pooled libraries (>100 bp)",
                           MaterialKind.SELECTION, source=sequencing_source)
    gel_fraction = graph.product("selected_gel_fraction", "Gel fraction containing pooled library DNA >100 bp",
                                 MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    primer_waste = graph.product("excess_primers", "Excluded gel material, including excess primers",
                                 MaterialKind.WASTE)
    graph.react("page_select", "Select the pooled library region above 100 bp on PAGE",
                StepKind.SELECTION,
                ((pooled, InputRole.TEMPLATE), (page_gel, InputRole.SELECTION)),
                (gel_fraction, primer_waste), changes_molecule=False, source=sequencing_source)
    graph.discard(primer_waste, "Excluded by selecting the library region above 100 bp.")
    selected = graph.product("size_selected", "Recovered PAGE-purified Omni-ATAC sequencing pool",
                             MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    gel_remainder = graph.product("page_recovery_remainder", "Gel material outside the recovered DNA solution",
                                  MaterialKind.WASTE)
    graph.react("page_recover", "Recover the selected DNA for deep sequencing", StepKind.CLEANUP,
                ((gel_fraction, InputRole.TEMPLATE),), (selected, gel_remainder),
                changes_molecule=False, source=sequencing_source,
                reason="The article gives the size interval and instrument. The extraction and loading conditions are unassigned.")
    graph.discard(gel_remainder, "Gel material does not enter the recovered sequencing pool.")
    graph.sequence(selected, SequencingPlan(library=FINAL_LIBRARY,
                                            primers=tuple(SEQ_PRIMERS), acquired_roles=("Read 1", "Read 2"),
                                            unassigned_roles=("Index 1 (i7)",), read_lengths=READ_LENGTHS,
        limitation="The defining article specifies2×75 reads; the molecular Ad2 index length does not establish acquired index cycles."))
    graph.declare_reviewed_scope([
        "cells", "permeabilization_mix", "permeabilize", "nuclei_wash_buffer",
        "wash_nuclei", "transposome", "transposome_roles", "tde1_adapter", "tn5",
        "transposition_mix", "tagment", "cleanup_beads", "cleanup", "ad1_primer", "ad2_primer",
        "polymerase", "gap_fill_condition", "preamp_condition", "gap_fill", "pre_amplify", "split_qpcr", "qpcr_ad1", "qpcr_ad2",
        "qpcr_polymerase", "qpcr_dye", "choose_cycles", "library",
        "preamp_remainder", "extra_cycles", "amplified", "final_amplify",
        "final_column", "final_column_waste", "final_cleanup", "page_gel",
        "size_selected", "excess_primers", "page_select", "other_indexed_libraries",
        "pool_libraries", "page_recover"], source)
    return graph.require_publishable()
