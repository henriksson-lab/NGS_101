"""snapTotal-seq: MALBAC/template-switch total-RNA amplification and tag library.

Authority: Niu, Luo & Zong, Nat. Commun. 15:5941 (2024), PMC11251146 JATS
Methods (cell lysis/RT/amplification and "Sequencing library construction")
and Supplementary Data 12 (MOESM15 workbook, "Sequence of DNA oligos used in
snapTotal-seq").  The page draws the paper's standard-Illumina-primer option.
"""
import illumina as il
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, Scene, Segment, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import ThreePrimeOverhangAdapter, dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer, PrimerExtension, PCRStrandContact, StrandPCRGeometry
from assembly_geometry import pcr_product
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)

TITLE = "snapTotal-seq — single-cell total-RNA sequencing"
NOTES = "01_snaptotal-seq.html"
DOI = "https://doi.org/10.1038/s41467-024-50291-3"
SOURCE = (f'Defining source: <a href="{DOI}">Niu, Luo &amp; Zong, <i>Nature Communications</i> '
          '15:5941 (2024)</a>, Methods and Supplementary Data 12.')
SUMMARY = ("The drawn standard-primer alternative reads transcript-derived sequence "
           "in Read 1. Read 2 carries the cell barcode at bases 1–8 and the UMI at "
           "bases 44–48. The original NextSeq 500 analysis instead extracted the "
           "UMI from the first five bases of custom Read 2. That primer placement "
           "remains unresolved.")

# Supplementary Data 12 (MOESM15), transcribed verbatim (spaces removed).
GAT27 = "GTGAGTGATGGTTGAGGATGTGTGGAG"
UMI_FEATURE=feature("umi","umi","random")
RT_PRIMERS = {"GAT27-5N-3G": GAT27 + "NNNNN" + "GGG",
              "GAT27-5N-3T": GAT27 + "NNNNN" + "TTT",
              "GAT27-5N-dT": GAT27 + "NNNNN" + "T" * 12}
CELL_BARCODE_PRIMER = "GTGTGCTCTTCCGATCT" + "NNNNNNNN" + "AGGAG" + "AGTGTGAGTGATGGTTGAGGATGTGTGGAG"
ADAPTER_DSC = "GCACGACATCTGCTAACGCAGTA" + "GTGTGCTCTTCCGATCT"
TRUSEQ_P5_INDEX = ("AATGATACGGCGACCACCGAGATCTACAC" + "NNNNNNNN"
                   + "ACACTCTTTCCCTACACGACGCTCTTCCGATCT")
Y_COMPLEMENT = "GATCGGAAGAGCACACGTCTGAACTCCAGTCACATCTCGTATGCCGTCTTCTGCTTG"  # printed P*
ADAPTER_PCR = "GCACGACATCTGCTAACGCAGTA"
ILLUMINA_P5 = "AATGATACGGCGACCACCGAGA"
ADAPTER_P7 = "CAAGCAGAAGACGGCATACGAGATGCACGACATCTGCTAACGCAGTA"
TRUSEQ_P7_ARM = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
TRUSEQ_P7_EXAMPLE = "CAAGCAGAAGACGGCATACGAGAT" + "CGAGTAAT" + TRUSEQ_P7_ARM  # example index
CUSTOM_READ2 = "AGAGGTGAGTGAGTGATGGTTGAGGATGTGTGGAG"
CUSTOM_I7 = "CTCCACACATCCTCAACCATCACTCACTCACCTCT"

# The spacer between the cell barcode and the UMI is the cell-barcode primer's
# 3' 35 nt (AGGAG + 30 nt), read in Read 2 as bases 9-43 (Methods: barcode 1-8, UMI 44-48).
_SPACER = CELL_BARCODE_PRIMER[-35:]
if not _SPACER.endswith(GAT27):
    raise AssertionError("cell-barcode primer must end in GAT27")
if revcomp(CUSTOM_READ2) != CUSTOM_I7:
    raise AssertionError("custom i7 primer is printed as the reverse complement of Read 2")

SAMPLE_INDEX_I7 = feature("sample_index_i7", "sample_index", "unknown",
                          note="CGAGTAAT is printed only as an example index")
FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5"),
    seg("i5 library barcode", "J" * 8, "cbc", placeholder=True,
        feature=feature("library_barcode_i5", "sample_index", "unknown",
                        note="Supplementary Data 12 'cell barcode 2 (library barcode)' NNNNNNNN")),
    seg("Read 1 arm", il.TRUSEQ_READ1, "r1"),
    seg("captured RNA sequence (with RT-primer 3′ anchor)", "X" * 42, placeholder=True),
    seg("UMI", "U" * 5, "umi", placeholder=True, feature=UMI_FEATURE),
    seg("GAT27/AGGAG spacer", revcomp(_SPACER)),
    seg("cell barcode", "B" * 8, "cbc", placeholder=True,
        feature=feature("cell_barcode", "cell_barcode", "unknown",
                        note="printed only as NNNNNNNN in Supplementary Data 12")),
    seg("Read 2 / Index 1 arm", revcomp(TRUSEQ_P7_ARM), "r2"),
    seg("i7 reverse complement", "I" * 8, "cbc", placeholder=True,
        feature=SAMPLE_INDEX_I7),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="snapTotal-seq standard-primer library")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS,
                      required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _problems:
    raise ValueError("; ".join(_problems))

FINAL_CAPTION = ("Standard-Illumina option (TruSeq-P7 primer in the final PCR): Read 1 reads the "
                 "captured RNA from the ligated Y-adapter end; Read 2 reads the 8-nt cell barcode "
                 "(bases 1–8), the 35-nt primer-derived spacer and the 5-nt UMI (bases 44–48).")
SEQUENCING_INTRO = ("Drawn for the standard-primer alternative. The original NextSeq 500 runs used "
                    "Adapter-P7 and custom Read 2 / i7 primers, whose site is discussed in the "
                    "discrepancy notice above. The Reporting Summary confirms the printed primer orders. "
                    "Its first-five-base Read 2 UMI extraction describes the reported analysis. "
                    "The standard-primer alternative places its UMI at bases 44–48.")
Y_ADAPTER = ThreePrimeOverhangAdapter("snapTotal-seq Y-adapter ligating stem",
                                      TRUSEQ_P5_INDEX[-13:], Y_COMPLEMENT[:12])


def oligos():
    rows = [f"<b>{name}</b> — 5′-{seq}-3′ (NNNNN: UMI)" for name, seq in RT_PRIMERS.items()]
    rows += [f"<b>GAT27</b> (cDNA PCR) — 5′-{GAT27}-3′",
             f"<b>Cell barcode primer</b> — 5′-{CELL_BARCODE_PRIMER}-3′ (NNNNNNNN: cell barcode)",
             f"<b>Adapter-DSC</b> — 5′-{ADAPTER_DSC}-3′",
             f"<b>Truseq-P5-index primer</b> (Y-adapter strand) — 5′-{TRUSEQ_P5_INDEX}-3′",
             f"<b>Y-shape complementary sequence</b> — 5′-P*{Y_COMPLEMENT}-3′ (P*: as printed, 5′ phosphate)",
             f"<b>Adapter-PCR</b> — 5′-{ADAPTER_PCR}-3′; <b>Illumina-P5</b> — 5′-{ILLUMINA_P5}-3′",
             f"<b>Adapter-P7</b> (custom-sequencing final PCR) — 5′-{ADAPTER_P7}-3′",
             f"<b>Truseq-P7</b> (standard final PCR; CGAGTAAT is an example index) — 5′-{TRUSEQ_P7_EXAMPLE}-3′",
             f"<b>Custom Read 2</b> — 5′-{CUSTOM_READ2}-3′; <b>custom Index i7</b> — 5′-{CUSTOM_I7}-3′"]
    return rows


def protocol_graph():
    src = f"Niu et al. 2024 ({DOI}) Methods"
    graph = ProtocolGraph("snapTotal-seq", authority=f"Defining source: {DOI}")
    rna = graph.input("total_rna", "single-cell lysate total RNA (42 °C, 3.5 min lysis)",
                      MaterialKind.BIOLOGICAL, primary=True)
    malbac = graph.input("malbac_primer", "GAT27-5N-3G / -3T / -dT primer mix (in lysis buffer)",
                         MaterialKind.OLIGO, state=tuple(RT_PRIMERS.values()))
    rt = graph.input("reverse_transcriptase", "Maxima H Minus reverse transcriptase",
                     MaterialKind.CATALYST)
    cdna = graph.product("first_strand_cdna", "multiply primed total-RNA cDNA", MaterialKind.MOLECULAR)
    graph.react("reverse_transcription",
                "10 cycles 8→15→20→30→42→50 °C multiple annealing and extension",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna, InputRole.TEMPLATE), (malbac, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna,))
    native = Construct([
        Segment("RT-primer GAT27",GAT27),
        Segment("RT-primer UMI","N"*5,placeholder=True,feature=UMI_FEATURE),
        Segment("Primer anchor, copied RNA and switch register","[cDNA interval]",placeholder=True),
        Segment("Copied GAT27 from the template-switch primer",revcomp(GAT27)),
    ],name="Representative GAT27-flanked switched first strand")
    native_view=Scene()
    native_view.strand("Switched first strand",list(native),label=native.name)
    switched = graph.product("switched_cdna", "template-switched cDNA with both GAT27 sites",
                             MaterialKind.MOLECULAR,state=native_view,chemical_state=native)
    graph.react("template_switch",
                "Template-switch onto the same MALBAC primers (no separate TSO); 74 °C inactivation",
                StepKind.TEMPLATE_SWITCHING,
                ((cdna, InputRole.TEMPLATE), (malbac, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (switched,))
    gat27_body=Construct([Segment("GAT27 cDNA amplification primer",GAT27)],name="GAT27")
    gat27 = graph.input("gat27_primer", "GAT27 primer stock", MaterialKind.OLIGO,state=gat27_body)
    first_primer=graph.product("first_gat27","GAT27 primer contribution to the first copy",
                               MaterialKind.OLIGO,state=gat27_body)
    later_primer=graph.product("later_gat27","Remaining GAT27 from the same addition",
                               MaterialKind.OLIGO,state=gat27_body)
    graph.react("gat27_allocation","Account for uses of one GAT27 primer addition",
                StepKind.SPLIT,((gat27,InputRole.TEMPLATE),),(first_primer,later_primer))
    gotaq = graph.input("gotaq", "GoTaq Flexi DNA polymerase", MaterialKind.CATALYST)
    extension=PrimerExtension(native,gat27_body,len(GAT27),
        "The single GAT27 primer first binds the copied template-switch handle of the native strand.")
    copied_reference=extension.product("First complementary GAT27 copy")
    duplex=Scene.duplex(list(native),label="Representative paired GAT27 PCR intermediate",
                        unpaired=("Primer anchor, copied RNA and switch register'",))
    paired=graph.product("paired_malbac","Representative paired GAT27 intermediate",
                         MaterialKind.MOLECULAR,state=duplex,chemical_state=copied_reference)
    graph.react("malbac_first_copy","Copy the switched strand within the source amplification",
                StepKind.EXTENSION,((switched,InputRole.TEMPLATE),(first_primer,InputRole.STRUCTURAL),
                (gotaq,InputRole.CATALYST)),(paired,),geometry=extension)
    geometry=PCRGeometry.symmetric(native,PCRPrimer("GAT27",GAT27,anneal_nt=len(GAT27)),
         statement="The source GAT27 primer binds opposite sites after the first copy. "
                   "The transcript and template-switch register are unresolved.")
    product=pcr_product(geometry,gat27_body,gat27_body,
                        name="Representative paired GAT27 cDNA",whole_placeholders=True)
    amplified = graph.product("amplified_cdna", "GAT27-amplified cDNA", MaterialKind.MOLECULAR,
                              state=product)
    graph.react("malbac_pcr", "Amplify paired cDNA within the source 23–26-cycle GAT27 program",
                StepKind.PCR,
                ((paired, InputRole.TEMPLATE), (later_primer, InputRole.STRUCTURAL),
                 (gotaq, InputRole.CATALYST)), (amplified,),geometry=geometry)
    barcode_primer = graph.input("barcode_dsc_primer", "cell barcode primer (8-nt cell barcode)",
                                 MaterialKind.OLIGO, state=CELL_BARCODE_PRIMER)
    deep_vent = graph.input("polymerase", "Deep Vent (exo-) DNA polymerase", MaterialKind.CATALYST)
    barcoded = graph.product("barcoded_cdna", "one-end cell-barcoded cDNA", MaterialKind.MOLECULAR)
    graph.react("barcode_conversion",
                "Double-strand conversion: 15 cycles 63/72 °C, EDTA stop",
                StepKind.EXTENSION,
                ((amplified, InputRole.TEMPLATE), (barcode_primer, InputRole.STRUCTURAL),
                 (deep_vent, InputRole.CATALYST)), (barcoded,))
    shear = graph.input("shearing_condition", "pool 4 µL/cell, 1.1X AMPure, Covaris S220 to "
                        "150–250 bp, 1.8X AMPure", MaterialKind.CONDITION)
    sheared = graph.product("sheared_fragments", "pooled sheared cDNA fragments",
                            MaterialKind.MOLECULAR)
    graph.react("shear", "Pool, purify and sonicate the barcoded cDNA", StepKind.FRAGMENTATION,
                ((barcoded, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (sheared,))
    adapter_dsc = graph.input("adapter_dsc", "Adapter-DSC primer", MaterialKind.OLIGO,
                              state=ADAPTER_DSC)
    handled = graph.product("handle_fragments",
                            "fragments; tagged ones gain the Adapter-DSC handle (untagged carried along)",
                            MaterialKind.MOLECULAR)
    graph.react("enrich", "Second double-strand conversion: 6 cycles 56/72 °C, 1.4X AMPure",
                StepKind.EXTENSION,
                ((sheared, InputRole.TEMPLATE), (adapter_dsc, InputRole.STRUCTURAL),
                 (deep_vent, InputRole.CATALYST)), (handled,))
    klenow = graph.input("tailing_polymerase", "Klenow fragment (3′→5′ exo-), dATP",
                         MaterialKind.CATALYST)
    tailed_construct = repair_and_dA_tail(Construct([seg("tagged cDNA fragment", "X" * 36,
                                                         placeholder=True)]))
    tailed = graph.product("tailed_fragments", "dA-tailed fragments", MaterialKind.MOLECULAR,
                           state=dA_tailed_scene(tailed_construct))
    graph.react("da_tail", "Add 3′ dA (room temperature, 30 min; no separate end repair is "
                "described), 1.4X AMPure", StepKind.TAILING,
                ((handled, InputRole.TEMPLATE), (klenow, InputRole.CATALYST)), (tailed,))
    adapter = graph.input("y_adapter", "Y-shape adapter (Truseq-P5-index primer + P*-complement)",
                          MaterialKind.ADAPTER, state=(TRUSEQ_P5_INDEX, Y_COMPLEMENT))
    ligase = graph.input("ligase", "Quick Ligase", MaterialKind.CATALYST)
    adapter_view = Scene()
    donor_stem = Segment("Y-adapter index strand stem", Y_ADAPTER.core)
    donor_tip = Segment("Y-adapter 3′ dT", Y_ADAPTER.overhang_3)
    adapter_arm = Segment("Y-adapter complement stem", Y_ADAPTER.bottom)
    adapter_flank = Segment("Y-adapter complement beyond the paired stem",
                            Y_COMPLEMENT[len(Y_ADAPTER.bottom):])
    adapter_view.strand("adapter top", [donor_stem, donor_tip])
    adapter_view.anneal("adapter bottom", [adapter_arm, adapter_flank], to="adapter top",
                       pair=(adapter_arm.name, donor_stem.name), unpaired=(adapter_flank.name,),
                       mod5="phosphate")
    donor_end = adapter_view.overhang("adapter top", donor_tip.name, polarity="3-prime")
    recipient_end = next(end for end in tailed.state.overhangs if end.strand == "top")
    insert_end = tailed.state.strands[recipient_end.strand].segs
    ligated_view = Scene()
    ligated_view.strand("ligation precursor", [*insert_end, adapter_arm, adapter_flank],
                       label="INFERRED — selected adapter-bearing cDNA strand")
    ligated_view.junction("ligation precursor", recipient_end.first, adapter_arm.name,
                          "Selected cDNA-to-Y-adapter bond")
    precursor = graph.product("adapter_ligated", "Y-adapter-ligated fragments",
                              MaterialKind.MOLECULAR, state=ligated_view)
    graph.react("adapter_ligation", "Ligate the Y adapter (RT, 20 min)",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (precursor,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, adapter_view,
                    contact_pairs=((donor_end, recipient_end),),
                    statement="Supplementary Data 12 prints both Y-adapter strands; the "
                    "Truseq-P5-index strand ends in 3′-T and the complement carries P*."))
    ligation_workup_source = (
        "Published snapTotal-seq Methods, Single-cell RNA expression library construction, "
        "ligation quench and first library PCR"
    )
    edta = graph.input("ligation_edta", "Published ligation EDTA quench", MaterialKind.CONDITION)
    quenched = graph.product("quenched_ligation", "Quenched ligation mixture",
                             MaterialKind.MOLECULAR, state=precursor.state)
    graph.react("quench_ligation", "Quench the adapter ligation", StepKind.QUENCHING,
                ((precursor, InputRole.TEMPLATE), (edta, InputRole.CONDITION)),
                (quenched,), changes_molecule=False, source=ligation_workup_source)
    ligation_beads = graph.input("ligation_cleanup_beads", "1.2× AMPure XP",
                                MaterialKind.SELECTION)
    recovered = graph.product("recovered_ligation", "Purified library-ligation stock",
                              MaterialKind.MOLECULAR, state=quenched.state)
    removed = graph.product("ligation_cleanup_excluded", "Ligation cleanup excluded fractions",
                            MaterialKind.WASTE)
    graph.react("clean_ligation", "Recover ligation products before the first PCR",
                StepKind.CLEANUP,
                ((quenched, InputRole.TEMPLATE), (ligation_beads, InputRole.SELECTION)),
                (recovered, removed), source=ligation_workup_source)
    graph.discard(removed, "Excluded by the published post-ligation AMPure cleanup.")
    pcr_source = "Published snapTotal-seq Methods, Sequencing library construction"
    def pcr_aliquot(template, key, volume):
        sample = graph.product(key, f"{volume} µL PCR template", MaterialKind.MOLECULAR,
                               state=template.state)
        remainder = graph.product(key + "_remainder", "Remaining template stock",
                                  MaterialKind.MOLECULAR, state=template.state)
        graph.react(key + "_allocate", f"Withdraw {volume} µL for PCR", StepKind.SPLIT,
                    ((template, InputRole.TEMPLATE),), (sample, remainder),
                    changes_molecule=False, source=pcr_source)
        graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                     "The source does not assign the remaining stock."))
        graph.declare_reviewed_scope((key + "_allocate",), pcr_source)
        return sample

    ligation_template = pcr_aliquot(recovered, "ligation_pcr_template", 6)
    adapter_pcr = graph.input("adapter_pcr_primer", "Adapter-PCR primer", MaterialKind.OLIGO,
                              state=ADAPTER_PCR)
    p5 = graph.input("p5_primer", "Illumina-P5 primer", MaterialKind.OLIGO,
                     state=ILLUMINA_P5)
    pcr_buffer = graph.input("library_pcr_buffer", "ThermoPol Buffer",
                             MaterialKind.CONDITION, source=pcr_source)
    pcr_dntps = graph.input("library_pcr_dntps", "dNTP mix for library amplification",
                            MaterialKind.MOLECULAR, source=pcr_source)
    pcr_supplies = ((pcr_buffer, InputRole.CONDITION), (pcr_dntps, InputRole.STRUCTURAL))
    graph.declare_reviewed_scope((pcr_buffer.id, pcr_dntps.id), pcr_source)
    amplified_lib = graph.product("ligation_pcr_product", "handle-to-P5 amplified fragments",
                                  MaterialKind.MOLECULAR)
    graph.react("ligation_pcr", "Amplify ligation products: Adapter-PCR + Illumina-P5, 10 cycles",
                StepKind.PCR,
                ((ligation_template, InputRole.TEMPLATE), (adapter_pcr, InputRole.STRUCTURAL),
                 (p5, InputRole.STRUCTURAL), (deep_vent, InputRole.CATALYST), *pcr_supplies), (amplified_lib,),
                geometry=PCRGeometry.unavailable(
                    ligation_template.state, reason="The first PCR product ends remain unresolved; "
                    "Adapter-PCR anneals inside the Adapter-DSC handle."))
    beads = graph.input("pre_dsn_ampure", "1.2× AMPure XP for post-PCR purification",
                        MaterialKind.SELECTION)
    dsn_stock = graph.product("purified_dsn_stock", "Purified amplified library stock",
                              MaterialKind.MOLECULAR, state=amplified_lib.state)
    excluded = graph.product("pre_dsn_excluded", "Post-PCR bead-cleanup excluded fractions",
                             MaterialKind.WASTE)
    graph.react("purify_before_dsn", "Purify PCR products before selecting DSN input",
                StepKind.CLEANUP, ((amplified_lib, InputRole.TEMPLATE),
                                   (beads, InputRole.SELECTION)), (dsn_stock, excluded))
    graph.discard(excluded, "Excluded by the published post-PCR AMPure cleanup.")
    dsn_draw = graph.product("dsn_input", "100 ng purified amplified product",
                             MaterialKind.MOLECULAR, state=dsn_stock.state)
    reserve = graph.product("dsn_reserve", "Any remaining amplified library stock",
                            MaterialKind.MOLECULAR, state=dsn_stock.state)
    graph.react("allocate_dsn", "Withdraw the documented 100 ng DSN input",
                StepKind.SPLIT, ((dsn_stock, InputRole.TEMPLATE),),
                (dsn_draw, reserve), changes_molecule=False)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 "Residual quantity and fate are unassigned."))
    dsn = graph.input("dsn", "Duplex-specific nuclease (Evrogen)", MaterialKind.CATALYST)
    dsn_buffer = graph.input("dsn_buffer", "Evrogen DSN buffer and water for DNA denaturation and re-annealing",
                             MaterialKind.CONDITION, source=pcr_source)
    normalized_view = Scene()
    normalized_view.strand("normalized PCR precursor", [
        Segment("Handle-to-P5 fragments after DSN", "[complete strands unresolved]", placeholder=True),
    ])
    normalized = graph.product("dsn_treated", "DSN-treated DNA and its reaction companions",
                               MaterialKind.MOLECULAR, state=normalized_view)
    digested = graph.product("dsn_digested", "Possible short products from digested re-annealed duplexes",
                             MaterialKind.MOLECULAR)
    graph.react("dsn_treatment", "Denature at 95 °C for 30 s, re-anneal at 80 °C for 3 h, then treat with DSN for 15 min",
                StepKind.DIGESTION,
                ((dsn_draw, InputRole.TEMPLATE), (dsn_buffer, InputRole.CONDITION),
                 (dsn, InputRole.CATALYST)), (normalized, digested), source=pcr_source)
    edta = graph.input("dsn_edta", "EDTA addition followed by immediate cooling",
                       MaterialKind.CONDITION, source=pcr_source)
    quenched_dsn = graph.product("quenched_dsn", "Quenched DSN mixture",
                                 MaterialKind.MOLECULAR, state=normalized.state)
    graph.react("quench_dsn", "Quench the whole nuclease reaction before cleanup",
                StepKind.QUENCHING, ((normalized, InputRole.TEMPLATE), (digested, InputRole.TEMPLATE),
                                     (edta, InputRole.CONDITION)), (quenched_dsn,),
                changes_molecule=False, source=pcr_source)
    dsn_beads = graph.input("post_dsn_beads", "1.2× AMPure XP for post-DSN cleanup",
                            MaterialKind.SELECTION, source=pcr_source)
    recovered_dsn = graph.product("recovered_dsn", "Recovered DNA for enrichment PCR",
                                   MaterialKind.MOLECULAR, state=quenched_dsn.state)
    dsn_waste = graph.product("post_dsn_waste", "Physically separated bead-cleanup fractions",
                             MaterialKind.WASTE)
    graph.react("purify_after_dsn", "Recover the DNA from the quenched DSN mixture",
                StepKind.CLEANUP, ((quenched_dsn, InputRole.TEMPLATE), (dsn_beads, InputRole.SELECTION)),
                (recovered_dsn, dsn_waste), changes_molecule=False, source=pcr_source)
    graph.discard(dsn_waste, "Excluded by the published post-DSN AMPure cleanup.")
    graph.declare_reviewed_scope((dsn_buffer.id, edta.id, "quench_dsn",
                                  dsn_beads.id, "purify_after_dsn"), pcr_source)
    enriched_state = Scene.duplex(
        [Segment("Adapter-DSC-derived primer interval", ADAPTER_DSC),
         Segment("Retained cDNA region", "XXXXXXXX", placeholder=True)],
        label="Representative productive post-DSN PCR duplex, regional view",
    )
    enriched_state.note("top", "The enrichment primer supplies this end. Its copied "
                               "complement faces the final TruSeq-P7 primer. The P5-side register remains open.")
    enriched = graph.product("enriched_fragments", "undigested fragments re-amplified",
                             MaterialKind.MOLECULAR, state=enriched_state)
    enrichment_template = pcr_aliquot(recovered_dsn, "enrichment_pcr_template", 8)
    graph.react("enrichment_pcr", "Enrichment PCR: Adapter-DSC + Illumina-P5, 5 cycles",
                StepKind.PCR,
                ((enrichment_template, InputRole.TEMPLATE), (adapter_dsc, InputRole.STRUCTURAL),
                 (p5, InputRole.STRUCTURAL), (deep_vent, InputRole.CATALYST), *pcr_supplies), (enriched,),
                geometry=PCRGeometry.unavailable(
                    enrichment_template.state, reason="Exact Adapter-DSC and P5 footprints on the normalized population remain open."))
    enrichment_beads = graph.input("enrichment_beads", "1.2× AMPure XP for enrichment PCR cleanup",
                                   MaterialKind.SELECTION, source=pcr_source)
    purified_enriched = graph.product("purified_enriched_fragments", "Recovered enriched PCR product",
                                      MaterialKind.MOLECULAR, state=enriched.state)
    enrichment_excluded = graph.product("enrichment_excluded", "Off-bead cleanup fractions",
                                       MaterialKind.WASTE)
    graph.react("purify_enriched_fragments", "Purify enriched products before indexing",
                StepKind.CLEANUP,
                ((enriched, InputRole.TEMPLATE), (enrichment_beads, InputRole.SELECTION)),
                (purified_enriched, enrichment_excluded), changes_molecule=False, source=pcr_source)
    graph.discard(enrichment_excluded, "Excluded by the published post-enrichment AMPure cleanup.")
    graph.declare_reviewed_scope((enrichment_beads.id, "purify_enriched_fragments"), pcr_source)
    index_template = pcr_aliquot(purified_enriched, "library_pcr_template", 1)
    p7_primer = Construct([
        Segment("P7", il.P7),
        Segment("Representative i7", TRUSEQ_P7_EXAMPLE[len(il.P7):-len(TRUSEQ_P7_ARM)],
                feature=SAMPLE_INDEX_I7),
        Segment("Printed TruSeq-P7 arm", TRUSEQ_P7_ARM),
    ], name="TruSeq-P7 example")
    truseq_p7 = graph.input("p7_primer", "Truseq-P7 primer (8-nt i7 index)", MaterialKind.OLIGO,
                             state=p7_primer)
    local_contact = StrandPCRGeometry(
        index_template.state,
        (PCRStrandContact("bottom", truseq_p7.id, p7_primer, len(ADAPTER_DSC) - len(ADAPTER_PCR)),),
        "The post-DSN enrichment PCR installs the printed Adapter-DSC primer. On the "
        "representative productive duplex its copied complement supplies the final P7 "
        "primer’s 3′ contact. The P5 contact, both complete strands and other products remain open.")
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("library_pcr", "Final PCR, standard option: Truseq-P7 + Illumina-P5, 5 cycles",
                StepKind.PCR,
                ((index_template, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (truseq_p7, InputRole.STRUCTURAL), (deep_vent, InputRole.CATALYST), *pcr_supplies), (library,),
                geometry=local_contact, source=pcr_source)
    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS),
        read_uses={p.role: ("demultiplex" if "Index" in p.role else "include")
                   for p in SEQ_PRIMERS}))
    graph.annotate(SourceDiscrepancy(
        "library", "Custom Read 2 / Index i7 primers versus the cell-barcode primer",
        (SourceClaim("Methods, Supplementary Data 12 and Reporting Summary p. 1 Data collection",
                     f"Read 2 5′-{CUSTOM_READ2}-3′; Index i7 5′-{CUSTOM_I7}-3′ (its reverse complement)"),
         SourceClaim("Methods (DSC paragraph) and Supplementary Data 12 step 1, cell barcode primer",
                     f"…NNNNNNNN-{_SPACER}-3′: the 8 nt before GAT27 are AGGAGAGT, "
                     "where the custom Read 2 primer has AGAGGTGA")),
        "The page draws only the paper's standard-primer option (Truseq-P7, standard "
        "Illumina primers), whose Read 2 layout (barcode 1–8, UMI 44–48) the Methods state.",
        "Computed from the printed sequences: the custom primers agree with the template "
        "only over GAT27; the custom i7 primer's 3′ 8 nt therefore do not pair with the "
        "drawn barcode-side spacer.",
        "The source does not explain how the custom index read primes on this template or "
        "which sequence is intended; the custom-primer run layout is not drawn."))
    graph.annotate(SourceDiscrepancy(
        "enrich", "Second-DSC Adapter-DSC order differs between published sources",
        (SourceClaim("Published Methods, second-DSC paragraph",
                     f"Full Adapter-DSC order 5′-{ADAPTER_DSC}-3′."),
         SourceClaim("Published Supplementary Data 12, Library construction step 2",
                     f"Shorter Adapter-DSC order 5′-{ADAPTER_DSC[:-5]}-3′.")),
        "The second-DSC model follows the operation-specific Methods order. The post-DSN PCR "
        "uses the full order printed in both its Methods paragraph and Supplementary Data 12 step 5.",
        "The five 3′ residues omitted from the table's second-DSC order change the possible "
        "primer contact, so this part of the second-DSC model remains source-conditional.",
        "Which order was physically used for the second-DSC reaction remains unassigned."))
    graph.declare_reviewed_scope((
        "total_rna", "malbac_primer", "reverse_transcriptase", "reverse_transcription",
        "template_switch", "gat27_primer", "gat27_allocation", "gotaq", "malbac_first_copy", "malbac_pcr",
        "barcode_dsc_primer", "polymerase", "barcode_conversion", "shearing_condition", "shear",
        "adapter_dsc", "enrich", "tailing_polymerase", "da_tail", "y_adapter", "ligase",
        "adapter_ligation", "ligation_edta", "quench_ligation", "ligation_cleanup_beads",
        "clean_ligation", "adapter_pcr_primer", "p5_primer", "ligation_pcr", "pre_dsn_ampure", "purify_before_dsn", "allocate_dsn", "dsn",
        "dsn_treatment", "enrichment_pcr", "p7_primer", "library_pcr", "library"), src)
    return graph.require_publishable()
