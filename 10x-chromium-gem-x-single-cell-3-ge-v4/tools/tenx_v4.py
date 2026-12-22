"""Construct model for 10x GEM-X Single Cell 3' Gene Expression v4 (CG000731)."""
from __future__ import annotations
import illumina as il
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,revcomp
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
from protocol_handoff import export_material

PARTIAL_R1=il.TRUSEQ_READ1[11:]
CELL_BARCODE=feature("cell_barcode","cell_barcode","whitelist",whitelist="10x-gem-x-3prime-v4")
UMI_FEATURE=feature("umi","umi","random")
I5_FEATURE=feature("sample_index_i5","sample_index","unknown")
I7_FEATURE=feature("sample_index_i7","sample_index","unknown")
FEATURES={"cell barcode":CELL_BARCODE,"UMI":UMI_FEATURE,"i5":I5_FEATURE,"i7 reverse complement":I7_FEATURE}
def seg(name,top,tag=None,**kw):
    kw.setdefault("feature",FEATURES.get(name)); return Segment(name=name,top=top,tag=tag,**kw)
def inferred(name,top,tag=None,**kw): return Segment(name=name,top=top,tag=tag,inferred=True,**kw)
def bead_oligo(): return [seg("Partial Read 1",PARTIAL_R1,"r1"),seg("cell barcode","B"*16,"cbc",placeholder=True),seg("UMI","U"*12,"umi",placeholder=True),seg("poly(dT)30","T"*30),seg("V","V",placeholder=True),seg("N","N",placeholder=True)]
def inferred_tso(): return [inferred("TSO handle",CDNA_REVERSE+"TACAT","tso"),inferred("rGrGrG","GGG","tso")]
def capture_scene():
    mrna=[seg("mRNA","X"*32,placeholder=True),seg("poly(A)","A"*30)]; sc=Scene(); sc.strand("mRNA",mrna,label="mRNA")
    sc.anneal("bead primer",bead_oligo(),to="mRNA",pair=("poly(dT)30","poly(A)"),label="released GEM-X bead primer",unpaired=("V","N")); sc.arrow("bead primer","reverse transcriptase"); return sc
def first_strand(): return Construct([*bead_oligo(),seg("antisense cDNA","X"*34,placeholder=True),inferred("CCC","CCC","tso")],name="v4 first strand")
def switch_scene():
    first=first_strand(); sc=Scene(); sc.strand("first",list(first),label="first strand"); sc.anneal("TSO",inferred_tso(),to="first",pair=("rGrGrG","CCC"),label="TSO",above=True); sc.arrow("first","RT switches template"); return sc
def amplified_cdna(): return Construct([*bead_oligo(),seg("antisense cDNA","X"*34,placeholder=True),inferred("copied predecessor-style TSO",revcomp("".join(part.top for part in inferred_tso())),"tso")],name="v4 amplified cDNA")
SEQ_PRIMERS=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["I2"],sp.TRUSEQ["R2"])
def switched_strand():
    """Single-stranded template-switched first strand (before cDNA PCR makes a duplex)."""
    sc=Scene(); sc.strand("switched",list(amplified_cdna()),label="template-switched first-strand cDNA"); return sc
def final_library(insert_nt=36):
    lib=Construct([seg("P5",il.P5,"p5"),seg("i5","J"*10,"cbc",placeholder=True,feature=I5_FEATURE),seg("Read 1 arm",il.TRUSEQ_READ1,"r1"),seg("cell barcode","B"*16,"cbc",placeholder=True,feature=CELL_BARCODE),seg("UMI","U"*12,"umi",placeholder=True,feature=UMI_FEATURE),seg("poly(dT)30","T"*30),seg("V","V",placeholder=True),seg("N","N",placeholder=True),seg("cDNA insert","X"*insert_nt,placeholder=True),seg("dA junction","A"),seg("Index 1 / Read 2 arm",il.INDEX1_PRIMER,"r2"),seg("i7 reverse complement","I"*10,"cbc",placeholder=True,feature=I7_FEATURE),seg("P7 reverse complement",il.P7_RC,"p7")],name="10x 3' v4 library")
    problems=sp.verify(lib,SEQ_PRIMERS)
    if problems: raise ValueError("invalid v4 library: "+"; ".join(problems))
    return lib
def read1_layout(): return [(x.cycles,x.feature.label) for x in sp.feature_spans(final_library(),SEQ_PRIMERS,{"Read 1":28})]

# Same catalog reagent in this guide and the predecessor oligo appendix.
# Assignment is catalog-linked, not a direct reprint of the current supplied oligos.
CDNA_FORWARD = PARTIAL_R1
CDNA_REVERSE = "AAGCAGTGGTATCAACGCAGAG"

def cdna_primers():
    return (Construct([seg("cDNA forward", CDNA_FORWARD, "r1")], name="PN-2000089 forward"),
            Construct([seg("cDNA reverse", CDNA_REVERSE, "tso")], name="PN-2000089 reverse"))

def preamp_geometry(recovered_strand, forward, reverse):
    scope = ("Conditional on PN-2000089 formulation continuity and the illustrated "
             "predecessor-style TSO-derived end.")
    first_copy = PrimerExtension(recovered_strand, reverse, len(reverse), scope)
    opposite_strand = first_copy.product("Representative first PCR copy")
    next_copy = PrimerExtension(opposite_strand, forward, len(forward), scope)
    copied = next_copy.product("Conditional preamplification duplex reference")
    if not PrimerExtension.matches_reference(copied, recovered_strand):
        raise ValueError("the two representative copies must preserve the modeled cDNA and identifiers")
    geometry = PCRGeometry.exact(
        copied,
        PCRPrimer(forward.name, forward.top(), anneal_nt=len(forward), inferred=True),
        PCRPrimer(reverse.name, reverse.top(), anneal_nt=len(reverse), inferred=True),
        statement=scope,
    )
    return first_copy, geometry


# CG000731 Rev A/B name Ligation Mix PN-2001109 but print no adaptor oligo.
# CG000315 Rev F Appendix p. 62 (Protocol Step 3.3) prints the predecessor
# Adaptor Oligos PN-2000094: 5'-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3' paired with
# 3'-TCTAGCCTTCTCG-5'. The same 33 bases follow the dA junction in the CG000731
# p. 80 final library, and Steps 3.1-3.3 A-tail before ligation. The drawn
# adaptor is that standard TruSeq-style half adaptor, inferred for PN-2001109.
ADAPTOR_LONG = il.INDEX1_PRIMER
ADAPTOR_SHORT = il.STEM_COMPLEMENT + "T"
ADAPTOR_SOURCE = ("CG000315 Rev F Appendix p. 62, Adaptor Oligos PN-2000094 (predecessor); "
                  "inferred for CG000731 Ligation Mix PN-2001109")


def adaptor_long():
    return [inferred("Partial Read 2 adaptor strand", ADAPTOR_LONG, "r2")]


def adaptor_short():
    return [inferred("adaptor stem complement", ADAPTOR_SHORT[:-1], "r2"),
            inferred("adaptor 3' T", ADAPTOR_SHORT[-1], "r2")]


def adaptor_scene():
    """Predecessor PN-2000094 half adaptor, inferred for Ligation Mix PN-2001109."""
    sc = Scene()
    sc.strand("long oligo", adaptor_long(), label="INFERRED — Partial Read 2 adaptor strand")
    sc.anneal("short oligo", adaptor_short(), to="long oligo",
              pair=("adaptor stem complement", "Partial Read 2 adaptor strand"),
              label="INFERRED — short adaptor strand")
    sc.ligation_end("short oligo", "adaptor 3' T", kind="cohesive", polarity="3-prime",
                    owner="adapter", text="inferred 3′-T overhang")
    return sc


def ligated_scene(tailed):
    """Representative fragment with the inferred adaptor sealed at its Read 2 end."""
    top = list(tailed.strands["top"].segs)
    bottom = list(tailed.strands["bottom"].segs)
    sc = Scene()
    sc.strand("top", [*top, *adaptor_long()],
              label="INFERRED — Read 2 adaptor on the barcode-distal end")
    role_tokens = tuple(s.name for s in bottom if s.is_role_token())
    sc.anneal("bottom", [*adaptor_short(), *bottom], to="top",
              pair=(bottom[-2].name, top[0].name), unpaired=role_tokens)
    sc.junction("top", top[-1].name, "Partial Read 2 adaptor strand", "inferred ligation")
    sc.junction("bottom", "adaptor 3' T", bottom[0].name, "inferred ligation")
    sc.note("top", "The bead-primer end also carries a 3′ dA that can receive an adaptor; "
            "index PCR selects the barcode-bearing end shown here.")
    return sc, Construct([*top, *adaptor_long()], name="v4 adaptor-ligated cDNA fragment")


# Same TT Set A catalogue kit as in CG000399 Rev B, p. 63.
TT_SOURCE = "10x CG000399 Rev B, p. 63, Dual Index Plate TT Set A (PN-1000215)"
TT_GUIDE = (
    "https://cdn.10xgenomics.com/image/upload/v1660261286/support-documents/"
    "CG000399_ChromiumNextGEMSingleCell3-_LT_v3.1_RevB.pdf#page=63"
)


def tt_index_primers():
    return (
        Construct([
            Segment("P5", il.P5, "p5"),
            Segment("TT i5", "N" * 10, "cbc", placeholder=True, feature=I5_FEATURE),
            Segment("Partial Read 1", "ACACTCTTTCCCTACACGACGCTC", "r1"),
        ], name="TT Set A i5 primer"),
        Construct([
            Segment("P7", il.P7, "p7"),
            Segment("TT i7", "N" * 10, "cbc", placeholder=True, feature=I7_FEATURE),
            Segment("Partial Read 2", "GTGACTGGAGTTCAGACGTGTG", "r2"),
        ], name="TT Set A i7 primer"),
    )


def protocol_graph():
    authority = "10x Genomics CG000731 Rev A; manual singleplex GEX workflow"
    graph = ProtocolGraph("10x Chromium GEM-X Single Cell 3-prime Gene Expression v4", authority=authority)
    cells = graph.input("cells", "cells containing poly(A) RNA", MaterialKind.BIOLOGICAL,
                        state=molecule("cells", (role("poly(A) RNA"),)), primary=True)
    mix_source = authority + " §1.1, Master Mix table"
    rt_reagent = graph.input("rt_reagent", "RT Reagent E PN-2001106", MaterialKind.MOLECULAR)
    reducing_agent = graph.input("rt_reducing_agent", "Reducing Agent B PN-2000087",
                                 MaterialKind.CONDITION)
    enzyme = graph.input("rt", "RT Enzyme E", MaterialKind.CATALYST)
    tso = graph.input("tso", "Template Switch Oligo B PN-2001027", MaterialKind.OLIGO,
                      state=Construct(inferred_tso(), name="template-switch oligo"),
                      inferred=True, source=authority)
    master_mix = graph.product("gem_rt_master", "Dispensed GEM-RT Master Mix", MaterialKind.MOLECULAR)
    graph.react("prepare_gem_rt_master", "Make and dispense the GEM-RT Master Mix",
                StepKind.GENERIC, ((rt_reagent, InputRole.TEMPLATE), (reducing_agent, InputRole.CONDITION),
                                   (tso, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)),
                (master_mix,), changes_molecule=False, source=mix_source)
    gems = graph.input("gems", "GEM-X partitioning condition", MaterialKind.CONDITION)
    occupied = graph.product("occupied", "occupied GEMs", MaterialKind.MOLECULAR, state=cells.state)
    failed = graph.product("failed", "empty, multiplet or unresolved GEM products", MaterialKind.WASTE)
    gem_enzyme = graph.product("gem_rt_enzyme", "RT enzyme contribution within occupied GEMs",
                               MaterialKind.CATALYST)
    gem_tso = graph.product("gem_tso", "Template-switch oligo contribution within occupied GEMs",
                            MaterialKind.OLIGO, state=tso.state, inferred=True)
    graph.react("partition", "Partition cells with gel beads", StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (gems, InputRole.CONDITION), (master_mix, InputRole.STRUCTURAL)),
                (occupied, failed, gem_enzyme, gem_tso), changes_molecule=False)
    graph.discard(failed, "does not retain a resolvable single-cell barcode")
    rt_primer = graph.input("rt_primer", "cell-barcode/UMI oligo(dT) gel-bead primer", MaterialKind.OLIGO,
                           state=Construct(bead_oligo(), name="RT primer"),
                           inferred=False, source=authority)
    carried_enzyme = graph.product("carried_rt_enzyme", "RT enzyme continuing in the same incubation",
                                   MaterialKind.CATALYST)
    carried_tso = graph.product("carried_tso", "Template-switch oligo carried through first-copy synthesis",
                                MaterialKind.OLIGO, state=gem_tso.state, inferred=True)
    first = graph.product("first_strand", "first-strand cDNA", MaterialKind.MOLECULAR,
                          state=first_strand(), inferred=True, source=authority + "; conditional intermediate reconstruction")
    graph.react("reverse_transcribe", "INFERRED — capture and reverse-transcribe poly(A) RNA", StepKind.REVERSE_TRANSCRIPTION,
                ((occupied, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (gem_enzyme, InputRole.CATALYST), (gem_tso, InputRole.STRUCTURAL)),
                (first, carried_enzyme, carried_tso))
    switched = graph.product("switched", "template-switched cDNA", MaterialKind.MOLECULAR,
                             state=switched_strand(), inferred=True, source=authority + "; conditional end reconstruction")
    graph.react("template_switch", "INFERRED — copy the template-switch oligo", StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (carried_tso, InputRole.STRUCTURAL),
                 (carried_enzyme, InputRole.CATALYST)), (switched,))
    graph.declare_reviewed_scope(("rt_reagent", "rt_reducing_agent", "prepare_gem_rt_master"), mix_source)
    recovery = graph.input("gem_recovery", "Recovery Agent (GEM break)", MaterialKind.CONDITION)
    broken = graph.product("broken_gems", "aqueous post-GEM-RT phase", MaterialKind.MOLECULAR, state=switched.state, inferred=True)
    oil = graph.product("recovery_oil", "Recovery Agent/Partitioning Oil phase", MaterialKind.WASTE)
    graph.react("recover", "Break GEMs with Recovery Agent; remove the oil phase (§2.1a–b)", StepKind.EXTRACTION,
                ((switched, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (broken, oil), changes_molecule=False)
    graph.discard(oil, "pink Recovery Agent/Partitioning Oil phase aspirated from the tube bottom")
    recovered = cleanup(graph, broken, "dynabeads_cleanup", "Dynabeads MyOne SILANE cleanup (§2.1)",
                        "recovered", "bead-purified post-GEM-RT cDNA",
                        "leftover GEM-RT reagents and primers in the bead supernatant")
    forward, reverse = cdna_primers()
    primer_stock_source = authority + " §2.2"
    primer_sequence_source = primer_stock_source + "; predecessor appendix with same catalog number"
    stock = graph.input("preamp_primer_stock", "cDNA Primers PN-2000089",
                         MaterialKind.MOLECULAR, source=primer_stock_source)
    pf = graph.product("preamp_forward", "Forward primer component (catalog-linked)",
                        MaterialKind.OLIGO, state=forward, source=primer_sequence_source)
    pr = graph.product("preamp_reverse", "Reverse primer component (catalog-linked)",
                        MaterialKind.OLIGO, state=reverse, source=primer_sequence_source)
    graph.react("inventory_preamp_primers", "Identify the two co-present primer components",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (pf, pr),
                changes_molecule=False, source=primer_stock_source)
    graph.declare_reviewed_scope((stock.id, "inventory_preamp_primers"), primer_stock_source)
    recovered_strand = Construct(list(recovered.state.strands["switched"].segs),
                                 name="Recovered template-switched cDNA")
    _, preamp = preamp_geometry(recovered_strand, forward, reverse)
    pol = graph.input("preamp_polymerase", "Amp Mix PN-2000047/2000103 (not Library Amp Mix)", MaterialKind.CATALYST)
    preamp_program = graph.input(
        "preamp_program", "98 °C for 45 s, then cycles of 98 °C for 20 s, 63 °C for 30 s "
        "and 72 °C for 1 min, followed by 72 °C for 1 min and a 4 °C hold. "
        "The guide recommends 11–13 cycles based on targeted cell recovery.",
        MaterialKind.CONDITION, source=primer_stock_source,
    )
    graph.declare_reviewed_scope((preamp_program.id,), primer_stock_source)
    amplified = graph.product("amplified", "amplified cDNA", MaterialKind.MOLECULAR, state=preamp.template, inferred=True)
    graph.react("preamp", "INFERRED — amplify recovered cDNA (§2.2)", StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (pf, InputRole.STRUCTURAL), (pr, InputRole.STRUCTURAL),
                 (pol, InputRole.CATALYST), (preamp_program, InputRole.CONDITION)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    recovered.state, reason="The SILANE eluate supplies the first template. "
                    "The companion PCR reference assumes PN-2000089 sequence continuity "
                    "and a predecessor-style TSO-derived end for the selected cDNA."))
    cleaned = cleanup(graph, amplified, "cdna_cleanup", "SPRIselect 0.6X cDNA cleanup (§2.3)",
                      "cleaned_cdna", "SPRIselect-purified amplified cDNA",
                      "unbound short products and PCR reagents in the 0.6X supernatant")
    aliquot = graph.product("fragmentation_aliquot", "10 µl of purified cDNA for fragmentation",
                            MaterialKind.MOLECULAR, state=cleaned.state)
    reserve = graph.product("cdna_reserve", "Remaining purified cDNA for additional GEX libraries",
                            MaterialKind.MOLECULAR, state=cleaned.state)
    cdna_source = "CG000731 Rev A §§2.4 and 3.1."
    cdna_sizing = graph.product("cdna_sizing_sample", "Purified cDNA sample for Bioanalyzer sizing",
                                MaterialKind.QC)
    graph.react("allocate_cdna", "Allocate purified cDNA to sizing and library preparation",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (aliquot, cdna_sizing, reserve),
                changes_molecule=False, source=cdna_source)
    graph.mark_terminal(Terminal(cdna_sizing.id, Disposition.QC, "Independent cDNA sizing sample."))
    graph.declare_reviewed_scope((cdna_sizing.id,), cdna_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.STORED,
                                 "The guide allows the remaining cDNA to be stored for additional libraries."))
    fragmentation_source = authority + " §3.1, Fragmentation Mix"
    fragmentation = graph.input("fragmentase", "Fragmentation Enzyme PN-2000090/2000104",
                                MaterialKind.CATALYST, source=fragmentation_source)
    frag_buffer = graph.input("fragmentation_buffer", "Fragmentation Buffer PN-2000091",
                              MaterialKind.CONDITION, source=fragmentation_source)
    eb = graph.input("fragmentation_eb", "Buffer EB in the Fragmentation Mix",
                     MaterialKind.CONDITION, source=fragmentation_source)
    frag_program = graph.input("fragmentation_program", "Fragment at 32 °C, repair ends and A-tail at 65 °C",
                               MaterialKind.CONDITION, source=fragmentation_source)
    fragment = Segment("cDNA fragment", "XXXX", placeholder=True,
                       note="Representative region; sequence and length unassigned")
    insert = Construct([*bead_oligo(), fragment])
    prepared = dA_tailed_scene(EndPreparedDuplex(
        insert, five_prime_phosphates=(None, None), three_prime_overhang="A", overhang_inferred=True),
        label="End-repaired, dA-tailed cDNA")
    tailed = graph.product("tailed", "end-repaired A-tailed cDNA",
                           MaterialKind.MOLECULAR, state=prepared)
    graph.react("end_prep", "INFERRED end geometry — fragment, repair ends and A-tail in one reaction",
                StepKind.END_REPAIR,
                ((aliquot, InputRole.TEMPLATE), (fragmentation, InputRole.CATALYST),
                 (frag_buffer, InputRole.CONDITION), (eb, InputRole.CONDITION),
                 (frag_program, InputRole.CONDITION)),
                (tailed,), source=fragmentation_source)
    graph.declare_reviewed_scope((frag_buffer.id, eb.id, frag_program.id), fragmentation_source)
    sized = double_sided(graph, tailed, "fragment_size_selection",
                         "Recover end-prepared cDNA from the second bead cut (§3.2)", "sized_fragments",
                         "size-selected A-tailed fragments")
    adapter_view = adaptor_scene()
    ligation_source = authority + " §§3.2–3.3"
    adapter_supply = graph.input("adapter_supply", "40 µL Ligation Mix PN-2001109",
                                 MaterialKind.ADAPTER, state=adapter_view, inferred=True,
                                 source=ligation_source + "; adaptor bases from " + ADAPTOR_SOURCE)
    ligase_supply = graph.input("ligation_enzyme_supply", "10 µL DNA Ligase PN-220110/220131",
                                MaterialKind.CATALYST, source=ligation_source)
    combined_mix = graph.product("combined_ligation_mix", "50 µL prepared Adaptor Ligation Mix",
                                 MaterialKind.MOLECULAR, state=adapter_supply.state, inferred=True)
    graph.react("prepare_ligation_mix", "Combine Ligation Mix and DNA Ligase before adding to cDNA",
                StepKind.GENERIC, ((adapter_supply, InputRole.TEMPLATE),
                                   (ligase_supply, InputRole.CATALYST)), (combined_mix,),
                changes_molecule=False, source=ligation_source)
    adapter = graph.product("read2_adapter", "Adapter contribution in the prepared mix",
                            MaterialKind.ADAPTER, state=combined_mix.state, inferred=True)
    ligase = graph.product("ligase", "DNA ligase contribution in the same mix", MaterialKind.CATALYST)
    graph.react("ligation_mix_inventory", "Identify the adapter and catalyst in the same mix",
                StepKind.GENERIC, ((combined_mix, InputRole.TEMPLATE),), (adapter, ligase),
                changes_molecule=False, source=ligation_source)
    graph.declare_reviewed_scope(("adapter_supply", "ligation_enzyme_supply", "prepare_ligation_mix",
                                  "ligation_mix_inventory"), ligation_source)
    joined, linked = ligated_scene(sized.state)
    adapted = graph.product("adapted", "adapter-ligated cDNA", MaterialKind.MOLECULAR,
                            state=joined, chemical_state=linked, inferred=True, source=authority)
    ligation_program = graph.input("ligation_program", "50 µL combined ligation mix and 50 µL selected cDNA, "
                                   "20 °C for 15 minutes", MaterialKind.CONDITION, source=ligation_source)
    graph.declare_reviewed_scope((ligation_program.id,), ligation_source)
    graph.react("ligate", "Ligate the adapter to the selected cDNA fragments", StepKind.LIGATION,
                ((sized, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (ligation_program, InputRole.CONDITION)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", sized.state, adapter.state,
                    statement="CG000731 §§3.1–3.3 A-tail the fragments before adding Ligation Mix "
                              "PN-2001109. The drawn adaptor is the predecessor PN-2000094 half "
                              "adaptor printed in CG000315 Rev F p. 62, whose 33-nt strand matches "
                              "the bases after the dA junction in the CG000731 p. 80 library. Its use "
                              "in PN-2001109 and both 5′ terminal groups are inferred."),
                source=ligation_source)
    ligated = cleanup(graph, adapted, "ligation_cleanup", "SPRIselect 0.8X post-ligation cleanup (§3.4)",
                      "ligated", "purified adapter-ligated cDNA",
                      "unligated adapter and ligation reagents in the 0.8X supernatant")
    index_source = authority + " §3.5, Sample Index PCR"
    index_pair = graph.input("index_well", "One well of Dual Index Plate TT Set A (PN-3000431)",
                             MaterialKind.MOLECULAR, source=index_source)
    tt_i5, tt_i7 = tt_index_primers()
    index_f = graph.product("index_forward", tt_i5.name, MaterialKind.OLIGO,
                            state=tt_i5, inferred=True, source=TT_SOURCE)
    index_r = graph.product("index_reverse", tt_i7.name, MaterialKind.OLIGO,
                            state=tt_i7, inferred=True, source=TT_SOURCE)
    graph.react("index_inventory", "Identify the two co-present index oligos (§3.5)",
                StepKind.GENERIC, ((index_pair, InputRole.TEMPLATE),),
                (index_f, index_r), changes_molecule=False, source=index_source)
    index_pol = graph.input("index_polymerase", "Library Amp Mix PN-2000531 or Amp Mix PN-2000047/2000103", MaterialKind.CATALYST)
    index_program = graph.input(
        "index_program", "98 °C for 45 s, then cycles of 98 °C for 20 s, 54 °C for 30 s "
        "and 72 °C for 20 s, followed by 72 °C for 1 min and a 4 °C hold. "
        "The guide recommends 5–16 cycles based on cDNA input.",
        MaterialKind.CONDITION, source=index_source,
    )
    graph.declare_reviewed_scope((index_program.id,), index_source)
    final = final_library()
    indexed = graph.product("indexed", "sample-index PCR product", MaterialKind.LIBRARY, state=final)
    graph.react("index_pcr", "Select the barcode-bearing end and add sample indexes (§3.5)", StepKind.PCR,
                ((ligated, InputRole.TEMPLATE), (index_f, InputRole.STRUCTURAL), (index_r, InputRole.STRUCTURAL),
                 (index_pol, InputRole.CATALYST), (index_program, InputRole.CONDITION)),
                (indexed,), geometry=PCRGeometry.exact(
                    linked,
                    PCRPrimer(tt_i5.name, tt_i5.top(), anneal_nt=13, inferred=True),
                    PCRPrimer(tt_i7.name, tt_i7.top(), anneal_nt=22, inferred=True),
                    statement="The CG000399 appendix supplies both TT Set A primer families; the "
                              "selected well supplies the ten-base index values. The i7 primer "
                              "site lies on the inferred PN-2001109 adaptor strand."),
                source=index_source)
    library = double_sided(graph, indexed, "library_size_selection",
                           "Recover indexed library from the second bead cut (§3.6)", "library",
                           "dual-index GEX library", kind=MaterialKind.LIBRARY, state=final)
    qc_source = authority + " §3.7 and Appendix, Post Library Construction Quantification using KAPA qPCR."
    size_sample = graph.product("library_size_sample", "Aliquot for library fragment sizing",
                                MaterialKind.MOLECULAR, state=library.state)
    quant_sample = graph.product("library_quant_sample", "2 µL library stock for KAPA qPCR dilution",
                                 MaterialKind.MOLECULAR, state=library.state)
    stock = graph.product("library_after_qc", "Retained indexed GEX library stock",
                          MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_library_qc", "Allocate separate sizing and quantification aliquots",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (size_sample, quant_sample, stock),
                changes_molecule=False, source=qc_source)
    size_result = graph.product("library_size_estimate", "Average fragment size in the 200–2,000 bp region",
                                MaterialKind.CONDITION)
    measured_size_sample = graph.product("size_assay_aliquot", "Assayed fragment-sizing aliquot", MaterialKind.QC)
    graph.react("measure_library_size", "Estimate the average library fragment size", StepKind.GENERIC,
                ((size_sample, InputRole.TEMPLATE),), (measured_size_sample, size_result),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_size_sample.id, Disposition.QC, "Outside the library stock."))
    kapa_source = "Roche KAPA Library Quantification KR0405 v8.17 (January 2017), pp. 1–2, Illumina kit family."
    premix = graph.input("kapa_primer_premix", "Illumina Library Quantification Primer Premix",
                     MaterialKind.MOLECULAR, source=kapa_source)
    p5_sequence, p7_sequence = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    p5 = graph.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7 = graph.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    graph.react("inventory_kapa_primers", "Identify the two primer components in the supplied premix",
            StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5, p7),
            changes_molecule=False, source=kapa_source)
    master_mix = graph.input("kapa_library_quantification", "KAPA SYBR FAST qPCR Master Mix, formulation unassigned",
                         MaterialKind.CATALYST, source=kapa_source)
    amplified_qc = graph.product("amplified_kapa_sample", "Amplified analytical aliquot",
                             MaterialKind.MOLECULAR, state=quant_sample.state)
    graph.react("library_quantification_pcr", "Amplify the separate library aliquot for quantification",
            StepKind.PCR, ((quant_sample, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                           (p7, InputRole.STRUCTURAL), (master_mix, InputRole.CATALYST)),
            (amplified_qc,), geometry=PCRGeometry.exact(
                quant_sample.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                PCRPrimer("KAPA Primer 2", p7_sequence),
                statement="Both primer components documented for the Illumina kit family match the represented P5 and P7 ends."),
            relations=(MolecularRelation.PCR_PRODUCT,),
            source=qc_source)
    standards = graph.input("kapa_calibration_standards", "Illumina library quantification DNA standards for separate reference wells",
                        MaterialKind.MOLECULAR, source=kapa_source)
    standard_curve = graph.product("kapa_standard_curve", "Separate calibration curve",
                               MaterialKind.CONDITION)
    analyzed_standards = graph.product("kapa_assayed_standards", "Assayed KAPA standards",
                                   MaterialKind.QC)
    graph.react("kapa_calibration", "Obtain the standard curve from the independent reference wells",
            StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, analyzed_standards),
            changes_molecule=False, source=kapa_source)
    graph.mark_terminal(Terminal(analyzed_standards.id, Disposition.QC, "Independent reference wells."))
    concentration = graph.product("library_concentration_estimate", "Concentration estimate for flow-cell clustering",
                              MaterialKind.CONDITION)
    measured_qc = graph.product("quantification_measured_qc", "Analyzed KAPA qPCR aliquot",
                            MaterialKind.QC)
    graph.react("measure_library_concentration", "Determine library concentration from qPCR and the size estimate",
            StepKind.GENERIC, ((amplified_qc, InputRole.TEMPLATE),
                               (standard_curve, InputRole.CONDITION),
                               (size_result, InputRole.CONDITION)),
            (measured_qc, concentration), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_qc.id, Disposition.QC, "Outside the sequencing pool."))
    graph.declare_reviewed_scope(("library_quantification_pcr",), qc_source)
    graph.declare_reviewed_scope((premix.id, "inventory_kapa_primers", standards.id, "kapa_calibration"),
                             kapa_source)
    pooling_source = authority + " §4, Sequencing, Library Pooling."
    contribution = graph.product("selected_ge_contribution", "Measured GEX library contribution selected for loading",
                                 MaterialKind.LIBRARY, state=stock.state)
    reserve = graph.product("unallocated_ge_library", "Indexed library stock outside the selected pool, if any",
                            MaterialKind.LIBRARY, state=stock.state)
    graph.react("allocate_loading_library", "Allocate the measured library contribution",
                StepKind.SPLIT, ((stock, InputRole.TEMPLATE), (concentration, InputRole.CONDITION)),
                (contribution, reserve), changes_molecule=False, source=pooling_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, "Amount and fate of the remaining stock are unassigned."))
    other_libraries = graph.input("other_indexed_ge_libraries", "Separate libraries with distinct index pairs",
                                  MaterialKind.LIBRARY, source=pooling_source)
    pooled = graph.product("ge_sequencing_pool", "Illustrated pooled sequencing preparation",
                           MaterialKind.LIBRARY, state=contribution.state)
    graph.react("pool_ge_libraries", "Combine selected contributions for pooled sequencing",
                StepKind.POOL, ((contribution, InputRole.TEMPLATE), (other_libraries, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False, source=pooling_source,
                reason="Conditional pooled option. Cell numbers and read-depth targets determine contributions.")
    graph.declare_reviewed_scope(("allocate_library_qc", "measure_library_size", "kapa_library_quantification",
                                  "measure_library_concentration"), qc_source)
    graph.declare_reviewed_scope(("allocate_loading_library", "other_indexed_ge_libraries",
                                  "pool_ge_libraries", pooled.id), pooling_source)
    graph.sequence(pooled, SequencingPlan(library=final, primers=SEQ_PRIMERS,
                   acquired_roles=tuple(p.role for p in SEQ_PRIMERS),
                   read_lengths={"Read 1":28,"Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":90}, read_length_basis="recommended",
                   read_uses={"Read 1": "extract", "Read 2": "include",
                              "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex"},
                   limitation="CG000731 Rev A recommends 28/10/10/90 cycles. The separate "
                              "minimum of 20,000 read pairs per cell is a sequencing-depth "
                              "target. The executed instrument and cycle settings are unassigned."))
    graph.declare_reviewed_scope(["cells", "gems", "partition", "rt_primer", "rt", "reverse_transcribe",
        "tso", "template_switch", "gem_recovery", "recover", "dynabeads_cleanup", "dynabeads_cleanup_beads", "preamp_forward", "preamp_reverse",
        "preamp_polymerase", "preamp", "cdna_cleanup", "cdna_cleanup_beads", "allocate_cdna", "fragmentase", "end_prep",
        "fragment_size_selection", "fragment_size_selection_beads", "read2_adapter", "ligase", "ligate", "ligation_cleanup", "ligation_cleanup_beads",
        "index_well", "index_inventory", "index_polymerase", "index_pcr", "library_size_selection", "library_size_selection_beads", "library"], authority)
    export_material(
        graph, "cleaned_cdna_for_kit_c", cleaned,
        protocol="10x-chromium-gem-x-single-cell-3-ge-v4", version="CG000731 Rev A", page="10x-3prime-v4.html",
        source=("CG000731 Rev A §2.3; Library Construction Kit C CG000791 Rev A "
                "takes the manually generated GEM-X 3′ cDNA after Step 2."),
        limitation=("Purified bulk-amplified cDNA before fragmentation, adapter ligation and index PCR. "
                    "The modeled variable insert and conditionally reconstructed ends remain open. "
                    "Kit C chemistry and automated aliquot specifications are not inherited from the manual pathway."))
    return graph.require_publishable()


def cleanup(graph, substrate, step_id, label, kept_id, kept_label, waste_label):
    """One bead cleanup: retained bead eluate plus the discarded supernatant."""
    beads = graph.input(step_id + "_beads", label, MaterialKind.SELECTION)
    kept = graph.product(kept_id, kept_label, MaterialKind.MOLECULAR, state=substrate.state,
                         inferred=substrate.inferred, source=substrate.source)
    waste = graph.product(step_id + "_waste", waste_label, MaterialKind.WASTE)
    graph.react(step_id, label, StepKind.CLEANUP,
                ((substrate, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (kept, waste))
    graph.discard(waste, "removed with the supernatant and ethanol washes")
    return kept


def double_sided(graph, substrate, step_id, label, kept_id, kept_label, *,
                 kind=MaterialKind.MOLECULAR, state=None):
    """Source double-sided SPRIselect: 0.6X binds large species, 0.8X (cumulative) keeps the middle."""
    first = graph.input(step_id + "_first_beads", "SPRIselect, first 0.6X cut",
                        MaterialKind.SELECTION)
    transferred = graph.product(step_id + "_supernatant", "Transferred first-cut supernatant",
                                MaterialKind.MOLECULAR, state=substrate.state)
    large = graph.product(step_id + "_large", "First-cut beads left behind", MaterialKind.WASTE)
    graph.react(step_id + "_first", "Transfer the first-cut supernatant", StepKind.SELECTION,
                ((substrate, InputRole.TEMPLATE), (first, InputRole.SELECTION)),
                (transferred, large), changes_molecule=False)
    graph.discard(large, "Left behind during the first supernatant transfer.")
    second = graph.input(step_id + "_beads", "SPRIselect, second 0.8X cut",
                         MaterialKind.SELECTION)
    kept = graph.product(kept_id, kept_label, kind, state=substrate.state if state is None else state)
    small = graph.product(step_id + "_small", "Second-cut supernatant and washes",
                          MaterialKind.WASTE)
    graph.react(step_id, label, StepKind.SELECTION,
                ((transferred, InputRole.TEMPLATE), (second, InputRole.SELECTION)),
                (kept, small), changes_molecule=False)
    graph.discard(small, "Removed while the retained beads are washed and the DNA is eluted.")
    graph.declare_reviewed_scope((first.id, step_id + "_first"), "CG000731 Rev A, §§3.2 and 3.6")
    return kept
