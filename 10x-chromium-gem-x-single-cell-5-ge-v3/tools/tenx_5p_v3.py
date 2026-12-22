"""Construct model for 10x GEM-X Single Cell 5' Gene Expression v3 (CG000733)."""
from __future__ import annotations
from dataclasses import replace
import illumina as il
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
from protocol_handoff import export_material

PARTIAL_R1=il.TRUSEQ_READ1[11:]; SWITCH_SPACER="TTTCTTATAT"
CELL_BARCODE=feature("cell_barcode","cell_barcode","whitelist",whitelist="10x-gem-x-5prime-v3")
UMI_FEATURE=feature("umi","umi","random")
I5_FEATURE=feature("sample_index_i5","sample_index","unknown")
I7_FEATURE=feature("sample_index_i7","sample_index","unknown")
FEATURES={"cell barcode":CELL_BARCODE,"UMI":UMI_FEATURE,"i5":I5_FEATURE,"i7 reverse complement":I7_FEATURE}
def seg(name,top,tag=None,**kw):
    kw.setdefault("feature",FEATURES.get(name)); return Segment(name=name,top=top,tag=tag,**kw)
def inferred(name,top,tag=None,**kw): return Segment(name=name,top=top,tag=tag,inferred=True,**kw)
def bead_tso(): return [seg("Partial Read 1",PARTIAL_R1,"r1"),seg("cell barcode","B"*16,"cbc",placeholder=True),seg("UMI","U"*12,"umi",placeholder=True),seg("switch spacer",SWITCH_SPACER,"tso"),seg("rGrGrG","GGG","tso")]
def inferred_rt_primer(): return [inferred("RT handle",CDNA_REVERSE+"TAC","tso"),inferred("poly(dT)30","T"*30),inferred("V","V",placeholder=True),inferred("N","N",placeholder=True)]
def capture_scene():
    mrna=[seg("mRNA","X"*34,placeholder=True),seg("poly(A)","A"*30)]; sc=Scene(); sc.strand("mRNA",mrna,label="mRNA")
    sc.anneal("RT primer",inferred_rt_primer(),to="mRNA",pair=("poly(dT)30","poly(A)"),label="Poly-dT RT Primer B",unpaired=("V","N")); sc.arrow("RT primer","reverse transcriptase"); return sc
def first_strand(): return Construct([*inferred_rt_primer(),seg("antisense cDNA","X"*36,placeholder=True),inferred("CCC","CCC","tso")],name="v3 first strand")
def switch_scene():
    first=first_strand(); sc=Scene(); sc.strand("first",list(first),label="first strand"); sc.anneal("bead TSO",bead_tso(),to="first",pair=("rGrGrG","CCC"),label="barcoded bead TSO",above=True,mod5="bead"); sc.arrow("first","RT switches template"); return sc
def _copied(part):
    """The first-strand copy of one bead-TSO part; placeholders are never complemented."""
    if part.name=="rGrGrG": return inferred("CCC","CCC","tso")
    return replace(part,name=part.name+" reverse complement",top=part.top if part.placeholder else revcomp(part.top))
def switched_strand():
    """Single-stranded template-switched first strand (before cDNA PCR makes a duplex)."""
    first=[*inferred_rt_primer(),seg("antisense cDNA","X"*40,placeholder=True),*[_copied(part) for part in reversed(bead_tso())]]
    sc=Scene(); sc.strand("switched",first,label="template-switched first-strand cDNA"); return sc
def amplified_cdna(): return Construct([*bead_tso(),seg("5-prime cDNA","X"*40,placeholder=True),*[replace(part, name=part.name + " reverse complement", top=part.top if part.placeholder else revcomp(part.top)) for part in reversed(inferred_rt_primer())]],name="v3 amplified cDNA")
SEQ_PRIMERS=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["I2"],sp.TRUSEQ["R2"])
def final_library(insert_nt=38):
    lib=Construct([seg("P5",il.P5,"p5"),seg("i5","J"*10,"cbc",placeholder=True,feature=I5_FEATURE),seg("Read 1 arm",il.TRUSEQ_READ1,"r1"),seg("cell barcode","B"*16,"cbc",placeholder=True,feature=CELL_BARCODE),seg("UMI","U"*12,"umi",placeholder=True,feature=UMI_FEATURE),seg("switch spacer",SWITCH_SPACER,"tso"),seg("GGG","GGG","tso"),seg("5-prime cDNA insert","X"*insert_nt,placeholder=True),seg("dA junction","A"),seg("Index 1 / Read 2 arm",il.INDEX1_PRIMER,"r2"),seg("i7 reverse complement","I"*10,"cbc",placeholder=True,feature=I7_FEATURE),seg("P7 reverse complement",il.P7_RC,"p7")],name="10x 5' GEM-X v3 library")
    problems=sp.verify(lib,SEQ_PRIMERS)
    if problems: raise ValueError("invalid 5' v3 library: "+"; ".join(problems))
    return lib
def read1_layout(): return [(x.cycles,x.feature.label) for x in sp.feature_spans(final_library(),SEQ_PRIMERS,{"Read 1":28})]

# Same catalog reagent in this guide and the predecessor oligo appendix.
# Assignment is catalog-linked, not a direct reprint of the current supplied oligos.
CDNA_FORWARD = PARTIAL_R1
CDNA_REVERSE = "AAGCAGTGGTATCAACGCAGAG"

def cdna_primers():
    return (Construct([seg("cDNA forward", CDNA_FORWARD, "r1")], name="PN-2000089 forward"),
            Construct([seg("cDNA reverse", CDNA_REVERSE, "tso")], name="PN-2000089 reverse"))

# CG000733 Rev A names Poly-dT RT Primer B PN-2001110 and Ligation Mix
# PN-2001109 but prints neither oligo. The predecessor CG000331 Rev E
# appendix (p. 73) prints Poly-dT RT Primer PN-2000007
# (5'-AAGCAGTGGTATCAACGCAGAGTAC-T30-VN-3') and Adaptor Oligos PN-2000094:
# 5'-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3' paired with 3'-TCTAGCCTTCTCG-5'.
# The same 33 bases follow the insert in the CG000733 p. 99 final library and
# §5.1 A-tails before ligation; the predecessor oligos are drawn, inferred.
PREDECESSOR_OLIGOS = "CG000331 Rev E Appendix p. 73 (predecessor 5' v2 kit)"
ADAPTOR_LONG = il.INDEX1_PRIMER
ADAPTOR_SHORT = il.STEM_COMPLEMENT + "T"
ADAPTOR_SOURCE = (PREDECESSOR_OLIGOS + ", Adaptor Oligos PN-2000094; inferred for CG000733 "
                  "Ligation Mix PN-2001109")
RT_PRIMER_SOURCE = (PREDECESSOR_OLIGOS + ", Poly-dT RT Primer PN-2000007; inferred for CG000733 "
                    "Poly-dT RT Primer B PN-2001110")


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


def bead_end_dna():
    """DNA copy of the bead TSO end carried by amplified cDNA (rGrGrG copied as GGG)."""
    return [replace(part, name="GGG") if part.name == "rGrGrG" else part for part in bead_tso()]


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
    return sc, Construct([*top, *adaptor_long()], name="v3 adaptor-ligated cDNA fragment")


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
    authority = "10x Genomics CG000733 Rev A; manual singleplex GEX workflow"
    graph = ProtocolGraph("10x Chromium GEM-X Single Cell 5-prime Gene Expression v3", authority=authority)
    cells = graph.input("cells", "cells containing poly(A) RNA", MaterialKind.BIOLOGICAL,
                        state=molecule("cells", (role("poly(A) RNA"),)), primary=True)
    gems = graph.input("gems", "GEM-X partitioning condition", MaterialKind.CONDITION)
    occupied = graph.product("occupied", "occupied GEMs", MaterialKind.MOLECULAR, state=cells.state)
    failed = graph.product("failed", "empty, multiplet or unresolved GEM products", MaterialKind.WASTE)
    graph.react("partition", "Partition cells with gel beads", StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (gems, InputRole.CONDITION)), (occupied, failed), changes_molecule=False)
    graph.discard(failed, "does not retain a resolvable single-cell barcode")
    rt_primer = graph.input("rt_primer", "Poly-dT RT Primer B PN-2001110", MaterialKind.OLIGO,
                           state=Construct(inferred_rt_primer(), name="RT primer"),
                           inferred=True, source=authority + "; bases from " + RT_PRIMER_SOURCE)
    enzyme = graph.input("rt", "RT Enzyme E", MaterialKind.CATALYST)
    first = graph.product("first_strand", "first-strand cDNA", MaterialKind.MOLECULAR,
                          state=first_strand(), inferred=True, source=authority + "; conditional intermediate reconstruction")
    graph.react("reverse_transcribe", "INFERRED — capture and reverse-transcribe poly(A) RNA", StepKind.REVERSE_TRANSCRIPTION,
                ((occupied, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)), (first,))
    tso = graph.input("tso", "cell-barcode/UMI gel-bead template-switch oligo", MaterialKind.OLIGO,
                      state=Construct(bead_tso(), name="template-switch oligo"),
                      inferred=False, source=authority)
    switched = graph.product("switched", "template-switched cDNA", MaterialKind.MOLECULAR,
                             state=switched_strand(), inferred=True, source=authority + "; conditional end reconstruction")
    graph.react("template_switch", "INFERRED — copy the template-switch oligo", StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)), (switched,))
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
    stock = graph.input("preamp_primer_stock", "15 µL cDNA Primers PN-2000089",
                         MaterialKind.MOLECULAR, source=primer_stock_source)
    pf = graph.product("preamp_forward", "Forward primer component (catalog-linked)",
                        MaterialKind.OLIGO, state=forward, source=primer_sequence_source)
    pr = graph.product("preamp_reverse", "Reverse primer component (catalog-linked)",
                        MaterialKind.OLIGO, state=reverse, source=primer_sequence_source)
    graph.react("inventory_preamp_primers", "Identify the two co-present primer components",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (pf, pr),
                changes_molecule=False, source=primer_stock_source)
    graph.declare_reviewed_scope((stock.id, "inventory_preamp_primers"), primer_stock_source)
    amp_stock = graph.input("preamp_polymerase", "50 µL Amp Mix PN-2000047/2000103 for cDNA amplification",
                            MaterialKind.MOLECULAR, source=primer_stock_source)
    pol = graph.product("preamp_enzyme", "Polymerase in the cDNA Amp Mix", MaterialKind.CATALYST)
    amp_other = graph.product("preamp_amp_mix_other", "Other constituents of the same cDNA Amp Mix",
                              MaterialKind.MOLECULAR)
    graph.react("inventory_preamp_mix", "Identify co-present cDNA Amp Mix contributions",
                StepKind.GENERIC, ((amp_stock, InputRole.TEMPLATE),), (pol, amp_other),
                changes_molecule=False, source=primer_stock_source,
                reason="The guide specifies Amp Mix for cDNA amplification. Library Amp Mix "
                       "PN-2000531 is permitted later in the GEX indexing PCR.")
    graph.declare_reviewed_scope(("inventory_preamp_mix",), primer_stock_source)
    preamp_programme = graph.input("preamp_programme", "Current-kit cDNA PCR programme: 12–17 cycles by target cell recovery (§2.2)",
                                   MaterialKind.CONDITION, source=primer_stock_source)
    graph.declare_reviewed_scope((preamp_programme.id,), primer_stock_source)
    amplified = graph.product("amplified", "amplified cDNA", MaterialKind.MOLECULAR, state=amplified_cdna(), inferred=True)
    founding_contact = StrandPCRGeometry(
        recovered.state, (PCRStrandContact("switched", pf.id, forward, len(forward)),),
        "If the catalog-linked PN-2000089 sequence is retained in the current stock, "
        "the forward primer pairs to the copied bead-TSO end of the inferred first strand. "
        "The complete current-kit cDNA ends remain unverified.")
    graph.react("preamp", "INFERRED — amplify 35 µL of recovered cDNA with 65 µL reaction mix (§2.2)", StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (pf, InputRole.STRUCTURAL), (pr, InputRole.STRUCTURAL), (pol, InputRole.CATALYST),
                 (amp_other, InputRole.STRUCTURAL),(preamp_programme, InputRole.CONDITION)),
                (amplified,), source=primer_stock_source, geometry=founding_contact)
    first_copy, = founding_contact.bindings()
    second_copy = PrimerExtension(
        first_copy.product("Representative completed first PCR copy"), reverse, len(reverse),
        "The catalog-linked reverse primer contacts the RT-primer-derived region on the completed first copy.",
    )
    graph.annotate(DetailView("preamp", "INFERRED — primer contact on the first PCR copy",
                              second_copy.statement, state=second_copy.rows()))
    cleaned = cleanup(graph, amplified, "cdna_cleanup", "SPRIselect 0.6X cDNA cleanup (§2.3)",
                      "cleaned_cdna", "SPRIselect-purified amplified cDNA",
                      "unbound short products and PCR reagents in the 0.6X supernatant")
    cdna_source = "CG000733 Rev A §§2.4, 5.1 and 5.5, Gene Expression workflow."
    cdna_sizing = graph.product("cdna_sizing_sample", "Purified cDNA sample for Bioanalyzer sizing",
                                MaterialKind.QC)
    cdna_for_library = graph.product("fragmentation_aliquot", "10 µl of purified cDNA for fragmentation",
                                     MaterialKind.MOLECULAR, state=cleaned.state)
    reserve = graph.product("cdna_reserve", "Remaining purified cDNA for additional GEX libraries",
                            MaterialKind.MOLECULAR, state=cleaned.state)
    graph.react("allocate_cdna", "Allocate purified cDNA to sizing and library preparation",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (cdna_for_library, cdna_sizing, reserve),
                changes_molecule=False, source=cdna_source)
    cdna_assay = graph.input("cdna_assay", "Agilent Bioanalyzer High Sensitivity chip",
                             MaterialKind.CONDITION)
    measured_cdna = graph.product("measured_cdna_sample", "Assayed cDNA sample", MaterialKind.QC)
    cycle_input = graph.product("index_cycle_input", "Measured cDNA yield for index-PCR cycle selection",
                                MaterialKind.CONDITION)
    graph.react("quantify_cdna_for_indexing", "Measure cDNA yield for sample-index PCR",
                StepKind.GENERIC, ((cdna_sizing, InputRole.TEMPLATE), (cdna_assay, InputRole.CONDITION)),
                (measured_cdna, cycle_input), changes_molecule=False, source=cdna_source)
    graph.mark_terminal(Terminal(measured_cdna.id, Disposition.QC,
                                 "The guide uses the yield of the carried-forward cDNA for the cycle range."))
    graph.mark_terminal(Terminal(reserve.id, Disposition.STORED,
                                 "The guide allows the remaining cDNA to be stored for additional libraries."))
    graph.declare_reviewed_scope(("allocate_cdna", cdna_sizing.id, cdna_for_library.id, reserve.id,
                                  cdna_assay.id, "quantify_cdna_for_indexing", cycle_input.id),
                                 cdna_source)
    fragmentation = graph.input("fragmentase", "Fragmentation Mix: Fragmentation Enzyme PN-2000090 + Buffer PN-2000091", MaterialKind.CATALYST)
    fragments = graph.product("fragments", "fragmented cDNA", MaterialKind.MOLECULAR)
    frag_program = graph.input("fragmentation_program", "32 °C for 5 min, then 65 °C for 30 min "
                               "in the same tube (§5.1)", MaterialKind.CONDITION,
                               source="CG000733 Rev A §5.1")
    graph.declare_reviewed_scope((frag_program.id,), "CG000733 Rev A §5.1")
    graph.react("fragment", "Fragment the transferred cDNA (§5.1)", StepKind.FRAGMENTATION,
                ((cdna_for_library, InputRole.TEMPLATE), (fragmentation, InputRole.CATALYST),
                 (frag_program, InputRole.CONDITION)), (fragments,))
    fragment = Segment("cDNA fragment", "XXXX", placeholder=True,
                       note="Representative 5′ transcript region; sequence and length unassigned")
    insert = Construct([*bead_end_dna(), fragment])
    tailed_view = dA_tailed_scene(EndPreparedDuplex(
        insert, five_prime_phosphates=(None, None), three_prime_overhang="A", overhang_inferred=True),
        label="Selected A-tailed GEX cDNA (barcode-bearing fragment)")
    tailed_view.note("top", "The kit guide leaves both 5′ terminal groups unassigned.")
    tailed = graph.product("tailed", "End-repaired A-tailed cDNA", MaterialKind.MOLECULAR,
                           state=tailed_view)
    graph.react("end_prep", "End-repair and A-tail in the same tube (§5.1)", StepKind.END_REPAIR,
                ((fragments, InputRole.TEMPLATE), (fragmentation, InputRole.CATALYST),
                 (frag_program, InputRole.CONDITION)), (tailed,))
    sized = double_sided(graph, tailed, "fragment_size_selection",
                         "Recover end-prepared cDNA from the second bead cut (§5.2)", "sized_fragments",
                         "size-selected A-tailed fragments")
    ligation_source = authority + " §5.3"
    adapter_supply = graph.input("adapter_supply", "Ligation Mix PN-2001109",
                                  MaterialKind.ADAPTER, state=adaptor_scene(), inferred=True,
                                  source=ligation_source + "; adaptor bases from " + ADAPTOR_SOURCE)
    ligase_supply = graph.input("ligase_supply", "DNA Ligase PN-220110/220131",
                                 MaterialKind.CATALYST, source=ligation_source)
    prepared_ligation = graph.product("prepared_ligation", "Prepared GEX Adaptor Ligation Mix",
                                       MaterialKind.MOLECULAR, state=adapter_supply.state, inferred=True)
    graph.react("prepare_ligation", "Combine Ligation Mix and DNA Ligase before adding to cDNA",
                StepKind.GENERIC, ((adapter_supply, InputRole.TEMPLATE),
                                   (ligase_supply, InputRole.CATALYST)),
                (prepared_ligation,), changes_molecule=False, source=ligation_source)
    adapter = graph.product("read2_adapter", "Adapter contribution of the prepared mix",
                             MaterialKind.ADAPTER, state=prepared_ligation.state, inferred=True)
    ligase = graph.product("ligase", "DNA ligase contribution of the same mix",
                            MaterialKind.CATALYST)
    graph.react("ligation_components", "Identify the adapter and catalyst in the prepared mix",
                StepKind.GENERIC, ((prepared_ligation, InputRole.TEMPLATE),),
                (adapter, ligase), changes_molecule=False, source=ligation_source)
    graph.declare_reviewed_scope((adapter_supply.id, ligase_supply.id, "prepare_ligation",
                                  "ligation_components"), ligation_source)
    joined, linked = ligated_scene(sized.state)
    adapted = graph.product("adapted", "adapter-ligated cDNA", MaterialKind.MOLECULAR,
                            state=joined, chemical_state=linked, inferred=True, source=authority)
    graph.react("ligate", "Ligate the Read 2 adapter to the A-tailed fragments (§5.3)", StepKind.LIGATION,
                ((sized, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", sized.state, adapter.state,
                    statement="CG000733 §5.1 A-tails the fragments before adding Ligation Mix "
                              "PN-2001109, whose strands 10x does not print. The drawn adaptor is the "
                              "predecessor PN-2000094 half adaptor printed in CG000331 Rev E p. 73; its "
                              "33-nt strand matches the bases after the insert in the CG000733 p. 99 "
                              "library. Its use in PN-2001109 and both 5′ terminal groups are inferred."),
                source=ligation_source)
    ligated = cleanup(graph, adapted, "ligation_cleanup", "SPRIselect 0.8X post-ligation cleanup (§5.4)",
                      "ligated", "purified adapter-ligated cDNA",
                      "unligated adapter and ligation reagents in the 0.8X supernatant")
    index_stock = graph.input("index_stock", "20 µL from one Dual Index Plate TT Set A well (PN-3000431)",
                              MaterialKind.MOLECULAR)
    tt_i5, tt_i7 = tt_index_primers()
    index_f = graph.product("index_forward", tt_i5.name, MaterialKind.OLIGO,
                            state=tt_i5, inferred=True, source=TT_SOURCE)
    index_r = graph.product("index_reverse", tt_i7.name, MaterialKind.OLIGO,
                            state=tt_i7, inferred=True, source=TT_SOURCE)
    graph.react("index_stock_components", "Identify the two primer contributions from one selected well",
                StepKind.GENERIC, ((index_stock, InputRole.TEMPLATE),),
                (index_f, index_r), changes_molecule=False)
    index_pol = graph.input("index_polymerase", "50 µL Library Amp Mix PN-2000531 or Amp Mix PN-2000047/2000103 (§5.5)", MaterialKind.CATALYST)
    index_source = "CG000733 Rev A §5.5, GEX Sample Index PCR"
    index_program = graph.input(
        "index_program", "98 °C for 45 s, then cycles of 98 °C for 20 s, 54 °C for 30 s "
        "and 72 °C for 20 s, followed by 72 °C for 1 min and a 4 °C hold. "
        "The guide recommends 5–16 cycles according to the estimated carry-forward cDNA mass.",
        MaterialKind.CONDITION, source=index_source,
    )
    graph.declare_reviewed_scope((index_program.id,), index_source)
    final = final_library()
    indexed = graph.product("indexed", "sample-index PCR product", MaterialKind.LIBRARY, state=final)
    graph.react("index_pcr", "Select the barcode-bearing end and add sample indexes (§5.5)", StepKind.PCR,
                ((ligated, InputRole.TEMPLATE), (index_f, InputRole.STRUCTURAL), (index_r, InputRole.STRUCTURAL),
                 (index_pol, InputRole.CATALYST), (cycle_input, InputRole.CONDITION),
                 (index_program, InputRole.CONDITION)),
                (indexed,), geometry=PCRGeometry.exact(
                    linked,
                    PCRPrimer(tt_i5.name, tt_i5.top(), anneal_nt=13, inferred=True),
                    PCRPrimer(tt_i7.name, tt_i7.top(), anneal_nt=22, inferred=True),
                    statement="The CG000399 appendix supplies both TT Set A primer families; the "
                              "selected well supplies the ten-base index values. The i7 primer "
                              "site lies on the inferred PN-2001109 adaptor strand."),
                source=index_source)
    library = double_sided(graph, indexed, "library_size_selection",
                           "Recover indexed library from the second bead cut (§5.6)", "size_selected_library",
                           "dual-index GEX library", kind=MaterialKind.LIBRARY, state=final)
    qc_source = "CG000733 Rev A §5.7 and Appendix, Post Library Construction Quantification using KAPA qPCR."
    sizing = graph.product("sizing_aliquot", "Diluted 1 µL sample for fragment sizing", MaterialKind.QC)
    quantification = graph.product("quantification_aliquot", "Separate 2 µL library stock for qPCR dilution",
                                   MaterialKind.QC)
    retained = graph.product("retained_library", "Indexed library retained for sequencing",
                             MaterialKind.LIBRARY, state=final)
    graph.react("allocate_final_qc", "Withdraw size and concentration samples from the indexed library",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (retained, sizing, quantification),
                changes_molecule=False, source=qc_source)
    chip = graph.input("sizing_chip", "Agilent Bioanalyzer High Sensitivity chip",
                       MaterialKind.CONDITION, source=qc_source)
    profile = graph.product("size_profile", "Average fragment size within 200–2,000 bp", MaterialKind.CONDITION)
    measured_sizing = graph.product("measured_sizing", "Assayed sizing material", MaterialKind.QC)
    graph.react("measure_size", "Measure the average fragment size", StepKind.GENERIC,
                ((sizing, InputRole.TEMPLATE), (chip, InputRole.CONDITION)), (measured_sizing, profile),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_sizing.id, Disposition.QC, "Independent analytical material."))
    assay = graph.input("quantification_assay", "KAPA Library Quantification Kit for Illumina",
                        MaterialKind.CONDITION, source=qc_source)
    estimate = graph.product("clustering_concentration", "Library concentration estimated for clustering",
                             MaterialKind.CONDITION)
    measured_qpcr = graph.product("measured_qpcr", "Assayed qPCR material", MaterialKind.QC)
    graph.react("quantify_library", "Estimate the clustering concentration using qPCR and fragment size",
                StepKind.GENERIC, ((quantification, InputRole.TEMPLATE), (assay, InputRole.CONDITION),
                                   (profile, InputRole.CONDITION)), (measured_qpcr, estimate),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_qpcr.id, Disposition.QC, "Independent analytical material."))
    library = graph.product("library", "Quantified dual-index GEX library for sequencing",
                            MaterialKind.LIBRARY, state=final)
    graph.react("prepare_acquisition", "Allocate retained DNA using the clustering concentration estimate",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (estimate, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=qc_source)
    graph.declare_reviewed_scope(("allocate_final_qc", chip.id, "measure_size", assay.id,
                                  "quantify_library", "prepare_acquisition", library.id), qc_source)
    graph.sequence(library, SequencingPlan(library=final, primers=SEQ_PRIMERS,
                   acquired_roles=tuple(p.role for p in SEQ_PRIMERS),
                   read_lengths={"Read 1":28,"Index 1 (i7)":10,"Index 2 (i5)":10,"Read 2":90},
                   read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex",
                              "Index 2 (i5)": "demultiplex", "Read 2": "include"},
                   read_length_basis="recommended",
                   limitation="CG000733 Rev A p. 86 recommends this 5′ Gene Expression run configuration. No executed run is assigned."))
    graph.declare_reviewed_scope(["cells", "gems", "partition", "rt_primer", "rt", "reverse_transcribe",
        "tso", "template_switch", "gem_recovery", "recover", "dynabeads_cleanup", "dynabeads_cleanup_beads", "preamp_forward", "preamp_reverse",
        "preamp_polymerase", "preamp", "cdna_cleanup", "cdna_cleanup_beads", "fragmentase", "fragment", "end_prep",
        "fragment_size_selection", "fragment_size_selection_beads", "read2_adapter", "ligase", "ligate", "ligation_cleanup", "ligation_cleanup_beads",
        "index_stock", "index_stock_components", "index_forward", "index_reverse", "index_polymerase", "index_pcr", "library_size_selection", "library_size_selection_beads"], authority)
    export_material(
        graph, "cleaned_cdna_for_kit_c", cleaned,
        protocol="10x-chromium-gem-x-single-cell-5-ge-v3", version="CG000733 Rev A", page="10x-5prime-v3.html",
        source=("CG000733 Rev A §2.3; Library Construction Kit C CG000791 Rev A "
                "takes the manually generated GEM-X 5′ cDNA after Step 2."),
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
    graph.declare_reviewed_scope((first.id, step_id + "_first"), "CG000733 Rev A, §§5.2 and 5.6")
    return kept
