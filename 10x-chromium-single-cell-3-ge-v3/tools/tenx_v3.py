"""Construct model for 10x Chromium Single Cell 3' Gene Expression v3 (CG000183)."""
from __future__ import annotations
import illumina as il
import nextera
import rt
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_handoff import export_material
from protocol_graph import (Disposition, InputRole, MaterialKind, MolecularRelation,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph, SourceClaim, SourceDiscrepancy

PARTIAL_R1=il.TRUSEQ_READ1[11:]
TSO_DNA=rt.SMART_HANDLE+"ACAT"
CELL_BARCODE=feature("cell_barcode","cell_barcode","whitelist",whitelist="10x-chromium-3prime-v3")
UMI_FEATURE=feature("umi","umi","random")
SAMPLE_INDEX=feature("sample_index_i7","sample_index","unknown")
INDEX_LENGTH = 8
FEATURES={"cell barcode":CELL_BARCODE,"UMI":UMI_FEATURE,"i7 reverse complement":SAMPLE_INDEX}
def seg(name,top,tag=None,**kw):
    kw.setdefault("feature",FEATURES.get(name)); return Segment(name=name,top=top,tag=tag,**kw)
def bead_oligo(): return [seg("Partial Read 1",PARTIAL_R1,"r1"),seg("cell barcode","B"*16,"cbc",placeholder=True),seg("UMI","U"*12,"umi",placeholder=True),seg("poly(dT)30","T"*30)]
def tso(): return [seg("SMART handle",rt.SMART_HANDLE,"tso"),seg("ACAT","ACAT","tso"),seg("rGrGrG","GGG","tso")]
def capture_seq1_bead_oligo():
    """Second CG000183 gel-bead primer, printed as "not used for 3' Gene Expression"."""
    return [seg("Nextera Read 1 (Read 1N)",nextera.ADAPTOR_S5[11:],"r1"),
            seg("cell barcode","B"*16,"cbc",placeholder=True),
            seg("UMI","U"*12,"umi",placeholder=True),
            seg("Capture Sequence 1","TTGCTAGGACCGGCCTTAAAGC")]
def capture_scene():
    mrna=[seg("mRNA","X"*32,placeholder=True),seg("poly(A)","A"*30)]; sc=Scene(); sc.strand("mRNA",mrna,label="mRNA")
    sc.anneal("bead primer",bead_oligo(),to="mRNA",pair=("poly(dT)30","poly(A)"),label="released gel-bead primer"); sc.arrow("bead primer","reverse transcriptase"); return sc
def first_strand(): return Construct([*bead_oligo(),seg("antisense cDNA","X"*34,placeholder=True),seg("CCC",rt.UNTEMPLATED_TAIL,"tso")],name="v3 first strand")
def switch_scene():
    first=first_strand(); sc=Scene(); sc.strand("first",list(first),label="first strand"); sc.anneal("TSO",tso(),to="first",pair=("rGrGrG","CCC"),label="TSO",above=True); sc.arrow("first","RT switches template"); return sc
def amplified_cdna(): return Construct([*bead_oligo(),seg("antisense cDNA","X"*34,placeholder=True),seg("CCC",rt.UNTEMPLATED_TAIL,"tso"),seg("copied TSO",revcomp(TSO_DNA),"tso")],name="v3 amplified cDNA")
def adapter_top(): return [seg("Partial Read 2",il.INDEX1_PRIMER[:-1],"r2")]
def adapter_bottom(): return [seg("stem complement",il.STEM_COMPLEMENT,"r2"),seg("3' T","T","r2")]
def adapter_scene():
    """Adaptor Oligos PN-2000094 as printed in CG000183 Rev A Appendix p. 54, with the 3'-T end."""
    sc=Scene(); sc.strand("top",adapter_top(),label="Read 2 adapter"); sc.anneal("bottom",adapter_bottom(),to="top",pair=("stem complement","Partial Read 2"),label="short strand")
    sc.ligation_end("bottom","3' T",kind="cohesive",polarity="3-prime",owner="adapter",text="3'-T ligation overhang"); return sc
def read2_adapter_end(fragment, adapter):
    return AdapterLigationGeometry.known("cohesive", fragment, adapter,
        statement=("CG000183 Rev A Appendix p. 54 (Protocol Step 3.3) prints Adaptor Oligos "
                   "PN-2000094 as the 32-nt Partial Read 2 strand paired over 12 nt by "
                   "3'-TCTAGCCTTCTCG-5', leaving a single 3'-T for the dA-tailed fragment; "
                   "5' phosphorylation is not stated."))
SEQ_PRIMERS=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["R2"])
READ_LENGTHS={"Read 1":28,"Index 1 (i7)":8,"Read 2":91}
def final_library(insert_nt=36):
    lib=Construct([seg("P5",il.P5,"p5"),seg("Read 1 arm",il.TRUSEQ_READ1[4:],"r1"),seg("cell barcode","B"*16,"cbc",placeholder=True),seg("UMI","U"*12,"umi",placeholder=True),seg("poly(dT)30","T"*30),seg("cDNA insert","X"*insert_nt,placeholder=True),seg("dA junction","A"),seg("Index 1 / Read 2 arm",il.INDEX1_PRIMER,"r2"),seg("i7 reverse complement","I"*INDEX_LENGTH,"cbc",placeholder=True),seg("P7 reverse complement",il.P7_RC,"p7")],name="10x 3' v3 library")
    problems=sp.verify(lib,SEQ_PRIMERS,required_roles=("Read 1","Index 1 (i7)","Read 2"))
    if problems: raise ValueError("invalid v3 library: "+"; ".join(problems))
    return lib
def read1_layout(): return [(x.cycles,x.feature.label) for x in sp.feature_spans(final_library(),SEQ_PRIMERS,{"Read 1":28})]


def switched_cdna():
    """Single-stranded template-switched first strand; cDNA PCR makes the duplex later."""
    sc = Scene()
    sc.strand("switched", list(amplified_cdna()), label="v3 template-switched first-strand cDNA")
    return sc


def cdna_primers():
    return (PCRPrimer("cDNA forward primer", PARTIAL_R1),
            PCRPrimer("cDNA reverse primer", TSO_DNA[:22]))


def index_primers():
    # Source prints an N8 sample-index window; it represents one oligo in a well mix.
    return (PCRPrimer("sample-index forward primer", il.NEBNEXT_UNIVERSAL_PRIMER[:49],
                      anneal_nt=13),
            PCRPrimer("sample-index reverse primer",
                      il.P7+"N"*INDEX_LENGTH+il.TRUSEQ_READ2[:21]))


def pre_index_library(insert_nt=36):
    return Construct([*bead_oligo(),
                      seg("cDNA insert", "X"*insert_nt, placeholder=True),
                      seg("dA junction", "A"), *adapter_top()],
                     name="v3 adapter-ligated cDNA fragment")


def _cleanup(g, reviewed, ident, label, material, reagent, wastes, *,
             kind=MaterialKind.MOLECULAR, kept_id=None, kept_label=None):
    """A CG000183 Rev A bead cleanup: the kept fraction and each removed fraction."""
    beads=g.input(ident+"_beads", reagent, MaterialKind.SELECTION)
    kept=g.product(kept_id or ident+"_kept", kept_label or label+" (retained DNA)", kind,
                   state=material.state, chemical_state=material.chemical_state)
    removed=[g.product(ident+"_waste%d" % i, text, MaterialKind.WASTE)
             for i, (text, _) in enumerate(wastes, 1)]
    g.react(ident, label, StepKind.CLEANUP,
            ((material,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
            (kept,*removed), changes_molecule=False)
    for waste, (_, why) in zip(removed, wastes):
        g.discard(waste, why)
    reviewed.extend((beads.id, ident, kept.id, *(w.id for w in removed)))
    return kept


SUPERNATANT=("bead supernatant (unbound primers, reagents and fragments below the cut-off)",
             "supernatant removed from the magnet-held SPRIselect beads")
LARGE=("fragments bound at 0.6X SPRIselect (above the upper size cut-off)",
       "first-SPRI beads discarded after the supernatant is transferred")
SMALL=("supernatant after 0.8X SPRIselect (below the lower size cut-off)",
       "supernatant removed from the magnet-held SPRIselect beads")


def _source_pcr(g, reviewed, prefix, label, template, product_state, primers, *, library=False,
                first_strand=False, cycle_input=None):
    """The source prints both primers; locate their sites rather than claiming absence.

    A single-stranded cDNA precursor first receives the opposite-strand copy.
    """
    forward, reverse=primers
    forward_state = Construct([Segment(forward.name, forward.sequence)])
    if library:
        index_start = len(il.P7)
        index_end = index_start + INDEX_LENGTH
        reverse_parts = [
            Segment("P7", reverse.sequence[:index_start], "p7"),
            Segment("Sample i7 index", reverse.sequence[index_start:index_end], "cbc",
                    placeholder=True, feature=SAMPLE_INDEX),
            Segment("Partial Read 2", reverse.sequence[index_end:], "r2"),
        ]
    else:
        reverse_parts = [Segment(reverse.name, reverse.sequence)]
    reverse_state = Construct(reverse_parts, name=reverse.name)
    if library:
        f = g.input(prefix + "_forward", forward.name, MaterialKind.OLIGO, state=forward_state)
        r = g.input(prefix + "_reverse", reverse.name, MaterialKind.OLIGO, state=reverse_state)
    else:
        primer_source = "CG000183 Rev A §2.2 and Appendix"
        stock = g.input("preamp_primer_stock", "cDNA Primers", MaterialKind.MOLECULAR,
                        source=primer_source)
        f = g.product(prefix + "_forward", forward.name, MaterialKind.OLIGO, state=forward_state)
        r = g.product(prefix + "_reverse", reverse.name, MaterialKind.OLIGO, state=reverse_state)
        g.react("inventory_preamp_primers", "Identify the two supplied cDNA primer species",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (f, r),
                changes_molecule=False, source=primer_source)
        g.declare_reviewed_scope((stock.id, "inventory_preamp_primers"), primer_source)
    polymerase=g.input(prefix+"_polymerase", label+" polymerase", MaterialKind.CATALYST)
    product=g.product("index_pcr_product" if library else "amplified", label+" product",
                      MaterialKind.MOLECULAR, state=product_state)
    site_template = template.state
    if first_strand:
        extension = PrimerExtension(template.chemical_state, r.state, len(reverse.sequence),
                                    "The reverse primer first occupies the copied TSO handle.")
        copied = extension.product("Representative first cDNA PCR copy")
        paired_view = Scene()
        paired_view.strand("reverse primer copy", list(copied))
        paired_view.anneal("recovered first strand", list(extension.template), to="reverse primer copy",
                           pair=(extension.template.segments[0].name, copied.segments[-1].name),
                           unpaired=tuple(part.name for part in extension.template if part.placeholder))
        precursor = g.product(prefix + "_first_copy", copied.name, MaterialKind.MOLECULAR,
                              state=paired_view, chemical_state=copied)
        g.react(prefix + "_copy_tso", "Extend the reverse primer on recovered first-strand cDNA",
                StepKind.EXTENSION,
                ((template, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
                 (r, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (precursor,), geometry=extension)
        reviewed.append(prefix + "_copy_tso")
        template = precursor
        site_template = copied
        forward, reverse = reverse, forward
    g.react(prefix, label, StepKind.PCR,
            ((template,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),
             (r,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST))
            + (((cycle_input, InputRole.CONDITION),) if cycle_input is not None else ()),
            (product,),
            geometry=PCRGeometry.exact(site_template, forward, reverse,
                statement="Both primer architectures are printed in CG000183 Rev A Appendix pp. 54–55."))
    reviewed.extend((f.id,r.id,polymerase.id,prefix,product.id))
    return product


def _source_ligation(g, reviewed, tailed):
    adapter=g.input("read2_adapter", "3-prime-dT Read-2 adapter", MaterialKind.ADAPTER,
                    state=adapter_scene())
    ligase=g.input("ligase", "adapter ligase", MaterialKind.CATALYST)
    adapted=g.product("adapted", "Read-2-adapted barcode-bearing fragment",
                      MaterialKind.MOLECULAR,state=pre_index_library())
    g.react("ligate", "Ligate the Read-2 adapter", StepKind.LIGATION,
            ((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
             (ligase,InputRole.CATALYST)),(adapted,),geometry=read2_adapter_end(tailed.state, adapter.state))
    reviewed.extend((adapter.id,ligase.id,"ligate"))
    return adapted

def protocol_graph():
    authority=('Primary chemistry source: <a href="https://www.10xgenomics.com/support">'
               '10x Genomics User Guide CG000183 Rev A</a>.')
    graph = ProtocolGraph("10x Chromium Single Cell 3-prime Gene Expression v3", authority=authority)
    # Reaction choices and source coverage belong to this guide-specific declaration.
    reviewed = ["cells", "gems", "partition", "rt_primer", "rt", "reverse_transcribe",
                "tso", "template_switch", "gem_recovery", "recover", "fragmentase",
                "fragmentation_buffer", "fragmentation_eb", "end_prep"]
    final = final_library()
    cells = graph.input("cells", "cells containing poly(A) RNA", MaterialKind.BIOLOGICAL,
                        state=molecule("cells", (role("poly(A) RNA"),)), primary=True)
    gems = graph.input("gems", "Chromium GEM partitioning condition", MaterialKind.CONDITION)
    occupied = graph.product("occupied", "occupied GEMs containing cells", MaterialKind.MOLECULAR,
                             state=cells.state)
    failed = graph.product("failed", "empty, multiplet or unresolved GEM products", MaterialKind.MOLECULAR)
    graph.react("partition", "Partition cells with barcoded gel beads", StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (gems, InputRole.CONDITION)),
                (occupied, failed), changes_molecule=False)
    graph.mark_terminal(Terminal(failed.id, Disposition.UNRESOLVED,
        "GEM contents are pooled after GEM break. Barcode resolution is a downstream analysis "
        "criterion; the guide does not establish physical removal of these GEM classes here."))
    primer = graph.input("rt_primer", "cell-barcode/UMI oligo(dT) gel-bead primer", MaterialKind.OLIGO,
                         state=Construct(bead_oligo(), name="gel-bead primer"))
    enzyme = graph.input("rt", "template-switching reverse transcriptase", MaterialKind.CATALYST)
    first_state = Scene()
    first_state.strand("first", list(first_strand()), label="first-strand transcript cDNA")
    first = graph.product("first_strand", "first-strand transcript cDNA", MaterialKind.MOLECULAR,
                          state=first_state)
    graph.react("reverse_transcribe", "Capture and reverse-transcribe poly(A) RNA", StepKind.REVERSE_TRANSCRIPTION,
                ((occupied, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST)), (first,))
    switch_oligo = graph.input("tso", "template-switch oligo", MaterialKind.OLIGO,
                              state=Construct(tso(), name="template-switch oligo"))
    switched = graph.product("switched", "template-switched cell-barcoded cDNA", MaterialKind.MOLECULAR,
                             state=switched_cdna(), chemical_state=amplified_cdna())
    graph.react("template_switch", "Install the opposite cDNA amplification handle", StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (switch_oligo, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST)), (switched,))
    recovery = graph.input("gem_recovery", "GEM break and cDNA recovery condition", MaterialKind.CONDITION)
    recovered = graph.product("recovered", "recovered cell-barcoded cDNA", MaterialKind.MOLECULAR,
                              state=switched.state, chemical_state=switched.chemical_state)
    graph.react("recover", "Break GEMs and recover pooled cDNA", StepKind.EXTRACTION,
                ((switched, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (recovered,), changes_molecule=False)
    recovered = _cleanup(graph, reviewed, "silane_cleanup", "Post GEM-RT cleanup with Dynabeads MyOne Silane",
        recovered, "Dynabeads MyOne SILANE beads",
        (("Silane-bead supernatant (leftover GEM-RT reagents and primers)",
          "removed from the magnet-held Silane beads"),))
    amplified = _source_pcr(graph, reviewed, "preamp", "Amplify recovered full-length cDNA",
                            recovered, amplified_cdna(), cdna_primers(),
                            first_strand=True)
    amplified = _cleanup(graph, reviewed, "cdna_spri", "cDNA SPRIselect cleanup (0.6X)",
                         amplified, "SPRIselect reagent, 0.6X", (SUPERNATANT,))
    cdna_source = "CG000183 Rev A §§2.3–2.4, 3.1 and 3.5."
    cdna_qc = graph.product("cdna_sizing_sample", "Purified cDNA withdrawal for sizing",
                            MaterialKind.QC,state=amplified.state)
    cdna_remainder = graph.product("cdna_remainder", "Purified cDNA remaining in the stock",
                                   MaterialKind.MOLECULAR, state=amplified.state,
                                   chemical_state=amplified.chemical_state)
    cdna_for_library = graph.product("cdna_for_library", "Purified cDNA transferred for library preparation",
                                     MaterialKind.MOLECULAR, state=amplified.state,
                                     chemical_state=amplified.chemical_state)
    graph.react("allocate_cdna", "Separate the sizing sample and library input from the purified cDNA stock",
                StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),),
                (cdna_for_library, cdna_qc, cdna_remainder), changes_molecule=False, source=cdna_source)
    cdna_dilution = graph.input("cdna_qc_diluent", "Diluent for standard 1:10 cDNA QC sample",
                                MaterialKind.CONDITION,source=cdna_source)
    cdna_sized_input = graph.product("cdna_qc_prepared", "1 µL of 1:10 diluted cDNA for sizing",
                                     MaterialKind.QC,state=cdna_qc.state)
    graph.react("prepare_cdna_qc_sample", "Prepare only the analytical cDNA sample for sizing",
                StepKind.GENERIC,((cdna_qc,InputRole.TEMPLATE),(cdna_dilution,InputRole.CONDITION)),
                (cdna_sized_input,),changes_molecule=False,source=cdna_source,
                reason="The guide permits an undiluted sample as an alternative for low-RNA-content cells.")
    graph.declare_reviewed_scope((cdna_dilution.id,"prepare_cdna_qc_sample"),cdna_source)
    cdna_assay = graph.input("cdna_assay", "Agilent Bioanalyzer High Sensitivity chip",
                             MaterialKind.CONDITION)
    measured_cdna = graph.product("measured_cdna_sample", "Assayed cDNA sample", MaterialKind.QC)
    cycle_input = graph.product("index_cycle_input", "Measured cDNA yield for index-PCR cycle selection",
                                MaterialKind.CONDITION)
    graph.react("quantify_cdna_for_indexing", "Measure cDNA yield for sample-index PCR",
                StepKind.GENERIC, ((cdna_sized_input, InputRole.TEMPLATE), (cdna_assay, InputRole.CONDITION)),
                (measured_cdna, cycle_input), changes_molecule=False, source=cdna_source)
    graph.mark_terminal(Terminal(measured_cdna.id, Disposition.QC,
                                 "The guide uses the yield of the carried-forward cDNA for its recommended cycle range."))
    graph.mark_terminal(Terminal(cdna_remainder.id, Disposition.STORED,
                                 "Purified cDNA can be stored for an additional gene expression library."))
    graph.declare_reviewed_scope(("allocate_cdna", cdna_qc.id, cdna_remainder.id, cdna_for_library.id,
                                  cdna_assay.id, "quantify_cdna_for_indexing", cycle_input.id),
                                 cdna_source)
    end_prep_source = "CG000183 Rev A Step 3.1"
    fragmentase = graph.input("fragmentase", "Fragmentation Enzyme PN-2000090",
                               MaterialKind.CATALYST, source=end_prep_source)
    fragment_buffer = graph.input("fragmentation_buffer", "Fragmentation Buffer PN-2000091/2000104",
                                  MaterialKind.CONDITION, source=end_prep_source)
    eb = graph.input("fragmentation_eb", "Buffer EB for the transferred cDNA",
                     MaterialKind.CONDITION, source=end_prep_source)
    representative = Construct([*bead_oligo(), seg("Variable cDNA insert", "XXXX...XXXX", placeholder=True)],
                               name="Representative v3 barcode-bearing fragment")
    tail_geometry = dA_tailed_scene(
        EndPreparedDuplex(representative, five_prime_phosphates=(None, None)),
        label="End-repaired barcode-bearing fragment")
    tail_geometry.note("top", "Variable insert extent and either 5′ terminal group remain unassigned.")
    tailed = graph.product("tailed", "end-repaired dA-tailed cDNA fragments", MaterialKind.MOLECULAR,
                           state=tail_geometry)

    graph.react("end_prep", "Fragment, end-repair and dA-tail in one prepared reaction",
                StepKind.END_REPAIR,
                ((cdna_for_library, InputRole.TEMPLATE), (fragmentase, InputRole.CATALYST),
                 (fragment_buffer, InputRole.CONDITION), (eb, InputRole.CONDITION)),
                (tailed,), source=end_prep_source)
    transferred = _cleanup(graph, reviewed, "fragment_first_cut",
                           "Transfer the first-cut cDNA supernatant",
                           tailed, "SPRIselect, first 0.6X cut", (LARGE,),
                           kept_label="Transferred cDNA supernatant")
    tailed = _cleanup(graph, reviewed, "fragment_size_selection",
                      "Recover end-prepared cDNA from the second bead cut",
                      transferred, "SPRIselect, second 0.8X cut", (SMALL,))
    adapted = _source_ligation(graph, reviewed, tailed)
    adapted = _cleanup(graph, reviewed, "ligation_spri", "Post-ligation SPRIselect cleanup (0.8X)",
                       adapted, "SPRIselect reagent, 0.8X", (SUPERNATANT,))
    indexed = _source_pcr(graph, reviewed, "index_pcr", "Select barcode-bearing end and add sample index",
                          adapted, final, index_primers(), library=True, cycle_input=cycle_input)
    transferred = _cleanup(graph, reviewed, "index_first_cut",
                           "Transfer the first-cut indexed DNA supernatant",
                           indexed, "SPRIselect, first 0.6X cut", (LARGE,),
                           kept_label="Transferred indexed DNA supernatant")
    library = _cleanup(graph, reviewed, "index_size_selection",
                       "Recover the indexed library from the second bead cut",
                       transferred, "SPRIselect, second 0.8X cut", (SMALL,),
                       kind=MaterialKind.LIBRARY, kept_id="size_selected_library",
                       kept_label="size-selected indexed v3 library")
    qc_source = "CG000183 Rev A §3.7 and Appendix, Post Library Construction Quantification."
    sizing = graph.product("sizing_aliquot", "Analytical sample for fragment sizing",
                            MaterialKind.QC, state=library.state)
    quantification = graph.product("quantification_aliquot", "Separate 2 µL library stock for qPCR dilution",
                                   MaterialKind.MOLECULAR, state=library.state, inferred=True)
    retained = graph.product("retained_library", "Indexed library retained for sequencing",
                             MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_final_qc", "Withdraw size and concentration samples from the indexed library",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (retained, sizing, quantification),
                changes_molecule=False, source=qc_source)
    chip = graph.input("sizing_chip", "Agilent Bioanalyzer High Sensitivity chip",
                       MaterialKind.CONDITION, source=qc_source)
    profile = graph.product("size_profile", "Measured average fragment size", MaterialKind.CONDITION)
    measured_sizing = graph.product("measured_sizing", "Assayed sizing material", MaterialKind.QC)
    graph.react("measure_size", "Measure the average fragment size", StepKind.GENERIC,
                ((sizing, InputRole.TEMPLATE), (chip, InputRole.CONDITION)), (measured_sizing, profile),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_sizing.id, Disposition.QC, "Independent analytical material."))
    kapa_source = "Roche KR0405 v8.17 (January 2017), KK4824, pp. 1–2 and 6–7."
    master_mix = graph.input("quantification_assay", "KK4824 Universal SYBR FAST qPCR Master Mix",
                             MaterialKind.CATALYST, source=kapa_source)
    premix = graph.input("quantification_primer_mix", "KK4824 Library Quantification Primer Premix",
                         MaterialKind.MOLECULAR, source=kapa_source)
    p5_sequence, p7_sequence = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    p5 = graph.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                       state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7 = graph.product("kapa_p7", "Primer 2 in the same premix", MaterialKind.OLIGO,
                       state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    graph.react("inventory_kapa_primers", "Identify both oligo contributions of the premix",
                StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5, p7),
                changes_molecule=False, source=kapa_source)
    standards = graph.input("kapa_dna_standards", "KK4824 DNA standards for separate reference wells",
                            MaterialKind.MOLECULAR, source=kapa_source)
    reference = graph.product("kapa_reference_curve", "Calibration curve from independent standards",
                              MaterialKind.CONDITION)
    measured_standards = graph.product("kapa_measured_standards", "Assayed reference material",
                                       MaterialKind.QC)
    graph.react("kapa_calibration", "Obtain the calibration curve in separate reference wells",
                StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (reference, measured_standards),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_standards.id, Disposition.QC, "Independent reference wells."))
    amplified_qpcr = graph.product("amplified_qpcr", "Amplified analytical aliquot",
                                   MaterialKind.MOLECULAR, state=quantification.state, inferred=True)
    graph.react("amplify_library_qpcr", "Amplify the separate completed-library aliquot",
                StepKind.PCR, ((quantification, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                               (p7, InputRole.STRUCTURAL), (master_mix, InputRole.CATALYST)),
                (amplified_qpcr,),
                geometry=PCRGeometry.exact(
                    quantification.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                    PCRPrimer("KAPA Primer 2", p7_sequence),
                    statement="Both analytical primer contacts match the representative "
                              "completed duplex with the vendor-guide P5/P7 architecture."),
                relations=(MolecularRelation.PCR_PRODUCT,), source=qc_source)
    estimate = graph.product("clustering_concentration", "Library concentration estimated for clustering",
                             MaterialKind.CONDITION)
    measured_qpcr = graph.product("measured_qpcr", "Assayed qPCR material", MaterialKind.QC)
    graph.react("quantify_library", "Estimate clustering concentration from qPCR and fragment size",
                StepKind.GENERIC, ((amplified_qpcr, InputRole.TEMPLATE), (reference, InputRole.CONDITION),
                                   (profile, InputRole.CONDITION)),
                (measured_qpcr, estimate), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_qpcr.id, Disposition.QC, "Independent analytical material."))
    sequencing_source = "CG000183 Rev A §4, Library Loading and Library Pooling."
    library = graph.product("library", "Quantified indexed v3 library contribution for sequencing",
                            MaterialKind.LIBRARY, state=retained.state)
    reserve = graph.product("library_not_loaded", "Possible library remaining after loading allocation",
                            MaterialKind.LIBRARY, state=retained.state)
    graph.react("prepare_acquisition", "Allocate retained DNA using the clustering concentration estimate",
                StepKind.SPLIT, ((retained, InputRole.TEMPLATE), (estimate, InputRole.CONDITION)),
                (library, reserve), changes_molecule=False, source=sequencing_source,
                reason="The representative run follows the selected library contribution. The guide permits pooling with libraries that have different indexes.")
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 "Residual volume and fate depend on the selected run."))
    graph.declare_reviewed_scope(("allocate_final_qc", chip.id, "measure_size", "kapa_calibration",
                                  "amplify_library_qpcr", "quantify_library"), qc_source)
    graph.declare_reviewed_scope(("prepare_acquisition", library.id), sequencing_source)
    graph.declare_reviewed_scope((premix.id, master_mix.id, standards.id, "inventory_kapa_primers"),
                                 kapa_source)
    graph.sequence(library, SequencingPlan(library=final, primers=SEQ_PRIMERS,
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"), read_lengths=READ_LENGTHS, read_length_basis="recommended",
        read_uses={"Read 1": "extract", "Read 2": "include", "Index 1 (i7)": "demultiplex"},
        limitation="CG000183 Rev A Step 4 recommends 28/8/0/91 cycles. The paired-end recipe "
                   "acquires i7 only. The guide does not establish an executed run."))
    graph.declare_reviewed_scope(reviewed, authority)
    graph.require_publishable()
    graph.annotate(SourceDiscrepancy(
        "rt_primer", "CG000183 poly(dT) anchor disagreement",
        (SourceClaim("CG000183 Rev A, overview figure (Poly(dT)VN)",
                     "The bead primer is labelled Poly(dT)VN."),
         SourceClaim("CG000183 Rev A, Appendix, Oligonucleotide Sequences",
                     "The printed gel-bead primer ends with T30 and no VN bases.")),
        "The construct uses the appendix's printed T30 sequence.",
        "The appendix provides a base-resolved oligo, whereas the overview gives a role label.",
        "The physical bead-primer anchor may include VN bases omitted by the appendix."))
    graph.annotate(SourceDiscrepancy(
        "read2_adapter", "CG000183 adapter terminal-base disagreement",
        (SourceClaim("CG000183 Rev A, Appendix p. 54, Adaptor Oligos PN-2000094",
                     "The top-strand oligo is 32 bases and ends CAGTCA."),
         SourceClaim("CG000183 Rev A, Appendix p. 54, Ligation Product",
                     "The adapter region in the printed ligation product ends CAGTCAC."),
         SourceClaim("CG000315 Rev F, v3.1 Appendix, Step 3.3, Adaptor Oligos PN-2000094",
                     "The same catalogue number is printed with a 33-base top strand ending CAGTCAC.")),
        "The adapter input and pre-index state use the printed 32-base oligo; the final library contains the terminal C.",
        "The sample-index reverse primer on p. 55 restores this C when its full sequence is copied.",
        "The source does not establish whether the extra C in its ligation product is a drawing error or the oligo list omits a base."))
    export_material(
        graph, "full_length_cdna_rev_a", amplified,
        protocol="10x-chromium-single-cell-3-ge-v3", version="CG000183 Rev A",
        page="10x-3prime-v3.html", source="CG000183 Rev A §2.3m–n, printed p. 33",
        limitation="Purified full-length amplified cDNA before sizing, fragmentation, "
                   "Read 2 adapter ligation, and sample indexing. Barcode and UMI architecture "
                   "are modeled, with variable transcript and identifier bases. "
                   "A downstream 3′ v3 name alone does not establish this guide revision.")
    return graph
