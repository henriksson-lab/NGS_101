"""Molecular construct model for 10x Chromium Single Cell ATAC v1."""
from __future__ import annotations

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from protocol_families.tenx_graph import partition_material

CELL_BARCODE = feature("cell_barcode", "cell_barcode", "whitelist",
                       whitelist="10x-chromium-atac-v1")
SAMPLE_INDEX = feature("sample_index_i7", "sample_index", "whitelist",
                       whitelist="Chromium Sample Index Plate N, Set A",
                       note="Each plate well supplies a mixture of four distinct sample index words.")
FEATURES = {"10x cell barcode": CELL_BARCODE, "i7 sample index read": SAMPLE_INDEX}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


# CG000168 Rev A Appendix prints the i7 primer and final library with an 8-N
# "Sample Index N"; each Set A well is a mix of four 8-nt words (10x Set A CSV), so the
# model keeps a placeholder rather than one concrete index.
SAMPLE_INDEX_NT = 8
# CG000168 Rev A Appendix, Step 4.1: SI-PCR Primer B PN-2000128 ("Partial P5") and the
# i7 Sample Index Plate N, Set A PN-3000262 primer P7-N8-partial Read 2N.
SI_PCR_PRIMER_B = il.P5[:22]


def i7_primer_segments() -> list[Segment]:
    return [seg("P7", il.P7, "p7"),
            seg("i7 sample index", "N" * SAMPLE_INDEX_NT, "cbc", placeholder=True,
                feature=SAMPLE_INDEX),
            seg("partial Read 2N", nx.S7, "s7")]


def bead_oligo() -> list[Segment]:
    return [seg("P5", il.P5, "p5"),
            seg("10x cell barcode", "B" * 16, "cbc", placeholder=True),
            seg("s5", nx.S5, "s5")]


def transposed_scene(insert_nt: int = 28 - 2 * nx.TAGMENTATION_GAP) -> Scene:
    gap = nx.TAGMENTATION_GAP
    core = seg("shared genomic duplex", "X" * insert_nt, placeholder=True)
    top = [seg("s5", nx.S5, "s5"), seg("left ME", nx.ME, "me"),
           seg("left 9-nt gap", "X" * gap, placeholder=True), core]
    bottom = [seg("s7", nx.S7, "s7"), seg("right ME", nx.ME, "me"),
              seg("right 9-nt gap", "X" * gap, placeholder=True),
              *complement_segments([core])]
    sc = Scene()
    sc.strand("top", top, label="DNA")
    sc.anneal("bottom", bottom, to="top", pair=("shared genomic duplex'", "shared genomic duplex"), label="DNA")
    sc.anneal("left ME bottom", [seg("left ME'", nx.ME_RC, "me")], to="top",
              pair=("left ME'", "left ME"), label="", mod5="p")
    sc.anneal("right ME bottom", [seg("right ME'", nx.ME_RC, "me")], to="bottom",
              pair=("right ME'", "right ME"), label="", mod5="p", above=True)
    return sc


def gap_filled_template(insert_nt: int = 28) -> Construct:
    return Construct([seg("s7", nx.S7, "s7"), seg("mosaic end", nx.ME, "me"),
                      seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
                      seg("opposite ME reverse complement", nx.ME_RC, "me"),
                      seg("s5 reverse complement", nx.S5_RC, "s5")],
                     name="gap-filled 10x ATAC fragment")


def gap_filled_duplex() -> Scene:
    """Distinguish each transferred arm from the copy added opposite it."""
    s7, me, insert, me_rc, s5_rc = gap_filled_template().segments
    gap = nx.TAGMENTATION_GAP
    left = seg("Genomic interval beside transferred s7", insert.top[:gap], placeholder=True)
    middle = seg("Shared genomic duplex", insert.top[gap:-gap], placeholder=True)
    right = seg("Genomic interval copied toward s5", insert.top[-gap:], placeholder=True)
    scene = Scene.duplex([s7, me, left, middle, right, me_rc, s5_rc],
                         label="INFERRED — selected filled ATAC duplex")
    scene.mark("top", right.name, "new copy toward the s5 arm", through=s5_rc.name)
    scene.mark("bottom", left.name + "'", "new copy toward the s7 arm", through=s7.name + "'")
    return scene


def capture_scene(insert_nt: int = 28) -> Scene:
    template = gap_filled_template(insert_nt)
    sc = Scene()
    sc.strand("template", list(template), label="template")
    sc.anneal("bead primer", bead_oligo(), to="template", pair=("s5", "s5 reverse complement"),
              label="released gel-bead oligo")
    sc.arrow("bead primer", "linear extension through the accessible fragment")
    return sc


SEQ_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))
READ_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 8,
                "Index 2 (i5)": 16, "Read 2": 50}


def final_library(insert_nt: int = 28) -> Construct:
    lib = Construct([
        *bead_oligo(), seg("mosaic end", nx.ME, "me"),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("opposite ME reverse complement", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
        seg("i7 sample index read", "N" * SAMPLE_INDEX_NT, "cbc", placeholder=True),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="10x Chromium Single Cell ATAC library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid 10x ATAC library: " + "; ".join(problems))
    return lib


def final_scene() -> Scene:
    return Scene.duplex(list(final_library()), label="library")


def single_strand_scene(strand: Construct) -> Scene:
    scene = Scene()
    scene.strand("strand", list(strand), label=strand.name)
    return scene


def recover_barcoded_dna(graph, material, reviewed):
    stages = (
        ("recover_gems", "Break the GEMs and retain the aqueous fraction",
         "Recovery Agent", "Separated partitioning-oil phase"),
        ("silane_cleanup", "Recover barcoded DNA from the aqueous material on SILANE beads",
         "Dynabeads MyOne SILANE cleanup mix", "SILANE supernatant and washes"),
        ("spri_cleanup", "Recover barcoded DNA by SPRIselect cleanup",
         "SPRIselect cleanup with Buffer EB elution", "SPRIselect supernatant and washes"),
    )
    for key, title, reagent, excluded in stages:
        supply = graph.input(key+"_reagent", reagent, MaterialKind.SELECTION)
        kept = graph.product(key+"_retained", title, MaterialKind.MOLECULAR,
                             state=material.state, chemical_state=material.chemical_state)
        waste = graph.product(key+"_waste", excluded, MaterialKind.WASTE)
        graph.react(key, title, StepKind.CLEANUP,
                    ((material, InputRole.TEMPLATE), (supply, InputRole.SELECTION)), (kept, waste))
        graph.discard(waste, "Removed from the physical sequencing-library path in the vendor guide.")
        reviewed.extend((key, supply.id))
        material = kept
    return material



def protocol_graph():
    authority=('Authoritative source: 10x Genomics <a href="https://www.10xgenomics.com/support/single-cell-atac/documentation/steps/library-prep/chromium-single-cell-atac-reagent-kits-user-guide-v-1-chemistry">'
               'CG000168 Rev A user guide</a>.')
    g=ProtocolGraph("10x Chromium Single Cell ATAC v1",authority=authority)
    nuclei=g.input("nuclei","intact nuclei containing accessible chromatin",
                   MaterialKind.BIOLOGICAL,
                   state=molecule("nuclei",(role("accessible chromatin"),)),primary=True)
    transposome=g.input("transposome","s5/s7 mosaic-end-loaded transposome",
                        MaterialKind.ADAPTER)
    tn5=g.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged=g.product("tagged","tagmented accessible chromatin",MaterialKind.MOLECULAR,
                     state=transposed_scene())
    off=g.product("off_products","candidate s5/s5 and s7/s7 tagmentation products",
                  MaterialKind.MOLECULAR,inferred=True,
                  source=authority+" (candidate end classes derived from the two adaptors; not described in CG000168)")
    g.react("tagment","Tagment accessible chromatin in intact nuclei (37 C, 60 min)",
            StepKind.TAGMENTATION,((nuclei,InputRole.TEMPLATE),
            (transposome,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),(tagged,off))
    # CG000168 Rev A describes only the s5/s7 product (Stepwise Objectives; Appendix
    # "Oligonucleotide Sequences") and says nothing about same-adaptor products. Keep
    # physical amplification, sequencer compatibility and computational filtering apart.
    g.mark_terminal(Terminal(off.id,Disposition.UNRESOLVED,
        "Candidate same-adaptor products stay in the nuclei through partitioning; CG000168 "
        "Rev A describes no step that removes them physically. Physical amplification is "
        "not assigned: an s5/s5 fragment extended by bead primers from both ends "
        "(P5 ... P5') could be primed at both ends by SI-PCR Primer B, and a gap-filled "
        "s7/s7 fragment (s7' at both 3' ends) by the i7 primer's partial Read 2N, but the guide states no "
        "yield or suppression for either. Neither would carry both P5 and P7, which the "
        "guide says the final library provides for Illumina bridge amplification (Step 4 "
        "overview), so neither is a sequencer-compatible endpoint. Recovery through the "
        "SILANE/SPRIselect cleanups is not assigned, and no computational filter is "
        "involved."))
    reviewed=["nuclei","transposome","tn5","tagment"]
    occupied=partition_material(g,tagged,reviewed,label="tagmented nuclei",
        unresolved_reason=("CG000168 Rev A Step 2 overview: most GEMs contain no nuclei, and after "
            "incubation the GEMs are broken and pooled; no physical removal of empty or "
            "multiplet GEM products is described. Cell Ranger ATAC assigns barcodes "
            "computationally (Sequencing section); the products' fate is not modelled further."))
    transfer_source = authority + " §§2.4–2.5"
    vessel = g.input("gem_transfer_vessel", "Incubation tube strip on ice",
                     MaterialKind.CONDITION, source=transfer_source)
    transferred = g.product("transferred_gems", "Recovered GEMs in the incubation tube strip",
                            MaterialKind.MOLECULAR, state=occupied.state)
    g.react("transfer_gems", "Transfer the recovered GEMs to the incubation tube strip",
            StepKind.GENERIC, ((occupied,InputRole.TEMPLATE),(vessel,InputRole.CONDITION)),
            (transferred,), changes_molecule=False, source=transfer_source)
    reviewed.extend(("gem_transfer_vessel","transfer_gems"))
    fill_pol=g.input("fill_polymerase","Shared GEM Barcoding Enzyme (gap-fill activity inferred)",
                     MaterialKind.CATALYST)
    filled=g.product("filled","gap-filled accessible-chromatin fragments",
                     MaterialKind.MOLECULAR,state=gap_filled_duplex(),inferred=True,
                     source=authority+" (GEM incubation starts 72 C 5 min; its gap-fill purpose is inferred, not stated)")
    g.react("gap_fill","INFERRED: fill both nine-nucleotide Tn5 gaps at 72 C before denaturation",StepKind.EXTENSION,
            ((transferred,InputRole.TEMPLATE),(fill_pol,InputRole.CATALYST)),(filled,))
    denature_source = authority + ", GEM Incubation overview, p. 11"
    denaturation = g.input("gem_denaturation", "Denaturation in the GEM incubation program",
                           MaterialKind.CONDITION, source=denature_source)
    template = gap_filled_template()
    exposed = g.product("gem_copy_template", "Selected exposed strand for gel-bead copying",
                        MaterialKind.MOLECULAR, state=single_strand_scene(template),
                        chemical_state=template, inferred=True)
    g.react("denature_filled_gem", "Separate the filled duplex strands in the GEM",
            StepKind.THERMAL_TREATMENT, ((filled, InputRole.TEMPLATE),
                                        (denaturation, InputRole.CONDITION)), (exposed,),
            source=denature_source,
            reason="The representative primed strand is drawn. Other strands remain in the GEM mixture.")
    bead_state=Construct(bead_oligo(),name="Released 10x gel-bead oligo")
    bead=g.input("bead_primer","P5/cell-barcode/s5 gel-bead primer",MaterialKind.OLIGO,state=bead_state)
    barcoding = PrimerExtension(exposed.chemical_state, bead_state, len(nx.S5),
                                "CG000168 Rev A Appendix Step 2.5 gives the linear single-stranded product.")
    single_strand = barcoding.product("Cell-barcoded linear DNA fragment")
    barcoded=g.product("barcoded","Cell-barcoded DNA in the GEM reaction",
                       MaterialKind.MOLECULAR,state=single_strand_scene(single_strand),chemical_state=single_strand)
    g.react("barcode","Extend the gel-bead primer through each s5 fragment",
            StepKind.EXTENSION,((exposed,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
            (fill_pol,InputRole.CATALYST)),(barcoded,),geometry=barcoding)
    reviewed.extend(("fill_polymerase", "gap_fill", denaturation.id, "denature_filled_gem",
                     exposed.id, "bead_primer", "barcode"))
    recovered = recover_barcoded_dna(g, barcoded, reviewed)
    lib_state=final_library()
    primer_b=g.input("index_pcr_forward","SI-PCR Primer B PN-2000128 (partial P5)",
                     MaterialKind.OLIGO,state=Construct([seg("partial P5",SI_PCR_PRIMER_B,"p5")]))
    i7_primer=g.input("index_pcr_reverse",
                      "One well of i7 Sample Index Plate N, Set A PN-3000262",
                      MaterialKind.OLIGO,
                      state=Construct(i7_primer_segments(), name="Representative member of the four-word well mix"))
    amp=g.input("index_pcr_polymerase","Amp Mix",MaterialKind.CATALYST)
    library=g.product("index_pcr_product","Sample Index PCR product",MaterialKind.MOLECULAR,
                      state=lib_state)
    index_copy = PrimerExtension(
        recovered.chemical_state, i7_primer.state, len(nx.S7),
        "The indexed reverse primer makes the first copy on the recovered single barcoded strand.")
    copied_reference = index_copy.product("First i7 copy with P7 and sample index")
    first_pair = Scene()
    first_pair.strand("barcoded input", list(recovered.chemical_state))
    first_pair.anneal("i7 copy", list(copied_reference), to="barcoded input",
                      pair=("partial Read 2N", recovered.chemical_state.segments[-1].name),
                      unpaired=("P7", "i7 sample index"), label="First i7 copy")
    copied = g.product("index_first_copy","First copy made within the index PCR",
                       MaterialKind.MOLECULAR,state=first_pair,chemical_state=copied_reference)
    pcr_source = authority + " Step 4.1 and Appendix, Sample Index PCR"
    carried_f = g.product("index_forward_carried",primer_b.label,primer_b.kind,state=primer_b.state)
    carried_r = g.product("index_reverse_carried",i7_primer.label,i7_primer.kind,state=i7_primer.state)
    carried_amp = g.product("index_amp_carried",amp.label,amp.kind)
    g.react("index_copy","Make the first i7 copy within the Sample Index PCR",StepKind.EXTENSION,
            ((recovered,InputRole.TEMPLATE),(primer_b,InputRole.STRUCTURAL),
             (i7_primer,InputRole.STRUCTURAL),(amp,InputRole.CATALYST)),
            (copied,carried_f,carried_r,carried_amp),geometry=index_copy,source=pcr_source)
    geometry=PCRGeometry.exact(
        copied_reference,
        PCRPrimer("i7 Sample Index N primer",i7_primer.state.top(),anneal_nt=len(nx.S7)),
        PCRPrimer("SI-PCR Primer B",SI_PCR_PRIMER_B,anneal_nt=len(SI_PCR_PRIMER_B)),
        statement="The first i7 copy supplies the previously absent complement of the bead P5 end. "
                  "SI-PCR Primer B uses that new site during continued amplification.")
    g.react("index_pcr","Complete the indexed library in the same PCR",StepKind.PCR,
            ((copied,InputRole.TEMPLATE),(carried_f,InputRole.STRUCTURAL),
             (carried_r,InputRole.STRUCTURAL),(carried_amp,InputRole.CATALYST)),(library,),geometry=geometry)
    reviewed.extend(("index_pcr_forward","index_pcr_reverse","index_pcr_polymerase","index_copy","index_pcr"))
    selection_source = authority + " Section 4.2, Post Sample Index Double Sided Size Selection."
    first_beads = g.input("size_selection_first_beads", "SPRIselect for the first cut",
                          MaterialKind.SELECTION, source=selection_source)
    transferred = g.product("first_size_cut_supernatant", "Transferred first-cut supernatant",
                            MaterialKind.MOLECULAR, state=library.state)
    first_pellet = g.product("first_size_cut_pellet", "First-cut beads left behind", MaterialKind.WASTE)
    g.react("first_size_cut", "Transfer the supernatant after the first SPRIselect cut",
            StepKind.SELECTION, ((library, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
            (transferred, first_pellet), source=selection_source, changes_molecule=False)
    g.discard(first_pellet, "Left behind during the first supernatant transfer.")
    second_beads = g.input("size_selection_second_beads", "Fresh SPRIselect for the second cut",
                           MaterialKind.SELECTION, source=selection_source)
    selected = g.product("selected_library", "Size-selected indexed library eluate",
                         MaterialKind.LIBRARY, state=library.state)
    removed = g.product("second_size_cut_waste", "Second-cut supernatant and washes",
                        MaterialKind.WASTE)
    g.react("second_size_cut", "Retain the second bead fraction, wash and elute the library",
            StepKind.SELECTION, ((transferred, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION)),
            (selected, removed), source=selection_source, changes_molecule=False)
    g.discard(removed, "Removed while recovering the retained second-cut bead fraction.")
    g.declare_reviewed_scope(("size_selection_first_beads", "first_size_cut",
                              "size_selection_second_beads", "second_size_cut", selected.id),
                             selection_source)
    qc_source = authority + " §§4.3–4.4, Post Library Construction QC and Quantification."
    sizing = g.product("sizing_aliquot", "1 µL for Bioanalyzer or 2 µL for TapeStation sizing",
                       MaterialKind.MOLECULAR)
    quant = g.product("quantification_aliquot", "Separate 1 µL library stock for KAPA qPCR dilution",
                      MaterialKind.MOLECULAR, state=selected.state)
    stock = g.product("retained_library_stock", "Indexed library stock retained for pooling",
                      MaterialKind.LIBRARY, state=selected.state)
    g.react("allocate_library_qc", "Allocate separate sizing and quantification aliquots",
            StepKind.SPLIT, ((selected, InputRole.TEMPLATE),), (sizing, quant, stock),
            changes_molecule=False, source=qc_source)
    size_sample = g.product("sizing_assayed_material", "Size-profiled analytical aliquot", MaterialKind.QC)
    size_estimate = g.product("average_fragment_size", "Average fragment size in the 150–1,000 bp region",
                              MaterialKind.CONDITION)
    g.react("measure_fragment_size", "Measure a library fragment-size distribution",
            StepKind.GENERIC, ((sizing, InputRole.TEMPLATE),), (size_sample, size_estimate),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(size_sample.id, Disposition.QC, "Outside the sequencing pool."))
    kapa_source = "Roche KAPA Library Quantification KR0405 v8.17 (January 2017), pp. 1–2, KK4824."
    premix = g.input("kapa_primer_premix", "KK4824 Library Quantification Primer Premix",
                     MaterialKind.MOLECULAR, source=kapa_source)
    p5_sequence, p7_sequence = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    p5 = g.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7 = g.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    g.react("inventory_kapa_primers", "Identify the two primer components in the supplied premix",
            StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5, p7),
            changes_molecule=False, source=kapa_source)
    master_mix = g.input("kapa_quantification_kit", "KK4824 Universal SYBR FAST qPCR Master Mix",
                         MaterialKind.CATALYST, source=kapa_source)
    amplified_qc = g.product("amplified_kapa_sample", "Amplified analytical aliquot",
                             MaterialKind.MOLECULAR, state=quant.state)
    g.react("library_quantification_pcr", "Amplify the separate library aliquot for quantification",
            StepKind.PCR, ((quant, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                           (p7, InputRole.STRUCTURAL), (master_mix, InputRole.CATALYST)),
            (amplified_qc,), geometry=PCRGeometry.exact(
                quant.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                PCRPrimer("KAPA Primer 2", p7_sequence),
                statement="Both KK4824 primer components match the represented P5 and P7 ends."),
            relations=(MolecularRelation.PCR_PRODUCT,),
            source=qc_source)
    standards = g.input("kapa_calibration_standards", "KK4824 DNA standards for separate reference wells",
                        MaterialKind.MOLECULAR, source=kapa_source)
    standard_curve = g.product("kapa_standard_curve", "Separate calibration curve",
                               MaterialKind.CONDITION)
    analyzed_standards = g.product("kapa_assayed_standards", "Assayed KAPA standards",
                                   MaterialKind.QC)
    g.react("kapa_calibration", "Obtain the standard curve from the independent reference wells",
            StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, analyzed_standards),
            changes_molecule=False, source=kapa_source)
    g.mark_terminal(Terminal(analyzed_standards.id, Disposition.QC, "Independent reference wells."))
    concentration = g.product("measured_library_concentration", "Library concentration estimate for clustering",
                              MaterialKind.CONDITION)
    measured_qc = g.product("quantification_measured_qc", "Analyzed KAPA qPCR aliquot",
                            MaterialKind.QC)
    g.react("measure_library_concentration", "Determine library concentration from qPCR and the size estimate",
            StepKind.GENERIC, ((amplified_qc, InputRole.TEMPLATE),
                               (standard_curve, InputRole.CONDITION),
                               (size_estimate, InputRole.CONDITION)),
            (measured_qc, concentration), changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured_qc.id, Disposition.QC, "Outside the sequencing pool."))
    g.declare_reviewed_scope(("library_quantification_pcr",), qc_source)
    g.declare_reviewed_scope((premix.id, "inventory_kapa_primers", standards.id, "kapa_calibration"),
                             kapa_source)
    sequencing_source = authority + " Sequencing, Library Pooling, p. 41."
    contribution = g.product("selected_pool_contribution", "Selected contribution from this indexed library",
                             MaterialKind.LIBRARY, state=stock.state)
    reserve = g.product("library_stock_reserve", "Indexed library outside the selected pool, if any",
                        MaterialKind.LIBRARY, state=stock.state)
    g.react("allocate_pool_contribution", "Allocate the measured library contribution to the pool",
            StepKind.SPLIT, ((stock, InputRole.TEMPLATE), (concentration, InputRole.CONDITION)),
            (contribution, reserve), changes_molecule=False, source=sequencing_source)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, "Amount and fate of stock outside this pool are unassigned."))
    peers = g.input("peer_atac_libraries", "Separate Single Cell ATAC libraries for a compatible pool",
                    MaterialKind.LIBRARY, source=sequencing_source)
    pooled = g.product("pooled_atac_library", "Representative pool containing compatible ATAC libraries",
                       MaterialKind.LIBRARY, state=contribution.state)
    g.react("pool_atac_libraries", "Combine selected Single Cell ATAC library contributions",
            StepKind.POOL, ((contribution, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
            (pooled,), changes_molecule=False, source=sequencing_source,
            reason="Illustrated pooled option. The guide does not prescribe individual mixing proportions.")
    g.declare_reviewed_scope(("allocate_library_qc", "measure_fragment_size",
                              "kapa_quantification_kit", "measure_library_concentration"), qc_source)
    g.declare_reviewed_scope(("allocate_pool_contribution", "peer_atac_libraries", "pool_atac_libraries", pooled.id), sequencing_source)
    g.sequence(pooled, SequencingPlan(library=final_library(), primers=SEQ_PRIMERS,
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS), read_lengths=READ_LENGTHS, read_length_basis="recommended",
        read_uses={"Read 1": "include", "Read 2": "include",
                   "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "extract"},
        limitation="CG000168 Rev A Step 6 recommends 50/8/16/50 cycles. These are "
                   "standalone Single Cell ATAC v1 settings. The instrument, loading "
                   "concentration and actual run mask remain unassigned."))
    reviewed.append(library.id)
    g.declare_reviewed_scope(reviewed,authority)
    return g.require_publishable()
