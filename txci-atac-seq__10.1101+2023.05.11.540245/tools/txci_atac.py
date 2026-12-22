"""Molecular construct model for txci-ATAC-seq."""
from __future__ import annotations

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, Highlight, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, DetailView, Disposition, Terminal)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


TN5_BARCODE = "GAACCGCG"       # representative A1 well, Supplementary Table S5
I7_OLIGO_INDEX = "TCGCCTTA"    # P7.S701, Supplementary Table S7
SHORT_SBS = il.TRUSEQ_READ2[-18:]
I7_FEATURE = feature("sample_i7", "sample_index", "whitelist", whitelist="published P7 index set")
TN5_FEATURE = feature("cell_tn5", "cell_barcode", "combinatorial", group="cell_id", part="Tn5")
GEL_BEAD_SOURCE = "10x CG000209 Rev D Appendix, Protocol Step 2.5, Gel Bead Oligo Primer PN-2000210"
SI_PCR_SOURCE = "10x CG000209 Rev D Appendix, Protocol Step 4.1, SI-PCR Primer B PN-2000128"
SI_PCR_FORWARD = "AATGATACGGCGACCACCGAGA"


def tn5_a() -> list[Segment]:
    return [seg("s5", nx.S5, "s5"), seg("mosaic end", nx.ME, "me")]


def tn5_b() -> list[Segment]:
    return [seg("partial TruSeq Read 2", SHORT_SBS, "r2"),
            seg("Tn5 barcode", TN5_BARCODE, "cbc", feature=TN5_FEATURE),
            seg("mosaic end", nx.ME, "me")]


def tn5_bottom() -> list[Segment]:
    return [seg("mosaic-end reverse complement", nx.ME_RC, "me")]


def transposome_scene(which: str = "A") -> Scene:
    transfer = tn5_a() if which == "A" else tn5_b()
    sc = Scene()
    sc.strand("transfer", transfer, label=f"Tn5ME-{which}")
    sc.anneal("bottom", tn5_bottom(), to="transfer",
              pair=("mosaic-end reverse complement", "mosaic end"),
              label="Tn5MErev", mod5="p")
    return sc


def bead_oligo() -> list[Segment]:
    return [seg("P5", il.P5, "p5"),
            seg("GEM barcode", "N" * 16, "cbc", placeholder=True,
                feature=feature("cell_gem", "cell_barcode", "whitelist",
                                whitelist="10x ATAC whitelist", group="cell_id", part="GEM")),
            seg("s5", nx.S5, "s5")]


def p7_primer() -> list[Segment]:
    return [seg("P7", il.P7, "p7"), seg("i7 oligo index", I7_OLIGO_INDEX, "cbc", feature=I7_FEATURE),
            seg("TruSeq Read 2", il.TRUSEQ_READ2, "r2")]


SEQ_PRIMERS = (sp.NEXTERA["R1"], sp.TRUSEQ["I1"],
               sp.NEXTERA["I2"], sp.TRUSEQ["R2"])


def final_library(insert_nt: int = 32) -> Construct:
    lib = Construct([
        *bead_oligo(), seg("mosaic end", nx.ME, "me"),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("opposite mosaic end", nx.ME_RC, "me"),
        seg("Tn5 barcode, read orientation", revcomp(TN5_BARCODE), "cbc",
            feature=TN5_FEATURE),
        seg("TruSeq Read 2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
        seg("i7, read orientation", revcomp(I7_OLIGO_INDEX), "cbc",
            feature=I7_FEATURE),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="txci-ATAC sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError("invalid final txci-ATAC construct: " + "; ".join(problems))
    return lib


def filled_ab_reference(*, gem_barcoded=False):
    a_end = bead_oligo() if gem_barcoded else [seg("A-side s5", nx.S5, "s5")]
    return Construct([
        *a_end, seg("A-side ME", nx.ME, "me"),
        seg("selected genomic fragment", "X" * 32, placeholder=True),
        seg("B-side ME complement", nx.ME_RC, "me"),
        seg("Tn5 barcode complement", revcomp(TN5_BARCODE), "cbc",
            feature=TN5_FEATURE),
        seg("copied Short SBS region", revcomp(SHORT_SBS), "r2", inferred=True),
    ], name="Representative A/B fragment after opening extension")


def b_side_landing(precursor, primer_parts, name):
    """Check a B-side landing without supplying a kit-derived P5 footprint."""
    site = next(part for part in precursor if part.name == "copied Short SBS region")
    primer = Construct(primer_parts)
    annealing = primer.top()[-len(site):]
    if revcomp(annealing) != site.top:
        raise ValueError(f"{name} does not match the copied B-side site")
    scene = Scene()
    scene.strand("copied B-side site", [site], label="representative A/B B-side sequence")
    parts = []
    tail = primer.top()[:-len(site)]
    if tail:
        parts.append(Segment("unpaired 5′ tail", tail))
    parts.append(Segment("primer 3′ arm", annealing))
    scene.anneal(name, parts, to="copied B-side site", pair=("primer 3′ arm", site.name),
                 unpaired=("unpaired 5′ tail",), label=name)
    return scene


def primer_landings(lib: Construct | None = None, primers=SEQ_PRIMERS):
    lib = lib or final_library()
    out = []
    for primer in primers:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} does not land on {lib.name}")
        out.append((primer, hit))
    return out


def read2_layout() -> list[tuple[str, str]]:
    return [("1&ndash;8", "Tn5 barcode"), ("9&ndash;27", "mosaic end"),
            ("28&ndash;", "accessible genomic DNA")]


def tn5_b_template() -> list[Segment]:
    """Tn5ME-B exactly as Table S4 prints it: the 8 N are the per-well Tn5 barcode."""
    return [seg("partial TruSeq Read 2", SHORT_SBS, "r2"),
            seg("Tn5 barcode (Table S5, one per well)", "N" * 8, "cbc", placeholder=True,
                feature=feature("cell_tn5", "cell_barcode", "combinatorial",
                                group="cell_id", part="Tn5")),
            seg("mosaic end", nx.ME, "me")]


def short_sbs() -> list[Segment]:
    return [seg("Short SBS (partial TruSeq Read 2)", SHORT_SBS, "r2")]


# Published Genome Biology Methods, "txci-ATAC-seq using human lung, mouse lung, and
# mouse liver tissue samples" (the standard protocol), and the authors' protocols.io
# PDF (dx.doi.org/10.17504/protocols.io.dm6gp3o68vzp/v1) steps 1-7 and 50-52.
SEQUENCING_NOTE = (
    "The authors' protocols.io run sheet (step 52) gives Read 1 51, i7 8, i5 16 and Read 2 78 "
    "cycles. Native mouse liver replicate GSM7296477 documents index FASTQ generation, i7 sample "
    "assignment, i5 bead assignment and the Read 2 Tn5 tag. The published lung/liver run acquired 10 i7 cycles only to accommodate a co-pooled "
    "bulk ATAC library (the txci library has an 8-bp i7). Read 2 cycles 9-27 read the fixed "
    "mosaic end: the authors spiked 5% bulk ATAC library and recommend PhiX or dark cycles 9-27 "
    "when the library is sequenced alone.")


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1186/s13059-023-03150-1"
    bench=source+"; authors' protocols.io dx.doi.org/10.17504/protocols.io.dm6gp3o68vzp/v1"
    kit_source=source+"; cited 10x Chromium ATAC v1.1 user guide CG000209 Rev D"
    graph=ProtocolGraph("txci-ATAC-seq",authority=source)
    tn5_a_oligo=graph.input("tn5me_a","Tn5ME-A (Table S4)",MaterialKind.OLIGO,state=tuple(tn5_a()))
    tn5_b_oligo=graph.input("tn5me_b","Tn5ME-B, 96 barcoded versions (Tables S4/S5)",
                            MaterialKind.OLIGO,state=tuple(tn5_b_template()))
    tn5_rev=graph.input("tn5me_rev","[phos]Tn5MErev (Table S4)",MaterialKind.OLIGO,
                        state=tuple(tn5_bottom()))
    linkers=graph.product("annealed_linkers","annealed linker A and barcoded linker B duplexes",
                          MaterialKind.ADAPTER)
    graph.react("anneal_linkers","Anneal Tn5ME-A and each Tn5ME-B to Tn5MErev "
                "(95 °C 5 min, -0.1 °C/s to 65 °C, 65 °C 5 min, -0.1 °C/s to 4 °C)",
                StepKind.HYBRIDIZATION,
                ((tn5_a_oligo,InputRole.TEMPLATE),(tn5_b_oligo,InputRole.TEMPLATE),
                 (tn5_rev,InputRole.STRUCTURAL)),(linkers,),source=bench)
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    transposome_a = graph.product("indexed_transposome_a", "A/B adapter contribution from the well A transposome",
                                  MaterialKind.ADAPTER)
    transposome_b = graph.product("indexed_transposome_b", "A/B adapter contribution from the well B transposome",
                                  MaterialKind.ADAPTER)
    enzyme_a = graph.product("transposome_enzyme_a", "Tn5 activity of the same well A transposome",
                             MaterialKind.CATALYST)
    enzyme_b = graph.product("transposome_enzyme_b", "Tn5 activity of the same well B transposome",
                             MaterialKind.CATALYST)
    graph.react("load_tn5","Load linker A plus one barcoded linker B onto Tn5 in each well "
                "(protocols.io: 23 °C 30 min; the published iTSM plate was pre-loaded by Illumina)",
                StepKind.GENERIC,((linkers,InputRole.TEMPLATE),(tn5,InputRole.CATALYST)),
                (transposome_a, enzyme_a, transposome_b, enzyme_b),source=bench,changes_molecule=False,
                reason="Non-covalent assembly of the annealed linkers with Tn5 protein.")
    nuclei=graph.input("nuclei","isolated nuclei",MaterialKind.BIOLOGICAL,primary=True)
    well_a=graph.product("tn5_well_a","representative indexed-Tn5 well A nuclei",MaterialKind.BIOLOGICAL)
    well_b=graph.product("tn5_well_b","representative indexed-Tn5 well B nuclei",MaterialKind.BIOLOGICAL)
    graph.react("tn5_split","Split 20,000 nuclei (7 µL PBSB + 13 µL TBS) into each indexed-Tn5 well",
                StepKind.SPLIT,((nuclei,InputRole.TEMPLATE),),(well_a,well_b))
    tagged_a=graph.product("tagged_a","pre-indexed nuclei from well A",MaterialKind.MOLECULAR)
    tagged_b=graph.product("tagged_b","pre-indexed nuclei from well B",MaterialKind.MOLECULAR)
    same_end_a = graph.product("same_end_a", "A/A and B/B fragments co-present in well A",
                               MaterialKind.MOLECULAR)
    same_end_b = graph.product("same_end_b", "A/A and B/B fragments co-present in well B",
                               MaterialKind.MOLECULAR)
    tag_label="Tagment accessible chromatin in indexed well {}"
    tag_program=graph.input("tagmentation_program","37 °C 1 h, lid 47 °C; 5 min on ice, no stop buffer",
                            MaterialKind.CONDITION)
    graph.react("tagment_a",tag_label.format("A"),StepKind.TAGMENTATION,
                ((well_a,InputRole.TEMPLATE),(transposome_a,InputRole.STRUCTURAL),
                 (enzyme_a,InputRole.CATALYST),(tag_program,InputRole.CONDITION)),(tagged_a,same_end_a))
    graph.react("tagment_b",tag_label.format("B"),StepKind.TAGMENTATION,
                ((well_b,InputRole.TEMPLATE),(transposome_b,InputRole.STRUCTURAL),
                 (enzyme_b,InputRole.CATALYST),(tag_program,InputRole.CONDITION)),(tagged_b,same_end_b))
    pooled=graph.product("pooled_nuclei","pooled Tn5-pre-indexed nuclei",
                         MaterialKind.MOLECULAR)
    graph.react("pool","Pool the indexed-Tn5 wells",StepKind.POOL,
                ((tagged_a,InputRole.TEMPLATE),(same_end_a,InputRole.TEMPLATE),
                 (tagged_b,InputRole.TEMPLATE),(same_end_b,InputRole.TEMPLATE)),(pooled,),
                changes_molecule=False)
    tmg = graph.input("tmg_wash", "TMG washing buffer", MaterialKind.CONDITION)
    washed = graph.product("washed_nuclei", "Pooled nuclei recovered after TMG wash and pelleting",
                           MaterialKind.MOLECULAR)
    wash_waste = graph.product("tmg_supernatant", "Removed TMG supernatant", MaterialKind.WASTE)
    graph.react("wash_pooled_nuclei", "Wash and pellet pooled nuclei in TMG", StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE), (tmg, InputRole.CONDITION)), (washed, wash_waste),
                changes_molecule=False)
    graph.discard(wash_waste, "Removed before nuclei resuspension.")
    strainer = graph.input("nuclei_strainer", "40 µm Flowmi strainer", MaterialKind.SELECTION)
    filtered = graph.product("filtered_nuclei", "Nuclei suspended in the TMG filtrate",
                             MaterialKind.MOLECULAR)
    excluded_material = graph.product("strainer_waste", "Material retained by the strainer",
                                      MaterialKind.WASTE)
    graph.react("filter_nuclei", "Resuspend nuclei in TMG and collect the Flowmi filtrate",
                StepKind.CLEANUP,
                ((washed, InputRole.TEMPLATE), (tmg, InputRole.CONDITION),
                 (strainer, InputRole.SELECTION)),
                (filtered, excluded_material), changes_molecule=False, source=bench)
    graph.discard(excluded_material, "Strainer-retained material leaves the loading preparation.")
    pellet = graph.product("filtered_nuclei_pellet", "Pellet recovered from the filtered suspension",
                           MaterialKind.MOLECULAR)
    filtrate_supernatant = graph.product("filtered_nuclei_supernatant",
                                         "Post-filtration TMG supernatant", MaterialKind.WASTE)
    graph.react("pellet_filtered_nuclei", "Centrifuge the filtrate and aspirate the TMG supernatant",
                StepKind.CLEANUP, ((filtered, InputRole.TEMPLATE),),
                (pellet, filtrate_supernatant), changes_molecule=False, source=bench)
    graph.discard(filtrate_supernatant, "The supernatant is aspirated before pellet resuspension.")
    loading = graph.input("gem_loading", "Published loading buffer supplemented with Short SBS",
                          MaterialKind.CONDITION)
    loading_amounts = graph.input("gem_loading_amounts", "5 µM Short SBS; 30 µL resuspension; 100,000–200,000 nuclei in a 15 µL Chromium input",
                                  MaterialKind.CONDITION)
    suspension = graph.product("loading_suspension", "Nuclei resuspended in Short SBS loading buffer",
                               MaterialKind.MOLECULAR)
    graph.react("resuspend_for_loading", "Resuspend the recovered pellet in Short SBS loading buffer",
                StepKind.GENERIC, ((pellet, InputRole.TEMPLATE), (loading, InputRole.CONDITION), (loading_amounts, InputRole.CONDITION)),
                (suspension,), changes_molecule=False, source=bench)
    load = graph.product("gem_load", "Selected nuclei aliquot for the Chromium input",
                         MaterialKind.MOLECULAR)
    remainder = graph.product("loading_remainder", "Remaining suspension outside the selected load",
                              MaterialKind.MOLECULAR)
    graph.react("allocate_gem_load", "Count nuclei and dilute the selected aliquot in loading buffer",
                StepKind.SPLIT, ((suspension, InputRole.TEMPLATE), (loading, InputRole.CONDITION), (loading_amounts, InputRole.CONDITION)),
                (load, remainder), changes_molecule=False, source=bench)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "The article follows only the selected 15 µL load; it does not state a use for the remaining suspension."))
    gems = graph.product("productive_gems", "GEMs containing the representative pre-indexed nuclei and beads",
                         MaterialKind.MOLECULAR)
    other_gems = graph.product("other_gem_classes", "Other GEM classes co-carried in the emulsion",
                               MaterialKind.MOLECULAR)
    graph.react("partition", "Partition the prepared nuclei load into Chromium GEMs (CG000209 Rev D step 2)",
                StepKind.PARTITION, ((load, InputRole.TEMPLATE),), (gems, other_gems),
                reason="The collected emulsion includes empty GEMs and GEMs with multiple nuclei. "
                       "The analysis uses both barcode levels to resolve cells sharing a GEM.")
    bead=graph.input("bead_oligo","P5-GEM-barcode-s5 gel-bead oligo",MaterialKind.OLIGO,
                     state=tuple(bead_oligo()),source=GEL_BEAD_SOURCE)
    short=graph.input("short_sbs","Short SBS B-end primer (Table S8)",MaterialKind.OLIGO,
                      state=tuple(short_sbs()))
    polymerase=graph.input("polymerase","GEM and library PCR polymerase",MaterialKind.CATALYST)
    filled = filled_ab_reference()
    filled_view = Scene.duplex(list(filled), label="INFERRED — representative A/B fragment after opening hold")
    gem_filled = graph.product("gem_filled", "GEM pool at the opening hold; representative filled A/B class",
                               MaterialKind.MOLECULAR,state=filled_view,chemical_state=filled,inferred=True)
    graph.react("gem_gap_fill","INFERRED — fill the selected A/B fragment gaps",
                StepKind.EXTENSION, ((gems, InputRole.TEMPLATE), (other_gems, InputRole.TEMPLATE),
                                    (polymerase, InputRole.CATALYST)),
                (gem_filled,), source=bench,
                reason="The A/B duplex illustrates the selected class in the common "
                       "reaction. Products of the other GEM classes remain unassigned.")
    gem_reference = filled_ab_reference(gem_barcoded=True)
    gem_view = Scene.duplex(list(gem_reference),label="INFERRED — GEM-barcoded class before sample-index PCR")
    barcoded=graph.product("gem_barcoded","GEM-barcoded A/B tagmentation products",
                           MaterialKind.MOLECULAR,state=gem_view,chemical_state=gem_reference,
                           inferred=True,source=kit_source)
    graph.react("gem_pcr","Add the GEM barcode to A/B fragments by droplet PCR",
                StepKind.PCR,
                ((gem_filled,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
                 (short,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(barcoded,),
                geometry=PCRGeometry.exact(
                    gem_filled.chemical_state,
                    PCRPrimer("P5-GEM-barcode-s5 bead oligo", Construct(bead_oligo()).top(), len(nx.S5)),
                    PCRPrimer("Short SBS", SHORT_SBS, len(SHORT_SBS)),
                    statement="INFERRED for the representative filled A/B fragment: the Rev D bead oligo "
                              "pairs through its s5 tract at the A end and the printed Short SBS at the B end. "
                              "Products of the other GEM fragment classes are not drawn."),
                source=bench)
    cleaned=graph.product("gem_cleaned","recovered GEM-barcoded products",MaterialKind.MOLECULAR,
                          state=barcoded.state,chemical_state=barcoded.chemical_state,
                          inferred=True,source=kit_source)
    gem_waste=graph.product("gem_cleanup_waste","emulsion reagents and unrecovered material",
                            MaterialKind.WASTE)
    graph.react("gem_cleanup","Post GEM Incubation Cleanup (CG000209 Rev D step 3)",StepKind.CLEANUP,
                ((barcoded,InputRole.TEMPLATE),),(cleaned,gem_waste),
                changes_molecule=False,source=kit_source)
    graph.discard(gem_waste,"removed by the kit's post-GEM cleanup")
    primer_b = graph.input("sample_index_primer_b", "SI-PCR Primer B in the 10x sample-index PCR",
                           MaterialKind.OLIGO,
                           state=Construct([seg("Partial P5", SI_PCR_FORWARD, "p5")]),
                           source=SI_PCR_SOURCE + "; published Methods replace only the index primer")
    graph.declare_reviewed_scope((primer_b.id,), bench)
    p7=graph.input("p7_primer","published indexed P7.S701 primer (2.5 µL 25 µM)",MaterialKind.OLIGO,
                   state=tuple(p7_primer()))
    final=final_library()
    amplified=graph.product("amplified_library","sample-indexed library before size selection",
                            MaterialKind.MOLECULAR,state=final,inferred=True,source=kit_source)
    graph.react("library_pcr","Add the sample index and complete the flow-cell ends",StepKind.PCR,
                ((cleaned,InputRole.TEMPLATE),(primer_b,InputRole.STRUCTURAL),
                 (p7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.exact(
                    cleaned.chemical_state, PCRPrimer("SI-PCR Primer B", SI_PCR_FORWARD),
                    PCRPrimer("P7.S701", Construct(p7_primer()).top(), len(SHORT_SBS)),
                    statement="INFERRED for the representative GEM-barcoded A/B fragment: the Rev D "
                              "SI-PCR Primer B pairs within P5 and the published P7.S701 pairs through "
                              "its terminal Short SBS tract."),
                source=bench)
    graph.annotate(DetailView("gem_pcr","Short SBS contact in the A/B precursor",
        "The printed Short SBS anneals to its filled B-end complement.",state=b_side_landing(filled,short_sbs(),"Short SBS")))
    reference_contacts = PCRGeometry.exact(
        gem_reference, PCRPrimer("SI-PCR Primer B", SI_PCR_FORWARD),
        PCRPrimer("P7.S701", Construct(p7_primer()).top(), len(SHORT_SBS)),
        statement="The Rev D forward primer and published P7.S701 fit the inferred "
                  "GEM-barcoded A/B duplex; the same contacts define the library PCR geometry.",
    )
    graph.annotate(DetailView("library_pcr","INFERRED — index PCR contacts on the A/B reference",
        reference_contacts.statement, state=reference_contacts))
    size_source = ("Published txci-ATAC-seq Methods, 10× library generation; "
                   "10x CG000209 Rev D §4.2, p. 38")
    spri=graph.input("size_selection", "SPRIselect for the two successive additions",
                     MaterialKind.SELECTION, source=size_source)
    supernatant = graph.product("first_size_supernatant", "Supernatant retained from the first bead cut",
                                MaterialKind.MOLECULAR, state=amplified.state,
                                inferred=True, source=kit_source)
    first_reject = graph.product("first_size_beads", "Bead-bound fraction excluded at the first cut",
                                 MaterialKind.WASTE)
    graph.react("size_select_upper", "Retain the first SPRIselect supernatant",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),(spri, InputRole.SELECTION)),
                (supernatant, first_reject), changes_molecule=False, source=size_source)
    graph.discard(first_reject, "The first bead-bound fraction is outside the transferred supernatant.")
    selected = graph.product("size_selected", "Size-selected indexed txci-ATAC library",
                             MaterialKind.MOLECULAR, state=supernatant.state,
                             inferred=True, source=kit_source)
    size_waste=graph.product("size_excluded","Second supernatant and excluded wash fractions",
                             MaterialKind.WASTE)
    graph.react("size_select", "Wash and elute DNA retained on the second SPRIselect beads",
                StepKind.CLEANUP, ((supernatant, InputRole.TEMPLATE),(spri, InputRole.SELECTION)),
                (selected,size_waste), changes_molecule=False, source=size_source)
    graph.discard(size_waste, "The second bead-bound fraction supplies the retained library.")
    library = graph.product("library", final.name, MaterialKind.LIBRARY,state=selected.state,
                            inferred=True,source=kit_source)
    quantified = graph.product("qubit_qc", "Qubit dsDNA HS analytical allocation",
                               MaterialKind.QC)
    gel = graph.product("page_qc", "6% PAGE library quality check", MaterialKind.QC)
    graph.react("allocate_final_qc", "Separate the sequencing library from Qubit and PAGE allocations",
                StepKind.SPLIT, ((selected,InputRole.TEMPLATE),), (library,quantified,gel),
                changes_molecule=False,source=bench)
    graph.mark_terminal(Terminal(quantified.id,Disposition.QC,"Source concentration check; the article does not state the aliquot volume."))
    graph.mark_terminal(Terminal(gel.id,Disposition.QC,"Source analytical gel; the article does not state the loaded amount."))
    graph.sequence(library,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,acquired_roles=tuple(p.role for p in SEQ_PRIMERS),
        read_lengths={"Read 1":51,"Index 1 (i7)":8,"Index 2 (i5)":16,"Read 2":78},
        read_uses={"Read 1":"include","Index 1 (i7)":"demultiplex",
                   "Index 2 (i5)":"extract","Read 2":"extract_then_include"},
        read_length_basis="recommended",
        limitation=SEQUENCING_NOTE))
    graph.annotate(Highlight("library","Acquired cycles and base diversity",SEQUENCING_NOTE,
                             slot=AnnotationSlot.SEQUENCING))
    graph.declare_reviewed_scope((
        "tn5me_a","tn5me_b","tn5me_rev","anneal_linkers","tn5","load_tn5",
        "nuclei","tn5_split","tagment_a","tagment_b",
        "pool","tagmentation_program","tmg_wash","wash_pooled_nuclei","nuclei_strainer","filter_nuclei","pellet_filtered_nuclei","gem_loading","gem_loading_amounts",
        "resuspend_for_loading","allocate_gem_load","partition","bead_oligo","short_sbs","polymerase",
        "gem_gap_fill","gem_pcr","gem_cleanup","p7_primer","library_pcr","size_selection","size_select_upper","size_select","allocate_final_qc","qubit_qc","page_qc",
        "library"),source)
    return graph.require_publishable()
