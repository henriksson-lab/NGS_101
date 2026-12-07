"""Buenrostro et al. 2013 bulk ATAC-seq molecular model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from chemdraw import Construct, Row, Scene, Segment, feature, revcomp
import nextera as nx
import illumina as il
import seqprimers as sp
from protocol_model import molecule, role

# Buenrostro2013 Supplementary Table1; Ad2.1 is an explicit example member.
ATAC_AD1_NOMX=il.P5+nx.S5+nx.ME[:7]
AD2_1_INDEX = "TCGCCTTA"
ATAC_AD2_1=il.P7+AD2_1_INDEX+nx.S7+nx.ME[:6]
SAMPLE_INDEX = feature("sample_index_i7", "sample_index", "whitelist",
                       whitelist="ATAC2013 Ad2.1–Ad2.24")


def ad2_1_primer():
    return Construct([
        Segment("P7", il.P7),
        Segment("Ad2.1 index", AD2_1_INDEX, "cbc", feature=SAMPLE_INDEX),
        Segment("S7 and mosaic-end contact", nx.S7 + nx.ME[:6]),
    ], name="Ad2.1_TAAGGCGA")
seg=Segment
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Input, InputRole, Material, MaterialKind, MolecularRelation,
                            ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem,
                            Step, StepKind, Terminal)

TITLE = "ATAC-seq — transposition into accessible chromatin"
NOTES = "01_atac-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/nmeth.2688">Buenrostro et al., <i>Nature Methods</i> (2013)</a>.'
SUMMARY = ("The view starts with recovered tagmented fragments. Earlier Tn5 transfer "
           "provides the Nextera ends and sets the accessible-fragment boundaries. "
           "Gap extension and indexed PCR create the library, shown through final purification.")
CAVEAT = "The paper uses Nextera transposase and prints its PCR primers. The final construct is assembled from the repository’s canonical Nextera components."
def final_library():
    lib=Construct([Segment("P5",il.P5,"p5"),Segment("S5",nx.S5,"s5"),
        Segment("left mosaic end",nx.ME,"me"),Segment("accessible chromatin fragment","X"*36,placeholder=True),
        Segment("right mosaic end reverse complement",nx.ME_RC,"me"),Segment("S7 reverse complement",nx.S7_RC,"s7"),
        Segment("i7 reverse complement",revcomp(AD2_1_INDEX),"cbc",feature=SAMPLE_INDEX),
        Segment("P7 reverse complement",il.P7_RC,"p7")],name="ATAC-seq Ad2.1 example")
    primers=(sp.NEXTERA["R1"],sp.NEXTERA["I1"],sp.NEXTERA["R2"])
    problems=sp.verify(lib,primers,required_roles=tuple(p.role for p in primers))
    if problems:raise ValueError("ATAC-seq library: "+"; ".join(problems))
    return lib,primers

FINAL_LIBRARY,SEQ_PRIMERS=final_library()
FINAL_CAPTION = "Productive heterologous Tn5 product after 72 °C extension and limited indexed PCR."
mate_landings = tuple(sp.locate(FINAL_LIBRARY, sp.NEXTERA[role]) for role in ("R1", "R2"))
if any(landing is None or landing.reads_from != "accessible chromatin fragment"
       or not any("mosaic end" in segment for segment in landing.covers)
       for landing in mate_landings):
    raise ValueError("The original ATAC mates must begin beyond the mosaic-end footprints")
index_landing = sp.locate(FINAL_LIBRARY, sp.NEXTERA["I1"], n=len(AD2_1_INDEX))
SEQUENCING_INTRO = (
    "Both mates enter accessible genomic DNA in the modeled Nextera library. "
    "The mosaic ends are in the primer footprints. The independent index read reports "
    f"the displayed Ad2.1 example as <code>{index_landing.reads}</code> in reading orientation. "
    "Online Methods report 34 × 8 × 34 reads on MiSeq or 50 × 8 × 50 on HiSeq. "
    "The table shows the HiSeq configuration."
)
READ_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 8, "Read 2": 50}
SHOW_READ_CONTENT = True

def sections():
    return [
        ("Expose native chromatin", [Row(chunks=[("nucleosome -- linker -- nucleosome     [open regulatory DNA]", None, False)])],
         "Mild lysis releases nuclei while retaining chromatin architecture."),
        ("Tagment accessible DNA", Scene.duplex(list(_tagmented_template())).rows(),
         "Tn5 cleavage and mosaic-end transfer are coupled; ** marks both transferred adapter–insert boundaries."),
        ("Extend and amplify", [Row(chunks=[("72 °C fill/extension → indexed PCR → size-distributed library", None, False)])],
         "The initial extension makes both transposase-tagged ends amplifiable; PCR cycle number is limited by a qPCR side reaction."),
    ]


def _tagmented_template() -> Construct:
    """Productive heterologous S5/S7 molecule before PCR adds flow-cell arms."""
    return Construct([
        seg("S5", nx.S5, "s5"), seg("left mosaic end", nx.ME, "me"),
        seg("accessible chromatin fragment", "X" * 36, placeholder=True),
        seg("right mosaic end reverse complement", nx.ME_RC, "me"),
        seg("S7 reverse complement", nx.S7_RC, "s7"),
    ], name="productive ATAC-seq tagmentation product")


def protocol_graph() -> ProtocolGraph:
    source = "Buenrostro et al. 2013, doi:10.1038/nmeth.2688"
    graph = ProtocolGraph(TITLE, authority=source)
    cells = graph.input("intact_cells", "Intact cells for the standard ATAC-seq preparation",
                        MaterialKind.BIOLOGICAL, primary=True, source=source)
    pbs = graph.input("cell_wash_buffer", "Cold PBS", MaterialKind.CONDITION, source=source)
    washed = graph.product("washed_cells", "Washed cell pellet", MaterialKind.BIOLOGICAL)
    wash_waste = graph.product("cell_wash_waste", "Removed cell preparation supernatants",
                               MaterialKind.WASTE)
    graph.react("wash_cells", "Pellet the cells, wash with PBS and repellet", StepKind.CLEANUP,
                ((cells, InputRole.TEMPLATE), (pbs, InputRole.CONDITION)),
                (washed, wash_waste), source=source)
    graph.discard(wash_waste, "Removed while recovering the washed cell pellet.")
    lysis = graph.input("nuclei_lysis_buffer", "Cold IGEPAL-containing lysis buffer",
                        MaterialKind.CONDITION, source=source)
    lysate = graph.product("cell_lysate", "Cell lysate containing nuclei", MaterialKind.BIOLOGICAL)
    graph.react("lyse_cells", "Lyse the cells to release the nuclei", StepKind.EXTRACTION,
                ((washed, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)), (lysate,),
                source=source)
    nuclei = graph.product("native_chromatin", "Recovered nuclei containing native chromatin",
                           MaterialKind.BIOLOGICAL)
    supernatant = graph.product("lysate_supernatant", "Supernatant after pelleting nuclei",
                                MaterialKind.WASTE)
    graph.react("collect_nuclei", "Pellet the nuclei and remove the lysate supernatant",
                StepKind.CLEANUP, ((lysate, InputRole.TEMPLATE),), (nuclei, supernatant),
                source=source)
    graph.discard(supernatant, "Removed before the nuclei are resuspended in transposition mix.")
    graph.add_input(Material("loaded_mosaic_end", "loaded Nextera mosaic-end adapters",
                             MaterialKind.ADAPTER, source=source))
    graph.add_input(Material("tn5", "Tn5 transposase", MaterialKind.CATALYST,
                             source=source))
    graph.add_input(Material("transposition_buffer", "Illumina TD buffer and nuclease-free water",
                             MaterialKind.CONDITION, source=source))
    tagged = Material("tagged_fragment", "productive heterologous S5/S7 fragment",
                      MaterialKind.MOLECULAR, state=molecule("staggered transposition product",(role("S5-bearing end"),role("gapped genomic fragment"),role("S7-bearing end"))), source=source)
    off_product = Material(
        "non_library_tagmentation_products",
        "S5/S5, S7/S7, untagged and otherwise non-library fragments",
        MaterialKind.MOLECULAR, source=source)
    graph.add_step(Step(
        "tagment", "Tagment accessible chromatin", StepKind.TAGMENTATION,
        (Input("native_chromatin", InputRole.TEMPLATE),
         Input("loaded_mosaic_end", InputRole.STRUCTURAL),
         Input("tn5", InputRole.CATALYST),
         Input("transposition_buffer", InputRole.CONDITION)),
        (tagged.id, off_product.id), source=source), (tagged, off_product))
    graph.add_input(Material("minelute", "Qiagen MinElute column", MaterialKind.SELECTION,
                             source=source))
    purified = Material("purified_fragment", "MinElute eluate containing the representative tagged DNA",
                        MaterialKind.MOLECULAR, state=tagged.state, source=source)
    column_waste = Material("minelute_waste", "column flow-through: transposase and reaction mix",
                            MaterialKind.WASTE, source=source)
    graph.add_step(Step(
        "purify_tagmented", "Purify transposed DNA for the 50,000-cell preparation",
        StepKind.CLEANUP,
        (Input(tagged.id, InputRole.TEMPLATE), Input(off_product.id, InputRole.TEMPLATE),
         Input("minelute", InputRole.SELECTION)),
        (purified.id, column_waste.id), source=source, changes_molecule=False),
        (purified, column_waste))
    graph.mark_terminal(Terminal(column_waste.id, Disposition.DISCARD,
                                 "Column flow-through and washes are discarded. Recovery of each "
                                 "tagmentation end class remains unassigned."))

    graph.add_input(Material("extension_polymerase", "NEBNext PCR master mix polymerase",
                             MaterialKind.CATALYST, source=source))
    # Supplementary Table 1 prints both primers unmodified; Ad2.1 stands for Ad2.1-Ad2.24.
    graph.add_input(Material("ad1_nomx", "Ad1_noMX", MaterialKind.OLIGO, source=source,
                             state=Construct([seg("Ad1_noMX", ATAC_AD1_NOMX)])))
    graph.add_input(Material("ad2_indexed", "Ad2.1_TAAGGCGA", MaterialKind.OLIGO,
                             source=source, state=ad2_1_primer()))
    components = tuple(graph.materials[key] for key in
                       ("ad1_nomx", "ad2_indexed", "extension_polymerase"))
    component_roles = (InputRole.STRUCTURAL, InputRole.STRUCTURAL, InputRole.CATALYST)

    def carried_components(stage, location, current):
        return tuple(
            graph.product(stage + "_" + original.id, original.label + " " + location,
                          original.kind, state=prior.state, source=source)
            for original, prior in zip(components, current)
        )

    extended = graph.product("extended_fragment", "Representative gap-filled tagmented fragment",
                             MaterialKind.MOLECULAR, state=_tagmented_template(), source=source)
    after_hold = carried_components("after_opening_hold", "after the opening hold", components)
    graph.react("extend", "Fill tagged ends during the opening 72 °C PCR hold",
                StepKind.EXTENSION,
                ((purified, InputRole.TEMPLATE), *zip(components, component_roles)),
                (extended, *after_hold), source=source)

    geometry = PCRGeometry.exact(
        extended.state, PCRPrimer("Ad1_noMX", ATAC_AD1_NOMX),
        PCRPrimer("Ad2.1_TAAGGCGA", ATAC_AD2_1),
        statement="Supplementary Table 1 prints both amplification primers; their 3-prime mosaic-end regions face inward across the accessible-DNA insert.",
        amplicon_id="preamp")
    preamp = graph.product("preamp", "Five-cycle indexed ATAC-seq product",
                           MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    after_five = carried_components("after_five_cycles", "after five cycles", after_hold)
    graph.react("indexed_pcr", "Index and amplify for five cycles", StepKind.PCR,
                ((extended, InputRole.TEMPLATE), *zip(after_hold, component_roles)),
                (preamp, *after_five), geometry=geometry, source=source,
                relations=(MolecularRelation.PCR_PRODUCT,))
    aliquot = graph.product("qpcr_template", "Withdrawn analytical aliquot",
                            MaterialKind.MOLECULAR, state=preamp.state)
    remainder = graph.product("production_remainder", "Remaining 45 µl production reaction",
                              MaterialKind.MOLECULAR, state=preamp.state)
    production_components = carried_components("in_production_remainder", "in the production remainder", after_five)
    graph.react("split_qpcr", "Withdraw the aliquot for a separate qPCR", StepKind.SPLIT,
                ((preamp, InputRole.TEMPLATE), *zip(after_five, component_roles)),
                (aliquot, remainder, *production_components),
                changes_molecule=False, source=source)

    assay_ad1 = graph.input("qpcr_ad1", "Ad1 in the analytical PCR cocktail", MaterialKind.OLIGO,
                            state=graph.materials["ad1_nomx"].state, inferred=True)
    assay_ad2 = graph.input("qpcr_ad2", "Ad2 in the analytical PCR cocktail", MaterialKind.OLIGO,
                            state=graph.materials["ad2_indexed"].state, inferred=True)
    assay_mix = graph.input("qpcr_mix", "10 µL PCR cocktail for the withdrawn analytical aliquot",
                            MaterialKind.CATALYST,source=source)
    dye = graph.input("qpcr_dye", "SYBR Green at 0.6× in the analytical reaction",
                      MaterialKind.CONDITION,source=source)
    qc = graph.product("qpcr_product", "Amplified analytical DNA", MaterialKind.QC,
                       state=aliquot.state)
    decision = graph.product("cycle_decision", "Additional production cycles derived from fluorescence",
                             MaterialKind.CONDITION)
    later_geometry = PCRGeometry.exact(
        preamp.state, PCRPrimer("Ad1_noMX", ATAC_AD1_NOMX),
        PCRPrimer("Ad2.1_TAAGGCGA", ATAC_AD2_1),
        statement="The already-indexed five-cycle product carries both matching primer sites.")
    graph.react("measure_qpcr", "Run the analytical reaction for 20 cycles", StepKind.PCR,
                ((aliquot, InputRole.TEMPLATE), (assay_ad1, InputRole.STRUCTURAL),
                 (assay_ad2, InputRole.STRUCTURAL), (assay_mix, InputRole.CATALYST),
                 (dye, InputRole.CONDITION)), (qc, decision), geometry=later_geometry, source=source,
                relations=(MolecularRelation.PCR_PRODUCT,))
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Analytical DNA stays separate."))
    amplified = graph.product("amplified_library", "Amplified indexed ATAC-seq library",
                              MaterialKind.MOLECULAR, state=preamp.state)
    graph.react("continue_pcr", "Complete the production PCR using the qPCR-derived cycle decision",
                StepKind.PCR,
                ((remainder, InputRole.TEMPLATE), *zip(production_components, component_roles),
                 (decision, InputRole.CONDITION)), (amplified,), geometry=later_geometry, source=source)
    graph.add_input(Material("pcr_cleanup", "Qiagen PCR cleanup column", MaterialKind.SELECTION,
                             source=source))
    cleaned = Material("cleaned_atac_library", "cleaned indexed ATAC-seq library", MaterialKind.LIBRARY,
                       state=amplified.state, source=source)
    pcr_waste = Material("pcr_cleanup_waste", "primers and PCR mix removed by the column",
                         MaterialKind.WASTE, source=source)
    graph.add_step(Step(
        "purify_library", "Purify the library (Qiagen PCR cleanup; no size selection)",
        StepKind.CLEANUP,
        (Input(amplified.id, InputRole.TEMPLATE), Input("pcr_cleanup", InputRole.SELECTION)),
        (cleaned.id, pcr_waste.id), source=source, changes_molecule=False),
        (cleaned, pcr_waste))
    graph.mark_terminal(Terminal(pcr_waste.id, Disposition.DISCARD,
                                 "column flow-through and washes are discarded"))
    quant_source = "Buenrostro et al., Online Methods, Library QC and quantitation (PMC3959825, line 85)"
    quant_aliquot = graph.product("final_quant_aliquot", "Final-library quantitation aliquot",
                                  MaterialKind.QC, state=cleaned.state)
    sizing_aliquot = graph.product("final_sizing_aliquot",
                                   "Library material for Bioanalyzer and gel profiling",
                                   MaterialKind.QC, state=cleaned.state)
    library = graph.product("atac_library", "Indexed library retained for paired-end sequencing",
                            MaterialKind.LIBRARY, state=cleaned.state)
    graph.react("allocate_final_quant", "Separate analytical portions from the retained library",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),),
                (library, quant_aliquot, sizing_aliquot),
                source=quant_source)
    quant_method = graph.input("final_quant_method", "qPCR-based final library quantitation",
                               MaterialKind.CONDITION, source=quant_source)
    quantified = graph.product("final_quant_measurement", "Final library concentration measured",
                              MaterialKind.QC)
    graph.react("measure_final_quant", "Quantify the cleaned ATAC-seq library",
                StepKind.GENERIC, ((quant_aliquot, InputRole.TEMPLATE),
                                   (quant_method, InputRole.CONDITION)), (quantified,),
                source=quant_source, changes_molecule=False)
    graph.mark_terminal(Terminal(quantified.id, Disposition.QC, "Separate analytical sample."))
    sizing_method = graph.input("final_sizing_method", "Bioanalyzer and analytical gel profiling",
                                MaterialKind.CONDITION, source=quant_source)
    sized = graph.product("final_sizing_measurement", "Fragment-size observations motivating qPCR quantitation",
                          MaterialKind.QC)
    graph.react("measure_final_size", "Inspect the library size distribution",
                StepKind.GENERIC, ((sizing_aliquot, InputRole.TEMPLATE),
                                   (sizing_method, InputRole.CONDITION)), (sized,),
                source=quant_source, changes_molecule=False,
                reason="The source reports observations from both assays. Allocation across "
                       "individual assays and samples remains unassigned.")
    graph.mark_terminal(Terminal(sized.id, Disposition.QC,
                                 "Analytical profiling does not select the loaded library."))
    graph.declare_reviewed_scope(("allocate_final_quant", "final_quant_method",
                                  "measure_final_quant", sizing_method.id,
                                  "measure_final_size"), quant_source)
    acquisition_source = "Buenrostro et al., Online Methods, Primary data processing (PMC3959825, line 99)"
    instrument = graph.input("hiseq", "Illumina HiSeq, representative 50 × 8 × 50 configuration",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("hiseq_library", "Retained ATAC-seq library for the HiSeq configuration",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("present_hiseq_library", "Submit the retained indexed library for sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), source=acquisition_source, changes_molecule=False)
    graph.declare_reviewed_scope((instrument.id, "present_hiseq_library", loaded.id), acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        loaded.state, tuple(SEQ_PRIMERS), tuple(p.role for p in SEQ_PRIMERS),
        read_lengths=READ_LENGTHS))

    graph.declare_reviewed_scope(
        tuple(material.id for material in (*after_hold, *after_five, *production_components)), source)
    graph.declare_reviewed_scope(dict((
            ("native_nuclei", "native_chromatin"),
            ("intact_cells", "intact_cells"),
            ("cell_wash_buffer", "cell_wash_buffer"),
            ("wash_cells", "wash_cells"),
            ("nuclei_lysis_buffer", "nuclei_lysis_buffer"),
            ("lyse_cells", "lyse_cells"),
            ("collect_nuclei", "collect_nuclei"),
            ("loaded_adapter_reagent", "loaded_mosaic_end"),
            ("tn5_reagent", "tn5"),
            ("transposition_buffer", "transposition_buffer"),
            ("tagmentation", "tagment"),
            ("minelute_reagent", "minelute"),
            ("minelute_cleanup", "purify_tagmented"),
            ("productive_and_nonproductive_ends", "non_library_tagmentation_products"),
            ("extension_polymerase_reagent", "extension_polymerase"),
            ("extension", "extend"),
            ("ad1_primer_reagent", "ad1_nomx"),
            ("ad2_primer_reagent", "ad2_indexed"),
            ("indexed_pcr", "indexed_pcr"),
            ("split_qpcr", "split_qpcr"),
            ("analytical_ad1", "qpcr_ad1"),
            ("analytical_ad2", "qpcr_ad2"),
            ("analytical_mix", "qpcr_mix"),
            ("analytical_dye", "qpcr_dye"),
            ("analytical_pcr", "measure_qpcr"),
            ("production_continuation", "continue_pcr"),
            ("pcr_cleanup_reagent", "pcr_cleanup"),
            ("library_cleanup", "purify_library"),
            ("paired_end_sequencing", "atac_library"))), source)
    return graph.require_publishable()
