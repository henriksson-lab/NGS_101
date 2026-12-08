"""10x Chromium 3' v3 Cell Surface Protein chemistry (CG000185 Rev B)."""
from __future__ import annotations
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct,Scene,Segment,feature,revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_handoff import declare_input_origin
from protocol_graph import Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from protocol_families.tenx_graph import partition_material

CS1="TTGCTAGGACCGGCCTTAAAGC"; CS1_RC=revcomp(CS1)
PARTIAL_R1N=nx.READ1_PRIMER[-22:]
CELL_BARCODE=feature("cell_barcode","cell_barcode","whitelist",whitelist="10x-chromium-3prime-v3")
UMI_FEATURE=feature("umi","umi","random")
ANTIBODY_FEATURE=feature("antibody_feature_barcode","feature_barcode","unknown")
I7_FEATURE=feature("sample_index_i7","sample_index","unknown")
FEATURES={"cell barcode":CELL_BARCODE,"UMI":UMI_FEATURE,"feature barcode":ANTIBODY_FEATURE,
          "i7 reverse complement":I7_FEATURE}
def seg(name,top,tag=None,**kw):
    kw.setdefault("feature",FEATURES.get(name)); return Segment(name=name,top=top,tag=tag,**kw)
def bead_primer(): return [seg("Partial Read 1N",PARTIAL_R1N,"r1"),seg("cell barcode","B"*16,"cbc",placeholder=True),seg("UMI","U"*12,"umi",placeholder=True),seg("Capture Sequence 1",CS1,"tso")]
def antibody_oligo(): return [seg("TruSeq Read 2",il.TRUSEQ_READ2,"r2"),seg("diversity N10","N"*10,placeholder=True,length_bp=10),seg("feature barcode","F"*15,"cbc",placeholder=True),seg("diversity N9","N"*9,placeholder=True,length_bp=9),seg("Capture Sequence 1 reverse complement",CS1_RC,"tso")]
def capture_scene():
    sc=Scene(); sc.strand("antibody oligo",antibody_oligo(),label="antibody-conjugated DNA",mod5="antibody")
    sc.anneal("bead primer",bead_primer(),to="antibody oligo",pair=("Capture Sequence 1","Capture Sequence 1 reverse complement"),label="gel-bead primer",mod5="bead")
    sc.arrow("bead primer","extension"); return sc
def feature_cdna(): return Construct([*bead_primer(),seg("diversity N9","N"*9,placeholder=True,length_bp=9),seg("feature barcode","F"*15,"cbc",placeholder=True),seg("diversity N10","N"*10,placeholder=True,length_bp=10),seg("Read 2 reverse complement",revcomp(il.TRUSEQ_READ2),"r2")],name="Cell Surface Protein feature cDNA")
SEQ_PRIMERS=(sp.NEXTERA["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["R2"])
# CG000185 Rev B Step 5 run parameters (txt 5310-5330): recommended cycles; Read 2 minimum is 25.
READ_LENGTHS={"Read 1":28,"Index 1 (i7)":8,"Read 2":91}
READ2_MINIMUM=25
def final_library():
    lib=Construct([seg("P5",il.P5,"p5"),seg("Nextera Read 1",nx.READ1_PRIMER,"r1"),seg("cell barcode","B"*16,"cbc",placeholder=True),seg("UMI","U"*12,"umi",placeholder=True),seg("Capture Sequence 1",CS1,"tso"),seg("diversity N9","N"*9,placeholder=True,length_bp=9),seg("feature barcode","F"*15,"cbc",placeholder=True),seg("diversity N10","N"*10,placeholder=True,length_bp=10),seg("Read 2 leading A","A","r2"),seg("Index 1 / Read 2 arm",il.INDEX1_PRIMER,"r2"),seg("i7 reverse complement","I"*8,"cbc",placeholder=True),seg("P7 reverse complement",il.P7_RC,"p7")],name="10x 3' v3 Cell Surface Protein library")
    problems=sp.verify(lib,SEQ_PRIMERS,required_roles=("Read 1","Index 1 (i7)","Read 2"))
    if problems: raise ValueError("invalid Cell Surface Protein library: "+"; ".join(problems))
    return lib
def read_layout(library, primers, read_lengths):
    spans = sp.feature_spans(library, primers, read_lengths)
    rows=lambda role:[(f"{x.read}, {x.cycles}",x.feature.label) for x in spans if x.read==role]
    return [*rows("Read 1"),("Read 2, 1–10","diversity bases"),*rows("Read 2")]


SOURCE="10x Genomics User Guide CG000185 Rev B"
# CG000185 Rev B appendix p.65 (Step 2.2) and p.66 (Step 4.1); expressed via canonical parts.
ADT_FORWARD=nx.READ1_PRIMER[-27:]            # Feature cDNA Primers 2 PN-2000097, Partial Read 1N
ADT_REVERSE=il.TRUSEQ_READ2[:19]             # Feature cDNA Primers 2 PN-2000097, Partial Read 2
SI_FORWARD=il.P5+nx.READ1_PRIMER             # Feature SI Primers 2 PN-2000099
I7_PRIMER=il.P7+"N"*8+il.TRUSEQ_READ2[:21]   # Chromium i7 Sample Index PN-220103 (4-oligo well mix)
def oligo_state(name,parts): return Construct([seg(*x) if isinstance(x,tuple) else x for x in parts],name=name)
def amplified_feature():
    """Step 2.2 product: the 27-nt Partial Read 1N primer extends the 22-nt bead handle."""
    return Construct([seg("Partial Read 1N",ADT_FORWARD,"r1"),*list(feature_cdna())[1:]],name="amplified Cell Surface Protein feature DNA")


def protocol_graph():
    authority=('Primary chemistry source: <a href="https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG000185_ChromiumSingleCell3__FeatureBarcode_CellSurfaceProtein_Rev_B.pdf">'
               '10x Genomics User Guide CG000185 Rev B</a> (vendor PDF mirrored by scg_lib_structs); '
               'labeling per linked Demonstrated Protocol CG000149 Rev D.')
    g=ProtocolGraph("10x Chromium 3-prime v3 Cell Surface Protein",authority=authority)
    cells=g.input("cells","cells with surface epitopes",MaterialKind.BIOLOGICAL,
                  state=molecule("cells",(role("surface epitopes"),)),primary=True)
    antibodies=g.input("antibodies","antibody-conjugated Feature Barcode oligos (e.g. TotalSeq-B)",
                       MaterialKind.SELECTION)
    label_source = '10x CG000185 Rev B Cell Surface Protein Labeling Guidelines and CG000149 Rev D, cell washing'
    bound = g.product("bound_cells", "Antibody-tagged cells before removal of unbound conjugates",
                      MaterialKind.MOLECULAR,
                      state=molecule("labeled cell suspension", (
                          role("cells with epitope-bound barcode tags"), role("free conjugate"))))
    g.react("stain", "Fc-block cells and bind antibody Feature Barcode conjugates (guide example: 30 min at 4 °C)", StepKind.BINDING,
            ((cells, InputRole.TEMPLATE), (antibodies, InputRole.SELECTION)), (bound,),
            source=label_source)
    wash = g.input("label_wash", "Cell-wash reagents for the selected sample",
                   MaterialKind.SELECTION)
    stained = g.product("stained", "Washed cells retaining epitope-bound Feature Barcode oligos",
                        MaterialKind.MOLECULAR, state=molecule("washed labeled cells", (
                            role("surface epitopes"), role("epitope-bound antibody feature tags"))))
    unbound = g.product("unbound", "Wash fraction containing unbound antibody tags",
                        MaterialKind.WASTE)
    g.react("wash_labeled_cells", "Recover washed labeled cells for GEM generation",
            StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
            (stained, unbound), changes_molecule=False, source=label_source)
    g.discard(unbound, "Excluded with the wash liquid. Remaining carryover is unassigned.")
    reviewed = ["cells", "antibodies", "stain", "label_wash", "wash_labeled_cells"]
    occupied=partition_material(g,stained,reviewed,label="stained cells")
    bead=g.input("bead_primer","Capture Sequence 1 cell-barcode/UMI gel-bead primer",
                 MaterialKind.OLIGO,state=Construct(bead_primer(),name="Capture Sequence 1 gel-bead primer"))
    polymerase=g.input("extension_polymerase","RT Enzyme C (GEM-RT, 53 °C 45 min, 85 °C 5 min)",
                       MaterialKind.CATALYST)
    copied=g.product("copied","cell-barcoded antibody feature DNA",MaterialKind.MOLECULAR,
                     state=feature_cdna())
    g.react("copy","Extend the Capture Sequence 1 bead primer across the antibody tag",
            StepKind.EXTENSION,((occupied,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),
            (polymerase,InputRole.CATALYST)),(copied,))
    gex_source = SOURCE + ", bead oligos and steps 1.5, 2.2–2.3A"
    gex_primer_parts = (role("TruSeq Read 1 handle"), *bead_primer()[1:3],
                        role("oligo(dT)VN primer end"))
    gex_primer = g.input("gex_rt_primer", "Co-present v3 gene-expression bead primer",
                         MaterialKind.OLIGO, state=Construct(gex_primer_parts), source=gex_source)
    gex_copied = g.product(
        "gex_rt_product", "Cell-barcoded gene-expression cDNA in the same GEM preparation",
        MaterialKind.MOLECULAR,
        state=Construct((*gex_primer_parts, role("RNA-derived transcript cDNA"),
                         role("template-switch-derived terminal interval"))))
    g.react("gex_rt", "Copy polyadenylated transcripts with the gene-expression bead primer",
            StepKind.REVERSE_TRANSCRIPTION,
            ((occupied, InputRole.TEMPLATE), (gex_primer, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (gex_copied,), source=gex_source)
    g.declare_reviewed_scope((gex_primer.id, "gex_rt"), gex_source)
    gem_products = Scene()
    gem_products.strand("feature DNA", copied.state.segments, label=copied.label)
    gem_products.strand("transcript cDNA", gex_copied.state.segments, label=gex_copied.label)
    recovery=g.input("gem_recovery", "Recovery Agent", MaterialKind.SELECTION)
    aqueous=g.product("recovered_aqueous", "Aqueous GEM-RT products", MaterialKind.MOLECULAR,
                       state=gem_products)
    oil=g.product("removed_oil", "Recovery Agent and partitioning oil", MaterialKind.WASTE)
    g.react("break_gems", "Break GEMs and remove the Recovery Agent/oil phase", StepKind.CLEANUP,
            ((copied, InputRole.TEMPLATE), (gex_copied, InputRole.TEMPLATE),
             (recovery, InputRole.SELECTION)), (aqueous, oil))
    g.discard(oil, "The lower phase is removed before SILANE cleanup.")
    silane=g.input("silane", "Dynabeads MyOne SILANE cleanup", MaterialKind.SELECTION)
    recovered=g.product("recovered", "SILANE-purified GEM-RT DNA", MaterialKind.MOLECULAR,
                        state=aqueous.state)
    recovery_waste=g.product("recovery_waste", "SILANE supernatant and washes", MaterialKind.WASTE)
    g.react("recover", "Purify aqueous GEM-RT products with SILANE beads", StepKind.CLEANUP,
            ((aqueous, InputRole.TEMPLATE), (silane, InputRole.SELECTION)), (recovered, recovery_waste))
    g.discard(recovery_waste, "Removed during bead cleanup.")
    reviewed.extend(("bead_primer","extension_polymerase","copy","gem_recovery","break_gems",
                     "silane","recover"))
    fwd=g.input("feature_pcr_forward","Feature cDNA Primers 2 Partial Read 1N primer (PN-2000097)",
                MaterialKind.OLIGO,state=oligo_state("Partial Read 1N primer",[("Partial Read 1N",ADT_FORWARD,"r1")]))
    rev=g.input("feature_pcr_reverse","Feature cDNA Primers 2 Partial Read 2 primer (PN-2000097)",
                MaterialKind.OLIGO,state=oligo_state("Partial Read 2 primer",[("Partial Read 2",ADT_REVERSE,"r2")]))
    amp=g.input("feature_pcr_polymerase","Amp Mix (PN-2000047)",MaterialKind.CATALYST)
    amplified_view = Scene()
    amplified_view.strand("feature DNA", amplified_feature().segments,
                          label="Co-amplified short antibody-derived material")
    transcript = recovered.state.strands["transcript cDNA"]
    amplified_view.strand("transcript cDNA", (*transcript.segs[:-1], role("amplified distal cDNA end")),
                          label="Co-amplified long transcript cDNA")
    amplified=g.product("feature_pcr_product","co-amplified feature DNA and cDNA",MaterialKind.MOLECULAR,
                        state=amplified_view)
    g.react("feature_pcr","Co-amplify feature DNA with Feature cDNA Primers 2 (11–13 cycles)",StepKind.PCR,
            ((recovered,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),(rev,InputRole.STRUCTURAL),
             (amp,InputRole.CATALYST)),(amplified,),
            geometry=PCRGeometry.exact(feature_cdna(),PCRPrimer("Partial Read 1N",ADT_FORWARD),
                                       PCRPrimer("Partial Read 2",ADT_REVERSE),
                                       statement="CG000185 Rev B appendix Step 2.2 prints both feature primers; the poly(dT) cDNA pair in the same mix is not drawn."))
    reviewed.extend(("feature_pcr_forward","feature_pcr_reverse","feature_pcr_polymerase","feature_pcr"))
    beads=g.input("size_selection","0.6X SPRIselect",MaterialKind.SELECTION)
    selected=g.product("selected","transferred 80 µl supernatant with feature DNA",MaterialKind.MOLECULAR,
                       state=Construct(amplified.state.strands["feature DNA"].segs,
                                       name="amplified Cell Surface Protein feature DNA"))
    gex=g.product("gex_pellet","bead-bound gene-expression cDNA (pellet)",MaterialKind.MOLECULAR,
                  state=Construct(amplified.state.strands["transcript cDNA"].segs,
                                  name="Separate v3 gene-expression cDNA stock"))
    g.react("size_select","Separate short feature DNA (supernatant) from gene-expression cDNA (pellet)",
            StepKind.SELECTION,((amplified,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
            (selected,gex),changes_molecule=False)
    g.mark_terminal(Terminal(gex.id,Disposition.STORED,
        "pellet cleanup (2.3A) feeds the separate 3-prime Gene Expression library, step 3; not drawn"))
    clean=g.input("supernatant_cleanup","2.0X SPRIselect on the transferred supernatant",MaterialKind.SELECTION)
    cleaned=g.product("cleaned","purified feature DNA (40 µl recovered)",MaterialKind.MOLECULAR,
                      state=selected.state)
    clean_waste=g.product("cleanup_waste","2.0X SPRI supernatant and ethanol washes",MaterialKind.WASTE)
    g.react("supernatant_cleanup_step","Bind feature DNA at 2.0X SPRIselect and elute (2.3B)",
            StepKind.SELECTION,((selected,InputRole.TEMPLATE),(clean,InputRole.SELECTION)),
            (cleaned,clean_waste),changes_molecule=False)
    g.discard(clean_waste,"removed by the 2.3B bead cleanup")
    reviewed.extend(("size_selection","size_select","supernatant_cleanup","supernatant_cleanup_step"))
    index_template=g.product("index_template", "5 µl selected for feature indexing PCR",
                             MaterialKind.MOLECULAR, state=cleaned.state)
    stock=g.product("feature_stock", "Remaining 35 µl feature DNA",
                    MaterialKind.MOLECULAR, state=cleaned.state)
    g.react("feature_allocation", "Withdraw only the 5 µl feature indexing aliquot",
            StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (index_template, stock))
    g.mark_terminal(Terminal(stock.id, Disposition.STORED,
                             "The guide retains this stock for additional feature libraries."))
    reviewed.append("feature_allocation")
    lib=final_library()
    sif=g.input("index_pcr_forward","Feature SI Primers 2 P5/Read 1N primer (PN-2000099)",MaterialKind.OLIGO,
                state=oligo_state("Feature SI Primers 2",[("P5",il.P5,"p5"),("Nextera Read 1",nx.READ1_PRIMER,"r1")]))
    sir=g.input("index_pcr_reverse","Chromium i7 Sample Index (PN-220103)",MaterialKind.OLIGO,
                state=oligo_state("Chromium i7 Sample Index",[("P7",il.P7,"p7"),seg("i7","I"*8,"cbc",placeholder=True,feature=I7_FEATURE),("Partial Read 2",il.TRUSEQ_READ2[:21],"r2")]))
    sipol=g.input("index_pcr_polymerase","Amp Mix (PN-2000047)",MaterialKind.CATALYST)
    indexed=g.product("index_pcr_product","indexed Cell Surface Protein library",MaterialKind.MOLECULAR,state=lib)
    g.react("index_pcr","Add P5, P7 and sample index by Sample Index PCR (10 cycles)",StepKind.PCR,
            ((index_template,InputRole.TEMPLATE),(sif,InputRole.STRUCTURAL),(sir,InputRole.STRUCTURAL),
             (sipol,InputRole.CATALYST)),(indexed,),
            geometry=PCRGeometry.exact(index_template.state,PCRPrimer("Feature SI Primers 2",SI_FORWARD),
                                       PCRPrimer("Chromium i7 Sample Index",I7_PRIMER),
                                       statement="CG000185 Rev B appendix Step 4.1 prints both primers; each i7 well is a mix of four 8-nt index oligos."))
    final_beads=g.input("final_size_selection","1.2X SPRIselect",MaterialKind.SELECTION)
    library=g.product("purified_feature_library","10x 3' v3 Cell Surface Protein library",MaterialKind.LIBRARY,state=lib)
    final_waste=g.product("final_waste","1.2X SPRI supernatant (primers, short products)",MaterialKind.WASTE)
    g.react("final_cleanup","Post Sample Index PCR 1.2X SPRIselect (4.2)",StepKind.SELECTION,
            ((indexed,InputRole.TEMPLATE),(final_beads,InputRole.SELECTION)),(library,final_waste),
            changes_molecule=False)
    g.discard(final_waste,"removed by the 4.2 bead cleanup")
    reviewed.extend(("index_pcr_forward","index_pcr_reverse","index_pcr_polymerase","index_pcr",
                     "final_size_selection","final_cleanup"))
    qc_source = "CG000185 Rev B §4.3 and Appendix, Post Library Construction Quantification."
    sizing = g.product("feature_size_qc", "Feature library aliquot for fragment-size QC",
                       MaterialKind.MOLECULAR, state=library.state)
    quantification = g.product("feature_quant_qc", "2 µL feature-library aliquot for KAPA qPCR dilution",
                               MaterialKind.MOLECULAR, state=library.state)
    stock = g.product("retained_feature_stock", "Retained Cell Surface Protein library",
                      MaterialKind.LIBRARY, state=library.state)
    g.react("allocate_feature_qc", "Withdraw separate sizing and quantification aliquots",
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (sizing, quantification, stock),
            source=qc_source, changes_molecule=False)
    diluted_sizing = g.product("diluted_feature_sizing_sample", "Prepared feature-library sizing dilution",
                               MaterialKind.MOLECULAR, state=sizing.state)
    g.react("dilute_feature_sizing_sample", "Dilute the sizing aliquot 1:10",
            StepKind.GENERIC, ((sizing, InputRole.TEMPLATE),), (diluted_sizing,),
            changes_molecule=False, source=qc_source)
    sizing_instrument = g.input("feature_sizing_instrument", "Agilent Bioanalyzer High Sensitivity chip",
                                MaterialKind.CONDITION, source=qc_source)
    g.declare_reviewed_scope(("dilute_feature_sizing_sample", sizing_instrument.id), qc_source)
    measured_sizing = g.product("feature_sizing_assayed", "Assayed fragment-sizing aliquot",
                                MaterialKind.QC)
    average_size = g.product("feature_average_size", "Mean fragment size from the Bioanalyzer",
                             MaterialKind.CONDITION)
    g.react("measure_feature_size", "Measure the average feature-library fragment size",
            StepKind.GENERIC, ((diluted_sizing, InputRole.TEMPLATE), (sizing_instrument, InputRole.CONDITION)),
            (measured_sizing, average_size),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured_sizing.id, Disposition.QC, "Outside the sequencing stock."))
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
    master_mix = g.input("feature_quantification_kit", "KK4824 Universal SYBR FAST qPCR Master Mix",
                         MaterialKind.CATALYST, source=kapa_source)
    diluent = g.input("feature_qpcr_diluent", "Deionized water for analytical dilution",
                      MaterialKind.CONDITION, source=qc_source)
    diluted = g.product("diluted_feature_qpcr_sample", "Prepared feature-library assay dilution",
                        MaterialKind.MOLECULAR, state=quantification.state)
    g.react("dilute_feature_qpcr_sample", "Dilute the analytical aliquot to the assay range",
            StepKind.GENERIC, ((quantification, InputRole.TEMPLATE), (diluent, InputRole.CONDITION)),
            (diluted,), changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope((diluent.id, "dilute_feature_qpcr_sample"), qc_source)
    amplified_qc = g.product("amplified_kapa_sample", "Amplified analytical aliquot",
                             MaterialKind.MOLECULAR, state=quantification.state)
    g.react("library_quantification_pcr", "Amplify the separate library aliquot for quantification",
            StepKind.PCR, ((diluted, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                           (p7, InputRole.STRUCTURAL), (master_mix, InputRole.CATALYST)),
            (amplified_qc,), geometry=PCRGeometry.exact(
                diluted.state, PCRPrimer("KAPA Primer 1", p5_sequence),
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
    concentration = g.product("feature_pool_molarity", "Estimated feature-library concentration for clustering",
                              MaterialKind.CONDITION)
    measured_qc = g.product("quantification_measured_qc", "Analyzed KAPA qPCR aliquot",
                            MaterialKind.QC)
    g.react("measure_feature_concentration", "Determine library concentration from qPCR and the size estimate",
            StepKind.GENERIC, ((amplified_qc, InputRole.TEMPLATE),
                               (standard_curve, InputRole.CONDITION),
                               (average_size, InputRole.CONDITION)),
            (measured_qc, concentration), changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured_qc.id, Disposition.QC, "Outside the sequencing pool."))
    g.declare_reviewed_scope(("library_quantification_pcr",), qc_source)
    g.declare_reviewed_scope((premix.id, "inventory_kapa_primers", standards.id, "kapa_calibration"),
                             kapa_source)
    pooling_source = "CG000185 Rev B, Sequencing, Library Pooling, p. 57."
    pool_targets = g.input("library_pool_targets",
                           "Cell counts and per-cell sequencing depth targets for the two libraries",
                           MaterialKind.CONDITION, source=pooling_source)
    selected = g.product("selected_feature_contribution", "Measured feature-library contribution",
                         MaterialKind.LIBRARY, state=lib)
    remainder = g.product("feature_pool_remainder", "Feature library outside the selected pool, if any",
                          MaterialKind.LIBRARY)
    g.react("allocate_feature_for_pool", "Allocate the measured feature-library contribution",
            StepKind.SPLIT, ((stock, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
                             (pool_targets, InputRole.CONDITION)),
            (selected, remainder), changes_molecule=False, source=pooling_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Amount and fate of the remainder are unassigned."))
    gene_library = g.input("gene_expression_library_for_pool",
                            "Separately completed 3′ Gene Expression library with a distinct sample index",
                            MaterialKind.LIBRARY, source=pooling_source)
    declare_input_origin(
        g, gene_library, title="10x CG000185 Rev B — 3′ Gene Expression library route",
        url="https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG000185_ChromiumSingleCell3__FeatureBarcode_CellSurfaceProtein_Rev_B.pdf",
        version="CG000185 Rev B",
        stage="Finished and independently indexed 3′ Gene Expression library for optional final pooling",
        source=pooling_source,
        limitation="The guide permits pooling with the Feature Barcode library only after "
                   "separate indexing. No particular gene-expression index member or library "
                   "composition is assigned in this Feature Barcode graph.")
    gene_contribution = g.product("selected_gene_expression_contribution",
                                  "Selected contribution from the separate 3′ Gene Expression library",
                                  MaterialKind.LIBRARY)
    gene_remainder = g.product("gene_expression_pool_remainder",
                               "Gene Expression library outside the pool, if any", MaterialKind.LIBRARY)
    g.react("allocate_gene_expression_for_pool", "Allocate the Gene Expression contribution separately",
            StepKind.SPLIT, ((gene_library, InputRole.TEMPLATE), (pool_targets, InputRole.CONDITION)),
            (gene_contribution, gene_remainder), changes_molecule=False, source=pooling_source)
    g.mark_terminal(Terminal(gene_remainder.id, Disposition.UNRESOLVED,
                             "The guide does not establish a fixed ratio or the amount or fate of any remainder."))
    sequencing_stock = g.product("library", "Illustrated Feature Barcode and Gene Expression sequencing pool",
                                 MaterialKind.LIBRARY, state=lib)
    g.react("pool_feature_and_gene_expression", "Combine selected Feature Barcode and Gene Expression libraries",
            StepKind.POOL, ((selected, InputRole.TEMPLATE), (gene_contribution, InputRole.TEMPLATE)),
            (sequencing_stock,), changes_molecule=False, source=pooling_source,
            reason="Optional pooled route. Cell numbers and read-depth targets determine allocations.")
    g.declare_reviewed_scope(("allocate_feature_qc", "measure_feature_size", "feature_quantification_kit",
                              "measure_feature_concentration"), qc_source)
    g.declare_reviewed_scope((pool_targets.id, "allocate_feature_for_pool", "gene_expression_library_for_pool",
                              "allocate_gene_expression_for_pool",
                              "pool_feature_and_gene_expression", sequencing_stock.id), pooling_source)
    g.sequence(sequencing_stock,SequencingPlan(library=lib,primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths=dict(READ_LENGTHS), read_length_basis="recommended",
        read_uses={"Read 1": "extract", "Read 2": "extract", "Index 1 (i7)": "demultiplex"},
        limitation=f"CG000185 Rev B Step 5 recommends 28/8/0/91 cycles. The Cell Surface Protein "
                   f"library requires at least {READ2_MINIMUM} bases for Read 2. "
                   "The guide does not establish a specific executed run."))
    reviewed.append(library.id)
    g.declare_reviewed_scope(reviewed,authority)
    return g.require_publishable()
