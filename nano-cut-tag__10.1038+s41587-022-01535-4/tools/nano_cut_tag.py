"""nano-CUT&Tag molecular model from Bartosovic et al. Supplementary Table 1."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, oligo, revcomp
from pcr import PCRGeometry, PCRPrimer
from tagmentation import loaded_tn5_adapter
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import molecule, role

TITLE = "nano-CUT&Tag — multimodal nanobody–Tn5 chromatin profiling"
NOTES = "01_nano-cut-tag.html"
SOURCE = ('<a href="https://doi.org/10.1038/s41587-022-01535-4">Bartosovic et al., <i>Nature Biotechnology</i> (2023)</a>. '
          'Barcode assignments: <a href="https://github.com/mardzix/bcd_nano_CUTnTag/blob/7657a3a9f15e798b0a8d2ba01ab7f3006a238d21/config/config.yaml">author study configuration</a>.')
SUMMARY = ("The walkthrough starts after targeted MeA transfer. The MeA adapter carries "
           "the modality barcode, and the Chromium bead adds the cell barcode. In the "
           "reported 36/8/48/36 run, Read 1 and Read 2 enter genomic DNA at opposite "
           "ends. Index 2 starts with the modality barcode and later reaches the cell barcode.")
CAVEAT = ("The target-specific adapters and Tn5 loading geometry are source-defined. "
          "The linked 10x ATAC v1.1 guide prints gel-bead and SI-PCR oligo "
          "scaffolds. The end-competent PCR duplex is an inferred class after the second transfer. "
          "The 16-nt cell barcode and 8-nt sample index vary.")

OUTER = "TCCACGC"
BARCODE_A = "TATAGCCT"
BARCODE_B = "ATAGAGGC"
BARCODE_C = "CCTATCCT"
CONNECTOR = "GCGATCGAGGACGGC"
ME_REV = nx.ME_RC
CUSTOM_R1 = CONNECTOR + nx.ME
CUSTOM_I2 = nx.ME_RC + revcomp(CONNECTOR)


ATAC_GUIDE = "10x Chromium Next GEM Single Cell ATAC v1.1 guide CG000209 Rev G, Appendix A1"
GEM_PROGRAM = ("CG000209 Rev G Step 2.5 GEM incubation: 72 °C 5 min, then 12 cycles of "
               "98 °C/59 °C/72 °C; the guide prints the program, while assigning the "
               "initial 72 °C hold to gap filling is this model's reading")
GEL_BEAD_FORWARD = il.P5 + "N" * 16 + nx.S5
SI_PCR_FORWARD = "AATGATACGGCGACCACCGAGA"


def si_pcr_forward():
    return Construct([seg("partial P5", SI_PCR_FORWARD, "p5")],
                     name="SI-PCR Primer B")


def si_pcr_reverse():
    return Construct([
        seg("P7", il.P7, "p7"),
        seg("sample index", "N" * 8, "cbc", placeholder=True,
            feature=feature("sample_index_i7", "sample_index", "unknown")),
        seg("partial Read2N", "GTCTCGTGGGCTCGG", "r2")],
        name="Single Index N reverse primer")


def pcr_geometry():
    # Appendix A1 gives only 15 template-matching bases on the reverse primer;
    # its P7 and N8 index are a 5′ tail rather than extra template pairing.
    template = Construct([replace(part, inferred=True) for part in PRE_PCR],
                         name="INFERRED end-competent nano-CT duplex")
    return PCRGeometry.exact(
        template, PCRPrimer("SI-PCR Primer B", SI_PCR_FORWARD),
        PCRPrimer("Single Index N reverse primer", si_pcr_reverse().top(), anneal_nt=15),
        statement=ATAC_GUIDE + "; Nano-CT Methods, Single-cell indexing and library prep. "
                  "INFERRED end-competent PCR class; the precise timing of end completion remains unresolved.")


def modality_feature():
    return feature("nanoct_modality", "feature_barcode", "whitelist",
                   whitelist="Bartosovic et al. Supplementary Table 1")


def mea_parts(barcode=BARCODE_B, name="B", stagger=0):
    parts = [seg("S5", nx.S5, "s5"), seg("outer connector", OUTER),
             seg(f"Bcd{name} modality barcode", barcode, "cbc",
                 feature=modality_feature())]
    if stagger:
        parts.append(seg("sequencing stagger", "N" * stagger, placeholder=True))
    return [*parts, seg("inner connector", CONNECTOR),
            seg("MeA mosaic end", nx.ME, "me")]


def meb_parts():
    return [seg("S7", nx.S7, "s7"), seg("MeB mosaic end", nx.ME, "me")]


def loaded(parts, end, label):
    return loaded_tn5_adapter(parts, mosaic_end=end, label=label,
                              bottom_name="Tn5_Rev", bottom_label="5′-phosphorylated Tn5_Rev",
                              bottom_sequence=ME_REV, mod5="p")


FIRST_TAGGED = Construct([*mea_parts(), seg("targeted genomic DNA", "X" * 38,
                                            placeholder=True)],
                         name="BcdB-tagged target fragment")

PRE_PCR = Construct([
    seg("10x gel-bead P5", il.P5, "p5"),
    seg("10x cell barcode", "B" * 16, "cbc", placeholder=True,
        feature=feature("cell_barcode", "cell_barcode", "whitelist",
                        whitelist="10x Chromium ATAC whitelist")),
    *mea_parts(), seg("targeted genomic DNA", "X" * 38, placeholder=True),
    seg("MeB mosaic end reverse complement", nx.ME_RC, "me"),
    seg("S7 reverse complement", nx.S7_RC, "s7"),
], name="twice-tagmented nano-CT molecule before SI-PCR")

def second_tagmentation_mixture(parent=None):
    if parent is None:
        return molecule("Second-tagmentation DNA mixture", (
            role("cell-barcoded MeA-bearing DNA"),
            role("MeB-compatible end; precise strand and gap state unresolved"),
        ))
    mixture = Scene()
    retained = [
        replace(part, inferred=True) for part in parent.strands["selected GEM copy"].segs
    ]
    mixture.strand(
        "retained GEM interval", [*retained, role("MeB-side junction and strand geometry unresolved")],
        label="INFERRED — inherited cell-barcode and MeA interval in a retained fragment",
    )
    mixture.strand(
        "additional DNA classes", [role("Other possible second-tagmentation DNA classes")],
        label="Co-recovered molecules. Individual strand and gap states unassigned.",
    )
    return mixture


FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5"),
    seg("10x cell barcode", "B" * 16, "cbc", placeholder=True,
        feature=feature("cell_barcode", "cell_barcode", "whitelist",
                        whitelist="10x Chromium ATAC whitelist")),
    *mea_parts(), seg("targeted genomic DNA", "X" * 38, placeholder=True),
    seg("MeB mosaic end reverse complement", nx.ME_RC, "me"),
    seg("S7 reverse complement", nx.S7_RC, "s7"),
    seg("i7 sample index reverse complement", "I" * 8, "cbc", placeholder=True,
        feature=feature("sample_index_i7", "sample_index", "unknown")),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="nano-CUT&Tag BcdB library")

SEQ_PRIMERS = (
    sp.custom("Read 1", "nano-CT custom Read 1", CUSTOM_R1,
              "Bartosovic et al. Supplementary Table 1"),
    sp.NEXTERA["I1"],
    sp.custom("Index 2 (i5)", "nano-CT custom Index 2", CUSTOM_I2,
              "Bartosovic et al. Supplementary Table 1"),
    sp.NEXTERA["R2"],
)
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS,
                      required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _problems:
    raise ValueError("nano-CT final library: " + "; ".join(_problems))

FINAL_CAPTION = ("Representative BcdB_0N/H3K27ac product, following the author study configuration. "
                 "Custom Read 1 binds the MeA side and starts in genomic DNA; "
                 "custom Index 2 traverses the modality adapter toward the 10x cell barcode.")
_B_INDEX_PREFIX = sp.locate(FINAL_LIBRARY, SEQ_PRIMERS[2], n=29).reads
SEQUENCING_INTRO = ("The reported 36/8/48/36 run uses custom Read 1 and Index 2 primers. "
                    f"Representative BcdB Index 2 begins <code>{_B_INDEX_PREFIX}</code>. "
                    "The first eight cycles report the modality barcode in reading "
                    "orientation. Fixed bases occupy cycles 9–29 and the 10x cell "
                    "barcode occupies cycles 30–45.")
READ_LENGTHS = {"Read 1": 36, "Index 1 (i7)": 8,
                "Index 2 (i5)": 48, "Read 2": 36}
SHOW_READ_CONTENT = True


def oligos():
    for name, barcode in (("A", BARCODE_A), ("B", BARCODE_B), ("C", BARCODE_C)):
        for stagger in range(4):
            yield oligo(f"Tn5_P5_MeA_Bcd{name}_{stagger}N",
                        mea_parts(barcode, name, stagger))
    yield oligo("Tn5_P7_MeB", meb_parts())
    yield oligo("Tn5_Rev", [Segment("ME reverse", ME_REV, "me")], mods="/5Phos/")
    yield oligo("R1_seq", [seg("binding region", CUSTOM_R1, "r1")])
    yield oligo("I2_seq", [seg("binding region", CUSTOM_I2, "r2")])

    yield oligo("10x gel-bead oligo (CG000209 A1)", [
        seg("P5", il.P5, "p5"),
        seg("10x cell barcode", "N" * 16, "cbc", placeholder=True,
            feature=feature("cell_barcode", "cell_barcode", "whitelist",
                            whitelist="10x Chromium ATAC whitelist")),
        seg("partial Read1N", nx.S5, "s5")])
    yield oligo("10x SI-PCR forward (CG000209 A1)", list(si_pcr_forward()))
    yield oligo("10x indexed PCR reverse (CG000209 A1)", list(si_pcr_reverse()))


def workflow():
    start = Scene.duplex([seg("antibody-targeted chromatin", "X" * 38,
                              placeholder=True)], label="primary-antibody-bound chromatin")
    w = Workflow(MolecularState("Antibody-bound chromatin", tuple(start.rows())))
    w.react("Anneal BcdB MeA to Tn5_Rev and load nanobody–Tn5",
            loaded(mea_parts(), "MeA mosaic end", "BcdB nano-Tn5").rows(),
            name="target-coded nano-Tn5")
    w.react("Tagment antibody-proximal DNA and fill the staggered gap",
            Scene.duplex(list(FIRST_TAGGED), label="BcdB-tagged genomic template").rows(),
            name="BcdB-tagged genomic DNA")
    linear = Construct([seg("10x gel-bead P5", il.P5, "p5"),
                        seg("10x cell barcode", "B" * 16, "cbc", placeholder=True,
                            feature=feature("cell_barcode", "cell_barcode", "whitelist",
                                            whitelist="10x Chromium ATAC whitelist")),
                        *list(FIRST_TAGGED)], name="cell-barcoded linear-amplification product")
    w.react("Linearly amplify in Chromium droplets",
            Scene.duplex(list(linear), label="cell-barcoded copies").rows(),
            name="cell-barcoded linear products",
            note="The 10x ATAC v1.1 guide Appendix A1 prints P5–N16–partial Read1N for the gel-bead oligo.")
    w.react("Anneal MeB to Tn5_Rev and load standard Tn5",
            loaded(meb_parts(), "MeB mosaic end", "MeB-only Tn5").rows(),
            name="MeB-only transposome")
    mixture = second_tagmentation_mixture()
    w.react("Tagment the linear products with MeB-only Tn5",
            mixture.rows(),
            name="Twice-tagmented DNA mixture",
            note="The second transfer produces a DNA mixture. The duplex used to calculate PCR sites "
                 "represents the end-competent class after end completion.")
    w.pcr("Amplify with the 10x scATAC SI-PCR reagents",
          PCRGeometry.unavailable(mixture,
                                  reason="End completion and native primer occupancy remain unresolved."),
          Scene.duplex(list(FINAL_LIBRARY), label="nano-CT sequencing library").rows(),
          name="nano-CT sequencing library")
    return w


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    nuclei = graph.input(
        "nuclei", "permeabilized nuclei", MaterialKind.BIOLOGICAL,
        state=molecule("permeabilized nuclei", (role("chromatin epitopes"),)),
        primary=True)
    antibody = graph.input("primary_antibodies", "species-resolved primary antibodies",
                           MaterialKind.SELECTION)
    mea_adapter = graph.input(
        "loaded_mea", "target-coded MeA-loaded nanobody–Tn5",
        MaterialKind.ADAPTER,
        state=loaded(mea_parts(), "MeA mosaic end", "BcdB nano-Tn5"))
    nano_tn5 = graph.input("nanobody_tn5", "TP1170 anti-mouse κ / TP897 anti-rabbit Fc nanobody–Tn5",
                           MaterialKind.CATALYST)
    targeted = graph.product("targeted_nuclei", "antibody-bound nano-Tn5 chromatin",
                             MaterialKind.MOLECULAR, state=nuclei.state)
    wash = graph.product("unbound_targeting_reagents", "unbound antibodies and nano-Tn5",
                         MaterialKind.WASTE)
    graph.react("target_chromatin", "Bind target-coded nano-Tn5 through primary antibodies",
                StepKind.AFFINITY_CAPTURE,
                ((nuclei, InputRole.TEMPLATE), (antibody, InputRole.SELECTION),
                 (mea_adapter, InputRole.STRUCTURAL), (nano_tn5, InputRole.CATALYST)),
                (targeted, wash))
    graph.discard(wash, "is removed before target-proximal tagmentation")
    first_tagged = graph.product("mea_tagged", FIRST_TAGGED.name,
                                 MaterialKind.MOLECULAR, state=FIRST_TAGGED)
    other_mea_products = graph.product(
        "other_mea_products", "Other candidate products of the first tagmentation",
        MaterialKind.MOLECULAR, inferred=True, source=SOURCE)
    graph.react("mea_tagment", "Transfer the target-coded MeA adapter",
                StepKind.TAGMENTATION,
                ((targeted, InputRole.TEMPLATE), (mea_adapter, InputRole.STRUCTURAL),
                 (nano_tn5, InputRole.CATALYST)), (first_tagged, other_mea_products))
    graph.mark_terminal(Terminal(
        other_mea_products.id, Disposition.UNRESOLVED,
        "The publication follows the MeA-bearing class into bead copying. The "
        "stop and washes do not establish physical removal of DNA lacking this end."))
    gem_enzyme = graph.input(
        "barcoding_enzyme", "10x Barcoding Enzyme in GEM incubation",
        MaterialKind.CATALYST, source=ATAC_GUIDE + "; " + GEM_PROGRAM)
    gel_bead = graph.input(
        "gel_bead_oligo", "10x scATAC gel-bead amplification oligo",
        MaterialKind.OLIGO, state=Construct([seg("P5", il.P5, "p5"),
            seg("10x cell barcode", "N" * 16, "cbc", placeholder=True,
                feature=feature("cell_barcode", "cell_barcode", "whitelist",
                                whitelist="10x Chromium ATAC whitelist")),
            seg("partial Read1N", nx.S5, "s5")]), source=ATAC_GUIDE)
    filled = graph.product("gap_filled_mea", "gap-filled MeA-tagged genomic DNA",
                           MaterialKind.MOLECULAR, state=FIRST_TAGGED)
    graph.react("gap_fill", "Fill the first staggered Tn5 gap in GEMs",
                StepKind.EXTENSION,
                ((first_tagged, InputRole.TEMPLATE), (gel_bead, InputRole.STRUCTURAL),
                 (gem_enzyme, InputRole.CATALYST)), (filled,))
    linear_state = Scene()
    linear_state.strand(
        "selected GEM copy", [*gel_bead.state, *filled.state.segments[1:]],
        label="INFERRED — cell-barcoded single-stranded GEM product")
    linear_state.strand("other recovered classes", [
        role("Other DNA products with unassigned pairing and abundance"),
    ], label="Additional GEM material in the recovered population")
    linear_state.note("selected GEM copy",
                      "The vendor guide describes linear copying. The native strand geometry "
                      "that participates in the subsequent MeB transfer remains unassigned.")
    linear = graph.product(
        "cell_barcoded", "cell-barcoded MeA-tagged linear products",
        MaterialKind.MOLECULAR, state=linear_state, inferred=True,
        source=SOURCE + "; " + ATAC_GUIDE)
    graph.react("linear_amplification",
                "Add the cell barcode by linear copying in Chromium droplets",
                StepKind.EXTENSION,
                ((filled, InputRole.TEMPLATE), (gel_bead, InputRole.STRUCTURAL),
                 (gem_enzyme, InputRole.CATALYST)), (linear,))
    post_gem_beads = graph.input("post_gem_beads", "Dynabeads MyOne SILANE and SPRIselect",
                                 MaterialKind.SELECTION, source=ATAC_GUIDE + " Steps 3.0–3.2")
    recovered = graph.product("recovered_linear", "recovered cell-barcoded linear products",
                              MaterialKind.MOLECULAR, state=linear.state, inferred=linear.inferred)
    gem_waste = graph.product("post_gem_waste", "GEM reaction reagents and bead supernatants",
                              MaterialKind.WASTE)
    graph.react("post_gem_cleanup", "Recover DNA with SILANE and SPRIselect beads",
                StepKind.CLEANUP,
                ((linear, InputRole.TEMPLATE), (post_gem_beads, InputRole.SELECTION)),
                (recovered, gem_waste))
    graph.discard(gem_waste, "is removed by the post-GEM bead cleanups")
    meb_template = graph.product("meb_template", "38 µL linear DNA retained for MeB tagmentation",
                                 MaterialKind.MOLECULAR, state=recovered.state, inferred=recovered.inferred)
    post_gem_qc = graph.product("post_gem_qc", "2 µL of the post-GEM eluate for Qubit dsDNA HS",
                                MaterialKind.QC)
    graph.react("allocate_meb_template", "Allocate separate Qubit and MeB-tagmentation aliquots",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (meb_template, post_gem_qc),
                changes_molecule=False,source=SOURCE)
    qubit_source = SOURCE + " Methods, second tagmentation and library preparation"
    qubit_assay = graph.input("post_gem_qubit_assay", "Qubit dsDNA HS assay",
                               MaterialKind.CONDITION, source=qubit_source)
    assayed = graph.product("post_gem_qc_measured", "Assayed 2 µL Qubit sample",
                             MaterialKind.QC)
    concentration = graph.product("post_gem_dna_concentration", "Measured DNA concentration for P7 Tn5 dosing",
                                  MaterialKind.CONDITION)
    graph.react("measure_post_gem_dna", "Measure the withdrawn sample to calculate the P7 Tn5 addition",
                StepKind.GENERIC, ((post_gem_qc, InputRole.TEMPLATE),
                                   (qubit_assay, InputRole.CONDITION)),
                (assayed, concentration), changes_molecule=False, source=qubit_source)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent analytical material."))
    meb_stock = graph.input("meb_stock", "One MeB-loaded standard Tn5 preparation",
                            MaterialKind.MOLECULAR, source=qubit_source)
    meb_adapter = graph.product("loaded_meb", "Adapter contribution of the loaded P7 stock",
                                MaterialKind.ADAPTER,
                                state=loaded(meb_parts(), "MeB mosaic end", "MeB-only Tn5"))
    standard_tn5 = graph.product("standard_tn5", "Catalyst contribution of the same P7 stock",
                                 MaterialKind.CATALYST)
    graph.react("inventory_meb_stock", "Identify adapter and catalyst contributions of the P7 Tn5 stock",
                StepKind.GENERIC, ((meb_stock, InputRole.TEMPLATE),),
                (meb_adapter, standard_tn5), changes_molecule=False, source=qubit_source)
    graph.declare_reviewed_scope((qubit_assay.id, "measure_post_gem_dna", meb_stock.id,
                                  "inventory_meb_stock"), qubit_source)
    meb_buffer = graph.input("meb_tagmentation_buffer", "Magnesium-containing TD buffer for second tagmentation",
                             MaterialKind.CONDITION, source=SOURCE)
    mixture = second_tagmentation_mixture(meb_template.state)
    twice_tagged = graph.product("twice_tagged", "Second-tagmentation DNA with unassigned companion classes",
                                 MaterialKind.MOLECULAR, state=mixture)
    graph.react("meb_tagment", "Install the opposite MeB end on linear products",
                StepKind.TAGMENTATION,
                ((meb_template, InputRole.TEMPLATE), (meb_adapter, InputRole.STRUCTURAL),
                 (standard_tn5, InputRole.CATALYST), (meb_buffer, InputRole.CONDITION),
                 (concentration, InputRole.CONDITION)), (twice_tagged,))
    zymo = graph.input("zymo_dcc5", "Zymo DNA Clean & Concentrator-5", MaterialKind.SELECTION,
                       source=SOURCE)
    pcr_template = graph.product("purified_twice_tagged", "40 µL column eluate of twice-tagmented DNA",
                                 MaterialKind.MOLECULAR, state=mixture)
    zymo_waste = graph.product("zymo_flowthrough", "Tn5 reaction components and column washes",
                               MaterialKind.WASTE)
    zymo_binding = graph.input(
        "zymo_binding", "500 µL DNA Clean & Concentrator binding buffer",
        MaterialKind.CONDITION, source=SOURCE)
    zymo_elution = graph.input(
        "zymo_elution", "40 µL Zymo elution buffer", MaterialKind.CONDITION, source=SOURCE)
    graph.react("zymo_cleanup", "Purify the second-tagmentation reaction on a Zymo column",
                StepKind.CLEANUP,
                ((twice_tagged, InputRole.TEMPLATE), (zymo, InputRole.SELECTION),
                 (zymo_binding, InputRole.CONDITION), (zymo_elution, InputRole.CONDITION)),
                (pcr_template, zymo_waste))
    graph.discard(zymo_waste, "is removed by the column")
    graph.declare_reviewed_scope(
        (zymo_binding.id, zymo_elution.id),
        "Published nano-CT Methods, Single-cell indexing and library preparation")
    pcr_source = "Published Nano-CUT&Tag Methods, Single-cell indexing and library prep"
    forward = graph.input("si_pcr_forward", "7.5 µL 10x SI-PCR Primer B",
                          MaterialKind.OLIGO, state=si_pcr_forward(), source=ATAC_GUIDE)
    reverse = graph.input("si_pcr_reverse", "2.5 µL Single Index N Set A primer, A1 shown as reference",
                          MaterialKind.OLIGO, state=si_pcr_reverse(), inferred=True, source=ATAC_GUIDE)
    polymerase = graph.input("pcr_polymerase", "50 µL 10x Amp Mix", MaterialKind.CATALYST,
                              source=pcr_source)
    programme = graph.input("si_pcr_programme", "Published SI-PCR programme starting with 98 °C",
                             MaterialKind.CONDITION, source=pcr_source)
    graph.declare_reviewed_scope((programme.id,), pcr_source)
    retained_gem = pcr_template.state.strands["retained GEM interval"]
    indexed_product = Construct(
        (*retained_gem.segs[:-1], *FINAL_LIBRARY.segments[-4:]),
        name=FINAL_LIBRARY.name,
    )
    library = graph.product("sequencing_library", indexed_product.name,
                            MaterialKind.LIBRARY, state=indexed_product)
    graph.react("library_pcr", "Add the sample index by 10x SI-PCR",
                StepKind.PCR,
                ((pcr_template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (programme, InputRole.CONDITION)), (library,), source=pcr_source, geometry=PCRGeometry.unavailable(
                    pcr_template.state, reason="The Zymo eluate enters SI-PCR with Primer B and a Set A index. "
                                               "The study does not identify the selected well or the completed "
                                               "founding ends in the recovered mixture."))
    graph.annotate(DetailView(
        "library_pcr", "INFERRED — SI-PCR contacts on an end-completed reference",
        "This view uses a candidate with both termini completed. The defining source does not establish "
        "the physical state of every twice-tagmented molecule or when the remaining ends are completed.",
        pcr_geometry(),
    ))
    first_beads = graph.input("first_size_selection_beads", "SPRIselect for 0.4× selection",
                             MaterialKind.SELECTION, source=ATAC_GUIDE + " Step 4.2")
    supernatant = graph.product("first_size_selection_supernatant",
                                "Transferred first-selection supernatant",
                                MaterialKind.LIBRARY, state=library.state)
    long_fragments = graph.product("first_size_selection_rejects",
                                   "Long-fragment bead fraction", MaterialKind.WASTE)
    graph.react("first_size_selection", "Bind larger fragments and transfer the supernatant",
                StepKind.CLEANUP,
                ((library, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
                (supernatant, long_fragments))
    graph.discard(long_fragments, "Excluded from the transferred supernatant.")
    second_beads = graph.input("second_size_selection_beads", "Fresh SPRIselect for the 1.2× stage",
                              MaterialKind.SELECTION, source=ATAC_GUIDE + " Step 4.2")
    eluate = graph.product("size_selection_eluate", "Recovered double-sided size-selection eluate",
                           MaterialKind.LIBRARY, state=supernatant.state)
    short_fragments = graph.product("second_size_selection_rejects",
                                    "Short fragments, primers and wash fractions", MaterialKind.WASTE)
    graph.react("second_size_selection", "Bind the retained library, wash and elute",
                StepKind.CLEANUP,
                ((supernatant, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION)),
                (eluate, short_fragments))
    graph.discard(short_fragments, "Excluded from the recovered library eluate.")
    selected = graph.product("size_selected_library", "size-selected nano-CT library",
                             MaterialKind.LIBRARY, state=eluate.state)
    qc_source = "Published nano-CT Methods, Single-cell indexing and library preparation."
    assays = (
        ("qubit", "Qubit dsDNA HS assay", "Library concentration"),
        ("bioanalyzer", "Bioanalyzer High Sensitivity DNA kit", "Library size distribution"),
    )
    aliquots = tuple(graph.product("library_" + key, "Independent aliquot for " + label,
                                   MaterialKind.QC, state=eluate.state) for key, label, _ in assays)
    graph.react("library_qc_allocation", "Reserve material for concentration and size checks",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (selected, *aliquots),
                source=qc_source)
    for (key, label, result_label), aliquot in zip(assays, aliquots):
        condition = graph.input(key + "_assay", label, MaterialKind.CONDITION, source=qc_source)
        result = graph.product(key + "_result", result_label, MaterialKind.QC)
        graph.react("measure_" + key, "Measure " + result_label.lower(), StepKind.GENERIC,
                    ((aliquot, InputRole.TEMPLATE), (condition, InputRole.CONDITION)),
                    (result,), changes_molecule=False, source=qc_source)
        graph.mark_terminal(Terminal(result.id, Disposition.QC, "Independent analytical material."))
        graph.declare_reviewed_scope((condition.id, "measure_" + key), qc_source)
    graph.sequence(selected, SequencingPlan(
        library=selected.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS), read_lengths=READ_LENGTHS,
        limitation="Published NovaSeq v1.5 profile uses custom Read 1 and Index 2 primers. "
                   "The recovered library displays the representative BcdB modality."))
    graph.declare_reviewed_scope((
        "nuclei", "primary_antibodies", "loaded_mea", "nanobody_tn5",
        "target_chromatin", "mea_tagment", "barcoding_enzyme", "gap_fill",
        "gel_bead_oligo", "linear_amplification", "post_gem_beads",
        "post_gem_cleanup", "allocate_meb_template", "post_gem_qc", "loaded_meb",
        "standard_tn5", "meb_tagmentation_buffer", "meb_tagment", "zymo_dcc5",
        "zymo_cleanup", "si_pcr_forward", "si_pcr_reverse", "pcr_polymerase",
        "library_pcr", "first_size_selection_beads", "first_size_selection",
        "first_size_selection_supernatant", "first_size_selection_rejects",
        "second_size_selection_beads", "second_size_selection", "size_selection_eluate",
        "second_size_selection_rejects", "library_qc_allocation",
        "size_selected_library"), SOURCE)
    graph.annotate(SourceDiscrepancy(
        target="library_pcr", title="Published and detailed PCR programs differ",
        claims=(
            SourceClaim("Published Methods, Single-cell indexing and library prep; "
                        "linked CG000209 Rev F Step 4.1",
                        "The listed program starts with 98 °C for 45 s. The article reports 11–15 cycles."),
            SourceClaim("Author protocols.io v2, step 53",
                        "The program starts with 72 °C for 5 min before 98 °C and gives 13 cycles.")),
        model_choice="The graph follows the published 11–15-cycle route. The PCR geometry shows the "
                     "inferred class whose two ends are competent to bind the primers.",
        evidence="The vendor guide and paper list the same initial denaturation. "
                 "The later detailed author protocol prints an additional initial hold.",
        uncertainty="The figure leaves the exact time and molecular route of post-MeB end completion unassigned.",
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    graph.annotate(SourceDiscrepancy(
        target="loaded_mea", title="Corrected MeA barcode-adapter sequence",
        claims=(
            SourceClaim("Author protocols.io v2, materials table lines 123–138",
                        "BcdA/B/C oligos omit CCACGC between S5 and each 8-base modality barcode."),
            SourceClaim("Author protocols.io v2, correction lines 271–293; published Supplementary Table 1 rows 3–14",
                        "BcdA/B/C oligos include CCACGC before the modality barcode.")),
        model_choice="The drawn BcdB adapter includes CCACGC before ATAGAGGC.",
        evidence="The protocol labels the earlier strings erroneous, and the published oligo workbook prints the corrected family.",
        uncertainty="The source does not establish whether any earlier experiment used the erroneous strings.",
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    graph.annotate(SourceDiscrepancy(
        target="nanobody_tn5", title="Fusion-reagent deposit numbers disagree",
        claims=(
            SourceClaim("Published Supplementary Table 4, anti-rabbit/anti-mouse Tn5 reagent rows",
                        "Lists anti-rabbit-Tn5 as Addgene #183637 and anti-mouse-Tn5 as #183638."),
            SourceClaim("Addgene public deposits #183637 and #183638, names and Purpose fields",
                        "#183637 is psfaMs-Tn5 (anti-mouse); #183638 is psfaRb-Tn5 (anti-rabbit). Both cite this paper.")),
        model_choice="The graph identifies anti-mouse and anti-rabbit nano-Tn5 by their reported affinity; it does not assign the conflicting deposit numbers to experimental samples.",
        evidence="The deposited reagent names and Purpose fields reverse the numbers printed beside the species in Supplementary Table 4.",
        uncertainty="The current deposits clarify their present identities, but do not independently establish which physical reagent was used in each historical experiment.",
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    return graph.require_publishable()
