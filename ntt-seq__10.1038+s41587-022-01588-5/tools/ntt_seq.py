"""NTT-seq molecular model from Stuart et al. Extended Data Table 2."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, oligo, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from tagmentation import loaded_tn5_adapter
from protocol_graph import (InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan,
                            StepKind)
from protocol_model import molecule, role

TITLE = "NTT-seq — nanobody-tethered transposition with single-cell indexing"
NOTES = "01_ntt-seq.html"
SOURCE = '<a href="https://doi.org/10.1038/s41587-022-01588-5">Stuart et al., <i>Nature Biotechnology</i> (2023)</a>.'
SUMMARY = ("Species-selective nanobody–Tn5 fusions transfer a target-specific MEDSA "
           "barcode and a MEDSB opposite end before Chromium ATAC adds cell identity.")
CAVEAT = ("The target-specific adapters and Tn5 loading geometry are source-defined. "
          "The linked 10x ATAC v1.1 guide (Rev G) prints gel-bead and SI-PCR oligo "
          "scaffolds, drawn here at their binding sites; the 16-nt cell barcode and 8-nt sample index vary. "
          "This drawing follows the chromatin library. The published optional TotalSeq-A "
          "surface-protein branch adds a blocked bridge oligo and makes a separate antibody-tag library "
          "(Methods lines 110–112 and 128–136); its tag products are not represented by this molecule. "
          "The transferred intermediate is drawn closed. The single-cell Methods (JATS line 130) load "
          "the tagmented cells directly into the 10x workflow, so gap filling is assigned to the 72 °C "
          "5-min opening step of the GEM incubation; that assignment is inferred from the 10x program "
          "and the bulk PCR's own '72°C for 5 min (gap filling)' label (line 126).")

MEDSA_BARCODES = ("GGATTGCT", "GTAATGCA", "GTCAAGGA", "GTGAGCGT", "GTGTGACC", "TAAGGTGG")
CONNECTOR = "GCGATCGAGGACGGC"
MEDSA1 = nx.S5 + MEDSA_BARCODES[0] + CONNECTOR + nx.ME
MEDSB = nx.S7 + nx.ME
ME_REV = nx.ME_RC
CUSTOM_R1 = CONNECTOR + nx.ME
CUSTOM_I5 = nx.ME_RC + revcomp(CONNECTOR)


ATAC_GUIDE = "10x Chromium Next GEM Single Cell ATAC v1.1 guide CG000209 Rev G, Appendix A1"
GEL_BEAD_FORWARD = il.P5 + "N" * 16 + nx.S5
SI_PCR_FORWARD = "AATGATACGGCGACCACCGAGA"
SI_PCR_REVERSE = "CAAGCAGAAGACGGCATACGAGAT" + "N" * 8 + "GTCTCGTGGGCTCGG"


def si_pcr_geometry():
    """CG000209 Rev G Appendix A1 SI-PCR Primer B (partial P5) and P7-N8-partial Read2N."""
    return PCRGeometry.exact(
        PRE_PCR,
        PCRPrimer("SI-PCR forward (partial P5)", SI_PCR_FORWARD, anneal_nt=len(SI_PCR_FORWARD)),
        PCRPrimer("SI-PCR reverse (P7-i7-partial Read2N)", SI_PCR_REVERSE, anneal_nt=len(nx.S7)),
        statement="10x CG000209 Rev G Appendix A1 prints the SI-PCR forward and indexed reverse scaffolds; "
                  "the reverse primer anneals at the MEDSB S7 entry site on the recovered linear strand. The paired diagram models the duplex class once the initial copy supplies the forward contact. The exact historical 10x kit revision remains unassigned.")


def modality_feature():
    return feature("ntt_modality", "feature_barcode", "whitelist",
                   whitelist="Stuart et al. Extended Data Table 2")


def medsa_parts():
    return [seg("S5", nx.S5, "s5"),
            seg("MEDSA_1 modality barcode", MEDSA_BARCODES[0], "cbc",
                feature=modality_feature()),
            seg("connector", CONNECTOR), seg("MEDSA mosaic end", nx.ME, "me")]


def medsb_parts():
    return [seg("S7", nx.S7, "s7"), seg("MEDSB mosaic end", nx.ME, "me")]


def loaded(parts, end, label):
    return loaded_tn5_adapter(parts, mosaic_end=end, label=label,
                              bottom_name="ME reverse", bottom_label="5′-phosphorylated ME reverse",
                              bottom_sequence=ME_REV, mod5="p")


TAGGED = Construct([
    *medsa_parts(), seg("targeted chromatin fragment", "X" * 38, placeholder=True),
    seg("MEDSB mosaic end reverse complement", nx.ME_RC, "me"),
    seg("S7 reverse complement", nx.S7_RC, "s7"),
], name="MEDSA_1/MEDSB target-coded fragment")

PRE_PCR = Construct([
    seg("10x gel-bead P5", il.P5, "p5"),
    seg("10x cell barcode", "B" * 16, "cbc", placeholder=True,
        feature=feature("cell_barcode", "cell_barcode", "whitelist",
                        whitelist="10x Chromium ATAC whitelist")),
    *list(TAGGED),
], name="cell-barcoded NTT-seq molecule before SI-PCR")

FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5"),
    seg("10x cell barcode", "B" * 16, "cbc", placeholder=True,
        feature=feature("cell_barcode", "cell_barcode", "whitelist",
                        whitelist="10x Chromium ATAC whitelist")),
    *list(TAGGED),
    seg("i7 sample index reverse complement", "I" * 8, "cbc", placeholder=True,
        feature=feature("sample_index_i7", "sample_index", "unknown")),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="NTT-seq MEDSA_1 library")

SEQ_PRIMERS = (
    sp.custom("Read 1", "NTT custom Read 1", CUSTOM_R1,
              "Stuart et al. Extended Data Table 2"),
    sp.NEXTERA["I1"],
    sp.custom("Index 2 (i5)", "NTT custom i5", CUSTOM_I5,
              "Stuart et al. Extended Data Table 2"),
    sp.NEXTERA["R2"],
)
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS,
                      required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _problems:
    raise ValueError("NTT-seq final library: " + "; ".join(_problems))

FINAL_CAPTION = ("Representative MEDSA_1/MEDSB molecule. The MEDSA barcode identifies "
                 "the nanobody target and the 10x barcode identifies the cell.")
SEQUENCING_INTRO = ("The custom Read 1 primer lands across the MEDSA connector and mosaic end. "
                    "Read 1 starts in genomic DNA. Custom i5 reads the target barcode first "
                    "and continues toward the 10x cell barcode.")
READ_LENGTHS = {"Read 1": 60, "Index 1 (i7)": 8,
                "Index 2 (i5)": 38, "Read 2": 60}
SHOW_READ_CONTENT = True


def oligos():
    yield oligo("MEDSA_1", medsa_parts())
    yield oligo("MEDSB", medsb_parts())
    yield oligo("ME reverse", [Segment("ME reverse", ME_REV, "me")], mods="/5Phos/")
    yield oligo("Custom R1", [seg("binding region", CUSTOM_R1, "r1")])
    yield oligo("Custom i5", [seg("binding region", CUSTOM_I5, "r2")])

    yield oligo("10x gel-bead oligo (CG000209 A1)", [
        seg("P5", il.P5, "p5"),
        seg("10x cell barcode", "N" * 16, "cbc", placeholder=True,
            feature=feature("cell_barcode", "cell_barcode", "whitelist",
                            whitelist="10x Chromium ATAC whitelist")),
        seg("partial Read1N", nx.S5, "s5")])
    yield oligo("10x SI-PCR forward (CG000209 A1)",
                [seg("partial P5", SI_PCR_FORWARD, "p5")])
    yield oligo("10x indexed PCR reverse (CG000209 A1)", [
        seg("P7", il.P7, "p7"),
        seg("sample index", "N" * 8, "cbc", placeholder=True,
            feature=feature("sample_index_i7", "sample_index", "unknown")),
        seg("partial Read2N", "GTCTCGTGGGCTCGG", "r2")])


def recovered_chromatin_copies():
    reference = Scene()
    reference.strand("cell-barcoded copy", list(PRE_PCR),
                     label="Representative cell-barcoded linear strand")
    return reference


def recover_fraction(graph, source_material, key, title, reagent, retained, separated):
    supply = graph.input(key+"_reagent", reagent, MaterialKind.SELECTION, source=ATAC_GUIDE)
    recovered = graph.product(key+"_retained", retained, MaterialKind.MOLECULAR,
                              state=source_material.state, chemical_state=source_material.chemical_state)
    separated_material = graph.product(key+"_separated", separated, MaterialKind.WASTE)
    graph.react(key, title, StepKind.CLEANUP,
                ((source_material, InputRole.TEMPLATE), (supply, InputRole.SELECTION)),
                (recovered, separated_material))
    graph.discard(separated_material, "Removed from the selected chromatin-only workflow at this workup.")
    return recovered



def workflow():
    start = Scene.duplex([seg("antibody-targeted chromatin", "X" * 38,
                              placeholder=True)], label="primary-antibody-bound chromatin")
    w = Workflow(MolecularState("Antibody-bound chromatin", tuple(start.rows())))
    w.react("Anneal MEDSA_1 and MEDSB separately to pMENT, mix 1:1 and load nanobody–Tn5 (1 h RT)",
            [*loaded(medsa_parts(), "MEDSA mosaic end", "MEDSA_1 nanobody–Tn5").rows(),
             *loaded(medsb_parts(), "MEDSB mosaic end", "MEDSB nanobody–Tn5").rows()],
            name="MEDSA_1/MEDSB nanobody transposomes")
    w.react("Tagment target-proximal DNA in 10 mM MgCl2, 300 mM NaCl, 37 °C 1 h",
            Scene.duplex(list(TAGGED), label="MEDSA_1/MEDSB target-coded fragment").rows(),
            name="target-coded chromatin fragments")
    w.react("GEM incubation: 72 °C 5 min (inferred gap fill), then 12 linear-amplification cycles",
            recovered_chromatin_copies().rows(), name="cell-barcoded linear products",
            note="The guide gives the P5–N16–partial Read1N gel-bead oligo in Appendix A1.")
    w.react("Break the emulsion, recover DNA on SILANE beads, then clean with SPRIselect",
            recovered_chromatin_copies().rows(), name="Purified chromatin-library precursor",
            note="CG000209 v1.1 Steps 3.1–3.2. The chromatin-only route takes recovered linear products to indexing PCR.")
    geometry = si_pcr_geometry()
    w.pcr("PCR-complete the Chromium ATAC library", geometry,
          Scene.duplex(list(FINAL_LIBRARY), label="NTT-seq sequencing library").rows(),
          name="NTT-seq sequencing library")
    return w


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    nuclei = graph.input(
        "nuclei", "permeabilized nuclei", MaterialKind.BIOLOGICAL,
        state=molecule("permeabilized nuclei", (role("chromatin epitopes"),)),
        primary=True)
    antibody = graph.input("primary_antibodies", "species-resolved primary antibodies",
                           MaterialKind.SELECTION)
    loaded_adapters = graph.input(
        "loaded_medsa_medsb", "MEDSA/MEDSB-loaded nanobody–Tn5 transposomes",
        MaterialKind.ADAPTER,
        state=(loaded(medsa_parts(), "MEDSA mosaic end", "MEDSA_1 nanobody–Tn5"),
               loaded(medsb_parts(), "MEDSB mosaic end", "MEDSB nanobody–Tn5")))
    nanobody_tn5 = graph.input("nanobody_tn5", "species-selective nanobody–Tn5 fusions",
                               MaterialKind.CATALYST)
    targeted = graph.product("targeted_nuclei", "antibody-bound nanobody–Tn5 nuclei",
                             MaterialKind.MOLECULAR, state=nuclei.state)
    wash = graph.product("unbound_targeting_reagents", "unbound antibodies and transposomes",
                         MaterialKind.WASTE)
    graph.react("target_chromatin", "Primary antibodies overnight 4 °C, wash ×2; nb-Tn5 (2.5 µl per target) in 300 mM NaCl 1 h RT, high-salt wash ×2",
                StepKind.AFFINITY_CAPTURE,
                ((nuclei, InputRole.TEMPLATE), (antibody, InputRole.SELECTION),
                 (loaded_adapters, InputRole.STRUCTURAL),
                 (nanobody_tn5, InputRole.CATALYST)), (targeted, wash))
    graph.discard(wash, "is removed before target-proximal tagmentation")
    tagged = graph.product("target_coded_fragments", TAGGED.name,
                           MaterialKind.MOLECULAR, state=TAGGED)
    tagmentation_companions = graph.product("tagmentation_companions", "Other tagmented classes and reaction material",
                              MaterialKind.MOLECULAR)
    mg_buffer = graph.input("tagmentation_buffer",
                            "tagmentation buffer (10 mM MgCl2, 300 mM NaCl), 37 °C 1 h",
                            MaterialKind.CONDITION)
    graph.react("tagment", "Transfer MEDSA and MEDSB at target-proximal DNA (Mg2+, 37 °C 1 h)",
                StepKind.TAGMENTATION,
                ((targeted, InputRole.TEMPLATE), (loaded_adapters, InputRole.STRUCTURAL),
                 (nanobody_tn5, InputRole.CATALYST), (mg_buffer, InputRole.CONDITION)),
                (tagged, tagmentation_companions))
    recovery_source = "NTT-seq Methods, single cell encapsulation, PCR, and library construction"
    nuclei_buffer = graph.input("post_tagment_nuclei_buffer", "Diluted Nuclei Buffer for resuspension",
                                MaterialKind.CONDITION, source=recovery_source)
    pellet = graph.product("post_tagment_pellet", "Recovered and resuspended cells after tagmentation",
                           MaterialKind.MOLECULAR, state=tagged.state)
    separated = graph.product("post_tagment_supernatant", "Removed post-tagmentation supernatant",
                               MaterialKind.WASTE)
    graph.react("recover_tagmented_cells", "Pellet the tagmented cells and resuspend before encapsulation",
                StepKind.CLEANUP,
                ((tagged, InputRole.TEMPLATE), (tagmentation_companions, InputRole.TEMPLATE),
                 (nuclei_buffer, InputRole.CONDITION)), (pellet, separated),
                changes_molecule=False, source=recovery_source)
    graph.discard(separated, "Removed supernatant. Recovery of individual end classes is unassigned.")
    graph.declare_reviewed_scope((nuclei_buffer.id, "recover_tagmented_cells"), recovery_source)
    gel_bead = graph.input(
        "gel_bead_oligo", "10x scATAC gel-bead amplification oligo",
        MaterialKind.OLIGO, state=Construct([seg("P5", il.P5, "p5"),
            seg("10x cell barcode", "N" * 16, "cbc", placeholder=True,
                feature=feature("cell_barcode", "cell_barcode", "whitelist",
                                whitelist="10x Chromium ATAC whitelist")),
            seg("partial Read1N", nx.S5, "s5")]), source=ATAC_GUIDE)
    linear_polymerase = graph.input(
        "linear_polymerase", "Chromium barcoding-mix polymerase (gap fill and linear amplification)",
        MaterialKind.CATALYST)
    cell_barcoded = graph.product(
        "cell_barcoded", "Cell-barcoded GEM reaction and linear DNA products",
        MaterialKind.MOLECULAR, state=recovered_chromatin_copies(), chemical_state=PRE_PCR,
        source=SOURCE + "; " + ATAC_GUIDE)
    graph.react("linear_amplification",
                "GEM incubation: 72 °C 5 min (inferred gap fill), 98 °C 30 s, 12 cycles linear amplification with gel-bead oligo",
                StepKind.EXTENSION,
                ((pellet, InputRole.TEMPLATE), (gel_bead, InputRole.STRUCTURAL),
                 (linear_polymerase, InputRole.CATALYST)), (cell_barcoded,))
    recovered_gems = recover_fraction(
        graph, cell_barcoded, "recover_gems", "Break the GEM emulsion and recover aqueous DNA",
        "10x Recovery Agent (Step 3.1a–b)", "Aqueous post-GEM reaction",
        "Separated post-GEM oil and Recovery Agent phase")
    silane_eluate = recover_fraction(
        graph, recovered_gems, "silane_cleanup", "Recover DNA from the aqueous fraction on SILANE beads",
        "Dynabeads MyOne SILANE (Step 3.1)", "SILANE DNA eluate",
        "SILANE supernatants and washes")
    pcr_template = recover_fraction(
        graph, silane_eluate, "spri_cleanup", "Retain the chromatin DNA in the SPRIselect cleanup",
        "SPRIselect beads (Step 3.2)", "Purified cell-barcoded chromatin DNA",
        "SPRIselect supernatant and washes in the chromatin-only route")
    index_feature = next(part.feature for part in FINAL_LIBRARY
                         if part.feature and part.feature.role == "sample_index")
    forward_state = Construct([seg("Partial P5", SI_PCR_FORWARD, inferred=True)])
    reverse_state = Construct([
        seg("P7", il.P7, inferred=True),
        seg("i7", "N" * 8, "cbc", placeholder=True, feature=index_feature, inferred=True),
        seg("Partial Read 2N", nx.S7, inferred=True),
    ])
    forward = graph.input("si_pcr_forward", "10x scATAC SI-PCR Primer B",
                          MaterialKind.OLIGO, state=forward_state, inferred=True, source=ATAC_GUIDE)
    reverse = graph.input("si_pcr_reverse", "10x scATAC indexed reverse primer family",
                          MaterialKind.OLIGO, state=reverse_state, inferred=True, source=ATAC_GUIDE)
    polymerase = graph.input("pcr_polymerase", "SI-PCR polymerase", MaterialKind.CATALYST)
    first = PrimerExtension(pcr_template.chemical_state, reverse_state, len(nx.S7),
                            "The vendor reverse primer binds the recovered MEDSB S7 complement.")
    first_copy = first.product("Representative first indexed copy")
    first_state = Scene()
    first_state.strand("first index copy", list(first_copy))
    copied = graph.product("first_index_copy", first_copy.name, MaterialKind.MOLECULAR,
                           state=first_state, chemical_state=first_copy, inferred=True)
    graph.react("copy_index_reverse", "INFERRED within SI-PCR — copy the recovered linear strand",
                StepKind.EXTENSION, ((pcr_template, InputRole.TEMPLATE),(reverse, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (copied,),
                source=ATAC_GUIDE, geometry=first)
    second = PrimerExtension(first_copy, forward_state, len(SI_PCR_FORWARD),
                             "SI-PCR Primer B contacts the new partial P5 complement.")
    complete = second.product("Representative paired NTT-seq library strand")
    pair = Scene()
    pair.strand("second index copy", list(complete))
    pair.anneal("first index copy", list(first_copy), to="second index copy",
                pair=(first_copy.segments[0].name, complete.segments[-1].name),
                unpaired=tuple(part.name for part in first_copy if part.placeholder))
    founded = graph.product("paired_index_copy", complete.name, MaterialKind.MOLECULAR,
                            state=pair, chemical_state=complete, inferred=True)
    graph.react("copy_index_forward", "INFERRED within SI-PCR — copy from the complementary P5 site",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE),(forward, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (founded,),
                source=ATAC_GUIDE, geometry=second)
    graph.declare_reviewed_scope(("copy_index_reverse", "copy_index_forward", copied.id, founded.id), ATAC_GUIDE)
    library = graph.product("sequencing_library", FINAL_LIBRARY.name,
                            MaterialKind.LIBRARY, state=complete)
    graph.react("library_pcr", "Amplify the representative paired Chromium ATAC product", StepKind.PCR,
                ((founded, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (library,), geometry=PCRGeometry.exact(
                    complete, PCRPrimer("SI-PCR Primer B", SI_PCR_FORWARD, len(SI_PCR_FORWARD)),
                    PCRPrimer("10x indexed reverse", SI_PCR_REVERSE, len(nx.S7)),
                    statement="The guide-derived conditional strand class has both sites after "
                              "these two representative copies."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    finishing_source = "NTT-seq defining manuscript, Sequencing, PMC10272075 JATS line 144"
    platform = graph.input("nextseq_550", "Illumina NextSeq 550 with custom primers",
                           MaterialKind.CONDITION, source=finishing_source)
    loaded_library = graph.product("loaded_library", "Indexed NTT library presented for acquisition",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_library", "Present the library for the selected custom-primer run",
                StepKind.GENERIC, ((library,InputRole.TEMPLATE),(platform,InputRole.CONDITION)),
                (loaded_library,), changes_molecule=False, source=finishing_source)
    graph.declare_reviewed_scope((platform.id,"load_library",loaded_library.id), finishing_source)
    graph.sequence(loaded_library, SequencingPlan(
        library=loaded_library.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS), read_lengths=READ_LENGTHS,
        limitation="This view uses the reported 60-cycle paired-end run. The PBMC "
                   "chromatin-only run used 50 cycles on each mate. This model follows the custom NextSeq i5 entry described in the author library-structure reference."))
    graph.declare_reviewed_scope((
        "nuclei", "primary_antibodies", "loaded_medsa_medsb", "nanobody_tn5",
        "target_chromatin", "tagmentation_buffer", "tagment",
        "gel_bead_oligo", "linear_polymerase", "linear_amplification",
        "recover_gems_reagent", "recover_gems", "silane_cleanup_reagent", "silane_cleanup",
        "spri_cleanup_reagent", "spri_cleanup",
        "si_pcr_forward", "si_pcr_reverse", "pcr_polymerase", "library_pcr",
        "sequencing_library"), SOURCE)
    return graph.require_publishable()
