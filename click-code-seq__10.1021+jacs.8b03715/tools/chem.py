"""Private Click-code-seq preview from prepared yeast DNA to indexed library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, Scene, Segment, MolecularState, Workflow, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
import illumina as il
import seqprimers as sp
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PrimerExtension, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, StepKind, Terminal)
from protocol_views import render_annotations
from protocol_model import role

PAGE_FILE = "click-code-seq.html"
SOURCE = ("Wu, McKeague and Sturla, doi:10.1021/jacs.8b03715, published article and publisher "
          "Supporting Information, yeast genomic DNA methods and Table S1")
ROCHE_YEAST_GUIDE = "Roche 11 814 770 001, version 09 (September 2017), pp. 12–13, yeast procedure"
P5_SECOND = il.P5[:19]
P7_SECOND = il.P7[:19]
P5_UNI_SUFFIX = "GCCGTCGAC"
P7_INDEX_FEATURE = feature(
    "click_sample", "sample_index", "whitelist",
    whitelist="Published Table S1 P7-01 CGTGAT, P7-02 ACATCG, P7-03 TGGTCA",
    note="Printed primer orientation. The member used for a particular replicate is unassigned.",
)
CLICK_OLIGO = "TCGACGGCAGATCGGAAGAGCGTTT"
LP7_SPLINT_ARM = "AGATCGGAAGAG"
LP7_RANDOM_NT = 5


def lp7_adapter_scene(*, tagged_parts=()):
    """Table S1 splint and the selected Fig. S7 junction when attached."""
    arm = revcomp(LP7_SPLINT_ARM)
    if not il.TRUSEQ_READ2.endswith(arm):
        raise ValueError("Source L-P7 splint no longer pairs at the L-P7 terminus")
    outer = Segment("L-P7 outer arm", il.TRUSEQ_READ2[:-len(arm)])
    lp7_end = Segment("L-P7 paired arm", arm)
    splint_end = Segment("Random 5′ splint end", "N" * LP7_RANDOM_NT, placeholder=True)
    scene = Scene()
    if tagged_parts:
        scene.strand("long", (outer, lp7_end, *tagged_parts),
                     mod3="TEG-biotin", label="INFERRED — selected bead-associated ligation product")
    else:
        scene.strand("long", (outer, lp7_end), mod3="OH")
    scene.anneal("splint", (splint_end, Segment("L-P7-c paired arm", LP7_SPLINT_ARM)),
                 to="long", pair=("L-P7-c paired arm", lp7_end.name), mod3="phosphate")
    if tagged_parts:
        scene.junction("long", lp7_end.name, tagged_parts[0].name,
                       "INFERRED — selected L-P7–genomic junction")
        scene.junction("long", "Propargyl-dG", "L-P5-azido locator arm")
    else:
        scene.ligation_end("long", lp7_end.name, kind="splinted", polarity="3-prime",
                           text="L-P7 3′ hydroxyl adjacent to the random splint arm")
    return scene


def prepare_yeast_fragments(graph, ape, polymerase):
    yeast = graph.input("yeast_cells", "Cultured BY4741 yeast", MaterialKind.BIOLOGICAL, primary=True)
    kit = graph.input("extraction_kit", "Roche DNA Isolation Kit for Cells and Tissues",
                      MaterialKind.CONDITION)
    protease = graph.input("extraction_pk", "Proteinase K kit solution", MaterialKind.CATALYST,
                           source=ROCHE_YEAST_GUIDE, inferred=True)
    lysate = graph.product("yeast_lysate", "Homogenized yeast lysate after protease treatment",
                           MaterialKind.MOLECULAR, inferred=True)
    graph.react("lyse_yeast", "INFERRED — homogenize in lysis buffer and treat with Proteinase K",
                StepKind.EXTRACTION, ((yeast, InputRole.TEMPLATE), (kit, InputRole.CONDITION),
                                      (protease, InputRole.CATALYST)),
                (lysate,), source=ROCHE_YEAST_GUIDE)
    rnase = graph.input("extraction_rnase", "RNase kit solution", MaterialKind.CATALYST,
                        source=ROCHE_YEAST_GUIDE, inferred=True)
    digested = graph.product("yeast_after_rnase", "Lysate after RNA digestion", MaterialKind.MOLECULAR,
                             inferred=True)
    graph.react("digest_yeast_rna", "INFERRED — treat the lysate with RNase before clearing protein",
                StepKind.DIGESTION, ((lysate, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
                (digested,), source=ROCHE_YEAST_GUIDE)
    precipitant = graph.input("protein_precipitant", "Kit protein precipitation solution",
                              MaterialKind.CONDITION, source=ROCHE_YEAST_GUIDE, inferred=True)
    cleared = graph.product("cleared_yeast_lysate", "DNA-bearing supernatant", MaterialKind.MOLECULAR,
                            inferred=True)
    protein_waste = graph.product("yeast_protein_pellet", "Separated protein pellet", MaterialKind.WASTE)
    graph.react("clear_yeast_lysate", "INFERRED — transfer the supernatant after protein precipitation",
                StepKind.CLEANUP, ((digested, InputRole.TEMPLATE), (precipitant, InputRole.CONDITION)),
                (cleared, protein_waste), source=ROCHE_YEAST_GUIDE)
    graph.discard(protein_waste, "The cleared supernatant feeds DNA precipitation.")
    recovery = graph.input("yeast_dna_recovery", "Isopropanol precipitation and ethanol wash",
                           MaterialKind.CONDITION, source=ROCHE_YEAST_GUIDE, inferred=True)
    dna = graph.product("extracted_yeast_dna", "Resuspended yeast genomic DNA", MaterialKind.MOLECULAR)
    recovery_waste = graph.product("yeast_extraction_waste", "Removed recovery fractions", MaterialKind.WASTE)
    graph.react("extract_yeast_dna", "INFERRED — recover and resuspend the precipitated DNA",
                StepKind.CLEANUP, ((cleared, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (dna, recovery_waste), source=ROCHE_YEAST_GUIDE)
    graph.discard(recovery_waste, "Recovered DNA continues to the study-specific Covaris shearing step.")
    graph.declare_reviewed_scope((
        "extraction_pk", "lyse_yeast", "extraction_rnase", "digest_yeast_rna",
        "protein_precipitant", "clear_yeast_lysate", "yeast_dna_recovery", "extract_yeast_dna",
    ), ROCHE_YEAST_GUIDE)
    fragments = graph.product("yeast_fragments", "Sheared yeast genomic DNA", MaterialKind.MOLECULAR)
    sonication = graph.input("shearing_conditions", "Covaris S220 in Tris–EDTA", MaterialKind.CONDITION)
    deferoxamine = graph.input("deferoxamine", "Deferoxamine reported in the yeast pre-excision reactions",
                               MaterialKind.CONDITION, source=SOURCE)
    bht = graph.input("bht", "Butylated hydroxytoluene reported in the yeast pre-excision reactions",
                      MaterialKind.CONDITION, source=SOURCE)
    protected = graph.product("protected_yeast_dna",
                              "Yeast DNA with antioxidant contributions in the pre-excision preparation",
                              MaterialKind.MOLECULAR)
    graph.react("identify_antioxidants", "Account for the two reported pre-excision antioxidants",
                StepKind.GENERIC, ((dna, InputRole.TEMPLATE), (deferoxamine, InputRole.CONDITION),
                                   (bht, InputRole.CONDITION)), (protected,), changes_molecule=False,
                source=SOURCE,
                reason="The source gives the named compounds and a stated concentration without "
                       "assigning stock versus final concentration or individual additions.")
    graph.react("shear_yeast_dna", "Shear in Tris–EDTA with a Covaris S220", StepKind.FRAGMENTATION,
                ((protected, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)),
                (fragments,), source=SOURCE)
    retained = graph.product("retained_yeast_fragments", "Sheared yeast DNA retained for APE1",
                             MaterialKind.MOLECULAR, state=fragments.state, inferred=True)
    quality_sample = graph.product("shearing_qc_aliquot", "Sheared yeast DNA sampled for analysis",
                                   MaterialKind.QC, inferred=True)
    graph.react("allocate_shearing_qc", "Separate the analytical sample from the retained fragments",
                StepKind.SPLIT, ((fragments, InputRole.TEMPLATE),), (retained, quality_sample),
                source=SOURCE, reason="Supporting Information reports both measurements after shearing. "
                                      "Aliquot size and allocation between instruments are unspecified.")
    quality_instruments = graph.input("shearing_qc_instruments",
                                      "NanoDrop 8000 and Agilent 2200 TapeStation with High Sensitivity D1000",
                                      MaterialKind.CONDITION, source=SOURCE)
    measured = graph.product("shearing_qc", "Fragment concentration and distribution analysis",
                             MaterialKind.QC)
    graph.react("measure_sheared_dna", "Estimate DNA concentration and fragment distribution",
                StepKind.GENERIC, ((quality_sample, InputRole.TEMPLATE),
                                   (quality_instruments, InputRole.CONDITION)), (measured,),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Analytical sample outside the retained DNA."))
    incised = graph.product("ape1_treated_fragments", "Fragments after pretreatment of abasic sites",
                            MaterialKind.MOLECULAR)
    graph.react("pretreat_abasic_sites", "Treat pre-existing abasic sites with APE1", StepKind.DIGESTION,
                ((retained, InputRole.TEMPLATE), (ape, InputRole.CATALYST)), (incised,), source=SOURCE)
    ddntps = graph.input("blocking_ddntps", "Dideoxynucleotides", MaterialKind.MOLECULAR)
    crude = graph.product("blocked_fragment_mixture", "End-blocked DNA preparation", MaterialKind.MOLECULAR)
    graph.react("block_background_ends", "Use ddNTPs to block extendable background sites",
                StepKind.EXTENSION, ((incised, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST),
                                     (ddntps, InputRole.STRUCTURAL)), (crude,), source=SOURCE,
                reason="The supplement establishes the blocking step. The occupied sites and product mixture are unresolved.")
    cleanup = graph.input("monarch_kit", "Monarch nucleic acid purification kit", MaterialKind.SELECTION)
    blocked = graph.product("blocked_yeast_dna", "Purified end-blocked yeast DNA", MaterialKind.MOLECULAR)
    excluded = graph.product("blocking_cleanup_excluded", "Fractions outside the recovered DNA",
                             MaterialKind.WASTE)
    graph.react("purify_blocked_dna", "Purify after ddNTP blocking", StepKind.CLEANUP,
                ((crude, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)), (blocked, excluded),
                source=SOURCE)
    graph.discard(excluded, "Only the recovered DNA proceeds to lesion marking.")
    graph.declare_reviewed_scope((
        "yeast_cells", "extraction_kit", "deferoxamine", "bht", "identify_antioxidants",
        "shearing_conditions", "shear_yeast_dna", "allocate_shearing_qc",
        "shearing_qc_instruments", "measure_sheared_dna",
        "pretreat_abasic_sites", "blocking_ddntps", "block_background_ends",
        "monarch_kit", "purify_blocked_dna",
    ), SOURCE)
    return blocked


def lesion_marking(graph, tagged_parts):
    """Selected lesion-side strand and physical cleanup from the published yeast route."""
    fpg = graph.input("lesion_fpg", "Fpg for 8-oxoG excision", MaterialKind.CATALYST)
    ape = graph.input("lesion_ape1", "APE1 stock for pretreatment and lesion processing",
                      MaterialKind.CATALYST)
    therminator = graph.input("therminator_ix", "Therminator IX DNA polymerase", MaterialKind.CATALYST)
    blocked = prepare_yeast_fragments(graph, ape, therminator)
    gap = Scene()
    flank = Segment("Selected upstream genomic interval", "XXXXXX", placeholder=True, inferred=True)
    site_complement = Segment("C opposite the selected lesion site", "C", inferred=True)
    gap.strand("opposite strand", [site_complement, *complement_segments((flank,))], rev=True)
    gap.anneal("upstream strand", [flank], to="opposite strand",
               pair=(flank.name, flank.name + "'"), above=True, mod3="OH",
               label="INFERRED extendable upstream end after lesion processing")
    exposed = graph.product("lesion_processed", "Processed DNA with selected lesion-side extension site",
                            MaterialKind.MOLECULAR, state=gap, inferred=True)
    graph.react("excise_lesion", "INFERRED — excise 8-oxoG with Fpg and process the site with APE1",
                StepKind.DIGESTION,
                ((blocked, InputRole.TEMPLATE), (fpg, InputRole.CATALYST), (ape, InputRole.CATALYST)),
                (exposed,), source=SOURCE,
                reason="The selected reference shows the local extension site. "
                       "Other processed ends, residual material and occupancy remain open.")
    prop_nucleotide = graph.input("prop_dgtp", "3′-O-propargyl-dGTP", MaterialKind.MOLECULAR)
    filled = Scene()
    prop_g = next(part for part in tagged_parts if part.name == "Propargyl-dG")
    filled.strand("opposite strand", [site_complement, *complement_segments((flank,))], rev=True)
    filled.anneal("upstream strand", [flank, prop_g], to="opposite strand",
                  pair=(prop_g.name, site_complement.name), above=True, mod3="O-propargyl",
                  label="INFERRED selected chain-terminated product")
    marked = graph.product("lesion_marked", "DNA containing a selected terminal 3′-O-propargyl-dG",
                           MaterialKind.MOLECULAR, state=filled, inferred=True)
    graph.react("incorporate_prop_dg", "INFERRED — add one propargyl-dG opposite C",
                StepKind.EXTENSION, ((exposed, InputRole.TEMPLATE),
                                     (prop_nucleotide, InputRole.STRUCTURAL),
                                     (therminator, InputRole.CATALYST)),
                (marked,), source=SOURCE,
                reason="Supporting Fig. S1 shows single-base addition and chain termination.")
    code = Scene()
    code.strand("L-P5-azido", [tagged_parts[-1]], mod5="azide", mod3="TEG-biotin")
    code_oligo = graph.input("click_locator", "Biotin-tagged L-P5-azido from Table S1",
                             MaterialKind.OLIGO, state=code, source=SOURCE)
    copper = graph.input("click_copper", "Copper-containing click reaction mixture",
                         MaterialKind.CONDITION, source=SOURCE)
    joined = Scene()
    joined.strand("coded strand", tagged_parts, mod3="TEG-biotin",
                  label="INFERRED selected strand with attached locator")
    joined.anneal("opposite strand", [site_complement], to="coded strand",
                  pair=(site_complement.name, prop_g.name),
                  label="INFERRED local contact before denaturation")
    joined.junction("coded strand", prop_g.name, tagged_parts[-1].name,
                    "Triazole linkage joins the modified nucleotide and locator")
    labelled = graph.product("labelled_yeast_dna", "Click-labelled preparation before purification",
                             MaterialKind.MOLECULAR, state=joined, inferred=True)
    graph.react("click_attach_locator", "INFERRED — attach biotin-tagged L-P5 through a triazole junction",
                StepKind.CHEMICAL_CONVERSION,
                ((marked, InputRole.TEMPLATE), (code_oligo, InputRole.STRUCTURAL),
                 (copper, InputRole.CONDITION)), (labelled,), source=SOURCE)
    cleanup = graph.input("click_cleanup", "Post-click purification; study workflow details open",
                          MaterialKind.CONDITION, source=SOURCE)
    clicked = graph.product("clicked_yeast_dna", "Purified click-labelled yeast DNA before denaturation",
                            MaterialKind.MOLECULAR, state=labelled.state, inferred=True)
    excluded = graph.product("click_cleanup_excluded", "Reported purification fractions outside capture",
                             MaterialKind.WASTE)
    graph.react("purify_clicked_dna", "Purify labelled DNA before heat denaturation",
                StepKind.CLEANUP, ((labelled, InputRole.TEMPLATE), (cleanup, InputRole.CONDITION)),
                (clicked, excluded), source=SOURCE)
    graph.discard(excluded, "Only the retained DNA preparation enters the reported capture.")
    graph.declare_reviewed_scope((
        "blocked_yeast_dna", "lesion_fpg", "lesion_ape1", "excise_lesion", "prop_dgtp",
        "therminator_ix", "incorporate_prop_dg", "click_locator", "click_copper",
        "click_attach_locator", "click_cleanup", "purify_clicked_dna",
    ), SOURCE)
    return clicked


def protocol_graph():
    graph = ProtocolGraph("Click-code-seq: indexed yeast library amplification",
                          authority=SOURCE, representation="published_instance")
    genomic_end = Segment("Genomic 5′ contact window", "N" * LP7_RANDOM_NT, placeholder=True)
    genomic_body = Segment("Remaining yeast genomic interval", "XXX...XXX", placeholder=True)
    indexed = Construct([
        Segment("P5-uni outer arm", il.TRUSEQ_P5_FULL, inferred=True),
        Segment("Eight copied locator bases", P5_UNI_SUFFIX[:-1], inferred=True,
                feature=feature('click_code.locator', 'inline_barcode', 'fixed',
                                note='Fixed lesion locator trimmed before genomic alignment')),
        Segment("Complement of the lesion-site dG", P5_UNI_SUFFIX[-1], inferred=True),
        genomic_body,
        Segment("Copy of the genomic 5′ contact window", revcomp(genomic_end.top),
                placeholder=True, inferred=True),
        Segment("P7 indexed primer inner arm", revcomp(il.TRUSEQ_READ2), inferred=True),
        Segment("P7 index", "N" * 6, "cbc", placeholder=True,
                feature=P7_INDEX_FEATURE),
        Segment("P7 indexed primer outer arm", revcomp(il.P7), inferred=True),
    ], name="Selected indexed yeast library family")
    native = Construct([
        Segment("L-P7 arm", il.TRUSEQ_READ2, inferred=True),
        genomic_end,
        genomic_body,
        Segment("Propargyl-dG", "G", inferred=True),
        Segment("L-P5-azido locator arm", CLICK_OLIGO, inferred=True),
    ], name="Reconstructed released single strand")
    native_view = Scene()
    native_view.strand("released", list(native), mod3="TEG-biotin")
    native_view.junction("released", "L-P7 arm", genomic_end.name,
                         "INFERRED — retained L-P7–genomic junction")
    native_view.junction("released", "Propargyl-dG", "L-P5-azido locator arm",
                         "INFERRED — triazole junction at the attached locator")
    tagged_parts = list(native)[1:]
    clicked = lesion_marking(graph, tagged_parts)
    separated_view = Scene()
    separated_view.strand("tagged", tagged_parts, mod3="TEG-biotin",
                          label="Selected coded and biotinylated strand")
    separated_view.junction("tagged", "Propargyl-dG", "L-P5-azido locator arm",
                            "INFERRED — triazole junction at the attached locator")
    separated_view.strand("other", [role("complementary and background DNA")],
                          label="Other denatured strands")
    denature_conditions = graph.input("denature_capture_conditions", "Heat in TE and chill on ice",
                                      MaterialKind.CONDITION, source=SOURCE)
    single = graph.product("denatured_yeast_dna", "Denatured click-labelling preparation",
                           MaterialKind.MOLECULAR, state=separated_view, inferred=True)
    graph.react("denature_capture_input", "Heat-denature the purified DNA before bead capture",
                StepKind.THERMAL_TREATMENT,
                ((clicked, InputRole.TEMPLATE), (denature_conditions, InputRole.CONDITION)),
                (single,), source=SOURCE)
    tagged_view = Scene()
    tagged_view.strand("tagged", tagged_parts, mod3="TEG-biotin",
                       label="Representative bead-bound coded strand")
    tagged_view.junction("tagged", "Propargyl-dG", "L-P5-azido locator arm")
    streptavidin = graph.input("streptavidin_capture", "Dynabeads MyOne C1 and binding buffer",
                               MaterialKind.SELECTION, source=SOURCE)
    captured = graph.product("captured_yeast_dna", "Bead-associated coded DNA",
                             MaterialKind.MOLECULAR, state=tagged_view, inferred=True)
    unbound = graph.product("unbound_yeast_dna", "Removed capture fraction",
                            MaterialKind.WASTE)
    graph.react("capture_coded_dna", "Capture biotinylated DNA on streptavidin beads",
                StepKind.AFFINITY_CAPTURE,
                ((single, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (captured, unbound), source=SOURCE)
    graph.discard(unbound, "Excluded physical capture fraction; recovery remains unquantified.")
    wash = graph.input("bead_wash_buffer", "Source bead-washing buffer",
                       MaterialKind.SELECTION, source=SOURCE)
    washed = graph.product("washed_coded_dna", "Washed bead-associated coded DNA",
                           MaterialKind.MOLECULAR, state=tagged_view, inferred=True)
    capture_waste = graph.product("capture_wash_waste", "Removed capture washes",
                                  MaterialKind.WASTE)
    graph.react("wash_coded_dna", "Wash the captured DNA before phosphorylation",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (washed, capture_waste), source=SOURCE)
    graph.discard(capture_waste, "Removed bead washes.")
    pnk = graph.input("t4_pnk", "T4 polynucleotide kinase", MaterialKind.CATALYST, source=SOURCE)
    atp = graph.input("pnk_atp", "ATP phosphate donor", MaterialKind.MOLECULAR, source=SOURCE)
    pnk_buffer = graph.input("pnk_buffer", "T4 PNK buffer in the kinase resuspension",
                             MaterialKind.CONDITION, source=SOURCE)
    phosphorylated_view = Scene()
    phosphorylated_view.strand("tagged", tagged_parts, mod5="phosphate", mod3="TEG-biotin",
                                label="Representative phosphorylated coded strand")
    phosphorylated_view.junction("tagged", "Propargyl-dG", "L-P5-azido locator arm")
    phosphorylated_view.ligation_end("tagged", tagged_parts[0].name, kind="splinted",
                                     polarity="5-prime", owner="substrate",
                                     text="Genomic 5′ phosphate after T4 PNK")
    pnk_product = graph.product("pnk_reaction_product", "Phosphorylated bead-associated preparation",
                                MaterialKind.MOLECULAR, state=phosphorylated_view, inferred=True)
    graph.react("phosphorylate_coded_dna", "Phosphorylate the captured strand's 5′ end",
                StepKind.PHOSPHORYLATION,
                ((washed, InputRole.TEMPLATE), (pnk, InputRole.CATALYST),
                 (atp, InputRole.STRUCTURAL), (pnk_buffer, InputRole.CONDITION)),
                (pnk_product,), source=SOURCE)
    phosphorylated = graph.product("phosphorylated_bead_dna", "Washed bead-associated DNA after T4 PNK",
                                   MaterialKind.MOLECULAR, state=phosphorylated_view, inferred=True)
    pnk_waste = graph.product("pnk_wash_waste", "Removed post-phosphorylation washes", MaterialKind.WASTE)
    graph.react("wash_after_pnk", "Wash the phosphorylated preparation before L-P7 ligation",
                StepKind.CLEANUP, ((pnk_product, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (phosphorylated, pnk_waste), source=SOURCE)
    graph.discard(pnk_waste, "Removed post-phosphorylation bead washes.")
    adapter = graph.input("lp7_adapter", "Pre-annealed L-P7 and L-P7-c duplex",
                          MaterialKind.ADAPTER, state=lp7_adapter_scene(), source=SOURCE)
    ligase = graph.input("t4_ligase", "T4 DNA ligase", MaterialKind.CATALYST, source=SOURCE)
    ligation_buffer = graph.input("lp7_ligase_buffer", "T4 ligase buffer in the ligation resuspension",
                                  MaterialKind.CONDITION, source=SOURCE)
    peg = graph.input("lp7_peg", "PEG-4000 in the ligation resuspension", MaterialKind.CONDITION,
                     source=SOURCE)
    tween = graph.input("lp7_tween", "Tween-20 in the ligation resuspension", MaterialKind.CONDITION,
                       source=SOURCE)
    ligated = graph.product("bead_ligation", "Bead-associated ligation products", MaterialKind.MOLECULAR,
                            state=lp7_adapter_scene(tagged_parts=tagged_parts),
                            inferred=True, source=SOURCE)
    graph.react("attach_lp7", "Ligate the L-P7 adaptor to bead-associated DNA", StepKind.LIGATION,
                ((phosphorylated, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (ligation_buffer, InputRole.CONDITION),
                 (peg, InputRole.CONDITION), (tween, InputRole.CONDITION)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    "splinted", phosphorylated.state, adapter.state,
                    statement="Figure S7 locates the L-P7 attachment at the phosphorylated genomic 5′ end. "
                              "Table S1 supports the L-P7 3′ hydroxyl and the adjacent randomizing splint arm. "
                              "The occupied genomic bases and splint member remain unassigned."), source=SOURCE)
    washed_ligated = graph.product("washed_ligated_dna", "Washed bead-associated ligation product",
                                   MaterialKind.MOLECULAR, state=ligated.state, inferred=True)
    ligation_waste = graph.product("ligation_wash_waste", "Removed post-ligation washes", MaterialKind.WASTE)
    graph.react("wash_after_lp7", "Wash the L-P7 ligation preparation twice",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (washed_ligated, ligation_waste), source=SOURCE)
    graph.discard(ligation_waste, "Removed post-ligation washes stay outside the sequencing library.")
    heat = graph.input("release_conditions", "Resuspend in water and heat at 95 °C",
                       MaterialKind.CONDITION, source=SOURCE)
    hot_suspension = graph.product("heated_ligation_suspension",
                                   "Heated suspension containing released strands and beads",
                                   MaterialKind.MOLECULAR)
    graph.react("heat_ligated_beads", "Heat the washed ligation beads in water",
                StepKind.THERMAL_TREATMENT,
                ((washed_ligated, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (hot_suspension,), source=SOURCE)
    magnet = graph.input("release_magnet", "Magnetic rack for immediate bead pelleting",
                         MaterialKind.SELECTION, source=SOURCE)
    template = graph.product("released_strand", "Yeast supernatant after bead release",
                             MaterialKind.MOLECULAR, state=native_view, inferred=True, source=SOURCE)
    residual = graph.product("bead_residual", "Separated bead-associated remainder",
                             MaterialKind.MOLECULAR)
    graph.react("collect_library", "Pellet the beads and transfer the single-stranded library supernatant",
                StepKind.CLEANUP, ((hot_suspension, InputRole.TEMPLATE), (magnet, InputRole.SELECTION)),
                (template, residual), source=SOURCE)
    graph.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                                 "Bead-associated material stays outside the library."))
    p5_uni = Construct([Segment("P5-uni outer arm", il.TRUSEQ_P5_FULL),
                        Segment("P5-uni 3′ arm", P5_UNI_SUFFIX)], name="P5-uni")
    released_dna = Construct(template.state.strands["released"].segs,
                             name="Recovered coded single strand")
    first_copy = PrimerExtension(
        released_dna, p5_uni, len(P5_UNI_SUFFIX),
        "P5-uni pairs across the first eight code bases and the propargyl-dG. "
        "This view checks base contacts, with the triazole on the parent strand.", template_mod3="TEG-biotin")
    p7_index = Construct([
        Segment("P7 cap", il.P7),
        Segment("Sample index", "N" * 6, placeholder=True,
                feature=P7_INDEX_FEATURE),
        Segment("L-P7 arm", il.TRUSEQ_READ2),
    ], name="P7-index family")
    second_copy = PrimerExtension(
        first_copy.product("Vent first copy"), p7_index, len(il.TRUSEQ_READ2),
        "P7-index anneals to the copied L-P7 arm. Its chosen six-base index stays outside the contact.")
    indexed_copy = Construct(complement_segments(second_copy.product().segments))
    if indexed_copy.top().upper() != indexed.top().upper():
        raise ValueError("The Vent products do not reconstruct the selected indexed duplex")
    p5_first = graph.input("p5_first", "P5-uni", MaterialKind.OLIGO, state=p5_uni)
    p7_first = graph.input("p7_first", "One Table S1 P7-01, P7-02 or P7-03 primer", MaterialKind.OLIGO,
                           state=p7_index)
    vent = graph.input("vent_exo", "Vent exo− polymerase", MaterialKind.CATALYST)
    indexing_buffer_source = SOURCE + ", pp. S6–S7, yeast genomic DNA indexing"
    indexing_buffer = graph.input("indexing_buffer", "1× ThermoPol buffer",
                                  MaterialKind.CONDITION, source=indexing_buffer_source)
    index_program = graph.input("index_pcr_program", "Source five-cycle Vent indexing program",
                                MaterialKind.CONDITION, source=indexing_buffer_source)
    graph.declare_reviewed_scope((indexing_buffer.id, index_program.id), indexing_buffer_source)
    raw = graph.product("indexed_pcr", "Index PCR product before SPRIselect", MaterialKind.MOLECULAR,
                        state=indexed, inferred=True)
    graph.react("index_pcr", "INFERRED — index the released single strand in five cycles", StepKind.PCR,
                ((template, InputRole.TEMPLATE), (p5_first, InputRole.STRUCTURAL),
                 (p7_first, InputRole.STRUCTURAL), (vent, InputRole.CATALYST),
                 (indexing_buffer, InputRole.CONDITION), (index_program, InputRole.CONDITION)), (raw,),
                geometry=StrandPCRGeometry(
                    template.state,
                    (PCRStrandContact("released", p5_first.id, p5_uni, len(P5_UNI_SUFFIX)),),
                    first_copy.statement + " P7 indexes a Vent-derived copy. Intact products, the "
                    "chosen index and full population occupancy remain open.",
                ))
    graph.annotate(DetailView(raw.id, "INFERRED — P7-index on the Vent copy",
                              second_copy.statement, state=second_copy.rows()))
    graph.annotate(SourceDiscrepancy(
        "index_pcr", "The yeast preparation uses two oligo names in its source records",
        (SourceClaim("Published Supporting Information, yeast genomic DNA methods and Table S1",
                     "The method names biotin-modified L-P5-azido in a sentence that also mentions L19-azido. "
                     "Table S1 prints the biotinylated L-P5 order."),
         SourceClaim("GEO GSM3061026 extraction metadata", "L19-azido.")),
        "Use the printed biotinylated L-P5 order for the reference molecule.",
        "That order supplies the affinity handle required by the reported streptavidin capture.",
        "The exact oligo assigned to replicate 2 remains open."))
    beads = graph.input("spriselect", "SPRIselect beads", MaterialKind.CONDITION, source=SOURCE)
    purified = graph.product("purified_indexed", "Purified indexing PCR product", MaterialKind.MOLECULAR,
                             state=indexed, inferred=True)
    waste = graph.product("cleanup_waste", "Discarded cleanup fractions", MaterialKind.WASTE)
    graph.react("index_cleanup", "INFERRED — purify the indexing PCR product", StepKind.CLEANUP,
                ((raw, InputRole.TEMPLATE), (beads, InputRole.CONDITION)), (purified, waste))
    graph.discard(waste, "The selected PCR uses the cleaned library eluate.")
    p5 = graph.input("p5_second", "Pr-P5-2nd", MaterialKind.OLIGO,
                     state=Construct([Segment("Pr-P5-2nd", P5_SECOND)]), source=SOURCE)
    p7 = graph.input("p7_second", "Pr-P7-2nd", MaterialKind.OLIGO,
                     state=Construct([Segment("Pr-P7-2nd", P7_SECOND)]), source=SOURCE)
    enzyme = graph.input("q5", "Q5 polymerase", MaterialKind.CATALYST, source=SOURCE)
    product = graph.product("amplified", "Amplified indexed yeast library family", MaterialKind.MOLECULAR,
                            state=indexed, inferred=True)
    reference = PCRGeometry.exact(purified.state,
                                 PCRPrimer("Pr-P5-2nd", P5_SECOND, anneal_nt=len(P5_SECOND)),
                                 PCRPrimer("Pr-P7-2nd", P7_SECOND, anneal_nt=len(P7_SECOND)),
                                 statement="Table S1 places both short second primers at the outer ends of the indexing primers. "
                                           "The three printed index members lie outside both footprints.")
    graph.annotate(DetailView(purified.id, "INFERRED — Q5 contacts on the representative indexed duplex",
                              reference.statement, state=reference.rows()))
    graph.react("second_pcr", "INFERRED — amplify the indexed duplex with the short Table S1 primers", StepKind.PCR,
                ((purified, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)), (product,),
                geometry=reference)
    final_beads = graph.input("final_beads", "SPRIselect cleanup after Q5 PCR", MaterialKind.SELECTION)
    recovered_library = graph.product("recovered_library", "Purified indexed yeast library",
                                      MaterialKind.LIBRARY, state=indexed, inferred=True)
    final_waste = graph.product("final_waste", "Discarded cleanup fractions", MaterialKind.WASTE)
    graph.react("final_cleanup", "Purify after Q5 amplification", StepKind.CLEANUP,
                ((product, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)),
                (recovered_library, final_waste))
    graph.discard(final_waste, "Discarded fractions after the reported SPRIselect cleanup.")
    qc_input = graph.product("size_qc_aliquot", "Aliquot of recovered DNA for TapeStation size QC",
                             MaterialKind.QC, state=indexed, inferred=True)
    final = graph.product("final_library", "Purified indexed yeast library retained for MiSeq",
                          MaterialKind.LIBRARY, state=indexed, inferred=True)
    graph.react("allocate_size_qc", "Separate the analytical aliquot from the retained library",
                StepKind.SPLIT, ((recovered_library, InputRole.TEMPLATE),), (qc_input, final))
    tape = graph.input("tapestation", "Agilent 2200 TapeStation with High Sensitivity D1000 ScreenTape",
                       MaterialKind.CONDITION)
    qc_sample = graph.product("size_qc", "TapeStation analytical material", MaterialKind.QC)
    qc_result = graph.product("size_assessment", "Recorded library size assessment", MaterialKind.CONDITION)
    graph.react("measure_size", "Verify library size on TapeStation", StepKind.GENERIC,
                ((qc_input, InputRole.TEMPLATE), (tape, InputRole.CONDITION)), (qc_sample, qc_result),
                changes_molecule=False)
    graph.mark_terminal(Terminal(qc_sample.id, Disposition.QC, "Analytical material outside the loaded library."))
    miseq = graph.input("miseq_flow_cell", "Illumina MiSeq flow cell", MaterialKind.CONDITION)
    loaded = graph.product("loaded_yeast_library", "Indexed library loaded onto MiSeq",
                           MaterialKind.LIBRARY, state=final.state, inferred=True)
    graph.react("load_miseq", "Load retained library onto MiSeq after size verification",
                StepKind.GENERIC, ((final, InputRole.TEMPLATE), (miseq, InputRole.CONDITION),
                                   (qc_result, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=SOURCE)
    graph.annotate(SourceDiscrepancy(
        loaded.id, "The yeast recipe and archive report different read lengths",
        (SourceClaim("Published Supporting Information, yeast library sequencing", "MiSeq single-end 150"),
         SourceClaim("GSM3061026, linked SRR6879696", "One fixed 151-base stored read")),
        "Use the published 150-base recipe and report the archive length separately.",
        "The original archive records zero variation in stored read length.",
        "The reason for the difference and the exact instrument mask remain open.",
        slot=AnnotationSlot.AFTER_WORKFLOW,
    ))
    graph.sequence(loaded, SequencingPlan(library=indexed, primers=(sp.TRUSEQ["R1"], sp.TRUSEQ["I1"]),
                                        acquired_roles=("Read 1",), read_lengths={"Read 1": 150},
                                        unassigned_roles=("Index 1 (i7)",),
                                        read_uses={"Read 1": "extract_then_include"},
                                        deposited_reads=(DepositedReadLayout('SRR6879696', (('Read 1', 151),),
                                                                             'https://www.ncbi.nlm.nih.gov/sra/SRR6879696'),),
                                        limitation="Published yeast Methods report MiSeq single-end 150 "
                                                   "with the locator in the first eight cycles. GEO replicate "
                                                   "GSM3061026 links to single-end MiSeq run SRR6879696, "
                                                   "which stores one fixed 151-base read per spot. "
                                                   "Its processing trims eight 5′ bases before alignment. "
                                                   "Physical sequencing oligo, per-replicate index and exact "
                                                   "run mask remain open."))
    graph.declare_reviewed_scope(("clicked_yeast_dna", "denature_capture_conditions", "denature_capture_input",
                                  "streptavidin_capture", "capture_coded_dna", "bead_wash_buffer",
                                  "wash_coded_dna", "t4_pnk", "pnk_atp", pnk_buffer.id, "phosphorylate_coded_dna",
                                  "wash_after_pnk", "phosphorylated_bead_dna", "lp7_adapter", "t4_ligase", ligation_buffer.id, peg.id, tween.id, "attach_lp7",
                                  "wash_after_lp7", "release_conditions", "heat_ligated_beads",
                                  "release_magnet", "collect_library", "released_strand",
                                  "p5_first", "p7_first", "vent_exo", "index_pcr",
                                  "spriselect", "index_cleanup", "p5_second", "p7_second",
                                  "q5", "second_pcr", "final_beads", "final_cleanup",
                                  "allocate_size_qc", "tapestation", "measure_size", "final_library",
                                  "miseq_flow_cell", "load_miseq", "loaded_yeast_library"), SOURCE)
    graph.add_source_item(SourceItem("library_completion", "Defining publication full-text coverage",
                                     "The checked supporting information includes the yeast library procedure and Table S1. "
                                     "The Academia.edu record displays a copy of that supporting information. "
                                     "The article body remains unread. Exact kit revision, primer stock and selected "
                                     "index stay open assignments on the conditional reference."))
    graph.cover_source_item(SourceCoverage(
        "library_completion", "not applicable",
        reason="Reviewed 2026-12-20: the published JACS article body (user_click_code_seq_ja8b03715.pdf; "
               "Labeling and Amplifying 8-oxoG, yeast genome paragraph, Figure 1) and the publisher "
               "Supporting Information (user_click_code_ja8b03715_si_001.pdf; Experimental section and "
               "Table S1) were read. The article delegates the library procedure to the SI, states MiSeq "
               "sequencing and agrees with the modelled route; every Table S1 oligo matches the copy "
               "previously used. The drawn index is the printed P7-01/02/03 whitelist; the member used per "
               "replicate is not reported. The Roche extraction kit is modelled from its version 09 guide."))
    return graph


def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, SourceRead, assemble_page, deposited_read_layouts
    graph = protocol_graph().require_publishable()
    library = graph.materials["final_library"].state
    read1 = sp.TRUSEQ["R1"]
    contact = sp.locate(library, read1)
    if contact is None or not contact.reads.startswith(P5_UNI_SUFFIX[:-1]):
        raise ValueError("The reference Read 1 contact must lead into the eight locator bases")
    index1 = sp.TRUSEQ["I1"]
    index_contact = sp.locate(library, index1, min_anneal=len(index1.seq))
    if index_contact is None or index_contact.reads_from != "P7 index":
        raise ValueError("The reference index contact must lead into the published P7 index interval")
    plan = graph.sequencing["loaded_yeast_library"]
    locator, = sp.feature_spans(library, (read1,), plan.read_lengths)
    readout = SequencingReadout(
        "loaded_yeast_library",
        caption="INFERRED — yeast click-code-seq library with TruSeq Read 1 and Index 1 contacts",
        note="The drawn library is the yeast genomic DNA preparation. Its oligos are printed in Table S1; "
             "the reaction order between them is inferred where noted. The printed P7 index is one of "
             "three members, and the source does not report an index read.",
        reads=(SourceRead("Read 1", 150,
                          f"Locator at bases {locator.cycles}, followed by the lesion-adjacent genomic "
                          "sequence. After trimming the locator, the mapped strand-facing end identifies "
                          "the lesion coordinate.", "extract_then_include"),),
        after_html=deposited_read_layouts(plan),
    )
    return assemble_page(graph, (
        head("Click-code-seq"),
        '<main class="wrap" data-protocol-complete="true">'
        '<h1>Click-code-seq</h1>',
        info('<a href="https://doi.org/10.1021/jacs.8b03715">Wu, McKeague and Sturla (2018)</a>. '
             'Fpg and APE1 excise 8-oxoG and leave a one-nucleotide gap. A 3′-propargyl dGTP fills '
             'the gap, and copper-catalysed click chemistry joins an azide-bearing locator code to '
             'that end. Sequencing from the locator marks each lesion position in the yeast genome.'),
        '<p class="research-notes"><a href="01_click-code-seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From the coded yeast lesion to the sequencing library</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True),
        readout,
        '<details><summary>Indexing and amplification primer contacts, source records</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        info(plan.limitation),
        info("Source: " + SOURCE + "."),
        '</details></main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    lp7_adapter_scene()
    check("Q5 library PCR consumes the purified indexing product", graph.steps["second_pcr"].inputs[0].material,
          "purified_indexed")
    check("MiSeq uses the purified Q5 product", graph.terminals["loaded_yeast_library"].disposition,
          Disposition.SEQUENCING)
    ligated = graph.materials["bead_ligation"].state.strands["long"].segs
    released = graph.materials["released_strand"].state.strands["released"].segs
    check("The same five-base genomic contact window follows the ligated strand into release",
          (ligated[2:], len(released[1])), (released[1:], LP7_RANDOM_NT))
    check("Publishable page carries the completion marker", "data-protocol-complete=\"true\"" in render_page(), True)
    check.report()
