"""Protocol-owned source, oligos, molecular workflow and reaction graph."""
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from dumbbell import Dumbbell
from restriction import RestrictionEnzyme
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role
from topology import HairpinTopology
import seqprimers as sp
import illumina as il

BLESS_PROXIMAL = "TACTACCTCGAGAGTTACGCTAGGGATAACAGGGTAATATAGTTTTTTTCTATATTACCCTGTTATCCCTAGCGTAACTCTCGAGGTAGTA"

BLESS_DISTAL = "CGTCGTCTCGAGAGTTACGCTAGGGATAACAGGGTAATATAGTTTTTTTCTATATTACCCTGTTATCCCTAGCGTAACTCTCGAGACGACG"

BLESS_PCR_PROXIMAL = "CCCTAGCGTAACTCTCGAGGTAGTA"

BLESS_PCR_DISTAL = "CTAGCGTAACTCTCGAGACGACG"

XHOI = RestrictionEnzyme("XhoI", "CTCGAG", 1, 5)


def retained_tag(primer):
    site = primer.index(XHOI.site)
    return primer[site + XHOI.top_cut:]


BLESS_PROXIMAL_READ_TAG = retained_tag(BLESS_PCR_PROXIMAL)
BLESS_DISTAL_READ_TAG = retained_tag(BLESS_PCR_DISTAL)
INSERT_AMPLICON = Construct([
    Segment("Primer 1-derived end", BLESS_PCR_PROXIMAL),
    role("yeast genomic insert"),
    Segment("Opposite primer 2-derived end", revcomp(BLESS_PCR_DISTAL)),
], name="Representative proximal-to-distal insert-PCR product")


def trimmed_insert():
    """Show the terminal XhoI cuts on a representative PCR product."""
    proximal_pair = BLESS_PROXIMAL_READ_TAG[len(XHOI.overhang):]
    distal_pair = BLESS_DISTAL_READ_TAG[len(XHOI.overhang):]
    insert = "X" * 24
    sc = Scene()
    sc.strand("top", [
        Segment("proximal cohesive end", XHOI.overhang),
        Segment("proximal duplex end", proximal_pair),
        Segment("yeast genomic insert", insert, placeholder=True),
        Segment("distal duplex end", revcomp(distal_pair)),
    ], mod5="P", label="Representative XhoI-trimmed insert")
    sc.anneal("bottom", [
        Segment("distal cohesive end", XHOI.overhang),
        Segment("distal complementary end", distal_pair),
        Segment("opposite genomic insert", insert.lower(), placeholder=True),
        Segment("proximal complementary end", revcomp(proximal_pair)),
    ], to="top", pair=("proximal complementary end", "proximal duplex end"),
       mod5="P", label="Opposite strand")
    sc.overhang("top", "proximal cohesive end", polarity=XHOI.end)
    sc.overhang("bottom", "distal cohesive end", polarity=XHOI.end)
    return sc

TITLE = 'i-BLESS — immobilized Breaks Labeling, Enrichment on Streptavidin and Sequencing'
NOTES = '01_i_bless.html'
SOURCE = 'Biernacka et al., Communications Biology (2018); <a href="https://doi.org/10.1038/s42003-018-0165-9">doi:10.1038/s42003-018-0165-9</a>.'
SUMMARY = ("In-bead ligation marks each captured native break with the proximal hairpin. "
           "Later fragmentation creates the opposite end for the distinct distal hairpin.")
CAVEAT = ("The September 2016 Rubicon guide prints full single- and dual-indexed "
          "libraries in Figures 9 and 14. They share the terminal P5 and P7 sequences "
          "and both TruSeq read arms. The single-index example has a fixed AGGCGAAG "
          "at the P5-side position. That position varies with i5 in the dual-index recipe. "
          "The study does not identify which kit stock, i7 sequence or index cycles were used.")
FINAL_CAPTION = "Inferred common endpoint of the named ThruPLEX DNA-seq family, shown with the proximal tag on the P5 side."
READ_LENGTHS = {'Read 1': 75, 'Read 2': 75}
ACQUIRED_ROLES = tuple(READ_LENGTHS)
READ_SPECS = (
    sp.read_spec('Read 1', 75, 'One tagged end and adjacent yeast DNA', 'extract_then_include'),
    sp.read_spec('Read 2', 75, 'Opposite tagged end and adjacent yeast DNA', 'extract_then_include'),
)
SEQUENCING_ENDING = (
    "iSeq removes proximal and distal tags, selects the proximal-tagged reads for "
    "break-end mapping, and uses its quality report to choose downstream tail clipping."
)
SEQUENCING_UNAVAILABLE = (
    "The contacts follow the printed TruSeq-compatible arms. Either tag can face "
    "either read in the selected molecules. The study does not report its ThruPLEX "
    "index member or index-read cycles."
)

# QAM-108-003 Figures 9 and 14 print these constant arms on a 5′→3′ library
# strand. The post-repair tag windows follow the published i-BLESS read motifs.
RETAINED_INSERT = (
    Segment("Proximal BLESS tag", BLESS_PROXIMAL_READ_TAG, "r1", inferred=True),
    Segment("Yeast genomic insert", "X" * 76, placeholder=True),
    Segment("Distal BLESS tag complement", revcomp(BLESS_DISTAL_READ_TAG), "r2", inferred=True),
)
FINAL_LIBRARY = Construct((
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("P5-side eight-base slot", "N" * 8, placeholder=True,
            note="Fixed AGGCGAAG in Figure 9; variable i5 in the dual-index Figure 14."),
    Segment("TruSeq Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True),
    *RETAINED_INSERT,
    Segment("TruSeq Read 2 arm complement", revcomp(il.TRUSEQ_READ2), "r2", inferred=True),
    Segment("Eight-base i7 complement", "N" * 8, placeholder=True,
            feature=feature("ibless.i7", "sample_index", "unknown")),
    Segment("P7 complement", revcomp(il.P7), "p7", inferred=True),
), name="Shared i-BLESS library architecture")
SEQ_PRIMERS = tuple(sp.TRUSEQ[role] for role in ("R1", "R2", "I1"))
# Takara's ThruPLEX index-primer FAQ (2023 update; Rubicon kit family) prints both
# indexing oligos as P5/P7 + eight variable index bases + the full TruSeq read arm,
# with three 3'-terminal phosphorothioates. The 2016 guide figures print the same
# finished arms. The study's index member is not identified, so the eight index
# positions stay variable. Standard vendor chemistry: inferred, kit named.
THRUPLEX_I5_PRIMER = Construct((
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("i5 / fixed P5-side index slot", "N" * 8, "cbc", placeholder=True, inferred=True),
    Segment("TruSeq Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True),
), name="ThruPLEX i5-side indexing primer family (3′ T*C*T phosphorothioates)")
THRUPLEX_I7_PRIMER = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("i7 index", "N" * 8, "cbc", placeholder=True, inferred=True),
    Segment("TruSeq Read 2 arm", il.TRUSEQ_READ2, "r2", inferred=True),
), name="ThruPLEX i7 indexing primer family (3′ T*C*T phosphorothioates)")
# Only the 3'-terminal primer-annealing window of each opened stem-loop is drawn:
# Takara/Rubicon do not print the stem-loop adapter body or its cleavage positions.
OPEN_ANNEAL_NT = 18
OPENED_TEMPLATE = Construct((
    Segment("Opened stem-loop end: TruSeq Read 1 arm 3′ window", il.TRUSEQ_READ1[-OPEN_ANNEAL_NT:], "r1", inferred=True),
    *RETAINED_INSERT,
    Segment("Opened stem-loop end: TruSeq Read 2 arm 3′ window (complement)",
            revcomp(il.TRUSEQ_READ2[-OPEN_ANNEAL_NT:]), "r2", inferred=True),
), name="INFERRED — opened adapter-bearing tagged duplex (primer windows only)")

def oligos():
    return (f'proximal hairpin — 5′-/5Phos/{BLESS_PROXIMAL[:45]}/iBiodT/{BLESS_PROXIMAL[46:]}-3′', f'distal hairpin — 5′-/5Phos/{BLESS_DISTAL}-3′', f'proximal PCR primer — 5′-{BLESS_PCR_PROXIMAL}-3′', f'distal PCR primer — 5′-{BLESS_PCR_DISTAL}-3′')


def proximal_path(label):
    """Show the covalent path across the selected sealed hairpin junctions."""
    forward = Segment("Native genomic strand toward break", "X" * 24, placeholder=True)
    return_path = Segment("Opposite native genomic strand", revcomp(forward.top), placeholder=True)
    biotin = Segment("Internal biotin-dT", BLESS_PROXIMAL[45], note="Printed [BtndT]")
    left = Segment("Proximal hairpin before biotin", BLESS_PROXIMAL[:45])
    right = Segment("Proximal hairpin after biotin", BLESS_PROXIMAL[46:])
    scene = Scene()
    scene.strand("proximal_path", [forward, left, biotin, right, return_path], label=label)
    scene.junction("proximal_path", forward.name, left.name, "Native-break junction")
    scene.junction("proximal_path", right.name, return_path.name, "Opposite native-break junction")
    scene.note("proximal_path", "Covalent path through the selected hairpin. The two genomic "
               "intervals are opposite strands of one duplex. Folded stem is shown separately.")
    return scene


def protocol_graph():
    source = SOURCE
    graph = ProtocolGraph(TITLE, authority=source)
    sample = graph.input("sample", "yeast cells",
                         MaterialKind.BIOLOGICAL,
                         state=molecule("DSB-bearing sample", (role("genomic DNA with native DSBs"),)),
                         primary=True)
    current = sample
    deproteinization = graph.input("deproteinization_condition",
                                   "Reducta agarose bead emulsion, lyticase spheroplasting, sarkosyl/EDTA wash and overnight 50 °C proteinase K",
                                   MaterialKind.CONDITION)
    protected = graph.product("protected_dna", "agarose-protected deproteinated yeast DNA",
                              MaterialKind.MOLECULAR, state=sample.state)
    graph.react("immobilize", "Immobilize and deproteinate cells in agarose beads",
                StepKind.DEPROTEINIZATION,
                ((sample, InputRole.TEMPLATE),
                 (deproteinization, InputRole.CONDITION)), (protected,))
    current = protected
    repair = graph.input("proximal_repair", "Quick Blunting Kit (NEB), 2 h in beads",
                         MaterialKind.CATALYST)
    blunt_end = Scene.duplex([Segment("Native break-adjacent duplex", "X" * 24,
                                       placeholder=True)],
                              label="Selected blunt native break; genomic 5′ chemistry unassigned")
    repaired = graph.product("repaired_breaks", "blunted native breaks",
                             MaterialKind.MOLECULAR, state=blunt_end)
    graph.react("repair_breaks", "Blunt native breaks in beads (Quick Blunting Kit)",
                StepKind.END_REPAIR,
                ((current, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,))
    proximal = graph.input("proximal_adapter", "biotinylated proximal hairpin",
                           MaterialKind.ADAPTER, state=Construct([Segment("published proximal hairpin", BLESS_PROXIMAL)]), source="Supplementary Table 4; 5′ phosphate and internal biotin-dT shown in oligo list")
    proximal_ligase = graph.input("proximal_ligase", "T4 DNA ligase with 100 nM proximal adapter, up to 2 days at 16 °C",
                                  MaterialKind.CATALYST)
    labelled = graph.product("proximal_labelled", "proximal-hairpin-labelled native breaks",
                             MaterialKind.MOLECULAR,
                             state=proximal_path("Selected sealed native-break hairpin"))
    graph.react("ligate_proximal", "Ligate the proximal hairpin in situ",
                StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (proximal, InputRole.STRUCTURAL),
                 (proximal_ligase, InputRole.CATALYST)), (labelled,),
                geometry=reported_adapter_end(
                    "BLESS proximal hairpin", kind="blunt", body_sequence=BLESS_PROXIMAL,
                    substrate_scenes=(repaired.state,),
                    statement="Methods: in-bead DNA-end blunting with Quick Blunting Kit precedes proximal-adapter ligation; the adapter carries a printed 5′ phosphate. Methods name blunting only for this step (phosphorylation is named for the distal step)."))
    sonication = graph.input("sonication", "Covaris S220 sonication", MaterialKind.CONDITION)
    first = graph.product("initial_sonicated", "initially sonicated encapsulated DNA", MaterialKind.MOLECULAR, state=labelled.state)
    graph.react("initial_sonication", "Initially sonicate encapsulated DNA", StepKind.FRAGMENTATION,
                ((labelled, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)), (first,))
    recovery = graph.input("agarose_recovery", "Zymoclean Large Fragment DNA Recovery Kit", MaterialKind.CONDITION)
    extracted = graph.product("recovered_dna", "DNA recovered from agarose", MaterialKind.MOLECULAR, state=first.state)
    graph.react("recover_dna", "Recover total DNA from agarose", StepKind.EXTRACTION,
                ((first, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (extracted,))
    fragments = graph.product("fragments", "proximal-labelled fragments after second sonication (~400 bp)",
                              MaterialKind.MOLECULAR,
                              state=proximal_path("Retained proximal hairpin and new distal ends"))
    graph.react("fragment", "Sonicate recovered DNA again to about 400 bp", StepKind.FRAGMENTATION,
                ((extracted, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)), (fragments,))
    streptavidin = graph.input("streptavidin", "streptavidin beads (Invitrogen)",
                               MaterialKind.SELECTION)
    captured = graph.product("captured", "captured proximal-labelled break fragments",
                             MaterialKind.MOLECULAR, state=fragments.state)
    rejected = graph.product("uncaptured", "unlabelled genomic fragments", MaterialKind.WASTE)
    graph.react("capture", "Capture proximal-labelled molecules on streptavidin",
                StepKind.AFFINITY_CAPTURE,
                ((fragments, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (captured, rejected))
    graph.discard(rejected, "does not retain the biotinylated native-break adapter")
    distal_repair = graph.input("distal_repair", "Quick Blunting Kit (NEB) blunting and phosphorylation",
                                MaterialKind.CATALYST)
    distal_ready = graph.product("distal_ready", "blunt captured distal fragment ends",
                                 MaterialKind.MOLECULAR, state=captured.state)
    graph.react("repair_distal", "Blunt and phosphorylate the fragmentation-created distal end",
                StepKind.END_REPAIR,
                ((captured, InputRole.TEMPLATE), (distal_repair, InputRole.CATALYST)),
                (distal_ready,))
    distal = graph.input("distal_adapter", "distinct distal hairpin",
                         MaterialKind.ADAPTER, state=Construct([Segment("published distal hairpin", BLESS_DISTAL)]), source="Supplementary Table 4; 5′ phosphate shown in oligo list")
    distal_ligase = graph.input("distal_ligase", "distal-adapter DNA ligase (enzyme not named in Methods)",
                                MaterialKind.CATALYST)
    dual = graph.product("dual", "dual-hairpin break fragments", MaterialKind.MOLECULAR,
                         state=Dumbbell(
                             Construct([Segment("Break-to-fragmentation genomic duplex",
                                                "X" * 24, placeholder=True)]),
                             BLESS_PROXIMAL, BLESS_DISTAL,
                             name="Selected circular i-BLESS capture molecule",
                             insert_overhang="", adapter_overhang="",
                             left_stem_length=STEM_NT, right_stem_length=STEM_NT,
                         ))
    graph.react("ligate_distal", "Ligate the distinct distal hairpin",
                StepKind.LIGATION,
                ((distal_ready, InputRole.TEMPLATE), (distal, InputRole.STRUCTURAL),
                 (distal_ligase, InputRole.CATALYST)), (dual,),
                geometry=reported_adapter_end(
                    "BLESS distal hairpin", kind="blunt", body_sequence=BLESS_DISTAL,
                    substrate_scenes=(distal_ready.state,),
                    statement="Methods: captured fragments are blunted and phosphorylated with Quick Blunting Kit (NEB), then ligated to the 5′-phosphorylated distal adapter."))
    iscei = graph.input("iscei", "I-SceI (NEB)", MaterialKind.CATALYST)
    # The Table 4 adapter intervals between each genomic junction and the
    # I-SceI recognition motif are retained regardless of the precise cut span.
    iscei_motif = "TAGGGATAACAGGGTAAT"
    proximal_arm = BLESS_PROXIMAL.split(iscei_motif, 1)[0]
    distal_arm = BLESS_DISTAL.split(iscei_motif, 1)[0]
    released_state = Scene.duplex([
        Segment("Retained proximal duplex stem", revcomp(proximal_arm)),
        Segment("Native genomic interval", "N" * 24, placeholder=True),
        Segment("Retained distal duplex stem", distal_arm),
    ], label="INFERRED — retained stem intervals after I-SceI opening")
    released_state.note("top", "Local stem intervals only. Outer cleavage products and full retained ends remain unresolved.")
    released = graph.product("released", "linearized dual-tag break inserts",
                             MaterialKind.MOLECULAR, state=released_state, inferred=True)
    graph.react("linearize", "Linearize the captured hairpin product with I-SceI",
                StepKind.DIGESTION,
                ((dual, InputRole.TEMPLATE), (iscei, InputRole.CATALYST)), (released,))
    insert_fwd = graph.input("insert_forward", "published PCR primer 1", MaterialKind.OLIGO,
                             state=Construct([Segment("PCR primer 1", BLESS_PCR_PROXIMAL)]))
    insert_rev = graph.input("insert_reverse", "published PCR primer 2", MaterialKind.OLIGO,
                             state=Construct([Segment("PCR primer 2", BLESS_PCR_DISTAL)]))
    insert_pol = graph.input("insert_polymerase", "Insert-PCR polymerase (not named in i-BLESS Methods; original BLESS used Phusion, NEB)", MaterialKind.CATALYST)
    amplicon = graph.product("insert_amplicon", "amplified BLESS-tagged insert", MaterialKind.MOLECULAR, state=INSERT_AMPLICON)
    graph.react("insert_pcr", "PCR-amplify I-SceI-linearized inserts before XhoI", StepKind.PCR,
                ((released, InputRole.TEMPLATE), (insert_fwd, InputRole.STRUCTURAL),
                 (insert_rev, InputRole.STRUCTURAL), (insert_pol, InputRole.CATALYST)), (amplicon,),
                geometry=StrandPCRGeometry(released.state, (
                    PCRStrandContact("bottom", insert_fwd.id, insert_fwd.state, len(proximal_arm)),
                    PCRStrandContact("top", insert_rev.id, insert_rev.state, len(distal_arm)),
                ), "Supplementary Table 4 assigns both primer orders and hairpins. "
                   "The paired windows stop before the I-SceI recognition motifs. "
                   "The complete natural end spans and earlier junction occupancy remain unresolved."))
    cleanup = graph.input("insert_cleanup", "PCR-product purification (method not named in i-BLESS Methods; original BLESS gel-purified)", MaterialKind.CONDITION)
    clean = graph.product("purified_insert", "purified insert-PCR product", MaterialKind.MOLECULAR, state=amplicon.state)
    cleanup_other = graph.product("insert_cleanup_other", "uncharacterized material separated during PCR-product purification", MaterialKind.MOLECULAR)
    graph.react("purify_insert", "Purify insert PCR products", StepKind.CLEANUP,
                ((amplicon, InputRole.TEMPLATE), (cleanup, InputRole.CONDITION)), (clean, cleanup_other))
    graph.mark_terminal(Terminal(cleanup_other.id, Disposition.UNRESOLVED, "Source names purified PCR product; removed fraction composition and handling remain unassigned."))
    xhoi = graph.input("xhoi", "XhoI (NEB)", MaterialKind.CATALYST)
    trimmed = graph.product("trimmed", "XhoI-treated tagged inserts", MaterialKind.MOLECULAR,
                            state=trimmed_insert())
    graph.react("trim_tags", "XhoI-digest purified PCR products", StepKind.DIGESTION,
                ((clean, InputRole.TEMPLATE), (xhoi, InputRole.CATALYST)), (trimmed,))
    kit_repair = graph.input("kit_repair_reagent", "ThruPLEX Template Preparation reagent reference", MaterialKind.CATALYST, inferred=True)
    repair_view = Scene.duplex(
        RETAINED_INSERT,
        on="Yeast genomic insert",
        label="Inferred blunt tagged duplex retaining the published read motifs",
    )
    kit_ready = graph.product("kit_ready", "Blunt duplex carrying both BLESS tags",
                              MaterialKind.MOLECULAR, state=repair_view, inferred=True)
    graph.react("kit_repair", "Repair the XhoI ends for blunt ThruPLEX ligation", StepKind.END_REPAIR,
                ((trimmed, InputRole.TEMPLATE), (kit_repair, InputRole.CATALYST)), (kit_ready,),
                reason="The guide specifies blunt kit input and iSeq removes both full tag "
                       "motifs. Their preservation is compatible with filling the cohesive ends. "
                       "The individual end-repair enzymes remain unassigned.")
    left_stem = Segment("Proximal stem excerpt", "XXXX", placeholder=True)
    right_stem = Segment("Distal stem excerpt", "XXXX", placeholder=True)
    stock_view = Scene.duplex([left_stem], label="Guide reference: blunt stem-loop adapter end",
                              mod5="blocked")
    stock_view.ligation_end("top", left_stem.name, kind="blunt", owner="adapter")
    kit_adapter = graph.input("kit_adapter", "Guide reference: 5′-blocked stem-loop adapter",
                              MaterialKind.ADAPTER, state=stock_view, inferred=True)
    kit_ligase = graph.input("kit_ligase", "ThruPLEX Library Synthesis enzyme reference",
                            MaterialKind.CATALYST, inferred=True)
    nicked = Scene()
    opposite = complement_segments(RETAINED_INSERT, " complement")
    nicked.strand("proximal joined", (left_stem, *RETAINED_INSERT), label="Proximal 5′ junction sealed")
    nicked.anneal("distal joined", (right_stem, *opposite), to="proximal joined",
                  pair=(opposite[1].name, RETAINED_INSERT[1].name), label="Distal 5′ junction sealed")
    for section, owner in ((left_stem, "proximal joined"), (right_stem, "distal joined")):
        blocked_arm, = complement_segments((section,))
        nicked.anneal(section.name + " opposite", (blocked_arm,), to=owner,
                      pair=(blocked_arm.name, section.name), mod5="blocked",
                      label="Blocked adapter arm beside an insert 3′ nick")
    nicked.junction("proximal joined", left_stem.name, RETAINED_INSERT[0].name, "Proximal 5′ seal")
    nicked.junction("distal joined", right_stem.name, opposite[0].name, "Distal 5′ seal")
    kit_ligated = graph.product("kit_ligated", "Conditional nicked adapter-ligated DNA",
                               MaterialKind.MOLECULAR, state=nicked, inferred=True)
    graph.react("kit_ligate", "Attach blocked stem-loop adapters to both tagged ends", StepKind.LIGATION,
                ((kit_ready, InputRole.TEMPLATE), (kit_adapter, InputRole.STRUCTURAL),
                 (kit_ligase, InputRole.CATALYST)), (kit_ligated,),
                geometry=AdapterLigationGeometry.known(
                    "blunt", kit_ready.state, stock_view,
                    statement="The dated guide specifies blunt stem-loop ligation to the genomic "
                              "5′ end and a remaining nick at the genomic 3′ end. These local "
                              "windows are conditional on that kit-family reconstruction."))
    guide = "QAM-108-003 September 2016, §D.III, stages 1–5"
    kit_mix = graph.input("kit_amplification", "Prepared Library Amplification Master Mix",
                          MaterialKind.CATALYST, inferred=True)
    kit_index = graph.input("kit_index_mix", "Selected indexing reagent supplied separately",
                            MaterialKind.MOLECULAR, inferred=True)
    kit_fwd = graph.product("kit_forward", "i5-side indexing primer (P5 + index + TruSeq Read 1 arm)",
                            MaterialKind.OLIGO, state=THRUPLEX_I5_PRIMER, inferred=True)
    kit_rev = graph.product("kit_reverse", "i7 indexing primer (P7 + index + TruSeq Read 2 arm)",
                            MaterialKind.OLIGO, state=THRUPLEX_I7_PRIMER, inferred=True)
    graph.react("kit_index_roles", "INFERRED — identify primer roles in the selected indexing reagent",
                StepKind.GENERIC, ((kit_index, InputRole.TEMPLATE),), (kit_fwd, kit_rev),
                changes_molecule=False, source=guide)
    extended = graph.product("kit_extended", "Opened library intermediate before indexing",
                             MaterialKind.MOLECULAR, state=OPENED_TEMPLATE, inferred=True)
    carried_mix = graph.product("kit_carried_mix", "Amplification master mix carried in the same tube",
                               MaterialKind.CATALYST, inferred=True)
    carried_fwd = graph.product("kit_carried_forward", "i5-side indexing primer carried in the same tube",
                               MaterialKind.OLIGO, state=THRUPLEX_I5_PRIMER, inferred=True)
    carried_rev = graph.product("kit_carried_reverse", "i7 indexing primer carried in the same tube",
                               MaterialKind.OLIGO, state=THRUPLEX_I7_PRIMER, inferred=True)
    graph.react("kit_extend_open", "Extend the tagged insert and open the adapter stems before indexing",
                StepKind.EXTENSION,
                ((kit_ligated, InputRole.TEMPLATE), (kit_mix, InputRole.CATALYST),
                 (kit_fwd, InputRole.STRUCTURAL), (kit_rev, InputRole.STRUCTURAL)),
                (extended, carried_mix, carried_fwd, carried_rev), source=guide)
    amplified = graph.product("kit_indexed", "Indexed i-BLESS duplex", MaterialKind.MOLECULAR,
                              state=FINAL_LIBRARY, inferred=True)
    graph.react("kit_amplify", "Index and amplify the opened library in the same tube",
                StepKind.PCR,
                ((extended, InputRole.TEMPLATE), (carried_mix, InputRole.CATALYST),
                 (carried_fwd, InputRole.STRUCTURAL), (carried_rev, InputRole.STRUCTURAL)),
                (amplified,), source=guide, geometry=PCRGeometry.exact(
                    extended.state,
                    PCRPrimer("ThruPLEX i5-side indexing primer", THRUPLEX_I5_PRIMER.top(), OPEN_ANNEAL_NT, inferred=True),
                    PCRPrimer("ThruPLEX i7 indexing primer", THRUPLEX_I7_PRIMER.top(), OPEN_ANNEAL_NT, inferred=True),
                    statement="INFERRED — Takara's ThruPLEX index-primer sequences (FAQ; same finished arms "
                              "as QAM-108-003 Figures 9 and 14) anneal by their TruSeq arm 3′ ends to the "
                              "opened adapter ends. The study's index member is not reported, and Takara "
                              "does not print the stem-loop adapter body or cleavage positions."))
    qc_source = "Published i-BLESS Methods, library preparation and sequencing"
    retained = graph.product("library", "Retained i-BLESS sequencing library",
                             MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    qc = graph.product("qc_library", "Library aliquots for Bioanalyzer and Qubit",
                       MaterialKind.QC, state=FINAL_LIBRARY)
    graph.react("reserve_qc", "Reserve aliquots for library size and quantity measurements",
                StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (retained, qc),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Separate analytical library material."))
    graph.declare_reviewed_scope((qc.id, "reserve_qc", "kit_indexed"), qc_source)
    graph.sequence(retained, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS, acquired_roles=ACQUIRED_ROLES,
        read_lengths=READ_LENGTHS, unassigned_roles=("Index 1 (i7)",),
        read_uses={role: "extract_then_include" for role in ACQUIRED_ROLES},
        limitation=SEQUENCING_UNAVAILABLE,
    ))
    graph.declare_reviewed_scope((
        "sample", "deproteinization_condition", "immobilize", "proximal_repair", "repair_breaks",
        "proximal_adapter", "proximal_ligase", "ligate_proximal", "sonication", "initial_sonication",
        "agarose_recovery", "recover_dna", "fragment", "streptavidin", "capture", "distal_repair",
        "repair_distal", "distal_adapter", "distal_ligase", "ligate_distal", "iscei", "linearize",
        "insert_forward", "insert_reverse", "insert_polymerase", "insert_pcr", "insert_cleanup",
        "purify_insert", "xhoi", "trim_tags"), "i-BLESS Methods labeling paragraph and Supplementary Table 4; unresolved implementation choices explicitly marked")
    graph.declare_reviewed_scope(("kit_repair_reagent", "kit_repair", "kit_adapter", "kit_ligase",
        "kit_ligate", "kit_amplification", "kit_index_mix", "kit_index_roles", "kit_forward",
        "kit_reverse", "kit_extend_open", "kit_amplify", "library"),
        "QAM-108-003 September 2016 guide Principle, Workflow, and Figures 9 and 14; named kit family, exact study revision open")
    return graph.require_publishable()


STEM_NT = 42
PROXIMAL_TOPOLOGY = HairpinTopology(
    "i-BLESS proximal hairpin", BLESS_PROXIMAL, 0,
    len(BLESS_PROXIMAL) - STEM_NT, STEM_NT,
    colour="var(--c-r1)")
DISTAL_TOPOLOGY = HairpinTopology(
    "i-BLESS distal hairpin", BLESS_DISTAL, 0,
    len(BLESS_DISTAL) - STEM_NT, STEM_NT,
    colour="var(--c-r2)")
