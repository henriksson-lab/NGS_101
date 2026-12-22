"""CapTrap-seq dual full-length selection and long-read endpoints.

Every oligo below is transcribed from the published Nature Communications Methods
(Carbonell-Sala et al. 2024, PMC11211341 JATS, "CapTrap-seq full-length cDNA libraries").
The two linker strands are printed there without 5'/3' labels; only the reversal of
each printed lower strand pairs antiparallel with its upper strand, so the lower
strands are reversed here (a derived reading, checked by ``Scene.anneal``).
"""
from copy import deepcopy

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp
import nanopore_library as ont_lib
import pacbio
from protocol_model import role
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal, Disposition)

TITLE = "CapTrap-seq — cap- and poly(A)-selected full-length cDNA"
NOTES = "01_captrap-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/s41467-024-49523-3">Carbonell-Sala et al., '
          '<i>Nature Communications</i> (2024)</a>, Methods "CapTrap-seq full-length cDNA libraries" '
          '(full protocol cited as Nature Protocol Exchange).')
AUTHORITY = ("Carbonell-Sala et al. 2024 Nat Commun 15:5278 doi:10.1038/s41467-024-49523-3, Methods "
             "'CapTrap-seq full-length cDNA libraries' (PMC11211341)")
SUMMARY = ("Anchored oligo(dT) selects the RNA 3-prime end, cap trapping selects cDNA that "
           "reached the native 5-prime cap, and two splinted single-strand linker ligations "
           "add the handles used for UMI second-strand synthesis and LA-PCR before long-read "
           "library preparation.")
CAVEAT = ("The published Methods print both strands of each linker without 5′/3′ labels. "
          "The model reverses each printed lower strand because only that reading pairs "
          "antiparallel with its upper strand (derived). The cDNA-terminal bases opposite "
          "the 5′ linker's G-N5 tail and the 3′ linker's A5 tail are not drawn as sequence. "
          "The ONT SQK-LSK108/109 adapter-ligation step is shown as inferred: the article "
          "names the kits but not their adapter bases or end geometry. The same LA-PCR "
          "product was alternatively converted with the PacBio SMRTbell Express Template "
          "Prep Kit 2.0, shown with a same-kit comparator. The LA-PCR product is drawn as a full duplex; the "
          "article does not report its sequencing read layout beyond the platform kits.")

# Published Methods, verbatim bases (modifications as separate fields below).
OLIGO_DT_16VN = "TTTTTTTTTTTTTTTTVN"             # 5' [Phos]
LINKER5_UPPER = "GTGGTAUCAACGCAGAGUACGNNNNN"     # 3' -P
LINKER5_LOWER_PRINTED = "CACCATAGTTGCGTCTCATG"   # P- ... -P
LINKER3_UPPER = "AAAAAGCAUCGCUGTCTCUTAUACACAUCUCCGAGCCCACGAGAC"  # 3' -P
LINKER3_LOWER_PRINTED = "CGTAGCGACAGAGAATATGTGTAGAGGCTCGGGTGCTCTG"
UMI8_PRIMER = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGNNNNNNNNGTGGTATCAACGCAGAGTAC"
LA_FORWARD = "TCGTCGGCAGCGTC"
LA_REVERSE = "GTCTCGTGGGCTCGG"

# Derived 5'->3' orientation of the printed lower strands (see module docstring).
LINKER5_LOWER = LINKER5_LOWER_PRINTED[::-1]
LINKER3_LOWER = LINKER3_LOWER_PRINTED[::-1]

UMI = feature("umi", "umi", "random")

# INFERRED standard vendor parts (2026-12-20 standard-chemistry rule; kits named by the
# study).  PacBio: SMRTbell Express Template Prep Kit 2.0 Overhang Adapter v3, drawn as
# the standard SMRTbell hairpin body plus its 3' dT (lib/pacbio).  ONT: SQK-LSK108/109
# AMX strands from ONT's Dorado LSK109 templates (AATGT start, 22-nt arm, 3' dT and the
# 22-nt partner; ref/concepts/ont_adapter_disclosure.md class b).  ONT does not publish the
# leader, spacers, motor protein or the partner strand's 3' continuation.
SMRTBELL_CAP = (Segment("SMRTbell overhang-adapter body", pacbio.SMRTBELL_OVERHANG_BODY,
                        inferred=True),
                Segment("adapter 3′ dT", "T", inferred=True))
ONT_AMX = ont_lib.ligation_adapter("SQK-LSK109")


def ont_adapter_scene():
    """INFERRED SQK-LSK108/109 AMX DNA strands from ONT's Dorado LSK109 templates (class b)."""
    sc = Scene()
    sc.strand("ONT adapter top", ont_lib.adapter_top_segments(ONT_AMX, prefix="ONT adapter"),
              label="INFERRED — SQK-LSK109 adapter top strand", mod5=ont_lib.MOTOR_NOT_PUBLISHED)
    sc.anneal("ONT adapter bottom", ont_lib.adapter_bottom_segments(ONT_AMX, prefix="ONT adapter"),
              to="ONT adapter top", pair=ont_lib.adapter_pair_names("ONT adapter"),
              label="INFERRED 22-nt partner strand (3′ continuation not published)")
    return sc


def _umi8_segments():
    handle = UMI8_PRIMER[:len(LA_FORWARD)]
    if handle != LA_FORWARD:
        raise ValueError("UMI8 primer no longer starts with the forward LA-PCR primer")
    i = UMI8_PRIMER.index("N")
    j = UMI8_PRIMER.rindex("N") + 1
    return [Segment("forward LA-PCR primer site", handle, "r1"),
            Segment("UMI8-primer spacer", UMI8_PRIMER[len(handle):i]),
            Segment("UMI (8 nt)", UMI8_PRIMER[i:j], "umi", feature=UMI),
            Segment("5′-linker-complementary 3′ end", UMI8_PRIMER[j:], "tso")]


def _cdna(n=30):
    return Segment("cap-selected cDNA", "X" * n, placeholder=True)


def _dt_cdna_segments():
    return [Segment("oligo(dT)16", OLIGO_DT_16VN[:16]),
            Segment("anchor VN", OLIGO_DT_16VN[16:], placeholder=True, bottom="BN"), _cdna()]


def five_linker_scene() -> Scene:
    sc = Scene()
    sc.strand("5′ linker upper", [Segment("5′-linker paired handle", LINKER5_UPPER[:20], "tso"),
                                   Segment("G-N5 splint tail", LINKER5_UPPER[20:])],
              label="5′ linker upper (U-containing)", mod3="P")
    sc.anneal("5′ linker lower", [Segment("5′-linker lower strand", LINKER5_LOWER, "tso")],
              to="5′ linker upper", pair=("5′-linker lower strand", "5′-linker paired handle"),
              label="5′ linker lower", mod5="P", mod3="P")
    sc.ligation_end("5′ linker lower", "5′-linker lower strand", kind="splinted",
                    polarity="5-prime", owner="adapter",
                    text="5′-phosphate beside the G-N5 tail")
    sc.labels("5′ linker upper")
    return sc


def five_linker_geometry(substrate: Scene, linker: Scene) -> AdapterLigationGeometry:
    return AdapterLigationGeometry.known(
        "splinted", substrate, linker,
        statement="Methods print GTGGTAUCAACGCAGAGUACGNNNNN-P over P-CACCATAGTTGCGTCTCATG-P; read "
                  "antiparallel (derived), the 3′-blocked G-N5 tail splints the lower strand's "
                  "5′ phosphate against the single-strand cDNA 3′ end.")


def three_linker_scene() -> Scene:
    sc = Scene()
    sc.strand("3′ linker upper", [Segment("A5 splint tail", LINKER3_UPPER[:5]),
                                   Segment("3′-linker paired body", LINKER3_UPPER[5:], "p7")],
              label="3′ linker upper (U-containing)", mod3="P")
    sc.anneal("3′ linker lower", [Segment("3′-linker lower strand", LINKER3_LOWER, "p7")],
              to="3′ linker upper", pair=("3′-linker lower strand", "3′-linker paired body"),
              label="3′ linker lower")
    sc.ligation_end("3′ linker lower", "3′-linker lower strand", kind="splinted",
                    polarity="3-prime", owner="adapter", text="lower-strand 3′-OH beside the A5 tail")
    sc.labels("3′ linker upper")
    return sc


def three_linker_geometry(substrate: Scene, linker: Scene) -> AdapterLigationGeometry:
    return AdapterLigationGeometry.known(
        "splinted", substrate, linker,
        statement="Methods print the 3′-blocked upper strand AAAAAGCAUCGCUG…GAC-P over a lower "
                  "strand without end modification; read antiparallel (derived), the 5′ A5 tail "
                  "splints the lower strand's 3′-OH against the 5′-phosphorylated OligodT 16VN end.")


def five_linked_scene() -> Scene:
    sc = Scene()
    sc.strand("cDNA", [*_dt_cdna_segments(), Segment("5′-linker lower strand", LINKER5_LOWER, "tso")],
              label="5′-linked cDNA", mod5="P", mod3="P")
    sc.anneal("5′ linker upper", [Segment("5′-linker paired handle", LINKER5_UPPER[:20], "tso"),
                                   Segment("G-N5 splint tail", LINKER5_UPPER[20:])],
              to="cDNA", pair=("5′-linker paired handle", "5′-linker lower strand"),
              label="upper strand (not ligated)", mod3="P", unpaired=("G-N5 splint tail",))
    sc.junction("cDNA", "cap-selected cDNA", "5′-linker lower strand", "splinted ligation")
    sc.labels("cDNA")
    return sc


def handled_cdna_segments():
    return [Segment("3′-linker lower strand", LINKER3_LOWER, "p7"), *_dt_cdna_segments(),
            Segment("5′-linker lower strand", LINKER5_LOWER, "tso")]


def doubly_linked_scene() -> Scene:
    sc = Scene()
    sc.strand("cDNA", handled_cdna_segments(), label="doubly linked cDNA", mod3="P")
    sc.junction("cDNA", "3′-linker lower strand", "oligo(dT)16", "3′ linker ligation")
    sc.junction("cDNA", "cap-selected cDNA", "5′-linker lower strand", "5′ linker ligation")
    sc.labels("cDNA")
    return sc


def second_strand_priming_scene() -> Scene:
    sc = Scene()
    sc.strand("cDNA", handled_cdna_segments(), label="SAP/USER-treated cDNA")
    sc.anneal("UMI8 primer", _umi8_segments(), to="cDNA",
              pair=("5′-linker-complementary 3′ end", "5′-linker lower strand"),
              label="second primer UMI8")
    sc.labels("cDNA")
    return sc


HANDLED_CDNA = Construct(handled_cdna_segments(), name="SAP/USER-treated cDNA")
SECOND_STRAND = PrimerExtension(
    HANDLED_CDNA, Construct(_umi8_segments(), name="second primer UMI8"),
    len(LINKER5_LOWER),
    "Methods show the UMI8 primer copied from the cap-side linker through the opposite handle.",
)
SECOND_STRAND_PRODUCT = SECOND_STRAND.product("Representative completed second strand")
LA_PCR_PRODUCT = Construct(list(SECOND_STRAND_PRODUCT), name="LA-PCR-amplified CapTrap cDNA")
FINAL_LIBRARY = None
SEQ_PRIMERS = ()
SEQUENCING_ENDING = ("There is no synthesis sequencing primer on the ONT branch: the article states "
                     "that 500–1000 ng cDNA was prepared strictly following the SQK-LSK108 and "
                     "SQK-LSK109 adapter-ligation protocols and run on MinION R9.4 flow cells. "
                     "For PacBio Sequel I/II the same cDNA was converted with the SMRTbell Express "
                     "Template Prep Kit 2.0. No size selection was applied before loading.")


def oligos():
    return [
        "<b>OligodT 16VN</b> — 5′-[Phos]TTTTTTTTTTTTTTTTVN-3′",
        "<b>5′ linker, upper strand</b> — GTGGTAUCAACGCAGAGUACGNNNNN-P (as printed)",
        "<b>5′ linker, lower strand</b> — P-CACCATAGTTGCGTCTCATG-P (as printed; aligned 3′→5′ under the upper strand, derived)",
        "<b>3′ linker, upper strand</b> — AAAAAGCAUCGCUGTCTCUTAUACACAUCUCCGAGCCCACGAGAC-P (as printed)",
        "<b>3′ linker, lower strand</b> — CGTAGCGACAGAGAATATGTGTAGAGGCTCGGGTGCTCTG (as printed; aligned 3′→5′, derived)",
        "<b>second primer UMI8</b> — 5′-TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGNNNNNNNNGTGGTATCAACGCAGAGTAC-3′",
        "<b>forward LA-PCR primer</b> — 5′-TCGTCGGCAGCGTC-3′",
        "<b>reverse LA-PCR primer</b> — 5′-GTCTCGTGGGCTCGG-3′",
    ]


def protocol_graph():
    source = AUTHORITY
    ont_source = source + " (ONT and PacBio sequencing, named SQK-LSK108 and SQK-LSK109)"
    g = ProtocolGraph("CapTrap-seq", authority=source)
    rna = g.input("rna", "Total RNA (capped, polyadenylated mRNA analysed)",
                  MaterialKind.BIOLOGICAL, primary=True)
    oligo_dt = g.input("anchored_oligo_dt", "OligodT 16VN (5′-phosphorylated)", MaterialKind.OLIGO,
                       state=OLIGO_DT_16VN)
    rt = g.input("reverse_transcriptase", "PrimeScript II reverse transcriptase", MaterialKind.CATALYST)
    hybrid = g.product("rna_cdna_hybrid", "RNA–cDNA hybrids",
                       MaterialKind.MOLECULAR)
    g.react("reverse_transcription", "Prime at poly(A) and synthesize first-strand cDNA",
            StepKind.REVERSE_TRANSCRIPTION,
            ((rna, InputRole.TEMPLATE), (oligo_dt, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST),
             (g.input("rt_conditions", "5 µg total RNA; 42 °C for 60 min; RNAClean XP 1.8×",
                      MaterialKind.CONDITION), InputRole.CONDITION)), (hybrid,))
    periodate = g.input("periodate", "NaIO4 in NaOAc pH 4.5, 5 min on ice; Tris pH 8.5 stop",
                        MaterialKind.CONDITION)
    oxidized = g.product("oxidized_hybrids", "hybrids with RNA diols (m7G cap, RNA 3′ end) oxidized to aldehydes",
                         MaterialKind.MOLECULAR)
    g.react("oxidation", "Oxidize RNA diols with periodate", StepKind.CHEMICAL_CONVERSION,
            ((hybrid, InputRole.TEMPLATE), (periodate, InputRole.CONDITION)), (oxidized,))
    hydrazide = g.input("biotin_hydrazide", "Biotin (Long Arm) Hydrazide, NaOAc pH 6.0, 30 min 40 °C",
                        MaterialKind.CONDITION)
    biotinylated = g.product("biotinylated_hybrids", "biotinylated hybrids (cap and RNA 3′ end)",
                             MaterialKind.MOLECULAR)
    g.react("biotinylation", "Biotinylate the aldehydes", StepKind.CHEMICAL_CONVERSION,
            ((oxidized, InputRole.TEMPLATE), (hydrazide, InputRole.CONDITION)), (biotinylated,))
    rnase_one = g.input("rnase_one", "RNase ONE (single-strand RNA), 30 min 37 °C", MaterialKind.CATALYST)
    trimmed = g.product("trimmed_hybrids",
                        "hybrids keeping biotin only where cDNA protects the capped 5′ end",
                        MaterialKind.MOLECULAR)
    g.react("rnase_one_trim", "Digest unprotected single-strand RNA and its 3′-end biotin",
            StepKind.DIGESTION, ((biotinylated, InputRole.TEMPLATE), (rnase_one, InputRole.CATALYST)),
            (trimmed,))
    beads = g.input("streptavidin", "M-270 streptavidin beads in LiCl binding buffer",
                    MaterialKind.SELECTION)
    captured_view = Scene()
    priming_tract, anchor, insert = _dt_cdna_segments()
    captured_view.strand("cDNA", [priming_tract, anchor, insert],
                         label="First strand retained in the cap-selected hybrid",
                         mod5="P", mod3="OH")
    rna_tail_pair = Segment("Poly(A) window", revcomp(priming_tract.top))
    rna_body = Segment("RNA body", len(insert) * "X", placeholder=True)
    rna_anchor = Segment("RNA anchor region", revcomp(anchor.top), placeholder=True)
    captured_view.anneal("captured RNA", [rna_body, rna_anchor, rna_tail_pair], to="cDNA",
                         pair=(rna_tail_pair.name, "oligo(dT)16"),
                         label="Bead-associated capped RNA", mod5="biotinylated cap")
    captured_view.note("captured RNA", "Only the oligo(dT) contact is assigned by sequence. "
                       "The remaining hybrid and poly(A) tract have schematic lengths.")
    captured = g.product("captured_hybrids", "bead-bound cap-complete hybrids", MaterialKind.MOLECULAR,
                         state=captured_view)
    unbound = g.product("unbound_hybrids", "uncapped or truncated (non-biotinylated) hybrids",
                        MaterialKind.WASTE)
    g.react("cap_capture", "Capture biotinylated cap-complete hybrids",
            StepKind.AFFINITY_CAPTURE, ((trimmed, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (captured, unbound))
    g.discard(unbound, "Removed with the initial capture supernatant.")
    wash_buffer = g.input("cap_wash_buffer", "CapTrap washing buffer", MaterialKind.CONDITION)
    washed_capture = g.product("washed_cap_capture", "Washed cap-complete hybrids on beads",
                               MaterialKind.MOLECULAR, state=captured.state)
    cap_washes = g.product("cap_wash_supernatants", "Separated CapTrap wash fractions",
                           MaterialKind.WASTE)
    g.react("wash_cap_capture", "Wash the captured hybrids three times", StepKind.CLEANUP,
            ((captured, InputRole.TEMPLATE),(wash_buffer, InputRole.CONDITION)),
            (washed_capture, cap_washes), changes_molecule=False)
    g.discard(cap_washes, "The washed magnetic beads feed cDNA release.")
    release_source = "Carbonell-Sala and Guigó, Protocol Exchange 10.21203/rs.3.pex-2646/v1, D.5"
    single_strand = Scene()
    captured_cdna = washed_capture.state.strands["cDNA"]
    single_strand.strand("cDNA", captured_cdna.segs, label="Selected released first-strand cDNA",
                         mod5=captured_cdna.mod5, mod3=captured_cdna.mod3)
    releases = []
    remaining_beads = washed_capture
    for number in (1, 2):
        heat = g.input(f"release_heat_{number}", "Heat-release conditions in the cited protocol",
                       MaterialKind.CONDITION, source=release_source)
        recovered = g.product(f"released_supernatant_{number}", "cDNA-containing release supernatant",
                              MaterialKind.MOLECULAR, state=single_strand)
        bead_fraction = g.product(f"release_beads_{number}", "Remaining beads; retained cap RNA and residual hybrids possible",
                                  MaterialKind.MOLECULAR, state=remaining_beads.state)
        step = f"heat_release_{number}"
        g.react(step, f"Heat-release cDNA and transfer supernatant {number}", StepKind.EXTRACTION,
                ((remaining_beads, InputRole.TEMPLATE),(heat,InputRole.CONDITION)),
                (recovered,bead_fraction),source=release_source)
        g.declare_reviewed_scope((heat.id,step),release_source)
        releases.append(recovered)
        remaining_beads = bead_fraction
    g.mark_terminal(Terminal(remaining_beads.id, Disposition.UNRESOLVED,
                             "Beads after both transfers; residual cDNA and exact fate remain open."))
    released = g.product("pooled_releases", "Combined first- and second-release eluates",
                         MaterialKind.MOLECULAR, state=releases[0].state)
    g.react("pool_releases", "Combine both cDNA release supernatants", StepKind.POOL,
            tuple((fraction,InputRole.TEMPLATE) for fraction in releases),(released,),
            changes_molecule=False,source=release_source)
    release = g.input("release_digest", "RNase H and RNase ONE", MaterialKind.CATALYST,
                      source=release_source)
    treated_view = Scene()
    released_cdna = released.state.strands["cDNA"]
    treated_view.strand("cDNA", released_cdna.segs, label="Released first-strand DNA",
                        mod5=released_cdna.mod5, mod3=released_cdna.mod3)
    treated_view.strand("RNA products", [Segment("RNA digestion products", "[RNA fragments]",
                                               placeholder=True)])
    treated = g.product("release_rnase_product", "Released cDNA and RNA digestion products",
                        MaterialKind.MOLECULAR, state=treated_view)
    g.react("release", "Digest RNA after pooling the two releases", StepKind.DIGESTION,
            ((released,InputRole.TEMPLATE),(release,InputRole.CATALYST)),(treated,),
            source=release_source)
    cleanup = g.input("release_beads", "AMPure DNA XP for post-RNase recovery", MaterialKind.SELECTION,
                      source=release_source)
    single = g.product("released_cdna", "Recovered cap-selected single-strand cDNA",
                       MaterialKind.MOLECULAR, state=single_strand)
    depleted = g.product("release_waste", "Removed post-RNase cleanup fractions", MaterialKind.WASTE)
    g.react("release_cleanup", "Recover the first-strand cDNA after RNase digestion",
            StepKind.CLEANUP, ((treated,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),
            (single,depleted),source=release_source)
    g.discard(depleted, "Material physically removed during the bead workup.")
    g.declare_reviewed_scope(("pool_releases",cleanup.id,"release_cleanup"),release_source)
    concentration_source = "Published Methods, CapTrap cDNA recovery, PMC11211341 line 216"
    concentrated = g.product("concentrated_released_cdna", "Concentrated and resuspended first-strand DNA",
                             MaterialKind.MOLECULAR, state=single.state)
    vacuum = g.input("release_concentration", "SpeedVac and nuclease-free water for resuspension",
                     MaterialKind.CONDITION, source=concentration_source)
    g.react("concentrate_released_cdna", "Concentrate and resuspend the recovered first-strand cDNA",
            StepKind.GENERIC, ((single, InputRole.TEMPLATE), (vacuum, InputRole.CONDITION)),
            (concentrated,), changes_molecule=False, source=concentration_source)
    g.declare_reviewed_scope((vacuum.id, "concentrate_released_cdna"), concentration_source)
    single = concentrated
    linker5 = g.input("linker5", "5′ linker duplex (denatured 5 min 55 °C)", MaterialKind.ADAPTER,
                      state=five_linker_scene())
    ligase = g.input("ligase", "Mighty Mix DNA ligase (4 h 30 °C or 16 h 16 °C)", MaterialKind.CATALYST)
    linked5 = g.product("five_linked_cdna", "5′-linked cDNA", MaterialKind.MOLECULAR,
                        state=five_linked_scene())
    linker_source = "Published CapTrap-seq Methods, PMC11211341 lines 232–234"
    g.react("linker5_ligation", "Ligate the 5′ linker to the cDNA 3′ end", StepKind.LIGATION,
            ((single, InputRole.TEMPLATE), (linker5, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (linked5,), geometry=five_linker_geometry(single.state, linker5.state))

    def recover_linker_product(key, stock, label):
        beads = g.input(key + "_beads", "1.8× AMPure XP beads",
                        MaterialKind.SELECTION, source=linker_source)
        recovered = g.product(key + "_kept", label, MaterialKind.MOLECULAR, state=stock.state)
        removed = g.product(key + "_removed", "Separated cleanup fractions",
                            MaterialKind.WASTE)
        g.react(key, "Recover the linker-bearing cDNA", StepKind.CLEANUP,
                ((stock, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (recovered, removed), changes_molecule=False, source=linker_source)
        g.discard(removed, "Separated during the reported purification.")
        g.declare_reviewed_scope((beads.id, key), linker_source)
        return recovered

    first_recovery = recover_linker_product("recover_first_linker_1", linked5,
                                           "5′-linked cDNA after the first cleanup")
    second_recovery = recover_linker_product("recover_first_linker_2", first_recovery,
                                            "5′-linked cDNA after the second cleanup")
    vacuum = g.input("linker_speedvac", "SpeedVac drying and resuspension in water",
                     MaterialKind.CONDITION, source=linker_source)
    linker_input = g.product("concentrated_first_linker", "Concentrated 5′-linked cDNA",
                             MaterialKind.MOLECULAR, state=second_recovery.state)
    solvent = g.product("first_linker_removed_solvent", "Solvent removed by drying", MaterialKind.WASTE)
    g.react("concentrate_first_linker", "Concentrate and resuspend before the second ligation",
            StepKind.CLEANUP, ((second_recovery, InputRole.TEMPLATE), (vacuum, InputRole.CONDITION)),
            (linker_input, solvent), changes_molecule=False, source=linker_source)
    g.discard(solvent, "Solvent removed during the documented SpeedVac step.")
    g.declare_reviewed_scope((vacuum.id, "concentrate_first_linker"), linker_source)
    linker3 = g.input("linker3", "3′ linker duplex (denatured 5 min 65 °C)", MaterialKind.ADAPTER,
                      state=three_linker_scene())
    linked = g.product("doubly_linked_cdna", "doubly linked full-length cDNA", MaterialKind.MOLECULAR,
                       state=doubly_linked_scene())
    g.react("linker3_ligation", "Ligate the 3′ linker to the oligo(dT) 5′ end", StepKind.LIGATION,
            ((linker_input, InputRole.TEMPLATE), (linker3, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (linked,), geometry=three_linker_geometry(linker_input.state, linker3.state))
    linked_clean = recover_linker_product("recover_second_linker", linked,
                                          "Purified doubly linked cDNA")
    sap_user = g.input("sap_user", "Shrimp Alkaline Phosphatase + USER, 30 min 37 °C then 5 min 95 °C",
                       MaterialKind.CATALYST)
    processed = g.product("processed_linkers", "cDNA with both lower handles and treatment remnants",
                          MaterialKind.MOLECULAR, state=HANDLED_CDNA)
    g.react("sap_user_treatment", "Dephosphorylate and excise uracils to make single-strand handles",
            StepKind.DIGESTION, ((linked_clean, InputRole.TEMPLATE), (sap_user, InputRole.CATALYST)),
            (processed,))
    handled = recover_linker_product("recover_processed_linkers", processed,
                                      "Purified single-stranded cDNA carrying both lower handles")
    umi_primer = g.input("umi8_primer", "second primer UMI8", MaterialKind.OLIGO, state=SECOND_STRAND.primer)
    kapa = g.input("kapa_hifi", "2× KAPA HiFi mix",
                   MaterialKind.CATALYST)
    dmso = g.input("second_strand_dmso", "Separately added DMSO", MaterialKind.MOLECULAR)
    extension_temperature = g.input("second_strand_program",
                                    "95 °C for 5 min, 55 °C for 5 min, 72 °C for 30 min, then 4 °C hold",
                                    MaterialKind.CONDITION)
    duplex = g.product("ds_cdna", "double-stranded UMI-tagged cDNA", MaterialKind.MOLECULAR,
                       state=SECOND_STRAND_PRODUCT)
    g.react("second_strand", "Prime on the 5′-linker handle and synthesize the second strand",
            StepKind.EXTENSION, ((handled, InputRole.TEMPLATE), (umi_primer, InputRole.STRUCTURAL),
                                 (kapa, InputRole.CATALYST), (dmso, InputRole.STRUCTURAL),
                                 (extension_temperature, InputRole.CONDITION)),
            (duplex,), geometry=SECOND_STRAND)
    exo = g.input("exonuclease_i", "Exonuclease I, 30 min at 37 °C", MaterialKind.CATALYST)
    digested = g.product("exo_i_treated_cdna", "double-stranded cDNA and excess-primer digestion products",
                         MaterialKind.MOLECULAR, state=duplex.state)
    g.react("exo_cleanup", "Digest excess single-strand primer", StepKind.DIGESTION,
            ((duplex, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (digested,))
    first_beads = g.input("first_cdna_beads", "1.8× AMPure XP beads", MaterialKind.SELECTION)
    first_eluate = g.product("first_cdna_eluate", "cDNA recovered from the 1.8× cleanup",
                             MaterialKind.MOLECULAR, state=digested.state)
    first_waste = g.product("first_cdna_cleanup_waste", "1.8× cleanup discard fraction",
                            MaterialKind.WASTE)
    g.react("first_cdna_cleanup", "Purify Exonuclease I-treated cDNA at 1.8×",
            StepKind.CLEANUP, ((digested, InputRole.TEMPLATE),
                               (first_beads, InputRole.SELECTION)), (first_eluate, first_waste),
            changes_molecule=False)
    g.discard(first_waste, "Discard during the first cleanup. Recovery by molecular species is unresolved.")
    second_beads = g.input("second_cdna_beads", "1.4× AMPure XP beads", MaterialKind.SELECTION)
    cleaned = g.product("cleaned_second_strand", "purified double-stranded cDNA",
                        MaterialKind.MOLECULAR, state=first_eluate.state)
    second_waste = g.product("second_cdna_cleanup_waste", "1.4× cleanup discard fraction",
                             MaterialKind.WASTE)
    g.react("second_cdna_cleanup", "Purify the recovered cDNA at 1.4×",
            StepKind.CLEANUP, ((first_eluate, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION)),
            (cleaned, second_waste), changes_molecule=False)
    g.discard(second_waste, "Discard during the second cleanup.")
    concentrated = g.product("concentrated_cdna", "purified cDNA resuspended in 5 µL",
                             MaterialKind.MOLECULAR, state=cleaned.state)
    removed_solvent = g.product("removed_cdna_solvent", "solvent removed during SpeedVac drying",
                               MaterialKind.WASTE)
    g.react("concentrate_cdna", "Dry the purified cDNA by SpeedVac and resuspend",
            StepKind.CLEANUP, ((cleaned, InputRole.TEMPLATE),), (concentrated, removed_solvent),
            changes_molecule=False)
    g.discard(removed_solvent, "Solvent evaporated before resuspension.")
    la_fwd = g.input("la_pcr_forward", "forward LA-PCR primer", MaterialKind.OLIGO, state=LA_FORWARD)
    la_rev = g.input("la_pcr_reverse", "reverse LA-PCR primer", MaterialKind.OLIGO, state=LA_REVERSE)
    la_taq = g.input("la_taq", "TaKaRa LA Taq stock", MaterialKind.MOLECULAR)
    first_pcr_input = g.product("first_la_pcr_input", "2.5 µL cDNA for the first LA-PCR",
                                MaterialKind.MOLECULAR, state=concentrated.state)
    second_pcr_input = g.product("second_la_pcr_input", "2.5 µL cDNA for the second LA-PCR",
                                 MaterialKind.MOLECULAR, state=concentrated.state)
    g.react("split_la_pcr", "Split the 5 µL cDNA into two independent PCR inputs",
            StepKind.SPLIT, ((concentrated, InputRole.TEMPLATE),), (first_pcr_input, second_pcr_input),
            changes_molecule=False)
    separate_supplies = []
    for stock, role in ((la_fwd, InputRole.STRUCTURAL), (la_rev, InputRole.STRUCTURAL),
                        (la_taq, InputRole.CATALYST)):
        portions = tuple(
            g.product(f"{stock.id}_{number}", f"{stock.label} for LA-PCR {number}",
                      MaterialKind.CATALYST if role == InputRole.CATALYST else stock.kind,
                      state=stock.state)
            for number in (1, 2)
        )
        g.react(f"allocate_{stock.id}", f"Allocate {stock.label} to the two LA-PCR reactions",
                StepKind.SPLIT, ((stock, InputRole.TEMPLATE),), portions,
                changes_molecule=False)
        g.declare_reviewed_scope((f"allocate_{stock.id}", *(portion.id for portion in portions)), source)
        separate_supplies.append((portions, role))
    products = []
    for number, aliquot in enumerate((first_pcr_input, second_pcr_input), 1):
        amplified = g.product(f"la_pcr_product_{number}", f"LA-PCR product {number}",
                              MaterialKind.MOLECULAR, state=LA_PCR_PRODUCT)
        g.react(f"la_pcr_{number}", f"Amplify cDNA between the two handles in reaction {number}",
                StepKind.PCR,
                ((aliquot, InputRole.TEMPLATE),
                 *((portions[number - 1], role) for portions, role in separate_supplies)),
                (amplified,),
                geometry=PCRGeometry.exact(
                    aliquot.state, PCRPrimer("forward LA-PCR primer", LA_FORWARD, anneal_nt=len(LA_FORWARD)),
                    PCRPrimer("reverse LA-PCR primer", LA_REVERSE, anneal_nt=len(LA_REVERSE)),
                    statement="Methods place the primers at the UMI8-primer 5′ end and the 5′ end of the "
                              "derived 3′-linker lower strand."))
        products.append(amplified)
    pooled = g.product("pooled_la_pcr", "Merged LA-PCR products",
                       MaterialKind.MOLECULAR, state=LA_PCR_PRODUCT)
    g.react("pool_la_pcr", "Merge both LA-PCR reactions", StepKind.POOL,
            tuple((product, InputRole.TEMPLATE) for product in products), (pooled,),
            changes_molecule=False)
    pcr_beads = g.input("la_pcr_beads", "1× AMPure XP beads", MaterialKind.SELECTION)
    enriched = g.product("enriched_cdna", "Purified LA-PCR cDNA in 22 µL",
                         MaterialKind.MOLECULAR, state=pooled.state)
    pcr_waste = g.product("la_pcr_cleanup_waste", "LA-PCR bead cleanup discard fraction",
                          MaterialKind.WASTE)
    g.react("purify_la_pcr", "Purify merged LA-PCR products and resuspend",
            StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (pcr_beads, InputRole.SELECTION)),
            (enriched, pcr_waste), changes_molecule=False)
    g.discard(pcr_waste, "Discard during the reported 1× bead cleanup.")
    ont_input = g.product("ont_cdna_aliquot", "500–1000 ng cDNA aliquot for ONT",
                          MaterialKind.MOLECULAR, state=enriched.state)
    pacbio_input = g.product("pacbio_cdna_aliquot", "500 ng cDNA aliquot for PacBio",
                             MaterialKind.MOLECULAR, state=enriched.state)
    g.react("allocate_platforms", "Split the prepared cDNA between ONT and PacBio",
            StepKind.SPLIT, ((enriched, InputRole.TEMPLATE),), (ont_input,pacbio_input),
            changes_molecule=False)
    before_ont = Scene.duplex(list(ont_input.state), label="LA-PCR duplex entering the ONT workflow")
    adapter_view = ont_adapter_scene()
    ont_adapter = g.input("ont_adapter", "SQK-LSK108/109 Adapter Mix (DNA strands inferred)",
                          MaterialKind.ADAPTER,
                          state=adapter_view, inferred=True, source=ont_source)
    ont_ligase = g.input("ont_ligase", "ONT kit ligation reagents", MaterialKind.CATALYST,
                         inferred=True, source=ont_source)
    ont_interior = Scene.duplex(list(ont_input.state),
                               label="Representative LA-PCR interval retained in the ONT library")
    ont_interior.note("top", "Internal view. Physical ends and any attached motor adapter lie outside the drawing.")
    library = g.product("library", "ONT-adapted CapTrap-seq cDNA", MaterialKind.LIBRARY,
                        state=ont_interior, inferred=True, source=ont_source)
    g.react("ont_ligation", "INFERRED — Prepare the ONT adapter-ligation library", StepKind.LIGATION,
            ((ont_input, InputRole.TEMPLATE), (ont_adapter, InputRole.STRUCTURAL),
             (ont_ligase, InputRole.CATALYST)), (library,),
            geometry=AdapterLigationGeometry(
                "unavailable", "unavailable", (before_ont, adapter_view),
                "The duplex is the LA-PCR output entering the delegated kit workflow. The adapter "
                "arm and 3′ dT are standard ONT parts (inferred). The article does not describe the "
                "kit end preparation, so the cDNA end the adapter joins is not drawn."),
            source=ont_source)
    ont_instrument = g.input("ont_instrument", "MinION with R9.4 flow cell",
                             MaterialKind.CONDITION, source=source)
    loaded_ont = g.product("loaded_ont_library", "Adapter-ligated cDNA loaded on MinION",
                           MaterialKind.LIBRARY, state=library.state, inferred=True)
    g.react("load_ont", "Load the ONT library on the MinION R9.4 flow cell",
            StepKind.GENERIC, ((library, InputRole.TEMPLATE), (ont_instrument, InputRole.CONDITION)),
            (loaded_ont,), changes_molecule=False, source=source)
    g.sequence(loaded_ont, SequencingPlan(
        acquired_roles=("Nanopore strand",), read_uses={"Nanopore strand": "include"},
        limitation="The ONT aliquot of the shared enriched cDNA is separately adapter-ligated "
                   "and run on MinION R9.4. The separate PacBio aliquot enters SMRTbell preparation. "
                   "The basecalled strand reports transcript cDNA from the adapter end; read "
                   "length follows each molecule."))
    pacbio_source = (source + "; PacBio Express Template Prep 2.0 amplicon checklist "
                     "101-791-800 v02, Fig. 2 and p. 11, same-kit comparator")
    pacbio_repair = g.input("pacbio_end_prep", "Express Template Prep 2.0 cDNA end preparation supplies",
                            MaterialKind.CATALYST, source=pacbio_source)
    tailed_cdna = dA_tailed_scene(
        EndPreparedDuplex(pacbio_input.state, five_prime_phosphate=None, overhang_inferred=True),
        label="INFERRED — same-kit amplicon reference with opposing 3′ dA ends")
    prepared = g.product("pacbio_prepared", "Reference dA-tailed cDNA for SMRTbell ligation",
                         MaterialKind.MOLECULAR, state=tailed_cdna,
                         inferred=True, source=pacbio_source)
    g.react("prepare_pacbio_ends", "INFERRED — end-repair and dA-tail cDNA in the PacBio kit reference",
            StepKind.END_REPAIR,
            ((pacbio_input, InputRole.TEMPLATE),(pacbio_repair, InputRole.CATALYST)),
            (prepared,), source=pacbio_source)
    hairpin_view = Scene()
    hairpin_view.strand("hairpin stock", list(SMRTBELL_CAP),
                        label="INFERRED — SMRTbell overhang hairpin (stem self-pairs)")
    hairpin_view.ligation_end("hairpin stock", "adapter 3′ dT", kind="cohesive",
                              polarity="3-prime", owner="adapter")
    hairpins = g.input("pacbio_hairpins",
                       "Express 2.0 Overhang Adapter v3 (standard SMRTbell hairpin, inferred)",
                       MaterialKind.ADAPTER, state=hairpin_view, source=pacbio_source)
    pacbio_ligase = g.input("pacbio_ligase", "Express Template Prep 2.0 ligation reagents",
                            MaterialKind.CATALYST, source=pacbio_source)
    *retained_interval, _ = prepared.state.strands["top"].segs
    cdna_interior = Scene.duplex(retained_interval,
                                   label="Retained cDNA interval within the SMRTbell class")
    cdna_interior.note("top", "The end-prepared substrate supplies the paired interior. "
                       "A hairpin cap closes each end (inferred standard SMRTbell hairpin).")
    cdna_interior.strand("hairpin_context", list(SMRTBELL_CAP),
                         label="INFERRED — one of the two identical hairpin caps")
    smrtbell = g.product("pacbio_library", "CapTrap cDNA in the closed SMRTbell library class",
                         MaterialKind.LIBRARY, state=cdna_interior,
                         inferred=True, source=pacbio_source)
    g.react("ligate_pacbio", "INFERRED — ligate SMRTbell hairpins to form the closed library",
            StepKind.LIGATION,
            ((prepared, InputRole.TEMPLATE),(hairpins, InputRole.STRUCTURAL),
             (pacbio_ligase, InputRole.CATALYST)),
            (smrtbell,), source=pacbio_source,
            geometry=AdapterLigationGeometry.known(
                "cohesive", hairpins.state, prepared.state,
                statement="The same-kit amplicon checklist pairs dA-tailed amplicons with the "
                          "Overhang Adapter v3 3′ dT. The hairpin body is the standard SMRTbell "
                          "hairpin (inferred)."))
    for side in ("top", "bottom"):
        reference_contact = deepcopy(prepared.state)
        adapter_tip = Segment("candidate hairpin 3′ dT", "T", inferred=True)
        reference_contact.anneal(
            "reference hairpin tip", (adapter_tip,), to=side,
            pair=(adapter_tip.name, f"{side} 3-prime dA"),
            label="INFERRED — same-kit local A/T contact",
        )
        reference_contact.overhang("reference hairpin tip", adapter_tip.name,
                                   polarity="3-prime", owner="adapter",
                                   text="Candidate complement of the retained cDNA 3′ dA")
        g.annotate(DetailView(
            "ligate_pacbio", f"INFERRED — local A/T contact on the {side} cDNA strand",
            "The 101-791-800 v02 checklist pairs end-repaired and A-tailed amplicons with its "
            "Overhang Adapter v3. This view checks one end of the actual retained reference "
            "duplex. The article names the kit but not the adapter lot.",
            state=reference_contact,
        ))
    recovery_source = pacbio_source + "; p. 12, Purification of SMRTbell Templates"
    pacbio_beads = g.input("pacbio_ligation_cleanup", "AMPure PB recovery beads in the amplicon checklist",
                           MaterialKind.SELECTION, source=recovery_source)
    recovered_smrtbell = g.product(
        "pacbio_recovered_library", "Recovered SMRTbell library in the same-kit reference",
        MaterialKind.LIBRARY, state=smrtbell.state, inferred=True, source=recovery_source)
    saved_supernatant = g.product("pacbio_cleanup_supernatant", "Saved bead-cleanup supernatant",
                                     MaterialKind.MOLECULAR)
    discarded_washes = g.product("pacbio_cleanup_rejects", "Discarded bead-cleanup washes",
                                    MaterialKind.WASTE)
    g.react("recover_pacbio_ligation", "INFERRED — recover the ligated SMRTbell class from the bead cleanup",
            StepKind.CLEANUP, ((smrtbell, InputRole.TEMPLATE), (pacbio_beads, InputRole.SELECTION)),
            (recovered_smrtbell, saved_supernatant, discarded_washes),
            source=recovery_source, changes_molecule=False)
    g.mark_terminal(Terminal(saved_supernatant.id, Disposition.STORED,
                             "The comparator retains this fraction separately; composition remains unresolved."))
    g.discard(discarded_washes, "Separated washes in the same-kit reference.")
    g.declare_reviewed_scope(("pacbio_ligation_cleanup", "recover_pacbio_ligation"), recovery_source)
    pacbio_instrument = g.input("pacbio_instrument", "Sequel I or Sequel II",
                                MaterialKind.CONDITION, source=source)
    loaded_pacbio = g.product("loaded_pacbio_library", "SMRTbell cDNA loaded for PacBio acquisition",
                              MaterialKind.LIBRARY, state=recovered_smrtbell.state, inferred=True)
    g.react("load_pacbio", "Load the PacBio library for Sequel acquisition",
            StepKind.GENERIC,
            ((recovered_smrtbell, InputRole.TEMPLATE), (pacbio_instrument, InputRole.CONDITION)),
            (loaded_pacbio,), changes_molecule=False, source=source)
    g.sequence(loaded_pacbio, SequencingPlan(acquired_roles=("Polymerase read",),
        read_uses={"Polymerase read": "include"},
        limitation="Sequel I or II polymerase observations support cDNA read analysis. "
                   "Exact loaded primer, polymerase, loading geometry and read lengths remain open."))
    g.declare_reviewed_scope(
        ("allocate_platforms", "ont_instrument", "load_ont", "loaded_ont_library",
         "pacbio_instrument", "load_pacbio", "loaded_pacbio_library"), source,
    )
    g.declare_reviewed_scope(("pacbio_end_prep", "prepare_pacbio_ends", "pacbio_hairpins",
                              "pacbio_ligase", "ligate_pacbio", "pacbio_library"), pacbio_source)
    g.declare_reviewed_scope((
        "rna", "anchored_oligo_dt", "reverse_transcriptase", "rt_conditions", "reverse_transcription",
        "periodate", "oxidation", "biotin_hydrazide", "biotinylation", "rnase_one",
        "rnase_one_trim", "streptavidin", "cap_capture", "cap_wash_buffer", "wash_cap_capture", "release_digest", "release",
        "linker5", "ligase", "linker5_ligation", "linker3", "linker3_ligation", "sap_user", "sap_user_treatment",
        "umi8_primer", "kapa_hifi", "second_strand_dmso", "second_strand_program", "second_strand", "exonuclease_i", "exo_cleanup",
        "first_cdna_beads", "first_cdna_cleanup", "second_cdna_beads", "second_cdna_cleanup",
        "concentrate_cdna",
        "la_pcr_forward", "la_pcr_reverse", "la_taq", "split_la_pcr", "la_pcr_1", "la_pcr_2",
        "pool_la_pcr", "la_pcr_beads", "purify_la_pcr", "ont_adapter", "ont_ligase", "ont_ligation",
        "library"), source)
    return g.require_publishable()
