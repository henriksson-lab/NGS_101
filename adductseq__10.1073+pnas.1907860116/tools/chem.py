"""adductSeq: CPD-derived nick ends tagged with the L17 linker in human fibroblast DNA."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import INDEX1_PRIMER, P5, P7, P7_RC, STEM, STEM_COMPLEMENT, TRUSEQ_P5_FULL
from pcr import PCRGeometry, PCRPrimer
from page import head, info
import seqprimers as sp
from protocol_graph import (AnnotationSlot, DepositedReadLayout, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind, Terminal)
from protocol_model import molecule, role

PAGE_FILE = "adductseq.html"
TITLE = "adductSeq — lesion-derived DNA ends"
SOURCE = "Premi et al., PNAS 2019, Figure 1B–E and Methods, doi:10.1073/pnas.1907860116"
SI = ("Premi et al. 2019, SI Appendix (pnas.1907860116.sapp.pdf), adductSeq Method: Pretreatment, "
      "T4 endonuclease V nick, Photoreactivation, Second-strand synthesis, A-tailing, Linker ligation, "
      "Removing unligated linkers, Covaris shearing and biotin pull-down")
ARCHIVE = "GEO GSM4073616 and GSM4073634 (SP33_1, SP33_2), extraction protocol and characteristics"
LIBRARY_KIT = ("Barcoded Illumina adapters (GEO). Drawn as the standard TruSeq indexed adapter and P5/P7 "
               "PCR primers, inferred; the study names no kit.")
LESION_BASE = "Former 3′ pyrimidine of the CPD"
FIBROBLAST_RUNS = ("SRR10096344", "SRR10096362")
PCR_PRIMER_EXCEPTIONS = {}
SOURCE_OLIGO_EXCEPTIONS = {
    "linker": "The SI Appendix prints L25-TB-NotI with a NotI cut mark (˅) inside the sequence and "
              "L11(15)-NotI 3′→5′ with a cut mark (˄), so plain text matching cannot see them; "
              "selftest() checks both printed strings with their marks.",
}

# L17 linker, SI Appendix "Linker ligation" (verbatim):
#   L25-TB-NotI   /5Biosg/GCGGTGACCCGGGAGC^GGCCGCGATCTGAATTCT 3'
#   L11(15)-NotI  3'CCCTCGCCGG^CGCTAGACTTAAG 5'
L25 = "GCGGTGACCCGGGAGCGGCCGCGATCTGAATTCT"
L11_PRINTED_3_TO_5 = "CCCTCGCCGGCGCTAGACTTAAG"
L11 = L11_PRINTED_3_TO_5[::-1]                       # 5'→3'
L25_OVER = Segment("L25 5′ overhang (biotin end)", L25[:10])
L25_LEFT = Segment("L25 bases left of the NotI cut", L25[10:16])
L25_NOTI = Segment("L25 NotI overhang bases", L25[16:20])
L25_BODY = Segment("L25 linker body", L25[20:33])
L25_T = Segment("L25 3′ T", L25[33:])
L11_BODY = Segment("L11 opposite the linker body", revcomp(L25_BODY.top))
L11_NOTI = Segment("L11 opposite the NotI overhang", revcomp(L25_NOTI.top))
L11_LEFT = Segment("L11 opposite the left bases", revcomp(L25_LEFT.top))
if L11_BODY.top + L11_NOTI.top + L11_LEFT.top != L11:
    raise ValueError("L11 must pair with L25 over its full printed length")
NOTI_SITE = L25_LEFT.top[-2:] + L25_NOTI.top + L25_BODY.top[:2]
if NOTI_SITE != "GCGGCCGC":
    raise ValueError("the printed NotI site is not where the SI marks the cut")
RELEASED_LINKER = L25_NOTI.top + L25_BODY.top + L25_T.top   # parser L17 string
FILL = Segment("Fill-in opposite the NotI overhang", revcomp(L25_NOTI.top))
# Standard TruSeq adapter parts (inferred vendor chemistry).
INDEX = feature("adductseq_i7", "sample_index", "unknown")


def pyrimidine():
    return Segment(LESION_BASE, "Y", placeholder=True, inferred=True, bottom="R",
                   note="Pyrimidine class from Figure 1B")


def copied_end(*, tailed=False):
    paired_region = Segment("lesion-adjacent duplex", "XXXX", placeholder=True)
    opposite_region = Segment("native genomic continuation", "xxxx", placeholder=True)
    copied_base = Segment("Copied complement of the pyrimidine", "R", placeholder=True, inferred=True)
    extension = Segment("terminal A extension", "A")
    scene = Scene()
    copied = [paired_region, copied_base, extension] if tailed else [paired_region, copied_base]
    scene.strand("copied strand", copied, label="Copied strand from a semi-random decamer")
    scene.anneal("opposite strand", [pyrimidine(), opposite_region], to="copied strand",
                 pair=(LESION_BASE, copied_base.name), mod5="p",
                 label="Native strand, lesion-derived 5′ phosphate")
    if tailed:
        scene.overhang("copied strand", extension.name, polarity="3-prime", owner="substrate",
                       text="3′ A added by Klenow exo−")
    return scene


def linker_scene():
    scene = Scene()
    scene.strand("L25-TB-NotI", [L25_OVER, L25_LEFT, L25_NOTI, L25_BODY, L25_T], mod5="biotin",
                 label="L25-TB-NotI (biotin, NotI site)")
    scene.anneal("L11-NotI", [L11_BODY, L11_NOTI, L11_LEFT], to="L25-TB-NotI",
                 pair=(L11_LEFT.name, L25_LEFT.name), label="L11(15)-NotI, 5′ hydroxyl")
    scene.ligation_end("L25-TB-NotI", L25_T.name, kind="cohesive", polarity="3-prime",
                       owner="adapter", text="3′ T overhang")
    return scene


def tagged_end(tailed):
    copied = tailed.strands["copied strand"].segs
    lesion = tailed.strands["opposite strand"].segs
    scene = Scene()
    scene.strand("copied strand", copied, label="Copied genomic strand")
    scene.anneal("tagged native strand", [L25_OVER, L25_LEFT, L25_NOTI, L25_BODY, L25_T, *lesion],
                 to="copied strand", pair=(L25_T.name, copied[-1].name), unpaired=(L25_OVER.name,),
                 mod5="biotin", label="Native strand joined to L25")
    scene.anneal("L11-NotI", [L11_BODY, L11_NOTI, L11_LEFT], to="tagged native strand",
                 pair=(L11_LEFT.name, L25_LEFT.name), label="L11, unligated 5′ hydroxyl")
    scene.junction("tagged native strand", L25_T.name, lesion[0].name, "Seal at the lesion 5′ phosphate")
    return scene


def released_end(stage):
    """Native strand drawn on top after NotI release; L11 remnant and copied strand below."""
    py = pyrimidine()
    native_rest = Segment("native genomic continuation", "XXXX", placeholder=True)
    copied_rest = Segment("lesion-adjacent duplex", "xxxx", placeholder=True)
    copied_base = Segment("Copied complement of the pyrimidine", "R", placeholder=True, inferred=True)
    a_ext = Segment("terminal A extension", "A")
    scene = Scene()
    top = [L25_NOTI, L25_BODY, L25_T, py, native_rest]
    if stage == "tailed":
        top.append(Segment("dA at the distal shear end", "A", inferred=True))
    scene.strand("native strand", top, label="Lesion-end native strand with the NotI-cut linker")
    remnant = [L11_BODY]
    if stage in ("repaired", "tailed"):
        remnant.append(FILL)
    if stage == "tailed":
        remnant.append(Segment("dA added to the filled end", "A", inferred=True))
    scene.anneal("L11 remnant", remnant, to="native strand", pair=(L11_BODY.name, L25_BODY.name),
                 unpaired=tuple(p.name for p in remnant[2:]), label="L11 remnant")
    scene.anneal("copied strand", [copied_rest, copied_base, a_ext], to="native strand",
                 pair=(a_ext.name, L25_T.name), label="Copied strand (nick to the L11 remnant)")
    if stage == "tailed":
        scene.overhang("L11 remnant", remnant[-1].name, polarity="3-prime", owner="substrate",
                       text="INFERRED 3′ dA")
    return scene


def library():
    return Construct([
        Segment("P5 and Read 1 arm", TRUSEQ_P5_FULL, "p5", inferred=True),
        Segment("NotI-cut L17 remnant", RELEASED_LINKER),
        pyrimidine(),
        Segment("Genomic DNA beyond the lesion", "X" * 30, placeholder=True),
        Segment("dA junction", "A", inferred=True),
        Segment("Index 1 / Read 2 arm", INDEX1_PRIMER, "r2", inferred=True),
        Segment("Adapter index", "N" * 6, "cbc", placeholder=True, inferred=True, feature=INDEX),
        Segment("P7 reverse complement", P7_RC, "p7", inferred=True),
    ], name="adductSeq fibroblast library (lesion end at Read 1)")


def truseq_adapter_scene():
    uni_arm = Segment("universal arm (P5 and Read 1)", TRUSEQ_P5_FULL[:-13], "p5", inferred=True)
    uni_stem = Segment("universal stem", STEM_COMPLEMENT, "r2", inferred=True)
    uni_t = Segment("universal 3′ T", "T", "r2", inferred=True)
    idx_stem = Segment("indexed stem", STEM, "r2", inferred=True)
    idx_arm = [Segment("indexed Read 2 arm", INDEX1_PRIMER[len(STEM):], "r2", inferred=True),
               Segment("adapter index", "N" * 6, "cbc", placeholder=True, inferred=True, feature=INDEX),
               Segment("indexed P7 arm", P7_RC, "p7", inferred=True)]
    sc = Scene()
    sc.strand("indexed strand", [idx_stem, *idx_arm], label="INFERRED — TruSeq indexed adapter, indexed strand",
              mod5="p")
    sc.anneal("universal strand", [uni_arm, uni_stem, uni_t], to="indexed strand",
              pair=(uni_stem.name, idx_stem.name), label="INFERRED — universal strand",
              unpaired=(uni_arm.name,))
    sc.ligation_end("universal strand", uni_t.name, kind="cohesive", polarity="3-prime",
                    owner="adapter", text="3′ T overhang")
    return sc


def ligated_lesion_end():
    """The lesion end after TruSeq adapter ligation; the L11/copied-strand nick is preserved."""
    uni_arm = Segment("universal arm (P5 and Read 1)", TRUSEQ_P5_FULL[:-13], "p5", inferred=True)
    uni_stem = Segment("universal stem", STEM_COMPLEMENT, "r2", inferred=True)
    uni_t = Segment("universal 3′ T", "T", "r2", inferred=True)
    idx_stem = Segment("indexed stem", STEM, "r2", inferred=True)
    idx_arm = [Segment("indexed Read 2 arm", INDEX1_PRIMER[len(STEM):], "r2", inferred=True),
               Segment("adapter index", "N" * 6, "cbc", placeholder=True, inferred=True, feature=INDEX),
               Segment("indexed P7 arm", P7_RC, "p7", inferred=True)]
    py = pyrimidine()
    native_rest = Segment("native genomic continuation", "XXXX", placeholder=True)
    copied_rest = Segment("lesion-adjacent duplex", "xxxx", placeholder=True)
    copied_base = Segment("Copied complement of the pyrimidine", "R", placeholder=True, inferred=True)
    a_ext = Segment("terminal A extension", "A")
    d_a = Segment("dA added to the filled end", "A", inferred=True)
    distal_a = Segment("dA at the distal shear end", "A", inferred=True)
    d_stem = Segment("distal indexed stem", STEM, "r2", inferred=True)
    d_arm = [Segment("distal indexed Read 2 arm", INDEX1_PRIMER[len(STEM):], "r2", inferred=True),
             Segment("distal adapter index", "N" * 6, "cbc", placeholder=True, inferred=True, feature=INDEX),
             Segment("distal indexed P7 arm", P7_RC, "p7", inferred=True)]
    d_uni = [Segment("distal universal arm", TRUSEQ_P5_FULL[:-13], "p5", inferred=True),
             Segment("distal universal stem", STEM_COMPLEMENT, "r2", inferred=True),
             Segment("distal universal 3′ T", "T", "r2", inferred=True)]
    top = [uni_arm, uni_stem, uni_t, L25_NOTI, L25_BODY, L25_T, py, native_rest, distal_a, d_stem, *d_arm]
    sc = Scene()
    sc.strand("top", top, label="INFERRED — adapters joined to both ends of the native strand")
    sc.anneal("L11 chain", [L11_BODY, FILL, d_a, idx_stem, *idx_arm], to="top",
              pair=(L11_BODY.name, L25_BODY.name), unpaired=tuple(p.name for p in idx_arm),
              label="INFERRED — L11 remnant joined to the indexed strand")
    sc.anneal("copied strand", [*d_uni, copied_rest, copied_base, a_ext], to="top",
              pair=(a_ext.name, L25_T.name), unpaired=(d_uni[0].name,),
              label="Copied strand joined to the distal universal strand (nick to the L11 remnant)")
    sc.junction("top", uni_t.name, L25_NOTI.name, "Adapter T joined to the filled NotI end")
    return sc, Construct(top, name="Adapter-ligated lesion end")


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    g = graph

    def condition(key, label, source=SI):
        return g.input(key, label, MaterialKind.CONDITION, source=source)

    genomic = g.input("genomic_dna", "Genomic DNA from UVC-irradiated primary fibroblasts (DNeasy)",
                      MaterialKind.MOLECULAR, state=molecule("Isolated DNA", (role("genomic DNA"),)),
                      primary=True, source=SI)
    user_mix = g.input("user_mix", "NotI (20 U/µg) and USER (2 U/µg)", MaterialKind.CATALYST, source=SI)
    pre_cond = condition("pretreat_conditions", "CutSmart, 30 min at 37 °C")
    pretreated = g.product("user_pretreated_dna", "DNA with NotI ends and nicked abasic sites",
                           MaterialKind.MOLECULAR, state=molecule("Pretreated DNA", (role("genomic DNA"),)))
    g.react("incise_background_damage", "Cut at NotI sites and nick pre-existing abasic sites",
            StepKind.DIGESTION, ((genomic, InputRole.TEMPLATE), (user_mix, InputRole.CATALYST),
                                 (pre_cond, InputRole.CONDITION)), (pretreated,), source=SI)
    phosphatase = g.input("background_phosphatase", "rSAP, 2 U/µg; phenol–chloroform after",
                          MaterialKind.CATALYST, source=SI)
    prepared = g.product("prepared_dna", "DNA whose pre-existing 5′ ends are dephosphorylated",
                         MaterialKind.MOLECULAR, state=molecule("Background ends treated", (role("genomic DNA"),)))
    g.react("suppress_background_ends", "Dephosphorylate pre-existing ends so they cannot ligate",
            StepKind.DEPHOSPHORYLATION, ((pretreated, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)),
            (prepared,), source=SI)
    nuclease = g.input("endonuclease", "T4 endonuclease V, 20 U/µg, ≤30 min at 37 °C", MaterialKind.CATALYST,
                       source=SI)
    nicked = g.product("nicked", "Nick between the CPD pyrimidines, 5′ phosphate on the 3′ side",
                       MaterialKind.MOLECULAR, state=molecule("Nicked CPD", (role("genomic DNA"),)))
    g.react("nick", "Incise the CPD between its two pyrimidines", StepKind.DIGESTION,
            ((prepared, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST)), (nicked,), source=SI)
    photolyase = g.input("photolyase", "E. coli photolyase under 470 nm light, 2 h in the cold; "
                         "proteinase K and phenol–chloroform after", MaterialKind.CATALYST, source=SI)
    opened = g.product("opened", "Restored downstream pyrimidine at the 5′-phosphorylated nick end",
                       MaterialKind.MOLECULAR, state=molecule("Reverted lesion end", (role("genomic DNA"),)))
    g.react("revert", "Photoreverse the remaining cyclobutane bond", StepKind.CHEMICAL_CONVERSION,
            ((nicked, InputRole.TEMPLATE), (photolyase, InputRole.CATALYST)), (opened,), source=SI)
    primers = g.input("primers", "Eight degenerate semi-random decamers (e.g. WWWWWWWWWW), singly and pooled",
                      MaterialKind.OLIGO, source=SI)
    copying = g.input("copy_reagents", "Vent exo− polymerase with dNTPs", MaterialKind.CATALYST, source=SI)
    copy_cond = condition("copy_conditions", "95 °C 10 min, slow cooling, 10 °C; stepwise 10→65 °C, "
                          "then 72 °C 1 h; Zymo oligo cleanup")
    duplex = g.product("duplex_end", "Copied strand reaching the lesion 5′ end",
                       MaterialKind.MOLECULAR, state=copied_end())
    g.react("copy_end", "Prime and extend to produce a duplex end at the lesion",
            StepKind.EXTENSION, ((opened, InputRole.TEMPLATE), (primers, InputRole.STRUCTURAL),
                                 (copying, InputRole.CATALYST), (copy_cond, InputRole.CONDITION)),
            (duplex,), source=SI)
    tailing = g.input("a_extension_reagents", "Klenow exo− with 0.1–0.15 mM dATP", MaterialKind.CATALYST,
                      source=SI)
    tail_cond = condition("tail_conditions", "NEB buffer 2, 30 min at 37 °C; Zymo cleanup")
    tailed = g.product("tailed_end", "A-tailed duplex end ready for the T-overhang linker",
                       MaterialKind.MOLECULAR, state=copied_end(tailed=True))
    g.react("add_a_extension", "Add a 3′ A to the copied strand", StepKind.TAILING,
            ((duplex, InputRole.TEMPLATE), (tailing, InputRole.CATALYST), (tail_cond, InputRole.CONDITION)),
            (tailed,), source=SI)
    linker = g.input("linker", "L17 linker (L25-TB-NotI annealed to L11(15)-NotI)", MaterialKind.ADAPTER,
                     state=linker_scene(), source=SI)
    ligation = g.input("ligase", "T4 DNA ligase (NEB M0202S)", MaterialKind.CATALYST, source=SI)
    lig_cond = condition("ligation_conditions", "2–3 µM linker, ligase buffer with ATP, overnight at 4 °C")
    tagged = g.product("tagged", "L17-tagged lesion end", MaterialKind.MOLECULAR,
                       state=tagged_end(tailed.state), source=SI)
    g.react("mark", "Join the L25 strand to the lesion 5′ phosphate", StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (linker, InputRole.STRUCTURAL), (ligation, InputRole.CATALYST),
             (lig_cond, InputRole.CONDITION)), (tagged,), source=SI,
            geometry=AdapterLigationGeometry.known(
                "cohesive", tailed.state, linker.state,
                statement="The L25 3′ T pairs with the copied-strand A and is sealed to the lesion-derived "
                          "5′ phosphate. L11 has a 5′ hydroxyl, so it stays unligated."))
    ampure = g.input("linker_cleanup", "AMPure beads (fragments below 100 bp not bound), modified washes",
                     MaterialKind.SELECTION, source=SI)
    cleaned = g.product("linker_free", "Tagged DNA free of unused linker", MaterialKind.MOLECULAR,
                        state=tagged.state)
    free_linker = g.product("free_linker", "Unligated L17 linker", MaterialKind.WASTE)
    g.react("remove_linkers", "Remove unligated linkers", StepKind.CLEANUP,
            ((tagged, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)), (cleaned, free_linker), source=SI)
    g.discard(free_linker, "Unused linker removed by AMPure.")
    covaris = condition("covaris", "Covaris E220 shearing to 250–300 bp")
    sheared = g.product("sheared", "Sheared tagged and untagged DNA", MaterialKind.MOLECULAR, state=tagged.state)
    g.react("shear", "Shear the DNA after linker attachment", StepKind.FRAGMENTATION,
            ((cleaned, InputRole.TEMPLATE), (covaris, InputRole.CONDITION)), (sheared,), source=SI)
    beads = g.input("capture", "High Capacity Streptavidin Agarose, overnight at 4 °C; NaCl/EDTA/Tris and "
                    "TE washes", MaterialKind.SELECTION, source=SI)
    kept = g.product("recovered", "Bead-bound biotinylated lesion-end fragments", MaterialKind.MOLECULAR,
                     state=tagged.state)
    removed = g.product("removed", "Fragments without the biotinylated linker", MaterialKind.WASTE)
    g.react("recover", "Capture the biotinylated linker-bearing fragments", StepKind.AFFINITY_CAPTURE,
            ((sheared, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (kept, removed), source=SI)
    g.discard(removed, "Unbound fraction.")
    noti = g.input("noti_release", "NotI, 20 U, 30–60 min at 37 °C; Zymo cleanup of the supernatant",
                   MaterialKind.CATALYST, source=SI)
    released = g.product("released", "NotI-released lesion-end fragment", MaterialKind.MOLECULAR,
                         state=released_end("released"))
    on_beads = g.product("bead_remnant", "Biotinylated linker stub left on the beads", MaterialKind.WASTE)
    g.react("release", "Cut at the linker NotI site to release the DNA from the beads", StepKind.DIGESTION,
            ((kept, InputRole.TEMPLATE), (noti, InputRole.CATALYST)), (released, on_beads), source=SI)
    g.discard(on_beads, "Biotin, L25 overhang and the L11 stub stay on the streptavidin beads.")

    sizing = g.input("bioanalyzer", "Bioanalyzer sizing", MaterialKind.CONDITION, source=ARCHIVE)
    examined = g.product("size_profile", "Measured fragment size profile", MaterialKind.QC)
    assessed = g.product("assessed", "DNA after size assessment", MaterialKind.MOLECULAR, state=released.state)
    g.react("assess_size", "Assess fragment size before selection", StepKind.GENERIC,
            ((released, InputRole.TEMPLATE), (sizing, InputRole.CONDITION)), (assessed, examined),
            changes_molecule=False, source=ARCHIVE)
    g.mark_terminal(Terminal(examined.id, Disposition.QC, "The archive record names the sizing assay."))
    size_filter = g.input("size_filter", "Size selection (cutoffs not reported)", MaterialKind.SELECTION,
                          source=ARCHIVE)
    selected = g.product("selected", "Size-selected lesion-end fragments", MaterialKind.MOLECULAR,
                         state=released.state)
    excluded = g.product("excluded_sizes", "Fragments outside the selected size class", MaterialKind.WASTE)
    g.react("size_select", "Select the library size class", StepKind.SELECTION,
            ((assessed, InputRole.TEMPLATE), (size_filter, InputRole.SELECTION)), (selected, excluded),
            source=ARCHIVE)
    g.discard(excluded, "Outside the selected size class.")
    end_repair = g.input("end_repair_enzyme", "End-repair enzymes", MaterialKind.CATALYST, source=ARCHIVE)
    repaired = g.product("repaired", "Blunt end with the NotI overhang filled in", MaterialKind.MOLECULAR,
                         state=released_end("repaired"))
    g.react("repair_library_ends", "Fill in the NotI 5′ overhang", StepKind.END_REPAIR,
            ((selected, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)), (repaired,), source=ARCHIVE)
    da = g.input("library_da", "dA-tailing for T-overhang adapters", MaterialKind.CATALYST, inferred=True,
                 source=LIBRARY_KIT)
    tailed_lib = g.product("library_tailed", "INFERRED — dA-tailed library fragment", MaterialKind.MOLECULAR,
                           state=released_end("tailed"), inferred=True)
    g.react("library_tail", "INFERRED — add 3′ dA for the Illumina T-overhang adapter", StepKind.TAILING,
            ((repaired, InputRole.TEMPLATE), (da, InputRole.CATALYST)), (tailed_lib,), source=LIBRARY_KIT)
    adapters = g.input("library_adapters", "Barcoded Illumina adapter (TruSeq indexed adapter, inferred)",
                       MaterialKind.ADAPTER, state=truseq_adapter_scene(), source=LIBRARY_KIT)
    ligase = g.input("library_ligase", "DNA ligase for adapter ligation", MaterialKind.CATALYST, source=ARCHIVE)
    ligated_view, ligated_construct = ligated_lesion_end()
    adapted = g.product("adapted", "Adapter-ligated lesion-end fragment", MaterialKind.MOLECULAR,
                        state=ligated_view)
    g.react("ligate_library_adapters", "Ligate barcoded Illumina adapters", StepKind.LIGATION,
            ((tailed_lib, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
            (adapted,), source=ARCHIVE,
            geometry=AdapterLigationGeometry.known(
                "cohesive", tailed_lib.state, adapters.state,
                statement="INFERRED — standard TruSeq T-overhang ligation to the dA-tailed fragment. "
                          "The adapter kit and its index are not named in the sources."))
    forward = g.input("library_pcr_forward", "P5-end PCR primer (inferred)", MaterialKind.OLIGO, inferred=True,
                      state=Construct([Segment("P5 PCR primer", P5[:20], "p5", inferred=True)]), source=LIBRARY_KIT)
    reverse = g.input("library_pcr_reverse", "P7-end PCR primer (inferred)", MaterialKind.OLIGO, inferred=True,
                      state=Construct([Segment("P7 PCR primer", P7[:21], "p7", inferred=True)]), source=LIBRARY_KIT)
    polymerase = g.input("library_pcr_enzyme", "PCR polymerase, several cycles", MaterialKind.CATALYST,
                         source=ARCHIVE)
    library_state = Scene.duplex(list(library()), label="adductSeq library (lesion end at Read 1)")
    amplified = g.product("library", "Amplified Illumina library", MaterialKind.LIBRARY, state=library_state)
    g.react("library_pcr", "Amplify the adapter-ligated fragments", StepKind.PCR,
            ((adapted, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (amplified,), source=ARCHIVE,
            geometry=PCRGeometry.exact(
                ligated_construct, PCRPrimer("P5 PCR primer", P5[:20], 20, inferred=True),
                PCRPrimer("P7 PCR primer", P7[:21], 21, inferred=True),
                statement="INFERRED — standard P5/P7 enrichment primers on the adapter-ligated fragment; the "
                          "P7 primer acts on the adapter at the distal shear end."))
    g.sequence(amplified, SequencingPlan(
        library=library(), primers=(sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"]),
        acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)",),
        read_lengths={"Read 1": 76, "Read 2": 76}, read_uses={"Read 1": "include", "Read 2": "include"},
        deposited_reads=tuple(DepositedReadLayout(
            run, (("Read 1", 76), ("Read 2", 76)), "https://www.ncbi.nlm.nih.gov/sra/" + run,
        ) for run in FIBROBLAST_RUNS),
        limitation="SI Appendix: 75 bp paired-end HiSeq 2500 (High Output) at the Yale Center for Genome "
                   "Analysis; both deposits store two 76-base reads. TruSeq read primers are inferred. "
                   "The lesion end can sit at either adapter; freqSeq searches the first 8 nt of both mates "
                   "for the linker and names the linker mate R1. The index read is not deposited."))
    g.declare_reviewed_scope(tuple(g.steps) + tuple(g.materials), SI)
    g.add_source_item(SourceItem(
        "supplement", "Original pnas.1907860116.sapp.pdf, Supplementary Methods",
        "Read 2026-12-22 from the user-supplied PNAS SI Appendix: adductSeq Method (pretreatment through "
        "NotI release and sequencing) with the L17 linker oligos, and the freqSeq bioinformatics."))
    g.cover_source_item(SourceCoverage("supplement", "modelled", "mark"))
    return graph


def render_page():
    from protocol_views import SequencingReadout

    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ""
    readout = SequencingReadout(
        "library", caption="adductSeq library, lesion end at Read 1 (adapters and read primers inferred)",
        note="The read from the lesion end starts with the NotI-cut linker GGCCGCGATCTGAATTCT; the next base "
             "is the restored 3′ pyrimidine of the CPD. The 5′ pyrimidine is taken from the reference base "
             "before the alignment start. The mirror orientation, with the lesion end at Read 2, is equally "
             "possible.")
    return "\n".join((
        head(TITLE), f'<div class="wrap"{complete}><h1>{TITLE}</h1>',
        '<p><a href="01_adductseq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info("adductSeq nicks human genomic DNA at UV-induced cyclobutane pyrimidine dimers with T4 "
             "endonuclease V, photoreverses the dimer and copies up to the nick. It then ligates a "
             "biotinylated linker to the lesion-derived 5′ phosphate. After shearing and streptavidin "
             "capture, NotI releases the fragments for Illumina library preparation. The L17 linker is "
             "printed in the SI Appendix. INFERRED: the sequencing core's barcoded adapters, PCR primers "
             "and dA-tailing are drawn as standard TruSeq chemistry, because no kit is named."),
        "<h2>From the copied lesion end to the library</h2>",
        workflow_panel(workflow_from_protocol_graph(
            g, "library", stop_steps={"copy_end"},
            omit_unchanged={"remove_linkers", "assess_size"}), cls="long"),
        "<details><summary>DNA pretreatment, CPD nicking and copying</summary>",
        workflow_panel(workflow_from_protocol_graph(g, "duplex_end")),
        "</details>",
        readout.render(g),
        "</div>",
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    g = protocol_graph()
    c = Check()
    c("Graph is publishable", g.publication_problems(), [])
    c("Page carries the finished marker", 'data-protocol-complete="true"' in render_page(), True)
    c("Shearing follows linker removal", g.steps["shear"].inputs[0].material, "linker_free")
    c("NotI releases the captured DNA before library preparation",
      (g.steps["release"].inputs[0].material, g.steps["assess_size"].inputs[0].material),
      ("recovered", "released"))
    plan = g.sequencing["library"]
    hit = sp.locate(plan.library, plan.primers[0])
    c("Read 1 starts at the NotI-cut linker remnant",
      plan.library.top()[hit.end:hit.end + len(RELEASED_LINKER)] if hit else None, RELEASED_LINKER)
    si = Source(sources_root() / "adductseq__10.1073+pnas.1907860116" / "user_pnas.1907860116.sapp.pdf.txt",
                "published SI Appendix; MANIFEST moredocs6")
    if have(c, si, label="published SI Appendix"):
        text = si.path.read_text()
        c("SI transcription: L25-TB-NotI", "/5Biosg/" + L25[:16] + "˅" + L25[16:] in text, True)
        c("SI transcription: L11(15)-NotI", "3'" + L11_PRINTED_3_TO_5[:10] + "˄" + L11_PRINTED_3_TO_5[10:] in text,
          True)
    parser = Source(sources_root() / "adductseq__10.1073+pnas.1907860116" / "gh_findLinkers.py",
                    "freqSeq findLinkers.py at the inspected revision")
    if have(c, parser, label="freqSeq parser"):
        c("The parser's L17 string equals the NotI-cut linker remnant",
          f'linker = "{RELEASED_LINKER}"' in parser.path.read_text(), True)
    c.report(exit_on_fail=True)


if __name__ == "__main__":
    selftest()
