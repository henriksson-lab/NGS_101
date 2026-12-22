"""Li et al. GRID-seq bivalent-linker library."""
from __future__ import annotations
import sys
from copy import deepcopy
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from batch_ngs import seg
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, Terminal, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from rna_dna_bridge import BivalentRNADNABridge

TITLE = "GRID-seq — RNA–chromatin contacts"
NOTES = "01_grid-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/nbt.3968">Li et al. (2017)</a>.'
SUMMARY = "A biotinylated bivalent RNA–DNA linker captures a chromatin RNA and a nearby AluI-cut genomic end. MmeI releases a short RNA tag–linker–DNA tag molecule for Illumina sequencing."
CAVEAT = "The tag bases are molecule-specific placeholders. The 2017 paper, Methods 'Construction of GRID-seq library', prints linker L1 as /5Phos/rGrUrUrGrGrArUrUrCrNrNrNrGrACACAGC/iBiodT/CACTCCCACACACCGAACTCCAAC; the 2019 same-group Nature Protocols Table 1 prints /5Phos/rGrUrUrGrGrArUrUrCrNrNrNrGrACACAGC/iBiodT/CACTCCACACACCGAACTCCAAC, missing one C after CACT. The model uses the 2017 strand because it pairs fully with the L2 strand printed in both sources. Whether the shorter 2019 sequence was synthesized remains uncertain. The printed rG rA after rNNN are the first two bases of the L2-paired arm and are drawn as ribonucleotides within the duplex. The five-base PCR barcode is printed in both inspected methods, while a separate index-read priming recipe remains unverified."

GRID_R1 = il.TRUSEQ_READ1
GRID_P7_ARM = "AGATCGGAAGAGCACACGTCT"  # printed phosphorylated Y-adapter strand
GRID_Y_BOTTOM = "ACACTCTTTCCCTACACGACGCTCTTCCGATCTNN"
# 2017 Methods "Construction of GRID-seq library", printed PCR primers (B = barcode).
GRID_PCR1 = "AATGATACGGCGACCACCGAGATCTACACBBBBBACACTCTTTCCCTACACGACGCTCTTCCGATCT"
GRID_PCR2 = "CAAGCAGAAGACGGCATACGAGACGTGTGCTCTTCCGATCT"
GRID_BARCODE_LENGTH = GRID_PCR1.count("B")
if GRID_PCR1 != il.P5 + "B" * GRID_BARCODE_LENGTH + GRID_R1:
    raise ValueError("GRID PCR Primer #1 is not P5 + barcode + the printed Read 1 site")
if not GRID_PCR2.endswith(revcomp(GRID_P7_ARM)):
    raise ValueError("GRID PCR Primer #2 must end in the complement of the Y-adapter strand")
# Primer #2's 5' tail beyond the adapter complement; it is not the canonical
# P7 adapter string, so it is derived from the printed primer rather than il.P7_RC.
GRID_P7_TAIL = revcomp(GRID_PCR2[:-len(GRID_P7_ARM)])
# Printed L1: rG rU rU rG rG rA rU rU rC rN rN rN rG rA CACAGC /iBiodT/ CAC...
# The printed rG rA after rNNN are the first two bases of the L2-paired arm
# (revcomp(L2) begins GACACAGC), so no separate unpaired terminal base exists;
# the 2019 protocol likewise calls the linker 45 bp (9 + 3 + 33). Those two paired
# bases are declared as duplex ribonucleotide positions 0 and 1.
BRIDGE = BivalentRNADNABridge(
    "GRID-seq bridge", "GTTGGAGTTCGGTGTGTGGGAGTGAGCTGTGTC",
    "GUUGGAUUC", 3, "", "GACACAGCTCACTCCCACACACCGAACTCCAAC",
    biotin_offset=8, preadenylated_rna_5=True, barcode_id="grid_linker_umi",
    duplex_rna_positions=(0, 1))
LINKER_DNA = BRIDGE.dna_strand
LINKER_LENGTH = (len(BRIDGE.rna_fixed_5) + BRIDGE.barcode_length + len(BRIDGE.rna_terminal)
                 + len(BRIDGE.duplex_arm))
TAG_LENGTH = 20  # MmeI cuts ~20 nt beyond each linker-end site; 2019 protocol: 19-23 bp

FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5"),
    seg("five-base library index", "I" * GRID_BARCODE_LENGTH, "cbc", placeholder=True,
        feature=feature("sample_index_i5", "sample_index", "unknown")),
    seg("Read 1 site", GRID_R1, "r1"),
    seg("RNA-derived tag", "R" * TAG_LENGTH, placeholder=True, length_bp=TAG_LENGTH),
    seg("linker RNA-arm fixed bases", BRIDGE.rna_fixed_5.replace("U", "T")),
    seg("three-base molecular barcode", "N" * BRIDGE.barcode_length, "umi", placeholder=True,
        feature=feature("grid_linker_umi", "umi", "random")),
    seg("linker duplex fixed bases (first two printed as rG rA)", BRIDGE.duplex_arm),
    seg("genomic-DNA tag", "D" * TAG_LENGTH, placeholder=True, length_bp=TAG_LENGTH),
    seg("P7-side Y-adapter arm", GRID_P7_ARM, "r2"),
    seg("P7 tail from PCR Primer #2", GRID_P7_TAIL, "p7"),
], name="GRID-seq single-end library")
def sealed_y_strand():
    """Representative covalent strand from the Y-ligated RNA-tag orientation."""
    return Construct([
        seg("Source Y long arm", GRID_Y_BOTTOM[:-2], "r1"),
        *list(FINAL_LIBRARY)[3:-2],
        seg("Source phosphorylated Y arm", GRID_P7_ARM, "r2"),
    ], name="Representative strand of the native sealed Y-adapter precursor")


SEQ_PRIMERS = (sp.TRUSEQ["R1"],)
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=("Read 1",)):
    raise ValueError("GRID-seq final library: " + "; ".join(problems))
READ_LENGTHS = {"Read 1": 100}
SHOW_READ_CONTENT = True
FINAL_CAPTION = "The 100-nt read crosses an ~20-nt RNA tag, the orientation-defining bivalent linker and an ~20-nt genomic-DNA tag. The Y adapter is ligated to both MmeI ends, so either tag can lie next to Read 1; one orientation is drawn. PCR Primer #1 places a five-base multiplex barcode between P5 and the Read 1 site; the P7 end is the printed Primer #2 tail, not the canonical TruSeq P7 string. With 20-nt tags the modelled molecule is " + str(len(FINAL_LIBRARY)) + " bp; the 2019 protocol gives 20–21-nt tags, so the published 194-bp PCR band lies within the modelled range."
SEQUENCING_INTRO = "The HiSeq 2500 acquires one 100-base Read 1. The linker’s random barcode supports duplicate filtering. After multiplex barcode and adapter removal, the authors reported mostly 84–87-base reads. They clipped the linker at the MmeI motifs, assigned RNA and DNA by linker orientation, and deposited the resulting 18–23-base tag pairs with a common read ID."
SEQUENCING_UNAVAILABLE = "The paper prints the five-base barcode inside PCR Primer #1 but does not state the index-read recipe or a separate index sequencing primer; its binding geometry is therefore not asserted."

_initial = Scene()
_initial.strand("RNA", [seg("chromatin-associated RNA", "R" * 28, placeholder=True)], label="crosslinked chromatin RNA")
_initial.strand("DNA", [seg("nearby genomic DNA", "D" * 34, placeholder=True)], label="nearby genomic DNA")
_initial.mark("RNA", "chromatin-associated RNA", "fixed in spatial proximity")
INITIAL_ROWS = tuple(_initial.rows())
INITIAL_NAME = "Fixed RNA–chromatin contact"


def workflow():
    reagent = BRIDGE.unligated_contact_scene(rna_length=28, dna_length=34)
    reagent.ligation_end("bridge hybrid", "RNA-arm fixed bases", kind="single-strand", polarity="5-prime", owner="adapter", text="5′-App RNA-ligation end")
    reagent.ligation_end("chromatin RNA", "chromatin-associated RNA", kind="single-strand", polarity="3-prime", owner="substrate", text="RNA 3′-OH")
    rna_geometry=AdapterLigationGeometry.known("single-strand",reagent,statement="The paper prints the mixed RNA/DNA bridge strand and states that its RNA-facing 5′ end is pre-adenylated for ATP-free ligation to chromatin RNA 3′ ends.")
    joined = BRIDGE.contact_scene()
    dna_ready=BRIDGE.unligated_contact_scene(rna_length=28,dna_length=34)
    dna_ready.ligation_end("bridge DNA","bridge DNA strand",kind="blunt",owner="adapter",text="5′-phosphorylated blunt bridge end")
    dna_ready.ligation_end("genomic DNA","nearby genomic DNA",kind="blunt",owner="substrate",text="blunt AluI genomic end")
    dna_geometry=AdapterLigationGeometry.known("blunt",dna_ready,statement="AluI produces a blunt genomic end, and the source prints the 5′-phosphorylated DNA bridge strand used for T4 DNA ligation.")
    captured = Scene.duplex([seg("RNA-derived cDNA", "R" * 20, placeholder=True),
                             seg("biotin linker", "X" * 36, "me", placeholder=True),
                             seg("genomic DNA", "D" * 20, placeholder=True)],
                            label="captured, second-strand-completed contact")
    captured.mark("top", "biotin linker", "streptavidin capture")
    tags = Scene.duplex([seg("RNA tag", "R" * TAG_LENGTH, placeholder=True),
                         seg("bivalent linker, MmeI site at each end", "X" * LINKER_LENGTH, "me", placeholder=True),
                         seg("DNA tag", "D" * TAG_LENGTH, placeholder=True)], label="~85-bp GRID tag pair")
    tags.mark("top", "RNA tag", "MmeI-cut end")
    tags.mark("top", "DNA tag", "MmeI-cut end")
    final = Scene.duplex(list(FINAL_LIBRARY), label=f"{len(FINAL_LIBRARY)}-bp PCR library (20-nt tags)")
    y=Scene();y.strand("Y bottom",[seg("Y bottom duplex arm",GRID_Y_BOTTOM[:-2],"r1"),seg("two-base Y overhang",GRID_Y_BOTTOM[-2:])],label="printed Y-adapter bottom")
    y.strand("Y phosphorylated strand",[seg("phosphorylated Y strand",GRID_P7_ARM,"r2")],label="5′-phosphorylated Y strand",mod5="p")
    y.overhang("Y bottom","two-base Y overhang",polarity="3-prime",owner="adapter",text="3′-NN MmeI-compatible overhang")
    y.strand("MmeI tag",[seg("85-bp tag pair","X"*30,placeholder=True),seg("two-base MmeI end","N"*2,placeholder=True)],label="MmeI-cut tag pair")
    y.overhang("MmeI tag","two-base MmeI end",polarity="3-prime",owner="substrate",text="two-base MmeI 3′ overhang")
    y_geometry=AdapterLigationGeometry.known("cohesive",y,statement="The 2017 Methods print a Y adapter whose unphosphorylated strand ends 3′-NN; the 2019 protocol states that MmeI leaves a two-base 3′ overhang and that the random NN adapter end preserves those bases. Shrimp alkaline phosphatase first removes tag 5′ phosphates to prevent self-ligation.")
    w = Workflow(MolecularState(INITIAL_NAME, INITIAL_ROWS))
    w.react("Cut chromatin with AluI, then treat with T4 PNK", INITIAL_ROWS, name="AluI-cut, PNK-treated contact",
            note="In fixed, SDS-permeabilized nuclei AluI leaves blunt genomic ends. The 2019 protocol states that T4 PNK phosphorylates 5′ ends and removes 3′ phosphates of DNA and RNA.")
    w.react("Add the pre-annealed bivalent linker", reagent.rows(), name="Fixed contact plus free bridge",
            note="RNA, genomic DNA and both bridge strands are all retained; the bridge carries rNNN, internal biotin and a pre-adenylated RNA end.")
    w.ligate_adapter("Ligate chromatin RNA to the bridge",rna_geometry,joined.rows(),name="RNA-ligated bridge",note="ATP-free T4 RNA ligase 2 truncated KQ joins the pre-adenylated bridge to the RNA 3′ end.")
    w.react("Reverse-transcribe the bridge-bound RNA",joined.rows(),name="RNA-copied bridge",note="No separate primer is added: SuperScript III extends the bridge DNA strand's 3′ end across rNNN and into the ligated RNA.")
    w.ligate_adapter("Ligate the bridge to nearby DNA",dna_geometry,joined.rows(),name="RNA–linker–DNA contact",note="After washing away free linker, T4 DNA ligase joins the blunt duplex bridge end to a nearby AluI end (16 °C overnight).")
    w.react("Capture and make the second strand", captured.rows(), name="Captured duplex",
            note="After proteinase K and DNA extraction, streptavidin captures the biotinylated strand; 150 mM NaOH releases the non-biotinylated cDNA-containing strand, which random hexamers and Klenow (3′→5′ exo−) make double-stranded.")
    w.react("Cut both tags with MmeI", tags.rows(), name="MmeI tag pair",
            note="MmeI cuts about 20 nt beyond each outward-facing linker site. A 12% native gel selects the 85-bp RNA–linker–DNA band; a 65-bp band diagnoses linkers joined to only one partner.")
    w.ligate_adapter("Ligate Y adapters and PCR",y_geometry,final.rows(),name="Sequencing library",
            note="After dephosphorylation and Y-adapter ligation, T4 PNK and ligase seal the remaining nick; a 10% gel band at 165–185 bp is amplified for 16 Phusion cycles and the 194-bp product is gel-recovered.")
    return w




def _y_adapter_scene():
    y = Scene()
    long_arm = GRID_Y_BOTTOM[:-2]
    stem_width = max(n for n in range(1, len(GRID_P7_ARM) + 1)
                     if revcomp(long_arm[-n:]) == GRID_P7_ARM[:n])
    y.strand("Y bottom", [seg("Y bottom unpaired arm", long_arm[:-stem_width], "r1"),
                          seg("Y bottom stem", long_arm[-stem_width:], "r1"),
                          seg("two-base Y overhang", GRID_Y_BOTTOM[-2:], placeholder=True)])
    y.anneal("Y phosphorylated strand", (
        seg("phosphorylated Y stem", GRID_P7_ARM[:stem_width], "r2"),
        seg("phosphorylated Y unpaired arm", GRID_P7_ARM[stem_width:], "r2"),
    ), to="Y bottom", pair=("phosphorylated Y stem", "Y bottom stem"),
       unpaired=("phosphorylated Y unpaired arm",), mod5="p")
    y.overhang("Y bottom", "two-base Y overhang", polarity="3-prime", owner="adapter")
    return y


def _mmei_tag_pair(*, dephosphorylated=False):
    insert = Segment("Paired RNA tag–linker–DNA tag interval", "X" * 24,
                     placeholder=True, note="Condensed view of the 85-bp gel-selected tag pair")
    paired_insert, = complement_segments((insert,))
    top_end = Segment("RNA-side two-base MmeI overhang", "NN", placeholder=True)
    bottom_end = Segment("DNA-side two-base MmeI overhang", "NN", placeholder=True)
    terminal = "OH" if dephosphorylated else "p"
    scene = Scene()
    scene.strand("tag pair top", (insert, top_end), mod5=terminal)
    scene.anneal("tag pair bottom", (paired_insert, bottom_end), to="tag pair top",
                 pair=(paired_insert.name, insert.name), mod5=terminal)
    scene.overhang("tag pair top", top_end.name, polarity="3-prime", owner="substrate")
    scene.overhang("tag pair bottom", bottom_end.name, polarity="3-prime", owner="substrate")
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    contact = graph.input("rna_chromatin_contact", "fixed, permeabilized RNA–chromatin contact",
                          MaterialKind.BIOLOGICAL, state=INITIAL_ROWS, primary=True)

    # 2017 Methods: AluI in nuclei, then T4 PNK, both before linker ligation to RNA.
    alui = graph.input("alui", "AluI restriction enzyme", MaterialKind.CATALYST)
    cut_contact = graph.product("alui_cut_contact", "contact with blunt AluI genomic ends",
                                MaterialKind.MOLECULAR)
    graph.react("alui_digest", "Fragment chromatin in situ with AluI",
                StepKind.DIGESTION, ((contact, InputRole.TEMPLATE),
                                     (alui, InputRole.CATALYST)), (cut_contact,))
    pnk = graph.input("t4_pnk", "T4 polynucleotide kinase with ATP", MaterialKind.CATALYST)
    rna = Segment("chromatin-associated RNA", "R" * 28, placeholder=True)
    rna_end = Scene()
    rna_end.strand("chromatin RNA", [rna], mod3="OH",
                   label="Local PNK-treated chromatin RNA end")
    pnk_contact = graph.product("pnk_contact", "end-treated RNA and DNA in nuclei",
                                MaterialKind.MOLECULAR, state=rna_end)
    graph.react("pnk_end_treatment", "Treat RNA and DNA ends with T4 PNK",
                StepKind.PHOSPHORYLATION, ((cut_contact, InputRole.TEMPLATE),
                                           (pnk, InputRole.CATALYST)), (pnk_contact,),
                reason="2019 protocol: PNK phosphorylates 5′ ends and dephosphorylates 3′ ends of DNA and RNA.")

    bridge = graph.input("bivalent_bridge", "pre-annealed biotinylated RNA–DNA bridge",
                         MaterialKind.ADAPTER, state=BRIDGE.scene())
    rna_ligase = graph.input("rna_ligase", "T4 RNA ligase 2 truncated KQ (ATP-free)",
                             MaterialKind.CATALYST)
    reagent = deepcopy(bridge.state)
    reagent.strand("chromatin RNA", rna_end.strands["chromatin RNA"].segs,
                   mod3="OH", label="Local PNK-treated chromatin RNA end")
    reagent.ligation_end("bridge hybrid", "RNA-arm fixed bases", kind="single-strand",
                         polarity="5-prime", owner="adapter", text="5′-App bridge end")
    reagent.ligation_end("chromatin RNA", rna.name, kind="single-strand",
                         polarity="3-prime", owner="substrate", text="RNA 3′-OH")
    joined = Scene()
    joined.strand("bridge DNA", bridge.state.strands["bridge DNA"].segs,
                  label="5′-phosphorylated bridge DNA")
    hybrid = bridge.state.strands["bridge hybrid"]
    joined.anneal("bridge hybrid", [rna, *hybrid.segs], to="bridge DNA",
                  pair=(BRIDGE.duplex_names[-1], "bridge DNA strand"),
                  label="RNA ligated to the mixed RNA/DNA bridge strand",
                  unpaired=(rna.name, *hybrid.unpaired))
    joined.junction("bridge hybrid", rna.name, hybrid.segs[0].name, "RNA ligation")
    joined.mark("bridge hybrid", "internal biotin-dT", "streptavidin capture")
    rna_joined = graph.product("rna_joined", "RNA-ligated bivalent bridge",
                               MaterialKind.MOLECULAR, state=joined)
    rna_geometry = AdapterLigationGeometry.known(
        "single-strand", reagent,
        statement="The printed bridge has a pre-adenylated RNA-facing 5′ end.")
    graph.react("rna_ligation", "Ligate chromatin RNA to the bivalent bridge",
                StepKind.LIGATION,
                ((pnk_contact, InputRole.TEMPLATE), (bridge, InputRole.STRUCTURAL),
                 (rna_ligase, InputRole.CATALYST)), (rna_joined,), geometry=rna_geometry)

    # No separate RT primer: the annealed bridge DNA strand is extended into the RNA.
    rt = graph.input("reverse_transcriptase", "SuperScript III reverse transcriptase",
                     MaterialKind.CATALYST)
    copied = graph.product("rna_copied", "RNA-copied bridge contact",
                           MaterialKind.MOLECULAR)
    graph.react("reverse_transcribe", "Extend the bridge DNA strand into the ligated RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna_joined, InputRole.TEMPLATE), (rna_joined, InputRole.SELF_PRIMER),
                 (rt, InputRole.CATALYST)), (copied,))

    wash = graph.product("free_linker", "unligated free linker washed from nuclei",
                         MaterialKind.WASTE)
    washed = graph.product("washed_nuclei", "washed nuclei with RNA-ligated bridges",
                           MaterialKind.MOLECULAR)
    graph.react("wash_free_linker", "Wash nuclei to remove free linker", StepKind.CLEANUP,
                ((copied, InputRole.TEMPLATE),), (washed, wash), changes_molecule=False)
    graph.discard(wash, "free linker is removed by washing nuclei in DNA ligase buffer")

    dna_ligase = graph.input("dna_ligase", "T4 DNA ligase", MaterialKind.CATALYST)
    chimera = graph.product("contact_chimera", "RNA–bridge–DNA contact chimera",
                            MaterialKind.MOLECULAR,
                            state=tuple(BRIDGE.contact_scene().rows()))
    ready = deepcopy(rna_joined.state)
    ready.note("bridge DNA", "Local DNA-facing view. The extent of RT extension at the opposite end is unassigned.")
    genomic_end = Segment("nearby genomic DNA", "D" * 34, placeholder=True)
    ready.strand("genomic DNA", [genomic_end], label="Nearby blunt AluI-cut genomic DNA")
    genomic_bottom = complement_segments([genomic_end])
    ready.anneal("genomic complement", genomic_bottom, to="genomic DNA",
                 pair=(genomic_bottom[0].name, genomic_end.name))
    ready.ligation_end("bridge DNA", "bridge DNA strand", kind="blunt",
                       owner="adapter", text="5′-phosphorylated blunt bridge end")
    ready.ligation_end("genomic DNA", genomic_end.name, kind="blunt",
                       owner="substrate", text="blunt AluI genomic end")
    dna_geometry = AdapterLigationGeometry.known(
        "blunt", ready,
        statement="The already RNA-linked bridge presents a blunt DNA end for ligation to the nearby AluI fragment.")
    graph.react("dna_ligation", "Join the RNA-ligated bridge to a nearby AluI-cut DNA end in situ",
                StepKind.PROXIMITY_LIGATION,
                ((washed, InputRole.TEMPLATE), (dna_ligase, InputRole.CATALYST)),
                (chimera,), geometry=dna_geometry)

    proteinase = graph.input("proteinase_k", "proteinase K/SDS at 65 °C", MaterialKind.CATALYST)
    dna = graph.product("extracted_dna", "extracted total DNA with contact chimeras",
                        MaterialKind.MOLECULAR)
    graph.react("reverse_crosslink", "Digest protein, reverse crosslinks and extract DNA",
                StepKind.DEPROTEINIZATION,
                ((chimera, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)), (dna,),
                changes_molecule=False)

    beads = graph.input("streptavidin_beads", "streptavidin magnetic beads",
                        MaterialKind.SELECTION)
    captured = graph.product("captured_chimera", "bead-bound biotinylated contact chimera",
                             MaterialKind.MOLECULAR)
    uncaptured = graph.product("uncaptured", "DNA without a biotinylated bridge",
                               MaterialKind.WASTE)
    graph.react("capture", "Capture the biotinylated bridge on streptavidin",
                StepKind.AFFINITY_CAPTURE,
                ((dna, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (captured, uncaptured))
    graph.discard(uncaptured, "removed by five B&W washes")

    naoh = graph.input("naoh", "150 mM NaOH", MaterialKind.CONDITION)
    released = graph.product("released_ssdna", "released cDNA-containing single strand",
                             MaterialKind.MOLECULAR)
    bead_strand = graph.product("bead_strand", "bead-retained biotinylated hybrid strand",
                                MaterialKind.WASTE)
    graph.react("alkaline_release", "Release the non-biotinylated strand with NaOH",
                StepKind.STRAND_SEPARATION,
                ((captured, InputRole.TEMPLATE), (naoh, InputRole.CONDITION)),
                (released, bead_strand))
    graph.discard(bead_strand, "stays on the beads; only the cleared supernatant is kept")
    acid = graph.input("release_neutralizer", "Acetic acid, followed by TE dilution",
                       MaterialKind.CONDITION)
    neutral = graph.product("neutralized_ssdna", "Neutralized single-stranded DNA preparation",
                            MaterialKind.MOLECULAR)
    graph.react("neutralize_release", "Neutralize the transferred supernatant",
                StepKind.QUENCHING, ((released, InputRole.TEMPLATE), (acid, InputRole.CONDITION)),
                (neutral,), changes_molecule=False)
    precipitant = graph.input("ssdna_precipitant", "Isopropanol precipitation", MaterialKind.SELECTION)
    recovered = graph.product("recovered_ssdna", "Recovered single-stranded DNA in water",
                              MaterialKind.MOLECULAR)
    excluded = graph.product("ssdna_supernatant", "Excluded precipitation supernatant",
                              MaterialKind.WASTE)
    graph.react("recover_ssdna", "Precipitate single-stranded DNA and resuspend it in water",
                StepKind.CLEANUP, ((neutral, InputRole.TEMPLATE), (precipitant, InputRole.SELECTION)),
                (recovered, excluded), changes_molecule=False)
    graph.discard(excluded, "Excluded during single-strand recovery")

    random_primer = graph.input("random_primer", "random hexamer primers",
                                MaterialKind.OLIGO,
                                state=Construct([seg("random hexamer", "N" * 6)],
                                                name="random hexamer primer"))
    klenow = graph.input("klenow", "Klenow fragment (3′→5′ exo−)", MaterialKind.CATALYST)
    duplex = graph.product("contact_duplex", "random-primed double-stranded contact DNA",
                           MaterialKind.MOLECULAR)
    graph.react("second_strand", "Make the second DNA strand by random priming",
                StepKind.EXTENSION,
                ((recovered, InputRole.TEMPLATE), (random_primer, InputRole.STRUCTURAL),
                 (klenow, InputRole.CATALYST)), (duplex,))

    mmei = graph.input("mmei", "MmeI restriction enzyme with SAM", MaterialKind.CATALYST)
    digested = graph.product("mmei_digest_mix", "MmeI-digested contact DNA",
                             MaterialKind.MOLECULAR)
    graph.react("mmei_digest", "Cut ~20 nt beyond both outward-facing linker MmeI sites",
                StepKind.DIGESTION,
                ((duplex, InputRole.TEMPLATE), (mmei, InputRole.CATALYST)), (digested,))

    gel85 = graph.input("gel_12pct", "12% native polyacrylamide gel", MaterialKind.SELECTION)
    tag_pair = graph.product("tag_pair", "85-bp RNA tag–linker–DNA tag pair",
                             MaterialKind.MOLECULAR, state=_mmei_tag_pair())
    one_sided = graph.product("one_sided_65bp", "65-bp product with linker joined to only RNA or DNA",
                              MaterialKind.WASTE)
    other_dna = graph.product("mmei_waste", "flanking contact DNA and background smear",
                              MaterialKind.WASTE)
    graph.react("select_85bp", "Excise the 85-bp band", StepKind.SELECTION,
                ((digested, InputRole.TEMPLATE), (gel85, InputRole.SELECTION)),
                (tag_pair, one_sided, other_dna), changes_molecule=False)
    graph.discard(one_sided, "diagnostic 65-bp band left in the gel")
    graph.discard(other_dna, "outside the excised 85-bp band")

    sap = graph.input("sap", "shrimp alkaline phosphatase", MaterialKind.CATALYST)
    dephos = graph.product("dephosphorylated_tags", "5′-dephosphorylated tag pair",
                           MaterialKind.MOLECULAR, state=_mmei_tag_pair(dephosphorylated=True))
    graph.react("dephosphorylate", "Dephosphorylate tag ends to prevent self-ligation",
                StepKind.DEPHOSPHORYLATION,
                ((tag_pair, InputRole.TEMPLATE), (sap, InputRole.CATALYST)), (dephos,))

    y_adapter = graph.input("y_adapter", "two-base 3′-overhang Y adapter", MaterialKind.ADAPTER,
                            state=_y_adapter_scene())
    y_ligated = graph.product("y_ligated", "Y-adapter-ligated tag pair with nicks",
                              MaterialKind.MOLECULAR)
    y_geometry = AdapterLigationGeometry.known(
        "cohesive", dephos.state, y_adapter.state,
        contact_pairs=tuple((y_adapter.state.overhangs[0], end) for end in dephos.state.overhangs),
        statement="The 2019 protocol specifies a degenerate two-base 3′ Y-adapter overhang "
                  "for each two-base 3′ MmeI end. The retained tag pair is dephosphorylated. "
                  "The two overhang bases are set by each molecule's MmeI cut, so the random NN adapter pool "
                  "supplies a complementary member for any tag end; no single pair is drawn.")
    graph.react("y_ligation", "Ligate the tag pair to the Y adapter",
                StepKind.LIGATION,
                ((dephos, InputRole.TEMPLATE), (y_adapter, InputRole.STRUCTURAL),
                 (dna_ligase, InputRole.CATALYST)), (y_ligated,), geometry=y_geometry)
    native_y = sealed_y_strand()
    native_y_scene = Scene()
    native_y_scene.strand("Retained Y-ligated strand", list(native_y), label=native_y.name)
    sealed = graph.product("y_sealed", "nick-sealed adapter-ligated tag pair",
                           MaterialKind.MOLECULAR, state=native_y_scene, chemical_state=native_y)
    graph.react("seal_nicks", "Phosphorylate and seal the unligated nick",
                StepKind.NICK_SEALING,
                ((y_ligated, InputRole.TEMPLATE), (pnk, InputRole.CATALYST),
                 (dna_ligase, InputRole.CATALYST)), (sealed,))
    gel10 = graph.input("gel_10pct", "10% native polyacrylamide gel", MaterialKind.SELECTION)
    selected = graph.product("y_selected", "165–185-bp adapter-ligated band",
                             MaterialKind.MOLECULAR, state=sealed.state, chemical_state=native_y)
    free_adapter = graph.product("excess_adapter", "excess adapters and other bands",
                                 MaterialKind.WASTE)
    graph.react("select_ligated", "Gel-select the adapter-ligated band", StepKind.SELECTION,
                ((sealed, InputRole.TEMPLATE), (gel10, InputRole.SELECTION)),
                (selected, free_adapter), changes_molecule=False)
    graph.discard(free_adapter, "outside the excised 165–185-bp band")

    primer1 = Construct(list(FINAL_LIBRARY)[:3], name="GRID PCR Primer #1")
    pcr1 = graph.input("pcr_primer_1", "GRID PCR Primer #1 with five-base index",
                       MaterialKind.OLIGO, state=primer1)
    first_pcr1 = graph.product("initial_pcr1", "Primer #1 contributing to the complementary copy",
                               MaterialKind.OLIGO, state=primer1)
    later_pcr1 = graph.product("remaining_pcr1", "Remaining Primer #1 from the same addition",
                               MaterialKind.OLIGO, state=primer1)
    graph.react("account_pcr1", "Account for primer #1 contributions within the source PCR",
                StepKind.GENERIC, ((pcr1, InputRole.TEMPLATE),), (first_pcr1, later_pcr1),
                changes_molecule=False)
    primer2 = Construct([seg("PCR Primer #2", GRID_PCR2, "p7")], name="GRID PCR Primer #2")
    pcr2 = graph.input("pcr_primer_2", "GRID PCR Primer #2 stock", MaterialKind.OLIGO,
                       state=primer2)
    first_pcr2 = graph.product("initial_pcr2", "Primer #2 contributing to the first copy",
                               MaterialKind.OLIGO, state=primer2)
    later_pcr2 = graph.product("remaining_pcr2", "Remaining Primer #2 from the same addition",
                               MaterialKind.OLIGO, state=primer2)
    graph.react("allocate_pcr2", "Account for primer contributions within the source PCR",
                StepKind.SPLIT, ((pcr2, InputRole.TEMPLATE),), (first_pcr2, later_pcr2))
    polymerase = graph.input("pcr_polymerase", "Phusion High-Fidelity DNA polymerase",
                             MaterialKind.CATALYST)
    extension = PrimerExtension(native_y, primer2, len(GRID_P7_ARM),
        "Primer #2 binds the source phosphorylated arm on a continuous, sealed strand. "
        "The insert is drawn in the RNA-tag-first orientation; its tag bases are molecule-specific.")
    copied_reference = extension.product("Representative Y-template first PCR copy")
    copy_scene = Scene()
    copy_scene.strand("First PCR copy", list(copied_reference), label=copied_reference.name)
    copied = graph.product("first_pcr_copy", copied_reference.name, MaterialKind.MOLECULAR,
                           state=copy_scene, chemical_state=copied_reference)
    graph.react("library_initial_copy", "Extend primer #2 within the published PCR program",
                StepKind.EXTENSION, ((selected, InputRole.TEMPLATE), (first_pcr2, InputRole.STRUCTURAL),
                (polymerase, InputRole.CATALYST)), (copied,), geometry=extension)
    opposite_extension = PrimerExtension(
        copied_reference, primer1, len(GRID_R1),
        "Primer #1 binds the complement of the source Y long arm on the first PCR copy.")
    indexed_reference = opposite_extension.product("Representative indexed GRID-seq duplex")
    if indexed_reference.top() != FINAL_LIBRARY.top():
        raise ValueError("The traced GRID-seq PCR copies must produce the modeled library strand")
    opposite_view = Scene()
    opposite_view.strand("Primer #1 copy", list(indexed_reference), label="Primer #1 copy with new P5 tail")
    opposite = graph.product("opposite_pcr_copy", "Primer #1 copy before copying its P5 tail",
                             MaterialKind.MOLECULAR, state=opposite_view,
                             chemical_state=indexed_reference)
    graph.react("library_opposite_copy", "Extend primer #1 on the complementary copy",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), (first_pcr1, InputRole.STRUCTURAL),
                (polymerase, InputRole.CATALYST)), (opposite,), geometry=opposite_extension)
    completion = PrimerExtension(
        indexed_reference, primer2, len(GRID_PCR2),
        "Primer #2 extends across the P5 tail added by Primer #1.")
    completed_copy = completion.product()
    expected_complement = Construct(complement_segments(list(indexed_reference)))
    if not PrimerExtension.matches_reference(completed_copy, expected_complement):
        raise ValueError("GRID-seq PCR must copy the complete strand, including the P5 tail")
    initialized = graph.product("indexed_pcr_template", "Representative indexed GRID-seq duplex",
                                MaterialKind.MOLECULAR, state=indexed_reference,
                                chemical_state=completed_copy, inferred=True, source=SOURCE)
    graph.react("library_complete_duplex", "Copy the P5 tail to complete the duplex",
                StepKind.EXTENSION, ((opposite, InputRole.TEMPLATE), (later_pcr2, InputRole.STRUCTURAL),
                (polymerase, InputRole.CATALYST)), (initialized,), geometry=completion)
    pcr_geometry = PCRGeometry.exact(
        indexed_reference, PCRPrimer("Primer #1", GRID_PCR1, len(GRID_R1)),
        PCRPrimer("Primer #2", GRID_PCR2, len(GRID_P7_ARM)),
        statement="Both primers land inward on the representative initialized PCR duplex. "
                  "Neither the 2017 Methods nor the 2019 protocol lists the five-base BBBBB members used per sample; "
                  "tag bases are molecule-specific.")
    amplified = graph.product("pcr_product", "16-cycle PCR product", MaterialKind.MOLECULAR,
                              state=indexed_reference)
    graph.react("library_pcr", "Complete amplification within the published GRID-seq PCR program",
                StepKind.PCR,
                ((initialized, InputRole.TEMPLATE), (later_pcr1, InputRole.STRUCTURAL),
                 (later_pcr2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=pcr_geometry)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=FINAL_LIBRARY)
    pcr_waste = graph.product("pcr_gel_waste", "primers and off-size PCR products",
                              MaterialKind.WASTE)
    graph.react("select_194bp", "Gel-recover the 194-bp library from the production lane",
                StepKind.SELECTION, ((amplified, InputRole.TEMPLATE), (gel10, InputRole.SELECTION)),
                (library, pcr_waste), changes_molecule=False)
    graph.discard(pcr_waste, "Outside the recovered 194-bp band.")
    mock_source = ("Li et al. 2017, Construction of GRID-seq library, PMC5953555 PDF "
                   "lines 752–753, and the same-group Nature Protocols reference "
                   "PMC7721247 steps 114 and 141–146 and Figure 2c.")
    expected_negative = graph.input("parallel_negative_control",
                                    "Reference mock preparation carried through PCR",
                                    MaterialKind.MOLECULAR, source=mock_source)
    negative_result = graph.product("negative_control_gel_result",
                                    "Check the separate mock lane for a library-size band",
                                    MaterialKind.QC)
    graph.react("check_mock_lane", "Inspect the reference mock lane alongside the sample",
                StepKind.GENERIC, ((expected_negative, InputRole.TEMPLATE),
                                   (gel10, InputRole.SELECTION)), (negative_result,),
                changes_molecule=False, source=mock_source)
    graph.mark_terminal(Terminal(negative_result.id, Disposition.QC,
                                 "Parallel analytical control outside the sequenced library."))
    run_source = "Published GRID-seq, PMC5953555 JATS lines 138–142"
    platform = graph.input("sequencing_platform", "Illumina HiSeq 2500",
                           MaterialKind.CONDITION, source=run_source)
    run_primer = graph.input("custom_run_primer", "Published GRID-seq sequencing primer",
                             MaterialKind.OLIGO,
                             state=Construct([seg("GRID-seq Read 1 primer", GRID_R1)]),
                             source=run_source)
    submitted = graph.product("submitted_library", "Recovered 194-bp library submitted for sequencing",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Sequence the recovered library with the published custom primer",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (run_primer, InputRole.STRUCTURAL),
                                   (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.sequence(submitted, SequencingPlan(library=FINAL_LIBRARY,
                                           primers=tuple(SEQ_PRIMERS),
                                           acquired_roles=("Read 1",),
                                           read_lengths=READ_LENGTHS,
                                           unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
                                           read_uses={"Read 1": "extract_then_include"},
                                           limitation="The original Methods specify a 100-base single-end read. "
                                                      "RNA and DNA tags become separate mates after computational splitting "
                                                      "of that single acquired read. The physical five-base multiplex barcode "
                                                      "does not establish an acquired index role or cycle count."))
    graph.declare_reviewed_scope(tuple(graph.materials) + tuple(graph.steps), SOURCE)
    return graph.require_publishable()
