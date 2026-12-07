"""VanInsberghe et al. single-cell ribosome profiling."""
from __future__ import annotations
from copy import deepcopy
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import seqprimers as sp
from batch_ngs import seg
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, MolecularState, Scene, Workflow, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from assembly_geometry import dna_window
from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)

TITLE = "scRibo-seq — single-cell ribosome profiling"
NOTES = "01_scribo-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/s41586-021-03887-4">VanInsberghe et al. (2021)</a>.'
SUMMARY = "MNase generates ribosome-protected fragments in individual wells. One-pot end repair, 3′ and 5′ RNA-adapter ligation, reverse transcription and indexed PCR preserve a 10-nt UMI and a 10-nt cell index."
CAVEAT = ("Supplementary Table 1 (MOESM3 XLSX) prints the RNA/DNA adapters, RT primer and the indexed PCR primer families; "
          "the final construct below is assembled from those strings. The inferred first PCR copy exposes the reverse primer site. Model correction (2026-10-17): earlier versions drew a "
          "TruSeq small-RNA RA5 Read 1 site, but the published 5′ RNA adapter and well-indexed forward primers carry the TruSeq "
          "Read 1 sequence. The sequencing primers themselves are not printed in Table 1: Read 1 and i5 are inferred to be the "
          "standard TruSeq primers, and the i7 read primer is inferred from the RPI 3′ region (the standard TruSeq index primer "
          "would pair over only 12 nt); the Methods name no custom sequencing primer. Reaction order and conditions were re-read in "
          "the published article Methods (open repository copy, 2026-10-17). The end-repair drawing follows "
          "the ligation-compatible population. End conversion and occupancy are unassigned.")

# Supplementary Table 1 (MOESM3 XLSX, Sheet1) ordering strings, transcribed verbatim.
OMV630_3APP_ORDER = "/5rApp/TGGAATTCTCGGGTGCCAAGG/3ddC/"
OMV630_3APP = "TGGAATTCTCGGGTGCCAAGG"            # bases between the 5′ rApp and 3′ ddC
OMV572_RT = "GCCTTGGCACCCGAGAATTCCA"
OMV632_5P_ORDER = ("rCrUrArCrArCrGrArCrGrCrUrCrUrUrCrCrGrArUrCrUr(N1:25252525)"
                   "r(N1)r(N1)r(N1)r(N1)r(N1)r(N1)r(N1)r(N1)r(N1)")
OMV632_5P_FIXED = "CUACACGACGCUCUUCCGAUCU"          # fixed RNA before ten random rN
FWD_CBC_001 = "AATGATACGGCGACCACCGAGATCTACACGATTCACGACACACTCTTTCCCTACACGACGCTCTTCCG"  # well A1
RPI01 = "CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"


def _assemble_sites():
    """Derive the library arms from the ordering strings; raise if they do not interlock."""
    if not FWD_CBC_001.startswith(il.P5):
        raise ValueError("forward primer does not begin with P5")
    fwd_tail = FWD_CBC_001[len(il.P5) + 10:]
    adapter_dna = OMV632_5P_FIXED.replace("U", "T")
    overlap = next(n for n in range(min(len(fwd_tail), len(adapter_dna)), 11, -1)
                   if fwd_tail.endswith(adapter_dna[:n]))
    read1_site = fwd_tail + adapter_dna[overlap:]
    if read1_site != il.TRUSEQ_READ1:
        raise ValueError("forward-primer tail plus 5′ adapter is not the TruSeq Read 1 site")
    if not RPI01.startswith(il.P7):
        raise ValueError("RPI primer does not begin with P7")
    i7_arm = revcomp(RPI01[len(il.P7) + 6:])
    if not i7_arm.startswith(OMV630_3APP):
        raise ValueError("RPI 3′ region does not copy the 3′ adapter")
    if revcomp(OMV572_RT) != OMV630_3APP + "C":
        raise ValueError("RT primer is not complementary to the 3′ adapter plus its 3′ ddC")
    return read1_site, i7_arm


READ1_SITE, SMALL_RNA_I1 = _assemble_sites()

FINAL_LIBRARY = Construct([
    seg("P5", il.P5, "p5"),
    seg("ten-base cell index", "C" * 10, "cbc", placeholder=True,
        feature=feature("cell_index", "cell_barcode", "whitelist", whitelist="published well-specific forward primers")),
    seg("TruSeq Read 1 site (forward primer / 5′ RNA adapter)", READ1_SITE, "r1"),
    seg("ten-base UMI", "U" * 10, "umi", placeholder=True,
        feature=feature("umi", "umi", "random")),
    seg("ribosome-protected fragment", "R" * 35, placeholder=True, length_bp=35),
    seg("3-prime adapter / RPI Index 1 arm", SMALL_RNA_I1, "r2"),
    seg("six-base plate index reverse complement", "I" * 6, "cbc", placeholder=True,
        feature=feature("plate_i7", "sample_index", "whitelist", whitelist="published RPI primer set")),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="scRibo-seq library")
RNA_5P_DNA = OMV632_5P_FIXED.replace("U", "T")
FORWARD_FOOTPRINT = max(n for n in range(1, len(RNA_5P_DNA) + 1)
                        if FWD_CBC_001.endswith(RNA_5P_DNA[:n]))
REVERSE_FOOTPRINT = max(n for n in range(1, len(OMV572_RT) + 1)
                        if RPI01.endswith(OMV572_RT[-n:]))
FORWARD_FAMILY = Construct([
    seg("P5", il.P5, "p5"),
    seg("well index", "N" * 10, "cbc", placeholder=True, feature=FINAL_LIBRARY.segments[1].feature),
    seg("forward primer 5′ extension", FWD_CBC_001[len(il.P5) + 10:-FORWARD_FOOTPRINT], "r1"),
    seg("forward primer footprint", FWD_CBC_001[-FORWARD_FOOTPRINT:], "r1"),
], name="Table 1 well forward primer family")
REVERSE_FAMILY = Construct([
    seg("P7", il.P7, "p7"),
    seg("plate index", "N" * 6, "cbc", placeholder=True, feature=FINAL_LIBRARY.segments[-2].feature),
    seg("RPI 3′ arm", RPI01[len(il.P7) + 6:], "r2"),
], name="Table 1 RPI reverse primer family")


def rt_reference():
    return Construct([
        seg("RT primer-derived DNA", OMV572_RT, "r2"),
        FINAL_LIBRARY.segments[4],
        FINAL_LIBRARY.segments[3],
        seg("adapter DNA outside initial footprint", revcomp(RNA_5P_DNA[FORWARD_FOOTPRINT:]), "r1"),
        seg("adapter-derived forward binding site", revcomp(RNA_5P_DNA[:FORWARD_FOOTPRINT]), "r1"),
    ], name="Representative single cDNA after copying the ligated footprint")


def indexing_reference(native):
    extension = PrimerExtension(
        native, FORWARD_FAMILY, FORWARD_FOOTPRINT,
        "The first indexing primer extends from the copied 5′ RNA adapter during the source PCR.")
    copy = extension.product("Representative first well-primer copy")
    duplex = Scene()
    duplex.strand("native cDNA", list(native))
    duplex.anneal("first well-primer copy", list(copy), to="native cDNA",
                  pair=("forward primer footprint", "adapter-derived forward binding site"),
                  unpaired=("P5", "forward primer 5′ extension",
                            *(part.name for part in copy if part.placeholder)))
    # Project onto the region paired to the native cDNA. Upstream forward
    # primer additions are still overhanging at this point.
    start = copy.span("forward primer footprint")[0]
    core = Construct(dna_window(copy, start, len(copy), prefix="", whole_placeholders=True),
                     name="Representative paired cDNA region within indexing PCR")
    return extension, copy, duplex, core


SEQ_PRIMERS = (
    sp.TRUSEQ["R1"],
    sp.custom("Index 1 (i7)", "small-RNA index primer (inferred from RPI 3′ region)", SMALL_RNA_I1,
              "derived from VanInsberghe et al. Supplementary Table 1 RPI primers",
              "Not printed in Table 1; the standard TruSeq Index 1 primer would pair over only 12 nt."),
    sp.TRUSEQ["I2"],
)
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=tuple(p.role for p in SEQ_PRIMERS)):
    raise ValueError("scRibo-seq final library: " + "; ".join(problems))
READ_LENGTHS = {"Read 1": 75, "Index 1 (i7)": 6, "Index 2 (i5)": 10}
SHOW_READ_CONTENT = True
FINAL_CAPTION = "Read 1 begins with the 10-nt UMI and then enters the 30–45-nt footprint. The six-cycle i7 read is the plate index; the ten-cycle i5 read is the well/cell index."
SEQUENCING_INTRO = "The defining paper specifies 75 cycles Read 1, six i7 cycles and ten i5 cycles on NextSeq 500. Identifier cycle spans are derived from the annotated final construct."

_initial = Scene()
_initial.strand("mRNA", [seg("translated mRNA", "R" * 48, placeholder=True)], label="cycloheximide-stalled translating mRNA")
_initial.mark("mRNA", "translated mRNA", "ribosome shields one footprint")
INITIAL_ROWS = tuple(_initial.rows())
INITIAL_NAME = "Single-cell translating mRNA"


def _footprint_scene(*, repaired=False):
    scene = Scene()
    scene.strand("substrate", [seg("RPF", "R" * 35, placeholder=True)],
                 label="Ligation-compatible footprint" if repaired else "MNase-resistant footprint",
                 mod5="p" if repaired else "", mod3="OH" if repaired else "")
    return scene


def _adapter_3p():
    return Construct([seg("3′ adapter", OMV630_3APP, "r2")],
                     name="OMV630_miRNA4_3App " + OMV630_3APP_ORDER)


def _three_prime_geometry(footprint, adapter):
    ready = deepcopy(footprint)
    ready.strand("adapter", list(adapter), label="Pre-adenylated OMV630",
                 mod5="rApp", mod3="ddC")
    ready.ligation_end("substrate", "RPF", kind="single-strand", polarity="3-prime", owner="substrate")
    ready.ligation_end("adapter", "3′ adapter", kind="single-strand", polarity="5-prime", owner="adapter")
    return AdapterLigationGeometry.known(
        "single-strand", ready,
        statement="Supplementary Table 1 prints the 5′ pre-adenylated, 3′ dideoxy-C adapter. Its 5′ end ligates to the footprint 3′-OH.",
    )


def _three_prime_product(footprint, adapter):
    rpf = footprint.strands["substrate"]
    product = Scene()
    product.strand("substrate", [*rpf.segs, *adapter], label="3′-adapter-ligated footprint",
                   mod5=rpf.mod5, mod3="ddC")
    product.junction("substrate", "RPF", "3′ adapter", "RNA ligation")
    return product


def _five_prime_geometry():
    ready5=Scene()
    ready5.strand("substrate",[seg("RPF","R"*35,placeholder=True),seg("3′ adapter",OMV630_3APP)],label="3′-adapter-ligated footprint")
    ready5.strand("adapter",[seg("5′ adapter fixed RNA",OMV632_5P_FIXED),seg("ten-base UMI","U"*10,placeholder=True)],label="5′ RNA adapter with 3′ UMI")
    ready5.ligation_end("substrate","RPF",kind="single-strand",polarity="5-prime",owner="substrate")
    ready5.ligation_end("adapter","ten-base UMI",kind="single-strand",polarity="3-prime",owner="adapter")
    return AdapterLigationGeometry.known("single-strand",ready5,statement="Supplementary Table 1 prints the 5′ RNA adapter with ten random 3′ nucleotides; its 3′ end ligates to the phosphorylated RPF 5′ end.")


def workflow():
    footprint = Scene(); footprint.strand("RPF", [seg("ribosome-protected RNA", "R" * 35, placeholder=True, length_bp=35)], label="MNase-resistant RPF")
    footprint.mark("RPF", "ribosome-protected RNA", "30–45 nt retained after MNase")
    ligated = Scene(); ligated.strand("RNA", [
        seg("5-prime adapter fixed RNA", OMV632_5P_FIXED, "r1"),
        seg("ten-base UMI", "U" * 10, "umi", placeholder=True,
            feature=feature("umi", "umi", "random")),
        seg("RPF", "R" * 35, placeholder=True), seg("3-prime pre-adenylated adapter", OMV630_3APP, "r2")], label="doubly ligated footprint RNA")
    ligated.junction("RNA", "ten-base UMI", "RPF", "RNA ligation")
    ligated.junction("RNA", "RPF", "3-prime pre-adenylated adapter", "RNA ligation")
    ligated.labels("RNA")
    repaired = _footprint_scene(repaired=True)
    indexed = Scene.duplex(list(FINAL_LIBRARY), label="indexed single-cell RPF library")
    # Size selection removes molecules, not sequence features from a retained molecule.
    # Keep the complete indexed construct so the final Workflow state still carries the
    # cell index, UMI and plate index installed in the preceding reaction.
    selected = Scene.duplex(list(FINAL_LIBRARY), label="175–185-bp PAGE-selected library")
    selected.mark("top", "ribosome-protected fragment", "30–40-nt footprint-size selection")
    w = Workflow(MolecularState(INITIAL_NAME, INITIAL_ROWS))
    w.react("Digest exposed RNA with MNase", footprint.rows(), name="Ribosome-protected fragment",
            note="MNase (37 °C, 30 min) leaves the ribosome-shielded footprint in each single-cell well; Proteinase K/EGTA/EDTA/GuSCN stop mix ends digestion.")
    w.react("Repair footprint ends", repaired.rows(), name="Ligatable RPF",
            note="T4 PNK prepares both ends for the two RNA ligations.")
    adapter3 = _adapter_3p()
    g3 = _three_prime_geometry(repaired, adapter3)
    three = _three_prime_product(repaired, adapter3)
    w.ligate_adapter("Ligate the pre-adenylated 3′ RNA adapter",g3,three.rows(),name="3′-adapter-ligated RPF",note="T4 Rnl2(tr) KQ performs the ATP-independent single-strand ligation (4 °C, 18 h). OMV572_miRNA4_RT is then pre-annealed (65 °C → 37 °C → 25 °C) before the 5′ ligation.")
    g5=_five_prime_geometry()
    w.ligate_adapter("Ligate the UMI-bearing 5′ RNA adapter",g5,ligated.rows(),name="Adapter-ligated RPF",note="T4 Rnl1 joins the second single-strand RNA adapter (37 °C, 2 h) to the RT-primer-annealed molecule.")
    w.react("Reverse-transcribe and index each well", indexed.rows(), name="Indexed cDNA library",
            note="Maxima H-minus RT (50 °C, 1 h) extends the pre-annealed RT primer; well forward and RPI reverse primers install cell and plate indices in 10 Q5 PCR cycles.")
    w.react("Pool and footprint-size select", selected.rows(), name="Footprint-selected pool",
            note="PAGE retains the 175–185-bp library band, corresponding to a 30–40-nt insert.")
    return w


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    mrna = graph.input("translated_mrna", "cycloheximide-stalled translating mRNA",
                       MaterialKind.BIOLOGICAL, state=INITIAL_ROWS, primary=True)
    mnase = graph.input("mnase", "micrococcal nuclease", MaterialKind.CATALYST)
    rpf = graph.product("rpf", "ribosome-protected RNA fragment", MaterialKind.MOLECULAR,
                        state=_footprint_scene())
    exposed = graph.product("digested_rna", "MNase-digested exposed RNA", MaterialKind.WASTE)
    graph.react("mnase_digest", "Digest exposed RNA around each ribosome",
                StepKind.DIGESTION, ((mrna, InputRole.TEMPLATE), (mnase, InputRole.CATALYST)),
                (rpf, exposed))
    graph.discard(exposed, "unprotected RNA is digested and does not enter the library")
    pnk = graph.input("pnk", "T4 polynucleotide kinase", MaterialKind.CATALYST)
    repaired = graph.product("repaired_rpf", "Ligation-compatible 5′-phosphate/3′-hydroxyl RPF",
                             MaterialKind.MOLECULAR, state=_footprint_scene(repaired=True))
    graph.react("end_repair", "Repair both footprint ends", StepKind.END_REPAIR,
                ((rpf, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (repaired,),
                reason="The drawing follows the ligation-compatible population. End conversion and occupancy are unassigned.")
    adapter3 = graph.input("adapter_3p", "OMV630_miRNA4_3App pre-adenylated, 3′-ddC-blocked DNA adapter",
                           MaterialKind.ADAPTER,
                           state=_adapter_3p(),
                           source=SOURCE + " Supplementary Table 1")
    rnl2 = graph.input("rnl2", "T4 RNA ligase 2 truncated KQ", MaterialKind.CATALYST)
    lig3 = graph.product("ligated_3p", "3′-adapter-ligated footprint", MaterialKind.MOLECULAR,
                         state=_three_prime_product(repaired.state, adapter3.state))
    graph.react("ligate_3p", "Ligate the pre-adenylated 3′ adapter", StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL),
                 (rnl2, InputRole.CATALYST)), (lig3,),
                geometry=_three_prime_geometry(repaired.state, adapter3.state))
    rt_primer = graph.input("rt_primer", "OMV572_miRNA4_RT primer (complements the 3′ adapter including its ddC)",
                            MaterialKind.OLIGO,
                            state=Construct([seg("OMV572_miRNA4_RT", OMV572_RT)], name="OMV572_miRNA4_RT"),
                            source=SOURCE + " Supplementary Table 1")
    primed = graph.product("primed_3p", "RT-primer-annealed 3′-adapter-ligated footprint",
                           MaterialKind.MOLECULAR)
    graph.react("anneal_rt_primer", "Pre-anneal the RT primer to the 3′ adapter (65 °C 1 min, 37 °C 2 min, 25 °C 2 min)",
                StepKind.HYBRIDIZATION,
                ((lig3, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL)), (primed,))
    adapter5 = graph.input("adapter_5p", "OMV632_miRNA5_5A_10U RNA adapter with ten random 3′ rN (UMI)",
                           MaterialKind.ADAPTER,
                           state=Construct([seg("5′ adapter fixed RNA", OMV632_5P_FIXED, "r1"),
                                            seg("ten-base UMI", "U" * 10, "umi", placeholder=True,
                                                feature=feature("umi", "umi", "random"))],
                                           name="OMV632_miRNA5_5A_10U"),
                           source=SOURCE + " Supplementary Table 1")
    rnl1 = graph.input("rnl1", "T4 RNA ligase 1", MaterialKind.CATALYST)
    doubly = graph.product("doubly_ligated", "doubly adapter-ligated footprint",
                           MaterialKind.MOLECULAR)
    graph.react("ligate_5p", "Ligate the UMI-bearing 5′ adapter", StepKind.LIGATION,
                ((primed, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL),
                 (rnl1, InputRole.CATALYST)), (doubly,),
                geometry=_five_prime_geometry())
    rt = graph.input("reverse_transcriptase", "Maxima H-minus reverse transcriptase",
                     MaterialKind.CATALYST)
    native = rt_reference()
    native_scene = Scene()
    native_scene.strand("cDNA", list(native))
    cdna = graph.product("cdna", "footprint cDNA", MaterialKind.MOLECULAR,
                         state=native_scene, chemical_state=native, inferred=True)
    graph.react("reverse_transcribe", "Reverse-transcribe from the pre-annealed RT primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((doubly, InputRole.TEMPLATE), (doubly, InputRole.SELF_PRIMER),
                 (rt, InputRole.CATALYST)), (cdna,))
    fwd = graph.input("well_forward_primer", "miRv6-PCR_F-cbc well-indexed forward primer family (P5–10-nt cell index–TruSeq Read 1 tail)",
                      MaterialKind.OLIGO, state=FORWARD_FAMILY, source=SOURCE + " Supplementary Table 1")
    rev = graph.input("rpi_reverse_primer", "RPI plate-indexed reverse primer family (P7–6-nt index–3′-adapter complement)",
                      MaterialKind.OLIGO, state=REVERSE_FAMILY, source=SOURCE + " Supplementary Table 1")
    pol = graph.input("pcr_polymerase", "Q5 Hot Start High-Fidelity 2× Master Mix (10 cycles)", MaterialKind.CATALYST)
    tween = graph.input("pcr_tween", "Tween-20 in the reverse-primer PCR mix",
                        MaterialKind.CONDITION, source=SOURCE)
    pcr_reagents = (
        (fwd, InputRole.STRUCTURAL), (rev, InputRole.STRUCTURAL),
        (pol, InputRole.CATALYST), (tween, InputRole.CONDITION),
    )
    extension, copy, duplex, core = indexing_reference(native)
    paired = graph.product("indexed_copied_region", "Inferred paired region after the first well-primer copy",
                           MaterialKind.MOLECULAR, state=duplex, chemical_state=copy, inferred=True)
    graph.react("first_index_copy", "INFERRED — extend the well primer on footprint cDNA",
                StepKind.EXTENSION, ((cdna, InputRole.TEMPLATE), *pcr_reagents), (paired,), geometry=extension)
    indexed = graph.product("indexed_library", "indexed scRibo-seq library",
                            MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("index_pcr", "INFERRED — amplify the paired region within the same indexing PCR", StepKind.PCR,
                ((paired, InputRole.TEMPLATE), *pcr_reagents), (indexed,),
                geometry=PCRGeometry.exact(
                    core,
                    PCRPrimer("well forward family", FORWARD_FAMILY.top(), FORWARD_FOOTPRINT),
                    PCRPrimer("RPI reverse family", REVERSE_FAMILY.top(), REVERSE_FOOTPRINT),
                    statement="The first well-primer copy exposes the RPI binding interval. "
                              "The shown paired region excludes the previously installed forward overhang."))
    other_wells = graph.input("other_indexed_wells", "Other indexed wells on the same plate",
                              MaterialKind.MOLECULAR)
    pool = graph.product("indexed_plate_pool", "Pooled indexed products and plate oil",
                         MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
    graph.react("pool_indexed_wells", "Collect the indexed wells into a plate pool", StepKind.POOL,
                ((indexed,InputRole.TEMPLATE),(other_wells,InputRole.TEMPLATE)), (pool,))
    extract = graph.input("concentration_conditions", "Phase separation and solvent concentration",
                          MaterialKind.CONDITION)
    aqueous = graph.product("aqueous_plate_pool", "Concentrated aqueous library fraction",
                            MaterialKind.MOLECULAR,state=pool.state)
    phases = graph.product("excluded_plate_phases", "Excluded oil and solvent workup fractions",
                           MaterialKind.WASTE)
    graph.react("recover_plate_aqueous", "Separate and concentrate the aqueous library phase",
                StepKind.CLEANUP, ((pool,InputRole.TEMPLATE),(extract,InputRole.CONDITION)),
                (aqueous,phases),changes_molecule=False)
    graph.discard(phases,"Physical fractions outside the concentrated aqueous library.")
    beads = graph.input("library_ampure", "Diluted AMPure XP for pooled library cleanup",
                        MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_plate_pool", "Plate pool recovered in LoTET",
                            MaterialKind.MOLECULAR,state=aqueous.state)
    waste = graph.product("pooled_ampure_waste", "Excluded AMPure workup material", MaterialKind.WASTE)
    graph.react("clean_plate_pool", "Bead-clean the plate pool and recover it in LoTET",
                StepKind.CLEANUP, ((aqueous,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                (cleaned,waste),changes_molecule=False)
    graph.discard(waste,"Outside the bead-recovered library fraction.")
    gel_input = graph.product("page_aliquot", "Half of the recovered library pool for PAGE",
                              MaterialKind.MOLECULAR,state=cleaned.state)
    remainder = graph.product("page_remainder", "Other half of the recovered library pool",
                              MaterialKind.MOLECULAR,state=cleaned.state)
    graph.react("allocate_page", "Take half of the bead-cleaned pool into PAGE", StepKind.SPLIT,
                ((cleaned,InputRole.TEMPLATE),), (gel_input,remainder),changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,"Outside the reported gel allocation."))
    page = graph.input("page_selection", "175–185-bp PAGE selection", MaterialKind.SELECTION)
    selected = graph.product("excised_page_band", "Excised footprint-sized PAGE band", MaterialKind.MOLECULAR,
                             state=FINAL_LIBRARY)
    offsize = graph.product("offsize_library", "off-size library molecules", MaterialKind.WASTE)
    graph.react("size_select", "Select the footprint-sized library band", StepKind.SELECTION,
                ((gel_input, InputRole.TEMPLATE), (page, InputRole.SELECTION)),
                (selected, offsize))
    graph.discard(offsize, "molecules outside the 175–185-bp PAGE band are excluded")
    crushed = graph.product("crushed_page_band", "Crushed gel containing the selected DNA band",
                            MaterialKind.MOLECULAR, state=selected.state)
    graph.react("crush_page_band", "Crush the excised footprint library band",
                StepKind.GENERIC, ((selected, InputRole.TEMPLATE),), (crushed,),
                changes_molecule=False)
    elution_buffer = graph.input("page_elution_buffer", "LoTET/ammonium acetate, overnight at 4 °C",
                                 MaterialKind.CONDITION)
    eluate = graph.product("page_eluate", "DNA eluted from the crushed PAGE band",
                           MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
    gel_residue = graph.product("page_residue", "Gel material excluded from the eluate",MaterialKind.WASTE)
    graph.react("elute_page_band", "Elute library DNA from the crushed gel",StepKind.EXTRACTION,
                ((crushed,InputRole.TEMPLATE),(elution_buffer,InputRole.CONDITION)),
                (eluate,gel_residue),changes_molecule=False)
    graph.discard(gel_residue,"Outside the recovered gel eluate.")
    ethanol = graph.input("page_ethanol", "Ethanol precipitation",MaterialKind.SELECTION)
    library = graph.product("library", FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY)
    unretained = graph.product("page_precipitation_waste", "Unretained precipitation fraction",
                               MaterialKind.WASTE)
    graph.react("precipitate_page_eluate", "Precipitate the eluted DNA with ethanol",StepKind.CLEANUP,
                ((eluate,InputRole.TEMPLATE),(ethanol,InputRole.SELECTION)),
                (library,unretained),changes_molecule=False)
    graph.discard(unretained,"Excluded from the precipitated sequencing library.")
    graph.sequence(library, SequencingPlan(library=FINAL_LIBRARY,
                                            primers=tuple(SEQ_PRIMERS),
                                            acquired_roles=tuple(READ_LENGTHS),
                                            read_lengths=READ_LENGTHS,
                                            read_uses={"Read 1": "extract_then_include",
                                                       "Index 1 (i7)": "demultiplex",
                                                       "Index 2 (i5)": "extract"}))
    graph.annotate(SourceDiscrepancy(
        "library", "Order of identifiers in the processed barcode record",
        (SourceClaim("VanInsberghe et al., Methods, Read processing",
                     "Describes moving the Read 1 UMI to the start of the cell barcode in Read 2."),
         SourceClaim("Author workflow fc5579b, moveUMI.pl lines 74–86 and scRibo.config lines 16–22",
                     "Appends the UMI to the end of the cell barcode. STARSolo extracts the cell barcode first and the UMI second.")),
        "The read diagram shows the acquisition positions. For the released processing workflow, the cell barcode occupies processed bases 1–10 and the UMI occupies bases 11–20.",
        "The script writes the barcode followed by the UMI, and the matching STARSolo configuration uses those same positions.",
        "The paper does not pin the exact processing commit used for every library.",
        slot=AnnotationSlot.SEQUENCING))
    graph.declare_reviewed_scope((
        "translated_mrna", "mnase", "mnase_digest", "pnk", "end_repair", "adapter_3p",
        "rnl2", "ligate_3p", "rt_primer", "anneal_rt_primer", "adapter_5p", "rnl1", "ligate_5p",
        "reverse_transcriptase", "reverse_transcribe", "well_forward_primer",
        "rpi_reverse_primer", "pcr_polymerase", "pcr_tween", "first_index_copy", "indexed_copied_region", "index_pcr", "page_selection",
        "size_select", "crush_page_band", "page_elution_buffer", "elute_page_band", "page_ethanol",
        "precipitate_page_eluate", "library", "other_indexed_wells", "pool_indexed_wells", "concentration_conditions",
        "recover_plate_aqueous", "library_ampure", "clean_plate_pool", "allocate_page"), SOURCE)
    return graph.require_publishable()
