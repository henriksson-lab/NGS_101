"""Li et al. 2017 long-read ChIA-PET molecular model."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from proximity_linker import ThreePrimeBridgeLinker
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import role

def seg(name,top,tag=None,**kw):return Segment(name,top,tag,**kw)

NOT_REPORTED = "Li et al. do not report which Nextera N7xx/N5xx index pair each library used"
_PPC_REASON = ("Li et al. Step 67 adds Nextera PPC with the i7 and i5 index primers. The index "
               "primers carry the Nextera Index Kit formulas from Illumina Adapter Sequences "
               "(1000000002694 v00). Illumina names PPC in the Nextera DNA guide 15027987 v01 "
               "but does not publish its oligo sequences, so PPC is drawn without bases.")
PCR_PRIMER_EXCEPTIONS = {step: _PPC_REASON
                         for step in ("library_pcr", "library_pcr_tube2", "library_pcr_tube3")}
TITLE = "Long-read ChIA-PET — bridge-linked chromatin contacts"
NOTES = "01_long-read-chia-pet.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/nprot.2017.012">'
          'Li et al., <i>Nature Protocols</i> (2017)</a>.')
SUMMARY = ("The two Nextera-facing reads enter opposite contact tags. The source describes "
           "paired 150- or 250-base runs. The biotin bridge marks linker-bearing inserts "
           "enriched after tagmentation.")
CAVEAT = ("Original Methods (PMC5537732, workflow overview) place crosslink reversal and DNA release before Tn5 tagmentation; the graph now includes that transition. "
          "The bridge-linker bases and modification are published. INFERRED — one S5/S7-bearing precursor illustrates the 72 °C fill-in and common indexed-primer sites for the named Nextera kit. The index primers are drawn from the Nextera Index Kit primer formulas in Illumina Adapter Sequences (8-base i7 and i5 indexes; inferred). " + NOT_REPORTED + ". Illumina does not publish the PPC oligo sequences.")

INDEX_WIDTH = 8  # Nextera Index Kit N7xx/N5xx, Illumina Adapter Sequences 1000000002694 v00


def index_slot(name, key):
    return seg(name, "N" * INDEX_WIDTH, "cbc", placeholder=True, inferred=True,
               feature=feature(key, "sample_index", "fixed",
                               note="Nextera Index Kit 8-base index; " + NOT_REPORTED))


BRIDGE_F = "CGCGATATCTTATCTGACT"
BRIDGE_R = "GTCAGATAAGATATCGCGT"
BRIDGE = ThreePrimeBridgeLinker("biotin bridge linker", BRIDGE_F, BRIDGE_R,
                                overhang="T", modified_top_position=9)

def contact_segments() -> list[Segment]:
    core = BRIDGE.top_core
    return [
        seg("left contact tag", "X" * 28, placeholder=True),
        seg("left A:T ligation junction", "A", bottom="T"),
        seg("bridge core left", core[:9], "cbc"),
        seg("internal biotin-dT", core[9], "umi"),
        seg("bridge core right", core[10:], "cbc"),
        seg("right T:A ligation junction", "T", bottom="A"),
        seg("right contact tag", "X" * 28, placeholder=True),
    ]

CONTACT = Construct(contact_segments(), name="DNA–bridge–DNA proximity product")
# Explicit conditional reference for the named FC-121-1031 Nextera DNA kit.
# Source gives i5/i7 primer roles; the Nextera Index Kit primer formulas (Illumina
# Adapter Sequences) give the bodies and 8-base index width. The member is not reported.
FINAL_LIBRARY=Construct([
 seg("conditional P5",il.P5,"p5",inferred=True),
 index_slot("i5 index (8 nt; member not reported)","chia_i5"),
 seg("conditional S5",nx.S5,"s5",inferred=True),seg("conditional left mosaic end",nx.ME,"me",inferred=True),
 *contact_segments(),
 seg("conditional right mosaic end",nx.ME_RC,"me",inferred=True),seg("conditional S7 reverse complement",nx.S7_RC,"s7",inferred=True),
 index_slot("i7 index reverse complement (8 nt; member not reported)","chia_i7"),
 seg("conditional P7 reverse complement",il.P7_RC,"p7",inferred=True)],name="Conditional source-kit-compatible long-read ChIA-PET reference")
SEQ_PRIMERS=(sp.NEXTERA["R1"],sp.NEXTERA["R2"])
if sp.verify(FINAL_LIBRARY,SEQ_PRIMERS,required_roles=("Read 1","Read 2")):
 raise ValueError("Conditional Nextera reference primers do not land")
SHOW_READ_CONTENT=False
READ_SPECS=(sp.read_spec("Read 1","150 or250;source alternatives","contact-tag side A; bridge may be reached","include"),
 sp.read_spec("Read 2","150 or250;source alternatives","contact-tag side B; bridge may be reached","include"),
 sp.read_spec("Index 1 (i7)",None,"8-base i7 index; member and index-read cycles not reported by Li et al.","undetermined"),
 sp.read_spec("Index 2 (i5)",None,"8-base i5 index; member and index-read cycles not reported by Li et al.","undetermined"))
FINAL_CAPTION = ("INFERRED — Nextera Index Kit ends with 8-base indexes whose members Li et al. do not report. A bridge-containing proximity product after Nextera tagmentation, "
                 "streptavidin selection and indexed PCR.")
SEQUENCING_INTRO = ("Paired reads enter from the two Tn5 ends. The source describes 2 × 150 or 2 × 250 base reads; Li et al. do not report the run settings or index-read cycles. A bridge sequence identifies a linker-bearing fragment; it does not by itself establish a biological contact.")
TAGMENTATION = (55, 5)
MAX_PCR_CYCLES = 13


def index_primer_scene(which: str) -> Scene:
    """Nextera Index Kit PCR primer formula (Illumina Adapter Sequences)."""
    sc = Scene()
    if which == "i7":
        parts = [seg("P7", il.P7, "p7", inferred=True), index_slot("i7 index (8 nt)", "chia_i7"),
                 seg("S7 arm", nx.S7, "s7", inferred=True)]
    else:
        parts = [seg("P5", il.P5, "p5", inferred=True), index_slot("i5 index (8 nt)", "chia_i5"),
                 seg("S5 arm", nx.S5, "s5", inferred=True)]
    sc.strand(which + " primer", parts, label="Nextera " + which + " index primer formula")
    return sc


def contact_scene() -> Scene:
    sc = Scene.duplex(list(CONTACT), label="proximity product")
    sc.junction("top", "left A:T ligation junction", "bridge core left", "left seal")
    sc.junction("top", "right T:A ligation junction", "right contact tag", "right seal")
    sc.junction("bottom", "left contact tag'", "left A:T ligation junction'", "left seal")
    sc.junction("bottom", "bridge core right'", "right T:A ligation junction'", "right seal")
    sc.mark("top", "internal biotin-dT", "streptavidin handle")
    return sc


def independent_loci():
 sc=Scene()
 sc.strand("A",[role("protein-associated genomic locus A")],label="independent genomic locus A")
 sc.strand("B",[role("protein-associated genomic locus B")],label="independent genomic locus B")
 return sc


def prepared_fragments(*, tailed=False):
    """Show two independent duplexes with source-supported end geometry."""
    scene = Scene()
    for locus in ("A", "B"):
        top = "fragment " + locus + " top"
        bottom = "fragment " + locus + " bottom"
        core = Segment("genomic interval " + locus, "X" * 24, placeholder=True,
                       note="Symbolic sequence and width")
        opposite, = complement_segments([core])
        top_parts = [core]
        bottom_parts = [opposite]
        if tailed:
            top_parts.append(Segment("top 3′ dA " + locus, "A"))
            bottom_parts.append(Segment("bottom 3′ dA " + locus, "A"))
        scene.strand(top, top_parts, label="Independent duplex " + locus)
        scene.anneal(bottom, bottom_parts, to=top, pair=(opposite.name, core.name),
                     label="Paired strand")
        if tailed:
            scene.ligation_end(top, top_parts[-1].name, kind="cohesive", polarity="3-prime")
            scene.ligation_end(bottom, bottom_parts[-1].name, kind="cohesive", polarity="3-prime")
    return scene


def _tagged_contact_parts():
    """Split the variable flanks to retain both exposed genomic end regions."""
    parts = contact_segments()
    left = seg("exposed left genomic end", "N" * nx.TAGMENTATION_GAP,
               placeholder=True, inferred=True)
    right = seg("exposed right genomic end", "N" * nx.TAGMENTATION_GAP,
                placeholder=True, inferred=True)
    core = [
        seg(parts[0].name, parts[0].top[nx.TAGMENTATION_GAP:], placeholder=True),
        *parts[1:-1],
        seg(parts[-1].name, parts[-1].top[nx.TAGMENTATION_GAP:], placeholder=True),
    ]
    return left, core, right


def tagmented_precursor():
    """One conditional heterologous transferred-end geometry before copying."""
    left, core, right = _tagged_contact_parts()
    scene = Scene()
    scene.strand("top", [
        seg("transferred S5", nx.S5, "s5", inferred=True),
        seg("left mosaic end", nx.ME, "me", inferred=True),
        left, *core,
    ], label="S5-transferred contact strand")
    scene.anneal("bottom", [
        seg("transferred S7", nx.S7, "s7", inferred=True),
        seg("right mosaic end", nx.ME, "me", inferred=True),
        right, *complement_segments(core),
    ], to="top", pair=("bridge core left'", "bridge core left"),
        label="S7-transferred contact strand")
    scene.mark("top", left.name, "exposed template beside the recessed end")
    scene.mark("bottom", right.name, "exposed template beside the recessed end")
    return scene


def filled_contact() -> Construct:
    """Regional opposed copying adds complements of both transferred ends."""
    left, core, right = _tagged_contact_parts()
    return Construct([
        seg("S5 primer site", nx.S5, "s5", inferred=True),
        seg("left mosaic end", nx.ME, "me", inferred=True),
        left, *core, right,
        seg("right mosaic end reverse complement", nx.ME_RC, "me", inferred=True),
        seg("S7 primer site reverse complement", nx.S7_RC, "s7", inferred=True),
    ], name="conditional Nextera contact after initial fill-in")


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    chromatin = graph.input(
        "crosslinked_chromatin", "dual-cross-linked chromatin", MaterialKind.BIOLOGICAL,
        state=independent_loci(), primary=True)
    sonication = graph.input("sonication", "chromatin-sonication condition",
                             MaterialKind.CONDITION)
    fragments = graph.product("chromatin_fragments", "sonicated cross-linked chromatin",
                              MaterialKind.MOLECULAR, state=chromatin.state)
    graph.react("fragment", "Sonicate dual-cross-linked chromatin",
                StepKind.FRAGMENTATION,
                ((chromatin, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)),
                (fragments,))
    antibody = graph.input("target_antibody", "target-specific antibody and capture beads",
                           MaterialKind.SELECTION)
    enriched = graph.product("enriched_chromatin", "protein-associated chromatin fragments",
                             MaterialKind.MOLECULAR, state=fragments.state)
    flowthrough = graph.product("ip_flowthrough", "unbound chromatin fragments",
                                MaterialKind.WASTE)
    graph.react("immunoprecipitate", "Immunoprecipitate protein-associated chromatin",
                StepKind.AFFINITY_CAPTURE,
                ((fragments, InputRole.TEMPLATE), (antibody, InputRole.SELECTION)),
                (enriched, flowthrough))
    graph.discard(flowthrough, "is not retained by the protein-directed immunoprecipitation")
    repair_mix = graph.input("end_repair_mix", "DNA end-repair enzyme mix",
                             MaterialKind.CATALYST)
    repaired = graph.product("end_repaired", "end-repaired chromatin fragments",
                             MaterialKind.MOLECULAR, state=prepared_fragments())
    graph.react("end_repair", "Repair immunoprecipitated DNA ends", StepKind.END_REPAIR,
                ((enriched, InputRole.TEMPLATE), (repair_mix, InputRole.CATALYST)),
                (repaired,))
    tailing_polymerase = graph.input("tailing_polymerase", "dA-tailing polymerase",
                                     MaterialKind.CATALYST)
    dntp = graph.input("datp", "dATP tailing nucleotide", MaterialKind.MOLECULAR)
    tailed = graph.product("da_tailed", "3′-dA-tailed chromatin fragments",
                           MaterialKind.MOLECULAR, state=prepared_fragments(tailed=True))
    graph.react("da_tail", "Add one 3′ dA to repaired chromatin ends", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (dntp, InputRole.STRUCTURAL),
                 (tailing_polymerase, InputRole.CATALYST)), (tailed,))
    bridge = graph.input("bridge_linker", "published double-ended biotin bridge linker",
                         MaterialKind.ADAPTER, state=BRIDGE.scene())
    ligase = graph.input("bridge_ligase", "bridge-linker DNA ligase",
                         MaterialKind.CATALYST)
    contact = graph.product("bridge_contact", CONTACT.name, MaterialKind.MOLECULAR,
                            state=contact_scene())
    graph.react("bridge_ligation", "Join two dA-tailed fragments through the bridge linker",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (bridge, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (contact,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, BRIDGE.scene(),
                    statement="The published phosphorylated bridge duplex exposes one 3′ dT at each end for ligation to genomic 3′ dA ends."))
    release_scope = SOURCE + " Procedure steps 39–42"
    bead_fraction = graph.product("post_ligation_beads", "Magnet-retained proximity ligation beads",
                                  MaterialKind.MOLECULAR, state=contact.state)
    initial_liquid = graph.product("post_ligation_supernatant", "Removed ligation supernatant",
                                   MaterialKind.WASTE)
    graph.react("remove_ligation_supernatant", "Magnetically retain the beads after proximity ligation",
                StepKind.SPLIT, ((contact, InputRole.TEMPLATE),),
                (bead_fraction, initial_liquid), changes_molecule=False, source=release_scope)
    graph.discard(initial_liquid, "The defining procedure discards this supernatant before elution.")
    elution_buffer = graph.input("chip_elution_buffer", "ChIP Elution Buffer and 65 °C incubation",
                                 MaterialKind.CONDITION)
    first_eluate = graph.product("chip_first_eluate", "Transferred 200 µL ChIP eluate",
                                  MaterialKind.MOLECULAR, state=contact.state)
    eluted_beads = graph.product("beads_after_first_elution", "Magnet-retained beads after first elution",
                                 MaterialKind.MOLECULAR)
    graph.react("elute_chip_complexes", "Elute the protein–DNA complexes and transfer the supernatant",
                StepKind.EXTRACTION, ((bead_fraction, InputRole.TEMPLATE),
                                      (elution_buffer, InputRole.CONDITION)),
                (first_eluate, eluted_beads), source=release_scope)
    eb = graph.input("chip_elution_eb", "Buffer EB for the second bead recovery",
                     MaterialKind.CONDITION)
    second_eluate = graph.product("chip_second_eluate", "Transferred 400 µL Buffer EB eluate",
                                   MaterialKind.MOLECULAR, state=contact.state)
    spent_beads = graph.product("chip_spent_beads", "Beads after the Buffer EB recovery",
                                MaterialKind.MOLECULAR)
    graph.react("recover_chip_eb", "Recover the second supernatant from the same beads",
                StepKind.EXTRACTION, ((eluted_beads, InputRole.TEMPLATE), (eb, InputRole.CONDITION)),
                (second_eluate, spent_beads), source=release_scope)
    graph.mark_terminal(Terminal(spent_beads.id, Disposition.UNRESOLVED,
                                 "Outside the combined eluate; any bead-associated remainder is unassigned."))
    pooled_eluate = graph.product("chip_combined_eluate", "Combined 600 µL protein–DNA eluate",
                                   MaterialKind.MOLECULAR, state=contact.state)
    graph.react("pool_chip_eluates", "Combine both recovered eluates before protein digestion",
                StepKind.POOL, ((first_eluate, InputRole.TEMPLATE),
                                 (second_eluate, InputRole.TEMPLATE)),
                (pooled_eluate,), changes_molecule=False, source=release_scope)
    protease = graph.input("release_proteinase_k", "Source Proteinase K", MaterialKind.CATALYST)
    decrosslinking = graph.input("decrosslinking", "Source overnight incubation for crosslink reversal",
                                 MaterialKind.CONDITION)
    released = graph.product("released", "Released bridge-ligated DNA and reaction companions",
                             MaterialKind.MOLECULAR, state=contact.state)
    graph.react("release_dna", "Digest proteins and reverse crosslinks in the combined eluate",
                StepKind.DEPROTEINIZATION, ((pooled_eluate, InputRole.TEMPLATE),
                                             (protease, InputRole.CATALYST),
                                             (decrosslinking, InputRole.CONDITION)),
                (released,), source=release_scope)
    graph.declare_reviewed_scope((
        "remove_ligation_supernatant", "chip_elution_buffer", "elute_chip_complexes",
        "chip_elution_eb", "recover_chip_eb", "pool_chip_eluates", "release_proteinase_k",
    ), release_scope)
    solvent = graph.input("extraction_solvent", "Phenol–chloroform–isoamyl alcohol",
                          MaterialKind.SELECTION)
    aqueous = graph.product("extracted_dna", "Transferred upper aqueous phase",
                            MaterialKind.MOLECULAR, state=released.state)
    separated = graph.product("extraction_waste", "Material left in the phase-separation tube",
                              MaterialKind.WASTE)
    graph.react("extract_released_dna", "Extract released DNA and transfer the aqueous phase",
                StepKind.CLEANUP, ((released, InputRole.TEMPLATE), (solvent, InputRole.SELECTION)),
                (aqueous, separated), changes_molecule=False)
    graph.discard(separated, "Left behind when the aqueous phase is transferred.")
    precipitant = graph.input("dna_precipitant", "Sodium acetate, GlycoBlue and isopropanol",
                              MaterialKind.SELECTION)
    recovered = graph.product("recovered_contact_dna", "Washed and resuspended DNA pellet",
                              MaterialKind.MOLECULAR, state=aqueous.state)
    removed = graph.product("precipitation_waste", "Precipitation supernatant and pellet washes",
                            MaterialKind.WASTE)
    graph.react("recover_precipitated_dna", "Precipitate, wash and resuspend the extracted DNA",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (precipitant, InputRole.SELECTION)),
                (recovered, removed), changes_molecule=False)
    graph.discard(removed, "Removed while recovering the precipitated DNA.")
    graph.declare_reviewed_scope(("extraction_solvent", "extract_released_dna",
                                  "dna_precipitant", "recover_precipitated_dna"),
                                 "Defining protocol, Steps 43–49")
    loaded_adapter = graph.input("loaded_nextera_adapter", "Nextera DNA kit (FC-121-1031) transposome loaded with S5–ME and S7–ME adapters (standard Nextera chemistry, inferred)",
                                 MaterialKind.ADAPTER, inferred=True)
    tn5 = graph.input("tn5", "Nextera Tagment DNA Enzyme", MaterialKind.CATALYST)
    tagment_conditions = graph.input("tagment_conditions", "55 °C for 5 min in 1× Tagmentation buffer", MaterialKind.CONDITION)
    tagged = graph.product("tagmented_contact", "tagmented bridge-containing contact fragments",
                           MaterialKind.MOLECULAR, state=tagmented_precursor())
    tn5_waste = graph.product("tn5_waste", "candidate non-library tagmentation products",
                              MaterialKind.MOLECULAR)
    graph.react("tagment", "INFERRED representative — tagment bridge-linked contacts",
                StepKind.TAGMENTATION,
                ((recovered, InputRole.TEMPLATE), (loaded_adapter, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST), (tagment_conditions, InputRole.CONDITION)), (tagged, tn5_waste))
    graph.mark_terminal(Terminal(tn5_waste.id, Disposition.UNRESOLVED, "Candidate insertion products and physical recovery have not been resolved; capture is represented separately."))
    zymo=graph.input("post_tn5_cleanup","Steps51–56:Zymo GenomicDNA Clean&Concentrator column",MaterialKind.SELECTION)
    cleaned_tn5=graph.product("cleaned_tagmented","column-recovered tagmented contact products",MaterialKind.MOLECULAR,state=tagged.state)
    zymo_waste=graph.product("post_tn5_waste","column flowthrough and wash fractions",MaterialKind.WASTE)
    graph.react("purify_tagmented","Purify tagmented DNA before bridge capture",StepKind.CLEANUP,((tagged,InputRole.TEMPLATE),(zymo,InputRole.SELECTION)),(cleaned_tn5,zymo_waste))
    graph.discard(zymo_waste,"Physically separated by the source column transfers; molecular partition remains unassigned.")
    qc_volume = graph.input("tagment_qc_volume", "Step 56: 1 µL from the column eluate",
                            MaterialKind.CONDITION)
    qc = graph.product("tagment_size_qc", "Analytical aliquot for High Sensitivity Bioanalyzer",
                       MaterialKind.QC, state=cleaned_tn5.state)
    capture_input = graph.product("tagment_capture_input", "Column-recovered DNA remaining after QC sampling",
                                  MaterialKind.MOLECULAR, state=cleaned_tn5.state)
    graph.react("allocate_tagment_qc", "Reserve a tagmentation size-check aliquot",
                StepKind.SAMPLING, ((cleaned_tn5, InputRole.TEMPLATE), (qc_volume, InputRole.CONDITION)),
                (qc, capture_input), changes_molecule=False)
    chip = graph.input("tagment_size_chip", "High Sensitivity DNA Bioanalyzer chip",
                       MaterialKind.CONDITION)
    qc_result = graph.product("tagment_size_result", "Measured tagmentation fragment-size profile",
                              MaterialKind.QC)
    graph.react("measure_tagment_size", "Check fragment sizes in the withdrawn aliquot",
                StepKind.GENERIC, ((qc,InputRole.TEMPLATE),(chip,InputRole.CONDITION)),
                (qc_result,),changes_molecule=False)
    graph.mark_terminal(Terminal(qc_result.id, Disposition.QC,
                                 "Step 56 measures the sample separately from capture input."))
    graph.declare_reviewed_scope((chip.id,"measure_tagment_size"),SOURCE+" Procedure step 56")
    streptavidin = graph.input("streptavidin", "M280 streptavidin beads, iBlock and sheared-genomic-DNA surface blocking; source B&W washes",
                               MaterialKind.SELECTION)
    captured = graph.product("captured_contact", "biotin-bridge-bearing tagmented fragments",
                             MaterialKind.MOLECULAR, state=tagged.state)
    unretained = graph.product("capture_supernatant", "Unretained capture supernatant",
                               MaterialKind.WASTE)
    graph.react("capture_bridge", "Capture fragments retaining the internal biotin bridge",
                StepKind.AFFINITY_CAPTURE,
                ((capture_input, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (captured, unretained))
    graph.discard(unretained, "Physically excluded at the magnetic separation.")
    wash_stock = graph.input("capture_wash_buffer", "2× SSC with 0.5% SDS", MaterialKind.CONDITION)
    intermediate = graph.product("ssc_beads", "Beads after five SSC/SDS washes",
                                 MaterialKind.MOLECULAR, state=captured.state)
    ssc_waste = graph.product("ssc_waste", "Removed SSC/SDS supernatants", MaterialKind.WASTE)
    graph.react("wash_ssc", "Wash captured DNA on the beads five times with SSC/SDS",
                StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (wash_stock, InputRole.CONDITION)),
                (intermediate, ssc_waste))
    graph.discard(ssc_waste, "Separated during the source magnetic washes.")
    bw = graph.input("capture_final_wash_buffer", "1× Binding & Washing buffer and water",
                     MaterialKind.CONDITION)
    washed = graph.product("washed_contact", "DNA-bearing beads resuspended in 30 µL water",
                           MaterialKind.MOLECULAR, state=intermediate.state)
    bw_waste = graph.product("bw_waste", "Removed Binding & Washing supernatants", MaterialKind.WASTE)
    graph.react("wash_bw", "Wash twice in Binding & Washing buffer and resuspend",
                StepKind.CLEANUP, ((intermediate, InputRole.TEMPLATE), (bw, InputRole.CONDITION)),
                (washed, bw_waste))
    graph.discard(bw_waste, "Separated before resuspending the PCR precursor.")
    pcr_tubes = ("", "_tube2", "_tube3")
    beads_by_tube = tuple(
        graph.product("pcr_beads" + suffix, f"10 µL bead aliquot for PCR tube {tube}",
                      MaterialKind.MOLECULAR, state=washed.state)
        for tube, suffix in enumerate(pcr_tubes, start=1)
    )
    graph.react("allocate_pcr_beads", "Divide the washed beads among three PCR tubes",
                StepKind.SPLIT, ((washed, InputRole.TEMPLATE),), beads_by_tube,
                changes_molecule=False, source=SOURCE + " Procedure step 67")
    indexing_source = SOURCE + " Step 67 and Illumina Nextera DNA 15027987 v01 pp. 13–14, 25"
    ppc = graph.input("ppc_primers", "Nextera PCR Primer Cocktail (PPC; Illumina does not publish its oligo sequences)",
                      MaterialKind.OLIGO, source=indexing_source)
    forward = graph.input("pcr_forward", "Nextera i5 index primer (N5xx; 8-base member not reported by Li et al.)",
                          MaterialKind.OLIGO, source=indexing_source, inferred=True, state=index_primer_scene("i5"))
    reverse = graph.input("pcr_reverse", "Nextera i7 index primer (N7xx; 8-base member not reported by Li et al.)",
                          MaterialKind.OLIGO, source=indexing_source, inferred=True, state=index_primer_scene("i7"))
    polymerase = graph.input("pcr_polymerase", "Nextera PCR Master Mix (NPM)",
                             MaterialKind.CATALYST, source=indexing_source)
    filled = filled_contact()
    primer_sites = PCRGeometry.exact(
        filled, PCRPrimer("i5 primer shared S5 arm", nx.S5, len(nx.S5)),
        PCRPrimer("i7 primer shared S7 arm", nx.S7, len(nx.S7)),
        statement="Canonical Nextera 3′ arms face inward after fill-in. The full primers add P5 or P7 "
                  "and an 8-base index (Illumina Adapter Sequences). " + NOT_REPORTED + "; "
                  "Illumina does not publish the PPC oligo sequences.")
    libraries = []
    for tube, (suffix, selected_beads) in enumerate(zip(pcr_tubes, beads_by_tube), start=1):
        fill_product = graph.product("filled_contact" + suffix, filled.name, MaterialKind.MOLECULAR,
                                     state=filled, inferred=True)
        graph.react("fill_contact" + suffix, f"INFERRED within PCR — fill the opposed ends in tube {tube}",
                    StepKind.EXTENSION, ((selected_beads, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST)),
                    (fill_product,), source=indexing_source)
        library = graph.product("sequencing_library" + suffix, f"Indexed contact library from tube {tube}",
                                MaterialKind.LIBRARY, state=FINAL_LIBRARY)
        graph.react("library_pcr" + suffix, f"INFERRED reference product — index-amplify filled contacts in tube {tube}",
                    StepKind.PCR,
                    ((fill_product, InputRole.TEMPLATE), (ppc,InputRole.STRUCTURAL), (forward, InputRole.STRUCTURAL),
                     (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                    (library,), geometry=primer_sites, source=indexing_source)
        graph.declare_reviewed_scope(("fill_contact" + suffix, "library_pcr" + suffix),
                                     indexing_source)
        libraries.append(library)
    graph.annotate(SourceDiscrepancy(
        "library_pcr", "Index numbering in the original Step 67 reagent table",
        (SourceClaim("Li et al. Procedure step 67 table", "Labels both the i7 and i5 primers Index 1"),
         SourceClaim("Illumina Nextera DNA 15027987 v01, pp. 13–14 and 25",
                     "Index 1 supplies i7, and Index 2 supplies i5")),
        "The graph labels the two independently added primers by their i7 and i5 roles.",
        "The original specifies both roles separately, and the manufacturer stocks match those roles.",
        NOT_REPORTED + ", or the index-read cycles."))

    cleanup_source = SOURCE + " Procedure step 69 and Box 3, steps 2–8"
    combined = graph.product("pooled_contact_pcr", "Combined products of the three PCR tubes",
                             MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("pool_contact_pcr", "Combine the three PCR products for bead cleanup", StepKind.POOL,
                tuple((library, InputRole.TEMPLATE) for library in libraries), (combined,),
                changes_molecule=False, source=cleanup_source)
    cleanup = graph.input("post_pcr_cleanup", "270 µL AMPure XP for the pooled PCR product",
                          MaterialKind.SELECTION, source=cleanup_source)
    bound = graph.product("pcr_bound_on_beads", "Amplified library retained on AMPure XP",
                          MaterialKind.MOLECULAR, state=combined.state)
    initial_supernatant = graph.product("pcr_cleanup_supernatant", "Removed PCR cleanup supernatant",
                                       MaterialKind.WASTE)
    graph.react("bind_pcr_cleanup", "Bind the pooled PCR product and remove the supernatant",
                StepKind.AFFINITY_CAPTURE,
                ((combined, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (bound, initial_supernatant), source=cleanup_source)
    graph.discard(initial_supernatant, "Removed while the amplified DNA stays on the beads.")
    ethanol = graph.input("post_pcr_ethanol", "Two 400 µL washes of freshly prepared 80% ethanol",
                          MaterialKind.CONDITION, source=cleanup_source)
    washed = graph.product("pcr_washed_beads", "Washed AMPure beads bearing the library",
                           MaterialKind.MOLECULAR, state=bound.state)
    cleanup_waste = graph.product("pcr_cleanup_waste", "Removed ethanol wash fractions", MaterialKind.WASTE)
    graph.react("wash_pcr_cleanup", "Wash the retained beads and air-dry",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)),
                (washed, cleanup_waste), source=cleanup_source)
    graph.discard(cleanup_waste, "Physically excluded before final elution.")
    eluent = graph.input("post_pcr_eluent", "35 µL Buffer EB for library recovery",
                         MaterialKind.CONDITION, source=cleanup_source)
    cleaned = graph.product("cleaned_library", "Purified PCR library", MaterialKind.MOLECULAR,
                            state=washed.state)
    spent = graph.product("post_pcr_spent_beads", "Beads left after library recovery", MaterialKind.WASTE)
    graph.react("cleanup_pcr", "Elute the washed library from the beads",
                StepKind.CLEANUP, ((washed, InputRole.TEMPLATE), (eluent, InputRole.CONDITION)),
                (cleaned, spent), source=cleanup_source)
    graph.discard(spent, "Spent bead fraction is outside the recovered working library.")
    graph.declare_reviewed_scope(("pool_contact_pcr", "bind_pcr_cleanup", ethanol.id,
                                  "wash_pcr_cleanup", eluent.id), cleanup_source)
    size=graph.input("blue_pippin","Steps70–71:2%agarose BluePippin,300–600bp",MaterialKind.SELECTION)
    selected=graph.product("selected_library","300–600bp long-read ChIA-PET library",MaterialKind.LIBRARY,state=cleaned.state)
    offsize=graph.product("off_size","non-selected gel fractions",MaterialKind.WASTE)
    graph.react("size_select","Select300–600bp production library",StepKind.SELECTION,((cleaned,InputRole.TEMPLATE),(size,InputRole.SELECTION)),(selected,offsize))
    graph.discard(offsize,"Not included in the selected BluePippin fraction.")
    retained = graph.product("library_after_qc","Size-selected library retained for paired-end sequencing",
                             MaterialKind.LIBRARY,state=selected.state)
    analyzer = graph.product("final_bioanalyzer_qc","High Sensitivity Bioanalyzer size check",
                             MaterialKind.QC)
    qubit = graph.product("final_qubit_qc","Qubit library DNA quantification",MaterialKind.QC)
    graph.react("allocate_final_qc","Reserve separate final size and concentration checks",
                StepKind.SPLIT,((selected,InputRole.TEMPLATE),),(retained,analyzer,qubit),
                changes_molecule=False,source=SOURCE+" Procedure step 71, QC5")
    graph.mark_terminal(Terminal(analyzer.id,Disposition.QC,"Final library size assessment."))
    graph.mark_terminal(Terminal(qubit.id,Disposition.QC,"Final library concentration assessment."))
    graph.sequence(retained, SequencingPlan(
        library=retained.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1","Read 2"),
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"), limitation="Source biological reads 2×150 or 2×250 are alternatives. " + NOT_REPORTED + ", or the index-read cycles; the canonical Nextera priming sites are inferred from the named kit."))
    graph.declare_reviewed_scope((
        "crosslinked_chromatin", "sonication", "fragment", "target_antibody",
        "immunoprecipitate", "end_repair_mix", "end_repair", "tailing_polymerase",
        "datp", "da_tail", "bridge_linker", "bridge_ligase", "bridge_ligation",
        "decrosslinking", "release_dna", "loaded_nextera_adapter", "tn5", "tagment_conditions", "tagment", "streptavidin",
        "post_tn5_cleanup", "purify_tagmented", "tagment_qc_volume", "allocate_tagment_qc", "capture_bridge", "capture_wash_buffer", "wash_ssc",
        "capture_final_wash_buffer", "wash_bw", "allocate_pcr_beads", "ppc_primers", "pcr_forward", "pcr_reverse", "pcr_polymerase",
        "sequencing_library", "post_pcr_cleanup", "cleanup_pcr", "blue_pippin", "size_select", "selected_library", "allocate_final_qc",
        "final_bioanalyzer_qc", "final_qubit_qc", "library_after_qc"), SOURCE)
    return graph.require_publishable()
