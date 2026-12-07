"""Source-specific sci-ATAC-seq3 reaction graph (Supplementary Table S7)."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "lib"))
sys.path.insert(0, str(ROOT / "sci-atac-seq__10.1126+science.aab1601" / "tools"))
import sciatac as S
import illumina as il
import nextera as nx
from sciatac import pool_indexed_nuclei
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, oligo, revcomp
from dataclasses import replace
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


PROTOCOLS_IO = "https://dx.doi.org/10.17504/protocols.io.be8mjhu6"


def final_library() -> Construct:
    library = S.sci3_library()
    return Construct([
        replace(part, top="N" * len(part)) if part.feature and
        part.feature.part in ("PCR i5", "PCR i7") else part
        for part in library
    ], name=library.name)


def index_pcr_template(final: Construct) -> Construct:
    """The filled N5/N7 construct, before the PCR-installed arms and indices."""
    return Construct([replace(part, inferred=True) for part in final.segments[2:-2]],
                     name="INFERRED filled N5/N7 template with no PCR-added arms")


def index_primer(final: Construct, end: str) -> Construct:
    index_feature = final.segments[1 if end == "P5" else -2].feature
    platform, head = (il.P5, S.N5_HEAD) if end == "P5" else (il.P7, S.N7_HEAD)
    return Construct([
        seg(end, platform),
        seg("third-round "+end+" index", "N"*10, "cbc", placeholder=True, feature=index_feature),
        seg("ligation-oligo head contact", head),
    ], name=f"{end} round-three PCR primer")



def splint_segments(which: str) -> list[Segment]:
    """Table S7 3LV2 splint, 5'->3': the s-end arm then the ligation-oligo tail arm.

    Table S7 (sheet 3lv2_splintandseqprimers) prints both splints with a 3'-ddC.
    """
    tail, s_end, tag = ((S.N5_TAIL, nx.S5, "r2") if which == "N5"
                        else (S.N7_TAIL, nx.S7, "r3"))
    return [seg("splint s-arm", revcomp(s_end[:8]), tag),
            seg("splint tail arm", revcomp(tail), tag)]


def splint_sequence(which: str) -> str:
    return "".join(s.top for s in splint_segments(which))


CAVEAT = ('<div class="caveat"><b>Inferred step role.</b> All drawn oligo bases are from '
          'Domcke et al. Supplementary Table S7. The authors\' protocols.io procedure (step 11) '
          'starts the index PCR with 72 °C for 5 min before the first 98 °C denaturation; that '
          'this step fills the 9-nt Tn5 gaps is inferred, not stated, and the corresponding '
          'workflow step is captioned INFERRED.</div>')

# Table S7 sheet 3lv2_splintandseqprimers names for the four sequencing primers.
TABLE_S7_SEQ_PRIMER_NAMES = {"Read 1": "3lv2_seq_R1", "Index 1 (i7)": "3lv2_seq_IDX1",
                             "Index 2 (i5)": "3lv2_seq_IDX2", "Read 2": "3lv2_seq_R2"}


def key_oligos() -> str:
    """Table S7 oligo families, splints (3'-ddC) and custom sequencing primers."""
    rows = [
        oligo("3LV2_N5_Oligo (N5 ligation oligo)", [seg("head", S.N5_HEAD, "r2"), seg("N5 barcode", "A" * 10, "cbc", placeholder=True), seg("tail", S.N5_TAIL, "r2")]),
        oligo("3LV2_N7_Oligo (N7 ligation oligo)", [seg("head", S.N7_HEAD, "r3"), seg("N7 barcode", "B" * 10, "cbc", placeholder=True), seg("tail", S.N7_TAIL, "r3")]),
    ]
    for which, tag in (("N5", "r2"), ("N7", "r3")):
        splint = splint_sequence(which)
        if not splint.endswith("C"):
            raise ValueError(f"3LV2_{which}_Splint no longer ends in its 3'-ddC residue")
        rows.append(oligo(f"3LV2_{which}_Splint", [seg("splint", splint[:-1], tag)],
                          three="/3ddC/ -3'"))
    rows += [
        oligo("3LV2_P5_PCR", [seg("P5", il.P5, "p5"), seg("i5", "I" * 10, "cbc", placeholder=True), seg("N5 head", S.N5_HEAD, "r2")]),
        oligo("3LV2_P7_PCR", [seg("P7", il.P7, "p7"), seg("i7", "I" * 10, "cbc", placeholder=True), seg("N7 head", S.N7_HEAD, "r3")]),
    ]
    rows += [oligo(f"{TABLE_S7_SEQ_PRIMER_NAMES[p.role]} ({p.role} sequencing primer)",
                   [seg(p.role, p.seq)]) for p in S.SCI3_PRIMERS]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def ligation_oligo(which: str, final: Construct) -> list[Segment]:
    if which == "N5":
        head, tail, tag = S.N5_HEAD, S.N5_TAIL, "r2"
    else:
        head, tail, tag = S.N7_HEAD, S.N7_TAIL, "r3"
    barcode = next(part for part in final if part.feature and
                   part.feature.part == f"ligation {which}")
    return [
        seg(f"{which} head", head, tag),
        seg(f"{which} barcode", "N" * len(barcode), "cbc",
            placeholder=True, feature=barcode.feature),
        seg(f"{which} tail", tail, tag),
    ]


def ligation_scene(which: str, final: Construct) -> Scene:
    site, tag = (nx.S5, "s5") if which == "N5" else (nx.S7, "s7")
    tail = f"{which} tail"
    entry = f"{tag} first 8"
    joined = [*ligation_oligo(which, final), seg(entry, site[:8], tag),
              seg(f"{tag} rest", site[8:], tag), seg("ME", nx.ME, "me")]
    sc = Scene()
    sc.strand("joined strand", joined)
    sc.anneal("splint", splint_segments(which), to="joined strand",
              pair=("splint tail arm", tail), mod3="ddC",
              label=f"3LV2_{which}_Splint")
    sc.junction("joined strand", tail, entry, "Sealed barcode-to-transposon junction")
    return sc


def ligation_reagent_scene(which: str, final: Construct) -> Scene:
    adapter = ligation_oligo(which, final)
    sc = Scene(); sc.strand("adapter", adapter, label=f"{which} ligation oligo")
    sc.anneal("splint", splint_segments(which), to="adapter",
              pair=("splint tail arm", f"{which} tail"),
              unpaired=("splint s-arm",), mod3="ddC",
              label=f"3LV2_{which}_Splint")
    sc.ligation_end("adapter", f"{which} tail", kind="splinted",
                    polarity="3-prime", owner="adapter")
    sc.note("adapter", "Table S7 splint (3′-ddC): its 8-nt overhang captures the "
            "phosphorylated Tn5 s-end beside this 3′ end")
    return sc


def protocol_graph() -> ProtocolGraph:
    source = "https://doi.org/10.1126/science.aba7612"
    graph = ProtocolGraph(S.SCI3, authority=source)
    nuclei = graph.input(
        "nuclei", "accessible chromatin in nuclei", MaterialKind.BIOLOGICAL,
        state=Construct([seg("genomic DNA", "X" * 40, placeholder=True)]),
        primary=True)
    reviewed = ["nuclei"]
    # The Nextera v2 enzyme is a vendor-loaded mixture of s5-ME and s7-ME
    # transposons; its adapter oligos are not printed in the inspected sources,
    # so no single concatenated strand is declared as an exact reagent state.
    transposome = graph.input(
        "plain_transposome",
        "Nextera v2 transposome (vendor-loaded s5-ME and s7-ME adapters)",
        MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Nextera v2 enzyme (Illumina FC-121-1031), 2.5 µl/well",
                      MaterialKind.CATALYST)
    tagged_state = Construct([
        seg("s5", nx.S5, "s5"), seg("ME", nx.ME, "me"),
        seg("genomic insert", "X" * 30, placeholder=True),
        seg("ME'", nx.ME_RC, "me"), seg("s7'", nx.S7_RC, "s7")])
    tagged = graph.product("tagmented_fragments", "Tagmented nuclei with representative s5/s7 and other end classes",
                           MaterialKind.MOLECULAR, state=tagged_state)
    graph.react("tagment", "Tagment nuclei with plain Nextera Tn5",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE),
                 (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged,))
    stop = graph.input("tagment_stop", "EDTA and spermidine stop mixture", MaterialKind.CONDITION)
    stopped = graph.product("stopped_tagmentation", "Stopped tagmentation mixture in the traced well",
                            MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("stop_tagmentation", "Stop tagmentation in each well", StepKind.QUENCHING,
                ((tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (stopped,), changes_molecule=False)
    peers = graph.input("other_tagmented_sample_wells", "Other stopped wells from the same tissue sample",
                        MaterialKind.MOLECULAR)
    pooled = graph.product("pooled_tagmented_nuclei", "Tagmented nuclei pooled by tissue sample",
                           MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("pool_tagmented_nuclei", "Pool the stopped wells within their original sample",
                StepKind.POOL, ((stopped, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    wash = graph.input("post_tagmentation_wash", "ATAC-RSB with Tween-20", MaterialKind.CONDITION)
    recovered = graph.product("washed_tagmented_nuclei", "Washed nuclei resuspended for phosphorylation",
                              MaterialKind.MOLECULAR, state=tagged.state)
    removed = graph.product("post_tagmentation_waste", "Removed pelleting and wash supernatants",
                            MaterialKind.WASTE)
    graph.react("wash_tagmented_nuclei", "Pellet, wash and resuspend the tagmented nuclei",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (recovered, removed), changes_molecule=False)
    graph.discard(removed, "Excluded during nuclear recovery; fragment-class recovery is unassigned.")
    graph.declare_reviewed_scope((stop.id, "stop_tagmentation", peers.id, "pool_tagmented_nuclei",
                                  wash.id, "wash_tagmented_nuclei"),
                                 "Defining Methods, three-level combinatorial indexing")
    pnk = graph.input("pnk", "T4 polynucleotide kinase (NEB M0201) with 1 mM rATP",
                      MaterialKind.CATALYST)
    phosphorylated = graph.product("phosphorylated_fragments",
                                   "5′-phosphorylated tagmented fragments",
                                   MaterialKind.MOLECULAR, state=tagged_state)
    graph.react("phosphorylate", "Phosphorylate transferred 5′ ends (pooled nuclei, 37 °C 30 min)",
                StepKind.PHOSPHORYLATION,
                ((recovered, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)),
                (phosphorylated,))
    ligase = graph.input("dna_ligase", "T7 DNA ligase (NEB M0318) in 1X T7 ligase buffer",
                         MaterialKind.CATALYST)
    n5_splint = graph.input("n5_splint", "3LV2_N5_Splint (3′-ddC), in ligation master mix",
                            MaterialKind.OLIGO,
                            state=Construct(splint_segments("N5")))
    n7_splint = graph.input("n7_splint", "3LV2_N7_Splint (3′-ddC), in ligation master mix",
                            MaterialKind.OLIGO,
                            state=Construct(splint_segments("N7")))
    def stop_ligation_and_recover(prefix, ligated, buffer_label, peer_label):
        evidence = "Defining Methods, three-level combinatorial indexing, ligation rounds"
        stop_buffer = graph.input(prefix + "_stop_buffer", "Ligation stop mixture",
                                  MaterialKind.CONDITION, source=evidence)
        stopped = graph.product(prefix + "_stopped_well", "Nuclei after the per-well ligation stop",
                                MaterialKind.MOLECULAR, state=ligated.state)
        graph.react(prefix + "_stop", f"Stop {prefix.upper()} ligation in each well",
                    StepKind.QUENCHING, ((ligated, InputRole.TEMPLATE), (stop_buffer, InputRole.CONDITION)),
                    (stopped,), source=evidence, changes_molecule=False)
        pooled, reviewed_ids = pool_indexed_nuclei(graph, stopped, prefix=prefix + "_round",
                                                  state=ligated.state, label=peer_label)
        buffer = graph.input(prefix + "_recovery_buffer", buffer_label,
                             MaterialKind.CONDITION, source=evidence)
        recovered = graph.product(prefix + "_recovered_nuclei", "Recovered and resuspended nuclei",
                                  MaterialKind.MOLECULAR, state=ligated.state)
        waste = graph.product(prefix + "_recovery_waste", "Removed recovery supernatant",
                              MaterialKind.WASTE)
        graph.react(prefix + "_recover", f"Pellet and recover nuclei after {prefix.upper()} pooling",
                    StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
                    (recovered, waste), source=evidence, changes_molecule=False)
        graph.discard(waste, "Removed while recovering the nuclei from the pool.")
        graph.declare_reviewed_scope((stop_buffer.id, prefix + "_stop", buffer.id,
                                      prefix + "_recover"), evidence)
        return recovered, reviewed_ids

    final = final_library()
    n5_state = Construct(ligation_oligo("N5", final))
    n5 = graph.input("n5_adapter", "N5 split-pool ligation oligo",
                     MaterialKind.ADAPTER, state=n5_state)
    first_ligated = graph.product("n5_ligated", "N5-barcoded s5 fragments",
                                  MaterialKind.MOLECULAR,
                                  state=ligation_scene("N5", final))
    graph.react("n5_ligation", "Ligate the first-round N5 barcode through its splint (25 °C 1 h)",
                StepKind.LIGATION,
                ((phosphorylated, InputRole.TEMPLATE),
                 (n5, InputRole.STRUCTURAL),
                 (n5_splint, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (first_ligated,),
                geometry=AdapterLigationGeometry.known(
                    "splinted", ligation_reagent_scene("N5", final),
                    statement="Table S7 prints the N5 oligo and the 3′-ddC N5 splint; the splint pairs 8 nt of the oligo tail and 8 nt of s5."))
    pooled1, pool1_reviewed = stop_ligation_and_recover(
        "n5", first_ligated, "ATAC-RSB with Tween-20 for the nuclear wash",
        "Stopped N5-barcoded nuclei from other first-round wells")
    n7_state = Construct(ligation_oligo("N7", final))
    n7 = graph.input("n7_adapter", "N7 split-pool ligation oligo",
                     MaterialKind.ADAPTER, state=n7_state)
    ligated_ends = (pooled1.state, ligation_scene("N7", final))
    second_ligated = graph.product("n7_ligated", "N5/N7 ligation-barcoded fragments",
                                   MaterialKind.MOLECULAR, state=ligated_ends)
    graph.react("n7_ligation", "Ligate the second-round N7 barcode through its splint (25 °C 1 h)",
                StepKind.LIGATION,
                ((pooled1, InputRole.TEMPLATE),
                 (n7, InputRole.STRUCTURAL),
                 (n7_splint, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (second_ligated,),
                geometry=AdapterLigationGeometry.known(
                    "splinted", ligation_reagent_scene("N7", final),
                    statement="Table S7 prints the N7 oligo and the 3′-ddC N7 splint; the splint pairs 8 nt of the oligo tail and 8 nt of s7."))
    pooled2, pool2_reviewed = stop_ligation_and_recover(
        "n7", second_ligated, "Qiagen EB for resuspending the nuclear pellet",
        "Stopped N5/N7-barcoded nuclei from other second-round wells")
    test_nuclei = graph.product("test_nuclei", "N5/N7-barcoded nuclei in the test wells",
                                MaterialKind.MOLECULAR, state=pooled2.state)
    production_nuclei = graph.product("production_nuclei", "N5/N7-barcoded nuclei in the production wells",
                                      MaterialKind.MOLECULAR, state=pooled2.state)
    graph.react("allocate_pcr_wells", "Allocate separate test wells and production plates",
                StepKind.SPLIT, ((pooled2, InputRole.TEMPLATE),),
                (test_nuclei, production_nuclei), changes_molecule=False)
    reversal = graph.input("reverse_crosslink_mix",
                           "EB buffer and SDS reaction conditions for cross-link reversal",
                           MaterialKind.CONDITION, source=PROTOCOLS_IO)
    reversal_enzyme = graph.input("reversal_proteinase", "Proteinase K for cross-link reversal",
                                  MaterialKind.CATALYST, source=PROTOCOLS_IO)
    released = graph.product("released_fragments",
                             "N5/N7 fragments released from 1,000–3,000 nuclei per PCR well",
                             MaterialKind.MOLECULAR, state=ligated_ends)
    graph.react("reverse_crosslink",
                "Reverse cross-links in the production wells",
                StepKind.DEPROTEINIZATION,
                ((production_nuclei, InputRole.TEMPLATE), (reversal, InputRole.CONDITION),
                 (reversal_enzyme, InputRole.CATALYST)),
                (released,))
    polymerase = graph.input("pcr_polymerase",
                             "NEBNext High-Fidelity 2X PCR Master Mix (NEB M0541) with BSA",
                             MaterialKind.CATALYST)
    precursor = index_pcr_template(final)
    filled = graph.product("gap_filled_fragments", "gap-filled N5/N7 fragments",
                           MaterialKind.MOLECULAR, state=precursor, inferred=True,
                           source=PROTOCOLS_IO + " (step 11 prints 72 °C 5 min before "
                           "98 °C; its fill-in role is inferred)")
    graph.react("gap_fill",
                "INFERRED — gap fill-in role of the initial 72 °C 5 min of the PCR "
                "program, before the first denaturation", StepKind.EXTENSION,
                ((released, InputRole.TEMPLATE),
                 (polymerase, InputRole.CATALYST)), (filled,), source=PROTOCOLS_IO)
    p5_state = index_primer(final, "P5")
    p7_state = index_primer(final, "P7")
    p5_primer = PCRPrimer("P5/N5 index primer", p5_state.top(), anneal_nt=len(S.N5_HEAD))
    p7_primer = PCRPrimer("P7/N7 index primer", p7_state.top(), anneal_nt=len(S.N7_HEAD))
    p5 = graph.input("p5_index_primer", p5_primer.name, MaterialKind.OLIGO, state=p5_state)
    p7 = graph.input("p7_index_primer", p7_primer.name, MaterialKind.OLIGO, state=p7_state)
    trial = graph.product("released_test", "N5/N7 fragments in uncrosslinked test wells",
                          MaterialKind.MOLECULAR, state=ligated_ends)
    graph.react("reverse_test", "Reverse cross-links in the test wells", StepKind.DEPROTEINIZATION,
                ((test_nuclei, InputRole.TEMPLATE), (reversal, InputRole.CONDITION),
                 (reversal_enzyme, InputRole.CATALYST)), (trial,))
    test_tube = graph.input("test_pcr_vessel", "Eight-strip test-PCR tube",
                            MaterialKind.CONDITION, source=PROTOCOLS_IO)
    test_template = graph.product("transferred_test_template",
                                  "Uncrosslinked test material transferred into the test-PCR mix",
                                  MaterialKind.MOLECULAR, state=trial.state)
    graph.react("transfer_test_template", "Transfer the source test aliquot into the PCR strip",
                StepKind.GENERIC, ((trial,InputRole.TEMPLATE),(test_tube,InputRole.CONDITION)),
                (test_template,), changes_molecule=False, source=PROTOCOLS_IO)
    test_filled = graph.product("test_gap_filled_fragments", "Representative filled N5/N7 test fragments",
                                MaterialKind.MOLECULAR,state=precursor,inferred=True)
    graph.react("test_gap_fill", "INFERRED — fill gaps during the 72 °C opening test-PCR hold",
                StepKind.EXTENSION,((test_template,InputRole.TEMPLATE),(polymerase,InputRole.CATALYST)),
                (test_filled,),source=PROTOCOLS_IO)
    sybr = graph.input("test_sybr", "SYBR Green for fluorescence monitoring", MaterialKind.CONDITION)
    test_p5 = graph.input("test_p5", "Analytical-well P5 index primer family",
                          MaterialKind.OLIGO, state=p5_state, source=PROTOCOLS_IO)
    test_p7 = graph.input("test_p7", "Analytical-well P7 index primer family",
                          MaterialKind.OLIGO, state=p7_state, source=PROTOCOLS_IO)
    test_product = graph.product("test_product", "Amplified material from analytical wells",
                                 MaterialKind.MOLECULAR, state=final, inferred=True)
    cycles = graph.product("production_cycles", "Cycle count selected before test fluorescence saturates",
                           MaterialKind.CONDITION)
    graph.react("test_pcr", "Monitor test PCR fluorescence and choose the production cycle count",
                StepKind.PCR,
                ((test_filled, InputRole.TEMPLATE), (test_p5, InputRole.STRUCTURAL),
                 (test_p7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (sybr, InputRole.CONDITION)), (test_product, cycles),
                geometry=PCRGeometry.exact(
                    test_filled.state, p5_primer, p7_primer,
                    statement="Step 10 specifies P5 and P7 for the analytical wells. Table S7 "
                              "supports their fixed N5/N7 contacts. The test-well index members "
                              "remain unassigned and independent of the production allocation."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    graph.declare_reviewed_scope((test_p5.id, test_p7.id),
                                 PROTOCOLS_IO + " step 10 and published Table S7")
    gel_sample = graph.product("test_gel_sample", "One microlitre of test PCR product for PAGE",
                               MaterialKind.QC)
    unused_test = graph.product("unused_test", "Test PCR material outside the gel aliquot",
                                MaterialKind.MOLECULAR)
    graph.react("allocate_test_gel", "Withdraw a test PCR aliquot for gel QC",
                StepKind.SPLIT, ((test_product, InputRole.TEMPLATE),), (gel_sample, unused_test),
                changes_molecule=False)
    test_gel = graph.input("test_gel_assay", "Diagnostic 6% TBE PAGE with SYBR Gold",
                           MaterialKind.CONDITION,source=PROTOCOLS_IO)
    gel_observation = graph.product("test_gel_observation", "Analytical test PCR gel observation",
                                    MaterialKind.QC)
    graph.react("assess_test_gel", "Inspect the separate test PCR gel aliquot",
                StepKind.GENERIC,((gel_sample,InputRole.TEMPLATE),(test_gel,InputRole.CONDITION)),
                (gel_observation,),changes_molecule=False,source=PROTOCOLS_IO)
    graph.declare_reviewed_scope((test_gel.id,"assess_test_gel"),PROTOCOLS_IO)
    graph.mark_terminal(Terminal(gel_observation.id,Disposition.QC,"Test PCR gel quality check."))
    graph.mark_terminal(Terminal(unused_test.id, Disposition.UNRESOLVED,
                                 "Subsequent disposition of unwithdrawn test material is unassigned."))
    amplified = graph.product("amplified_library", "indexed PCR products",
                              MaterialKind.MOLECULAR, state=final)
    graph.react("index_pcr", "Add the third-round P5/P7 indices at the test-selected cycle count",
                StepKind.PCR,
                ((filled, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST), (cycles, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.exact(
                    precursor, p5_primer, p7_primer,
                    statement="Table S7 specifies the N5 and N7 head contacts. "
                              "The third-round indices and platform arms are primer tails."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    peers = graph.input("peer_indexed_wells", "Other independently indexed PCR wells",
                        MaterialKind.MOLECULAR)
    pooled = graph.product("indexed_pool", "Pool of indexed PCR wells",
                           MaterialKind.MOLECULAR, state=final)
    graph.react("pool_indexed_wells", "Pool the indexed PCR wells", StepKind.POOL,
                ((amplified, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (pooled,))
    column = graph.input("zymo_column", "Zymo DNA Clean & Concentrator-5", MaterialKind.SELECTION)
    column_eluate = graph.product("column_eluate", "Recovered DNA from Zymo column",
                                  MaterialKind.MOLECULAR, state=final)
    column_excluded = graph.product("column_excluded", "Fractions excluded by Zymo column",
                                    MaterialKind.WASTE)
    graph.react("column_cleanup", "Recover pooled PCR products from the Zymo column",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (column_eluate, column_excluded))
    graph.discard(column_excluded, "Excluded during column recovery")
    cleanup = graph.input("ampure_beads", "AMPure beads", MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_library", "sci-ATAC-seq3 library after bead cleanup",
                            MaterialKind.LIBRARY, state=final)
    cleanup_waste = graph.product("pcr_cleanup_waste",
                                  "Fractions excluded by AMPure cleanup",
                                  MaterialKind.WASTE)
    graph.react("cleanup", "Recover column eluate with AMPure beads",
                StepKind.CLEANUP,
                ((column_eluate, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (cleaned, cleanup_waste))
    graph.discard(cleanup_waste, "Excluded during bead recovery")
    quant_source = ("Domcke et al., sci-ATAC-seq3 Methods (PMC7785298 line 209); "
                    "authors’ protocols.io.be8mjhu6, step 12")
    aliquot = graph.product("tapestation_aliquot", "Separate library QC sample",
                            MaterialKind.QC, state=final)
    retained = graph.product("retained_library", "Library stock retained after QC allocation",
                             MaterialKind.LIBRARY, state=final)
    graph.react("allocate_library_qc", "Separate a TapeStation analytical aliquot",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (retained, aliquot),
                source=quant_source)
    tape = graph.input("tapestation", "Agilent 4200 TapeStation with D5000 ScreenTape",
                       MaterialKind.CONDITION, source=quant_source)
    measured = graph.product("tapestation_measurement", "Fragment-size profile measured",
                             MaterialKind.QC)
    molarity = graph.product("region_molarity", "Estimated molarity over the 200–1000 bp region",
                             MaterialKind.CONDITION)
    graph.react("measure_library", "Measure the library region molarity by TapeStation",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (tape, InputRole.CONDITION)),
                (measured, molarity), changes_molecule=False, source=quant_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical sample."))
    diluent = graph.input("normalization_diluent", "EB with 0.1% Tween-20",
                          MaterialKind.CONDITION, source=quant_source)
    standardized = graph.product("normalized_library", "Library normalized to 2 nM",
                                 MaterialKind.LIBRARY, state=final)
    graph.react("normalize_library", "Dilute the retained library to 2 nM using the measured molarity",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (molarity, InputRole.CONDITION),
                                   (diluent, InputRole.CONDITION)),
                (standardized,), changes_molecule=False, source=quant_source)
    others = graph.input("normalized_peer_libraries", "Other independently normalized 2 nM libraries",
                         MaterialKind.LIBRARY, source=quant_source)
    library = graph.product("library", "Equimolar 2 nM sci-ATAC-seq3 sequencing pool",
                            MaterialKind.LIBRARY, state=final)
    graph.react("pool_normalized_libraries", "Pool normalized libraries equimolarly for NovaSeq",
                StepKind.POOL, ((standardized, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)),
                (library,), source=quant_source)
    graph.declare_reviewed_scope(("allocate_library_qc", "tapestation", "measure_library",
                                  "normalization_diluent", "normalize_library",
                                  "normalized_peer_libraries", "pool_normalized_libraries"), quant_source)
    graph.sequence(library, SequencingPlan(
        library=final, primers=S.SCI3_PRIMERS,
        acquired_roles=tuple(p.role for p in S.SCI3_PRIMERS),
        read_lengths={"Read 1": 51, "Read 2": 51},
        limitation="Domcke et al., sci-ATAC-seq3 Methods, report NovaSeq 6000 acquisition. "
                   "Each production index read has 10 called cycles, 15 dark cycles and "
                   "10 called cycles. The authors’ protocols.io NextSeq recipe "
                   "3LV2_sciATAC_high describes a separate quality-check option "
                   "with two 50-base genomic reads."))
    reviewed.extend([
        "plain_transposome", "tn5", "tagment", "pnk", "phosphorylate",
        "dna_ligase", "n5_splint", "n7_splint", "n5_adapter", "n5_ligation", *pool1_reviewed,
        "n7_adapter", "n7_ligation", *pool2_reviewed, "reverse_crosslink_mix",
        "allocate_pcr_wells", "reversal_proteinase", "reverse_crosslink", "reverse_test", "test_pcr_vessel", "transfer_test_template", "test_gap_fill", "test_sybr", "test_pcr",
        "production_cycles", "allocate_test_gel", "gap_fill", "p5_index_primer", "p7_index_primer", "pcr_polymerase",
        "index_pcr", "amplified_library", "peer_indexed_wells", "pool_indexed_wells",
        "zymo_column", "column_cleanup", "ampure_beads", "cleanup",
        "pcr_cleanup_waste", "library",
    ])
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
