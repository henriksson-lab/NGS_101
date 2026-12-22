"""Molecular model for single-cell DamID (Kind et al., Cell 2015).

Provenance of the bases drawn here, none of which comes from the scg_lib_structs page
(inspiration only):

* The published Cell supplements (Elsevier CDN, PII S0092867415010922) print the
  oligos.  Figure S1E draws the ligated AdRt/AdRb adaptor (identical to Vogel et al.
  2007, whose double-stranded DamID adapter the Supplemental Experimental Procedures
  cite) and the N4-tailed pre-amplification primer; the Supplemental Experimental
  Procedures print that primer, the Illumina P5 library primer and Table S2 (53
  indexing primers with an 8-nt index).
* The Illumina Y-shaped adapter used for library ligation is named but not printed.
  Its two arms are inferred from standard TruSeq-type Y-adapter chemistry: they are
  exactly the sequences the printed P5 and Table S2 primer 3′ ends require.
"""
from __future__ import annotations

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import molecule, role
from protocol_graph import (Disposition, Terminal, DetailView, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)

# Kind et al. 2015 Figure S1E (ligated adaptor), identical to Vogel et al. 2007 AdRt/AdRb.
ADRT = "CTAATACGACTCACTATAGGGCAGCGTGGTCGCGGCCGAGGA"   # "AdRt", 42 nt
ADRB = "TCCTCGGCCG"                                    # "AdRb", 10 nt (drawn 3'-GCCGGCTCCT)
ADR_PCR = "GGTCGCGGCCGAGGATC"                          # Vogel "AdR_PCR"; also the Fig. S1E label
# Supplemental Experimental Procedures, "Single-cell DamID": the PCR primer as printed.
PREAMP_WRITTEN = "NNNNGTGGTCGCGGCCGAGGATC"
# The primer spans the adaptor/GATC junction: its last two bases are the restored
# half-site a DpnI end supplies, so it extends only from a ligated fragment.
JUNCTION = "TC"
RANDOM_NT = 4          # "4 random nucleotides at the 5' end" (Supplemental Procedures)
PREAMP_STUB = PREAMP_WRITTEN[RANDOM_NT:-len(JUNCTION)]
# Supplemental Experimental Procedures, library PCR: "Illumina P5 primer" as printed.
P5_PRIMER_WRITTEN = "ATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
# Table S2: CAAGCAGAAGACGGCATACGAG + 8-nt index + GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT.
INDEX_PRIMER_5 = "CAAGCAGAAGACGGCATACGAG"
INDEX_PRIMER_3 = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
TABLE_S2_INDEX_1 = "TAGCTTGT"
INDEX_PRIMER_1_WRITTEN = "CAAGCAGAAGACGGCATACGAGTAGCTTGTGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
TABLE_S2_N = 53
INDEX_NT = len(TABLE_S2_INDEX_1)
RUN_ROLES = ("Read 1", "Index 1 (i7)")
# Inferred TruSeq-type Y-adapter arms: exactly what the printed primers' 3′ ends require.
Y_READ1_STRAND = il.TRUSEQ_READ1            # 3′ T pairs with the insert dA
Y_READ2_STRAND = il.INDEX1_PRIMER           # 5′-phosphorylated GATCGGAAGAGC... arm


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def study(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    """Bases printed in Kind et al.'s published supplements."""
    return seg(name, top, tag, **kw)


def damid_adaptor_scene() -> Scene:
    paired = ADRT[-len(ADRB):]
    sc = Scene()
    sc.strand("AdRt", [study("5' tail", ADRT[:-len(ADRB)]),
                       study("paired end", paired)], label="AdRt")
    sc.anneal("AdRb", [study("paired end reverse complement", ADRB)],
              to="AdRt", pair=("paired end reverse complement", "paired end"),
              label="AdRb")
    sc.ligation_end("AdRt", "paired end", kind="blunt")
    return sc


def dpni_fragment(insert_nt: int = 28) -> Construct:
    """Blunt genomic fragment selected between two Dam-methylated GATC sites."""
    return Construct([
        seg("left DpnI half-site", JUNCTION),
        seg("Dam-marked genomic DNA", "X" * insert_nt, placeholder=True),
        seg("right DpnI half-site", revcomp(JUNCTION)),
    ], name="DpnI-selected genomic fragment")


def adapted_end_scene(substrate, adaptor) -> Scene:
    """One local strand junction in the conventional-adaptor reference."""
    fragment = substrate.strands["top"].segs
    tail, end = adaptor.strands["AdRt"].segs
    adrb, = adaptor.strands["AdRb"].segs
    scene = Scene()
    scene.strand("ligated reference", [tail, end, *fragment],
                 label="AdRt–genomic junction (Figure S1E)")
    scene.anneal("genomic partner", complement_segments(fragment),
                 to="ligated reference",
                 pair=(fragment[0].name + "'", fragment[0].name))
    scene.anneal("AdRb", (adrb,), to="ligated reference", pair=(adrb.name, end.name))
    scene.junction("ligated reference", end.name, fragment[0].name,
                   "AdRt 3′ end to genomic 5′ end")
    return scene


def dpni_ready_scene() -> Scene:
    fragment = dpni_fragment()
    scene = Scene.duplex(fragment.segments)
    scene.ligation_end("top", fragment.segments[0].name, kind="blunt",
                       owner="substrate", text="DpnI blunt end")
    return scene



def preamp_primer_stock() -> Construct:
    return Construct([
        seg("Source N4 tail", "N" * RANDOM_NT, placeholder=True),
        study("DamID adaptor stub", PREAMP_STUB),
        study("Primer junction bases", JUNCTION),
    ], name="N4-tailed scDamID pre-amplification primer")


def filled_end_contact(adapted: Scene) -> PrimerExtension:
    top = adapted.strands["ligated reference"].segs
    template = Construct(complement_segments(top), name="AdRt-complementary filled end")
    return PrimerExtension(
        template, preamp_primer_stock(), len(PREAMP_STUB) + len(JUNCTION),
        "Vogel et al. describe copying AdRt after release of AdRb. The candidate "
        "primer pairs across the copied adaptor–genomic junction and carries an "
        "unpaired source-stated N4 tail. Native first-copy occupancy remains unresolved.")


def preamp_product(insert_nt: int = 28) -> Construct:
    """One strand after the single DamID pre-amplification primer acts at both ends."""
    return Construct([
        seg("N4, left", "N" * RANDOM_NT, placeholder=True),
        study("DamID stub, left", PREAMP_STUB),
        study("restored GATC, left", JUNCTION),
        seg("Dam-marked genomic DNA", "X" * insert_nt, placeholder=True),
        study("restored GATC, right", revcomp(JUNCTION)),
        study("DamID stub, right", revcomp(PREAMP_STUB)),
        seg("N4, right", "N" * RANDOM_NT, placeholder=True),
    ], name="scDamID pre-amplification product")


SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"])


SAMPLE_I7 = feature("cell_i7", "cell_barcode", "fixed",
                    note=f"Table S2 lists {TABLE_S2_N} indexing primers; index 1 is drawn")


def final_library(insert_nt: int = 28, *, amplicon=None) -> Construct:
    """Single-index Illumina library from the printed P5 and Table S2 primers."""
    if amplicon is None:
        amplicon = preamp_product(insert_nt)
    p5_arm = P5_PRIMER_WRITTEN[:-len(il.TRUSEQ_READ1)]
    lib = Construct([
        study("P5 primer 5′ part (as printed)", p5_arm, "p5"),
        study("TruSeq Read 1 arm", il.TRUSEQ_READ1, "r1"),
        *amplicon,
        study("Read 2 arm reverse complement", revcomp(INDEX_PRIMER_3), "r2"),
        study("i7 (Table S2 index 1)", revcomp(TABLE_S2_INDEX_1), "cbc", feature=SAMPLE_I7),
        study("P7 primer 5′ part reverse complement", revcomp(INDEX_PRIMER_5), "p7"),
    ], name="scDamID sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS, required_roles=RUN_ROLES)
    if problems:
        raise ValueError("invalid scDamID final library: " + "; ".join(problems))
    return lib


def y_adapter_scene() -> Scene:
    """INFERRED TruSeq-type Y adapter: 12-nt paired stem, 3′ T, two unpaired arms."""
    stem = len(il.STEM)
    r1 = Y_READ1_STRAND
    r2 = Y_READ2_STRAND
    top = [seg("Read 1 fork arm", r1[:-(stem + 1)], "r1", inferred=True),
           seg("Read 1 stem", r1[-(stem + 1):-1], "r1", inferred=True),
           seg("adapter 3′ dT", r1[-1], inferred=True)]
    bottom = [seg("Read 2 stem", r2[:stem], "r2", inferred=True),
              seg("Read 2 fork arm", r2[stem:], "r2", inferred=True)]
    sc = Scene()
    sc.strand("read1", top, label="INFERRED Y-adapter Read 1 strand")
    sc.anneal("read2", bottom, to="read1", pair=("Read 2 stem", "Read 1 stem"),
              unpaired=("Read 2 fork arm",), label="INFERRED Y-adapter Read 2 strand (5′ phosphate)",
              mod5="P")
    sc.overhang("read1", "adapter 3′ dT", polarity="3-prime", owner="adapter", text="3′ dT")
    return sc


def preamp_duplex() -> Scene:
    return Scene.duplex(preamp_product().segments)


def _validate() -> None:
    # This is construction logic: the published adaptor can only be exposed if its short
    # strand actually pairs, and the final run must retain both used primer sites.
    if revcomp(ADRB) != ADRT[-len(ADRB):]:
        raise ValueError("AdRb is no longer the reverse complement of the AdRt 3' end")
    if PREAMP_STUB != ADRT[-len(PREAMP_STUB):] or not PREAMP_WRITTEN.endswith("GATC"):
        raise ValueError("pre-amplification primer no longer spans the AdRt 3' end and restored GATC")
    if INDEX_PRIMER_1_WRITTEN != INDEX_PRIMER_5 + TABLE_S2_INDEX_1 + INDEX_PRIMER_3:
        raise ValueError("Table S2 index primer 1 no longer splits into its printed parts")
    if revcomp(INDEX_PRIMER_3) != "A" + Y_READ2_STRAND or not P5_PRIMER_WRITTEN.endswith(Y_READ1_STRAND):
        raise ValueError("inferred Y-adapter arms no longer match the printed primer 3' ends")
    y_adapter_scene().rows()
    damid_adaptor_scene().rows()
    Scene.duplex(dpni_fragment().segments).rows()
    preamp_duplex().rows()
    final_library()


_validate()


def y_ligated_scene(tailed: Scene) -> Scene:
    """Both strands of the dA-tailed amplicon sealed to the inferred Y adapter."""
    stem = len(il.STEM)
    r1, r2 = Y_READ1_STRAND, Y_READ2_STRAND

    def arms(side: str):
        left = [seg(f"{side} Read 1 fork arm", r1[:-(stem + 1)], "r1", inferred=True),
                seg(f"{side} Read 1 stem", r1[-(stem + 1):-1], "r1", inferred=True),
                seg(f"{side} adapter dT", r1[-1], inferred=True)]
        right = [seg(f"{side} Read 2 stem", r2[:stem], "r2", inferred=True),
                 seg(f"{side} Read 2 fork arm", r2[stem:], "r2", inferred=True)]
        return left, right

    top = tailed.strands["top"].segs
    bottom = tailed.strands["bottom"].segs
    tl, tr = arms("top")
    bl, br = arms("bottom")
    sc = Scene()
    sc.strand("top", (*tl, *top, *tr), label="INFERRED — Y-adapter-ligated top strand")
    sc.anneal("bottom", (*bl, *bottom, *br), to="top", pair=(bottom[-2].name, top[0].name),
              unpaired=(bl[0].name, br[1].name),
              label="INFERRED — Y-adapter-ligated bottom strand")
    sc.junction("top", tl[-1].name, top[0].name, "Y-adapter dT to amplicon")
    sc.junction("top", top[-1].name, tr[0].name, "insert dA to Y-adapter 5′ phosphate")
    return sc


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1016/j.cell.2015.08.040"
    secondary_source = (source + "; published Figure S1E, Supplemental Experimental "
                        "Procedures and Table S2 (Elsevier PII S0092867415010922)")
    y_source = (secondary_source + "; Illumina Y-shaped adapter named but not printed, arms "
                "inferred from standard TruSeq-type Y-adapter chemistry matching the printed primers")
    graph = ProtocolGraph("scDamID", authority=source)
    genome = graph.input("dam_marked_genome", "Dam-methylated single-cell genomic DNA",
                         MaterialKind.BIOLOGICAL, primary=True)
    dpni = graph.input("dpni", "DpnI", MaterialKind.CATALYST)
    fragments = graph.product("dpni_fragments", "DpnI-selected GATC fragments",
                              MaterialKind.MOLECULAR, state=dpni_ready_scene())
    graph.react("dpni_digest", "Digest Dam-methylated GATC sites with DpnI",
                StepKind.DIGESTION,
                ((genome, InputRole.TEMPLATE), (dpni, InputRole.CATALYST)), (fragments,))
    adaptor = graph.input("damid_adaptor", "DamID AdRt/AdRb adaptor",
                          MaterialKind.ADAPTER, state=damid_adaptor_scene(),
                          source=secondary_source)
    ligase = graph.input("ligase", "DNA ligase", MaterialKind.CATALYST)
    adapted = graph.product("adapted_fragments", "DamID-adaptor-ligated fragments",
                            MaterialKind.MOLECULAR, state=adapted_end_scene(fragments.state, adaptor.state),
                            source=secondary_source)
    graph.react("adaptor_ligation", "Ligate the DamID adaptor to both blunt ends",
                StepKind.LIGATION,
                ((fragments, InputRole.TEMPLATE), (adaptor, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "blunt", adaptor.state, fragments.state,
                    statement="Figure S1E draws AdRb paired flush with the AdRt 3′ end, a blunt "
                              "ligating end for the blunt DpnI fragment."))
    preamp_primer = graph.input("preamp_primer", "N4-tailed pre-amplification primer pool",
                                MaterialKind.OLIGO, state=preamp_primer_stock(),
                                source=secondary_source)
    polymerase = graph.input("polymerase", "Advantage cDNA polymerase mix (Clontech)",
                             MaterialKind.CATALYST)
    preamp = graph.product("preamp_product", "single-primer DamID pre-amplification product",
                           MaterialKind.MOLECULAR, state=preamp_product(),
                           source=secondary_source)
    preamp_program = graph.input(
        "preamp_program", "26 total PCR cycles in the same well as DpnI digestion and adaptor ligation",
        MaterialKind.CONDITION, source=source + "; Single-Cell DamID Mapping Results",
    )
    graph.react("preamp_pcr", "Amplify adaptor-ligated fragments with the N4-tailed adaptor primer", StepKind.PCR,
                ((adapted, InputRole.TEMPLATE), (preamp_primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST), (preamp_program, InputRole.CONDITION)), (preamp,),
                geometry=PCRGeometry.unavailable(
                    adapted.state, symmetric_species=True,
                    reason="The printed N4-tailed primer spans the copied adaptor–GATC junction after "
                           "fill-in, shown in a separate view. The initial template selection and "
                           "opposite-strand copying path are not described."))
    contact = filled_end_contact(adapted.state)
    graph.annotate(DetailView(adapted.id, "N4-tailed primer contact after adaptor fill-in",
                              contact.statement, state=contact.rows()))
    graph.annotate(SourceDiscrepancy(
        adaptor.id, "A shorter AdRb in the cited DamID protocol",
        (SourceClaim("Vogel et al. 2007, Materials", "AdRb is TCCTCGGCCG (10 bases)."),
         SourceClaim("Rang and de Luca et al. 2022, EpiDamID Key Resources Table",
                     "AdRb is TCCTCGGCCGCG (12 bases), attributed to Vogel et al.")),
        "The model uses the 10-base AdRb.",
        "Kind et al. Figure S1E draws the ligated adaptor with the 10-base AdRb (3′-GCCGGCTCCT), "
        "matching Vogel et al.; it pairs with the 42-base AdRt, leaving a 32-base overhang.",
        "None for scDamID; the 12-base EpiDamID entry concerns a later protocol."))
    graph.annotate(SourceDiscrepancy(
        preamp_primer.id, "Two printed lengths of the pre-amplification primer",
        (SourceClaim("Kind et al. 2015 Supplemental Experimental Procedures, Single-cell DamID",
                     "PCR primer NNNNGTGGTCGCGGCCGAGGATC (4 random bases + 19)."),
         SourceClaim("Kind et al. 2015 Figure S1E, primer label",
                     "PCR primer 5′-NNNN GGTCGCGGCCGAGGATC (4 random bases + 17)."),
         SourceClaim("Kind et al. 2015 Figure S1E, read structure and read processing text",
                     "Product 5′-NNNNGTGGTCGCGGCCGAGGAtc…; reads parse as 4 random bases, 15 bp adapter, then GATC.")),
        "The model uses the 19-base primer body printed in the Supplemental Experimental Procedures.",
        "The printed text, the figure's own product line and the stated 4 + 15 read structure all contain the GT; "
        "the shorter figure label would give 13 adapter bases.",
        "Which order was physically synthesised is not stated beyond these printed versions."))
    gel_source = source + "; Single-Cell DamID Mapping Results and Figure S1F"
    gel = graph.input("preamp_qc_gel", "Gel electrophoresis for a clear amplified-DNA smear",
                      MaterialKind.SELECTION, source=gel_source)
    gel_sample = graph.product("preamp_gel_sample", "DamID preamp test fraction on the gel",
                               MaterialKind.QC, state=preamp.state)
    sequencing_stock = graph.product("preamp_for_indexing", "Retained product from a successful well",
                                     MaterialKind.MOLECULAR, state=preamp.state, inferred=True)
    graph.react("select_successful_preamp", "Check amplification by gel before library preparation",
                StepKind.SPLIT, ((preamp, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (gel_sample, sequencing_stock), changes_molecule=False, source=gel_source)
    graph.mark_terminal(Terminal(gel_sample.id, Disposition.QC,
                                 "Analytical gel fraction; aliquot size and exact acceptance rule are unresolved."))
    graph.declare_reviewed_scope((gel.id, "select_successful_preamp"), gel_source)
    end_source = (secondary_source + "; Supplemental Experimental Procedures, Single-cell DamID "
                  "Illumina library preparation")
    end_repair = graph.input("end_repair_enzymes", "End-It DNA End-Repair Kit (Epicentre)",
                             MaterialKind.CATALYST, source=end_source)
    repaired = graph.product("repaired_product", "Blunt-ended DamID amplicon",
                             MaterialKind.MOLECULAR,
                             state=blunt_duplex_scene(sequencing_stock.state,
                                                      label="Blunt-ended DamID amplicon"),
                             source=end_source)
    graph.react("end_repair", "Blunt the DamID amplicon ends", StepKind.END_REPAIR,
                ((sequencing_stock, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)),
                (repaired,), source=end_source)
    tailing = graph.input("tailing_polymerase", "Klenow 3′→5′ exo– with dATP",
                          MaterialKind.CATALYST, source=end_source)
    tailed = graph.product("da_tailed_product", "dA-tailed DamID amplicon",
                           MaterialKind.MOLECULAR, state=dA_tailed_scene(
                               EndPreparedDuplex(Construct(repaired.state.strands["top"].segs),
                                                 five_prime_phosphates=(None, None)),
                               label="dA-tailed DamID amplicon; 5′ phosphate state not stated"),
                           source=end_source)
    graph.react("da_tailing", "Add a 3′ dA to each strand", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)),
                (tailed,), source=end_source)
    indexed_adapter = graph.input("indexed_adapter", "Illumina Y-shaped adapter",
                                  MaterialKind.ADAPTER, state=y_adapter_scene(), inferred=True,
                                  source=y_source)
    library_ligase = graph.input("library_ligase", "T4 DNA ligase (Roche)",
                                 MaterialKind.CATALYST, source=end_source)
    adapter_ligated = graph.product("adapter_ligated", "Y-adapter-ligated DamID amplicon",
                                    MaterialKind.MOLECULAR,
                                    state=y_ligated_scene(tailed.state), inferred=True,
                                    source=y_source)
    graph.react("illumina_ligation", "Ligate the Y adapter to both dA-tailed ends", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (indexed_adapter, InputRole.STRUCTURAL),
                 (library_ligase, InputRole.CATALYST)), (adapter_ligated,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, indexed_adapter.state,
                    statement="INFERRED — the Supplemental Procedures add a 3′ dA with Klenow exo– "
                              "and ligate Illumina Y-shaped adapters; a TruSeq-type Y adapter "
                              "presents the complementary 3′ dT. Its arms are inferred from the "
                              "printed P5 and Table S2 primer 3′ ends."))
    library_polymerase = graph.input("library_polymerase", "MyTaq Red DNA polymerase (Bioline)",
                                     MaterialKind.CATALYST, source=end_source)
    p5_state = Construct([study("Illumina P5 primer (as printed)", P5_PRIMER_WRITTEN, "p5")],
                         name="Illumina P5 primer")
    p7_state = Construct([study("P7 part", INDEX_PRIMER_5, "p7"),
                          study("Table S2 index 1", TABLE_S2_INDEX_1, "cbc", feature=SAMPLE_I7),
                          study("Read 2 arm", INDEX_PRIMER_3, "r2")],
                         name="Table S2 indexing primer 1")
    p5 = graph.input("p5_primer", "Illumina P5 library primer", MaterialKind.OLIGO,
                     state=p5_state, source=end_source)
    p7 = graph.input("p7_primer", f"Table S2 indexing primer (index 1 of {TABLE_S2_N})",
                     MaterialKind.OLIGO, state=p7_state, source=end_source)
    graph.annotate(SourceDiscrepancy(
        p5.id, "Printed P5 primer lacks the first base of Illumina P5",
        (SourceClaim("Kind et al. 2015 Supplemental Experimental Procedures, library PCR",
                     "Illumina P5 primer ATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT (56 bases)."),
         SourceClaim("Illumina adapter sequences (P5 / TruSeq universal adapter)",
                     "P5 begins AATGATACGGCGACCACCGAGATCTACAC; the universal primer is 57 bases.")),
        "The model draws the primer and library end exactly as printed.",
        "The study prints one primer sequence; a one-base 5′ truncation would not change the "
        "Read 1 site or the drawn route.",
        "Whether the ordered primer carried the leading A is not stated."))
    final = final_library(amplicon=adapter_ligated.state.strands["top"].segs[3:-3])
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                            source=end_source)
    graph.react("library_pcr", "PCR adds P5 and the indexed P7 end", StepKind.PCR,
                ((adapter_ligated, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (library_polymerase, InputRole.CATALYST)), (library,),
                geometry=StrandPCRGeometry(
                    adapter_ligated.state,
                    tuple(PCRStrandContact(strand, "p7_primer", p7_state, len(INDEX_PRIMER_3))
                          for strand in ("top", "bottom")),
                    "The Table S2 primer's 34-base 3′ arm pairs with the Read 2 arm and insert dA "
                    "at each 3′ end of the ligated duplex. The printed P5 primer pairs only with "
                    "the copy of the Read 1 arm, so its contact forms after the first extension."))
    other_libraries = graph.input(
        "other_indexed_libraries", "Other independently indexed scDamID libraries",
        MaterialKind.LIBRARY, source=source,
    )
    pooled = graph.product("sequencing_pool", "Pool of indexed scDamID libraries",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("pool_libraries", "Pool separately indexed libraries for multiplex sequencing",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (other_libraries, InputRole.TEMPLATE)),
                (pooled,), source=source + "; Single-Cell DamID Mapping Results",
                changes_molecule=False)
    graph.sequence(pooled, SequencingPlan(
        library=pooled.state, primers=SEQ_PRIMERS, acquired_roles=RUN_ROLES,
        read_lengths={"Read 1": 51},
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex"},
        limitation="The Supplemental Experimental Procedures state 51-bp reads (4 random bases, 15 adaptor bases, then GATC and genomic DNA) and 8-base Table S2 indexes; index-read cycles are not stated. The Y-adapter arms are inferred."))
    graph.declare_reviewed_scope((
        "dam_marked_genome", "dpni", "dpni_digest", "damid_adaptor", "ligase",
        "adaptor_ligation", "preamp_primer", "polymerase", "preamp_program", "preamp_pcr",
        "end_repair_enzymes", "end_repair", "tailing_polymerase", "da_tailing",
        "indexed_adapter", "library_ligase", "illumina_ligation", "p5_primer", "p7_primer",
        "library_polymerase", "library_pcr", "library", "other_indexed_libraries",
        "pool_libraries", "sequencing_pool"), source)
    return graph.require_publishable()
