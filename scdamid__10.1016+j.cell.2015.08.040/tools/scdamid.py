"""Molecular model for single-cell DamID (Kind et al., Cell 2015).

Provenance of the bases drawn here, none of which comes from the scg_lib_structs page
(inspiration only):

* The defining paper's own oligo figure (S1E) and indexing-primer table (S2) are PMC
  supplements behind the download gate, so the paper itself gives no sequence.  What it
  does state is that detecting Dam methylation "is similar to that of conventional DamID
  (Vogel et al., 2007) and uses largely the same reagents", and that the pre-amplification
  primer carries an "NNNN: random nucleotide tail added at the 5' end" producing a 51-nt
  read (Fig. S1E legend, both in the accessible text).
* Vogel et al. 2007 print AdRt, AdRb and AdR_PCR. The later EpiDamID table
  agrees on AdRt and AdR_PCR and attributes a longer AdRb to Vogel. The reference
  follows the cited primary protocol, using ``predecessor()`` to mark inferred
  assignment to the scDamID stocks.
* The outer Illumina arms are canonical ``illumina`` constants, also inferred, because
  Table S2 is unavailable and the paper names no kit.
"""
from __future__ import annotations

from copy import deepcopy

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRGeometry, PrimerExtension
from protocol_model import molecule, role
from protocol_graph import (Disposition, Terminal, DetailView, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)

# Conventional-DamID oligos as published by Vogel et al. 2007. Kind et al.
# report broad reagent reuse, so assignment of these bodies remains inferred.
ADRT = "CTAATACGACTCACTATAGGGCAGCGTGGTCGCGGCCGAGGA"   # "AdRt", 42 nt
ADRB = "TCCTCGGCCG"                                    # "AdRb", 10 nt
ADR_PCR = "GGTCGCGGCCGAGGATC"                          # "AdR_PCR", 17 nt
# The PCR primer spans the adaptor/GATC junction: its last two bases are the restored
# half-site a DpnI end supplies, so it extends only from a ligated fragment.
JUNCTION = ADR_PCR[-2:]
PREAMP_STUB = ADR_PCR[:-len(JUNCTION)]
RANDOM_NT = 4          # "NNNN ... added at the 5' end of the primer" (Fig. S1E legend)
INDEX_NT = 6           # drawing width; Table S2 is unavailable
RUN_ROLES = ("Read 1", "Index 1 (i7)")


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def predecessor(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    """A segment whose bases come from the reused predecessor protocol, never this paper.

    Always inferred: the defining paper states the reuse but its own oligo figure is
    unavailable, so no base here may render as established for scDamID.
    """
    return seg(name, top, tag, inferred=True, **kw)


def damid_adaptor_scene() -> Scene:
    paired = ADRT[-len(ADRB):]
    sc = Scene()
    sc.strand("AdRt", [predecessor("5' tail", ADRT[:-len(ADRB)]),
                       predecessor("paired end", paired)], label="AdRt")
    sc.anneal("AdRb", [predecessor("paired end reverse complement", ADRB)],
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
                 label="INFERRED conventional-adaptor junction")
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
        predecessor("Conventional DamID stub", PREAMP_STUB),
        predecessor("Primer junction bases", JUNCTION),
    ], name="N4-tailed conventional DamID primer reference")


def filled_end_contact(adapted: Scene) -> PrimerExtension:
    top = adapted.strands["ligated reference"].segs
    template = Construct(complement_segments(top), name="AdRt-complementary filled end")
    return PrimerExtension(
        template, preamp_primer_stock(), len(ADR_PCR),
        "Vogel et al. describe copying AdRt after release of AdRb. The candidate "
        "primer pairs across the copied adaptor–genomic junction and carries an "
        "unpaired source-stated N4 tail. Native first-copy occupancy remains unresolved.")


def preamp_product(insert_nt: int = 28) -> Construct:
    """One strand after the single DamID pre-amplification primer acts at both ends."""
    return Construct([
        predecessor("N4, left", "N" * RANDOM_NT, placeholder=True),
        predecessor("DamID stub, left", PREAMP_STUB),
        predecessor("restored GATC, left", JUNCTION),
        seg("Dam-marked genomic DNA", "X" * insert_nt, placeholder=True),
        predecessor("restored GATC, right", revcomp(JUNCTION)),
        predecessor("DamID stub, right", revcomp(PREAMP_STUB)),
        predecessor("N4, right", "N" * RANDOM_NT, placeholder=True),
    ], name="scDamID pre-amplification product")


SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"])


def final_library(insert_nt: int = 28, *, amplicon=None) -> Construct:
    """Single-index Illumina library; no outer base is established for this paper."""
    if amplicon is None:
        amplicon = preamp_product(insert_nt)
    lib = Construct([
        predecessor("P5", il.P5, "p5"),
        predecessor("Read 1 remainder", il.TRUSEQ_READ1[4:], "r1"),
        *amplicon,
        predecessor("Read 2 reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
        predecessor("i7", "I" * INDEX_NT, "cbc", placeholder=True,
                    feature=feature("cell_i7", "cell_barcode", "unknown")),
        predecessor("P7 reverse complement", il.P7_RC, "p7"),
    ], name="scDamID sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS, required_roles=RUN_ROLES)
    if problems:
        raise ValueError("invalid scDamID final library: " + "; ".join(problems))
    return lib


def preamp_duplex() -> Scene:
    return Scene.duplex(preamp_product().segments)


def _validate() -> None:
    # This is construction logic: the published adaptor can only be exposed if its short
    # strand actually pairs, and the final run must retain both used primer sites.
    if revcomp(ADRB) != ADRT[-len(ADRB):]:
        raise ValueError("AdRb is no longer the reverse complement of the AdRt 3' end")
    if ADR_PCR != ADRT[-(len(ADR_PCR) - len(JUNCTION)):] + JUNCTION:
        raise ValueError("AdR_PCR no longer spans the AdRt 3' end and the restored GATC")
    damid_adaptor_scene().rows()
    Scene.duplex(dpni_fragment().segments).rows()
    preamp_duplex().rows()
    final_library()


_validate()


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1016/j.cell.2015.08.040"
    secondary_source = (source + "; Figure S1E and Table S2 are behind the PMC download "
                        "gate, so the drawn bases are the conventional-DamID oligos the "
                        "paper says it reuses (Vogel et al., Nat Protoc 2007) and canonical "
                        "Illumina arms, all inferred for this paper")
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
                          MaterialKind.ADAPTER, state=damid_adaptor_scene(), inferred=True,
                          source=secondary_source)
    ligase = graph.input("ligase", "DNA ligase", MaterialKind.CATALYST)
    adapted = graph.product("adapted_fragments", "DamID-adaptor-ligated fragments",
                            MaterialKind.MOLECULAR, state=adapted_end_scene(fragments.state, adaptor.state),
                            inferred=True, source=secondary_source)
    graph.react("adaptor_ligation", "Ligate the DamID adaptor to both blunt ends",
                StepKind.LIGATION,
                ((fragments, InputRole.TEMPLATE), (adaptor, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "blunt", adaptor.state, fragments.state,
                    statement="INFERRED — the conventional AdRt/AdRb pair gives a blunt "
                              "ligating end, consistent with the DpnI digest and reported adaptor ligation."))
    preamp_primer = graph.input("preamp_primer", "N4-tailed pre-amplification primer pool",
                                MaterialKind.OLIGO, state=preamp_primer_stock(),
                                inferred=True, source=secondary_source)
    polymerase = graph.input("polymerase", "DamID pre-amplification polymerase, identity unresolved",
                             MaterialKind.CATALYST)
    preamp = graph.product("preamp_product", "single-primer DamID pre-amplification product",
                           MaterialKind.MOLECULAR, state=preamp_product(), inferred=True,
                           source=secondary_source)
    preamp_program = graph.input(
        "preamp_program", "26 total PCR cycles in the same well as DpnI digestion and adaptor ligation",
        MaterialKind.CONDITION, source=source + "; Single-Cell DamID Mapping Results",
    )
    graph.react("preamp_pcr", "INFERRED — N4-tailed single-primer geometry; source-stated 26 amplification cycles", StepKind.PCR,
                ((adapted, InputRole.TEMPLATE), (preamp_primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST), (preamp_program, InputRole.CONDITION)), (preamp,),
                geometry=PCRGeometry.unavailable(
                    adapted.state, symmetric_species=True,
                    reason="The source states the N4 tail. The conventional oligo gives a "
                           "junction-spanning candidate after fill-in, shown in a separate reference. "
                           "The selected initial template and opposite-strand copying path remain unresolved."))
    contact = filled_end_contact(adapted.state)
    graph.annotate(DetailView(adapted.id, "INFERRED — N4-tailed primer contact after adaptor fill-in",
                              contact.statement, state=contact.rows()))
    graph.annotate(SourceDiscrepancy(
        adaptor.id, "A shorter AdRb in the cited DamID protocol",
        (SourceClaim("Vogel et al. 2007, Materials", "AdRb is TCCTCGGCCG (10 bases)."),
         SourceClaim("Rang and de Luca et al. 2022, EpiDamID Key Resources Table",
                     "AdRb is TCCTCGGCCGCG (12 bases), attributed to Vogel et al.")),
        "The reference uses the 10-base adaptor strand printed in the protocol cited by Kind et al.",
        "Vogel's 10-base AdRb pairs with the 42-base AdRt, leaving the reported 32-base overhang.",
        "The original scDamID Figure S1E has yet to establish the strand used by Kind et al."))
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
    end_source = ("Kind et al. indexed Illumina ligation, PMC4583798 Results and Experimental Procedures; "
                  "Illumina TruSeq DNA Sample Preparation Guide 15026486 Rev C, End Repair and "
                  "Adenylate 3′ Ends, as period comparator. The selected kit is unresolved.")
    end_repair = graph.input("end_repair_enzymes", "End-repair mix in the period guide",
                             MaterialKind.CATALYST, source=end_source, inferred=True)
    repaired = graph.product("repaired_product", "Conditional blunt DamID amplicon",
                             MaterialKind.MOLECULAR,
                             state=blunt_duplex_scene(sequencing_stock.state,
                                                      label="INFERRED — blunt DamID amplicon"),
                             inferred=True, source=end_source)
    graph.react("end_repair", "INFERRED — end-repair the DamID amplicon", StepKind.END_REPAIR,
                ((sequencing_stock, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)),
                (repaired,), source=end_source)
    tailing = graph.input("tailing_polymerase", "dA-tailing mix in the period guide",
                          MaterialKind.CATALYST, source=end_source, inferred=True)
    tailed = graph.product("da_tailed_product", "dA-tailed DamID amplicon",
                           MaterialKind.MOLECULAR, state=dA_tailed_scene(
                               EndPreparedDuplex(Construct(repaired.state.strands["top"].segs),
                                                 five_prime_phosphates=(None, None),
                                                 overhang_inferred=True),
                               label="Inferred dA-tailed DamID amplicon; 5′ chemistry unresolved"),
                           inferred=True, source=end_source)
    graph.react("da_tailing", "INFERRED — add 3′ dA overhangs", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)),
                (tailed,), source=end_source)
    stock = molecule("Indexed Illumina adaptor stock", (role("exact adaptor strands and ends unresolved"),))
    indexed_adapter = graph.input("indexed_adapter", "indexed Illumina adaptor",
                                  MaterialKind.ADAPTER, state=stock, source=source)
    library_ligase = graph.input("library_ligase", "Indexed library adaptor ligase; identity unassigned",
                                 MaterialKind.CATALYST, source=source)
    outer_precursor = Scene()
    top = tailed.state.strands["top"].segs
    bottom = tailed.state.strands["bottom"].segs
    outer_precursor.strand("top", (*top, role("Indexed-adaptor region", inferred=True)),
                           label="INFERRED — retained amplicon and top 3′ adenylate interval")
    bottom_arm = role("Opposing adaptor region", inferred=True)
    outer_precursor.anneal("bottom", (*bottom, bottom_arm), to="top",
                           pair=(bottom[-2].name, top[0].name),
                           unpaired=(bottom_arm.name,), label="INFERRED — opposite adenylate interval")
    outer_precursor.note("top", "The period guide supports this adenylated precursor class. "
                         "The study adaptor arms, exact termini and seals remain open.")
    adapter_ligated = graph.product("adapter_ligated", "indexed-adaptor-ligated library precursor",
                                    MaterialKind.MOLECULAR, state=outer_precursor, inferred=True,
                                    source=secondary_source)
    graph.react("illumina_ligation", "INFERRED — end-preparation view for the reported indexed-adaptor ligation", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (indexed_adapter, InputRole.STRUCTURAL),
                 (library_ligase, InputRole.CATALYST)), (adapter_ligated,),
                geometry=AdapterLigationGeometry.unavailable(
                    "The Results establish ligation of an indexed adaptor. The amplicon end "
                    "preparation is conditional; adaptor strands and the sealed junction remain open.",
                    tailed.state, indexed_adapter.state))
    for side in ("top", "bottom"):
        contact = deepcopy(tailed.state)
        adenylate = contact.strands[side].segs[-1]
        thymine = seg("Period TruSeq adapter 3′ dT", "T", inferred=True)
        contact.anneal("reference donor tip", [thymine], to=side,
                        pair=(thymine.name, adenylate.name),
                        label="Conditional period-guide donor contact")
        contact.ligation_end("reference donor tip", thymine.name, kind="cohesive",
                             polarity="3-prime", owner="adapter")
        graph.annotate(DetailView(
            "illumina_ligation", f"INFERRED — period guide adapter contact on {side} strand",
            "The TruSeq DNA guide 15026486 Rev C describes the adapter's single 3′ dT. "
            "The checked pairing belongs to this period-kit comparison, with the study's "
            "actual adapter, occupied register and covalent seals still unresolved.",
            state=contact,
        ))
    graph.annotate(DetailView(
        "illumina_ligation", "INFERRED — period guide stop and recovery after indexed-adaptor ligation",
        "TruSeq DNA Sample Preparation Guide 15026486 Rev C, Add Stop Ligation Buffer and "
        "Clean Up ALP. The guide stops ligation before recovering an adapter-bearing stock. "
        "This view preserves the modeled insert and both adenylate intervals without assigning "
        "those operations or the exact adapter seals to Kind et al.'s preparation.",
        state=adapter_ligated.state,
    ))
    library_polymerase = graph.input("library_polymerase", "Illumina library PCR polymerase, identity unresolved",
                                     MaterialKind.CATALYST)
    p5 = graph.input("p5_primer", "P5 library PCR primer", MaterialKind.OLIGO,
                     inferred=True, source=secondary_source)
    p7 = graph.input("p7_primer", "indexed P7 library PCR primer", MaterialKind.OLIGO,
                     inferred=True, source=secondary_source)
    final = final_library(amplicon=adapter_ligated.state.strands["top"].segs[:-1])
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                            inferred=True, source=secondary_source)
    graph.react("library_pcr", "INFERRED — PCR-complete the indexed Illumina library", StepKind.PCR,
                ((adapter_ligated, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL), (library_polymerase, InputRole.CATALYST)), (library,),
                geometry=PCRGeometry.unavailable(
                    adapter_ligated.state, reason="The source names indexed adapter ligation and references Table S2 "
                    "for the indexing primers (PMC supplement NIHMS718969-supplement-8.doc). "
                    "The linked table and exact study adapter arms remain unverified."))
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
        limitation="The 51-nt single-end read is stated by the Figure S1E legend; the index width and every adapter base are inferred, because Figure S1E itself and Table S2 are behind the PMC download gate."))
    graph.declare_reviewed_scope((
        "dam_marked_genome", "dpni", "dpni_digest", "damid_adaptor", "ligase",
        "adaptor_ligation", "preamp_primer", "polymerase", "preamp_program", "preamp_pcr",
        "end_repair_enzymes", "end_repair", "tailing_polymerase", "da_tailing",
        "indexed_adapter", "library_ligase", "illumina_ligation", "p5_primer", "p7_primer",
        "library_polymerase", "library_pcr", "library", "other_indexed_libraries",
        "pool_libraries", "sequencing_pool"), source)
    return graph.require_publishable()
