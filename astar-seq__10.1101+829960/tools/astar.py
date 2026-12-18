"""Sequence model for ASTAR-seq.

Provenance of every base drawn here:

* the three C1 oligos (`C1_HANDLE`, `C1_DT_SPACER`, `C1_DT`, `C1_TSO`, `C1_PCR`)
  are transcribed from the authors' own oligo table, printed identically in the
  defining preprint (bioRxiv 829960, Supplementary Table 5, `media-5.xlsx`) and in
  the journal version (Genome Research 30:1027, Supplemental Table 5);
* every other concrete base is a canonical constant imported from `illumina` or
  `nextera` (P5, P7, s5/s7, mosaic end), never retyped here;
* the i5 and i7 windows are placeholders.

Nothing in this module comes from the scg_lib_structs drawn page: that page is
inspiration only, no copy of it was fetched for this protocol, and agreement with
it is not evidence.  The RNA library uses the same Nextera back end as the ATAC
library after the separated cDNA is tagmented.
"""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, feature, revcomp
from illumina import P5, P7
import nextera as nx
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer
from end_combinations import EndCombinationGeometry, EndProductGroup, LoadedEnd, LoadedEndPool
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            MolecularRelation, StepKind, Terminal)

TITLE = "ASTAR-seq — chromatin accessibility and transcriptome from one cell"
SOURCE = ('Defining source: <a href="https://doi.org/10.1101/gr.257840.119">Xing et al. (2020)</a>, '
          'Genome Research 30:1027 (published version of bioRxiv 829960); detailed '
          'reaction conditions from the bioRxiv v1 supplement because the published '
          'Supplemental Methods PDF could not be retrieved.')


C1_HANDLE = "GGCGACAACACCGATTGATCA"
C1_DT_SPACER = "CG"
C1_DT_LEN = 31
C1_DT = C1_HANDLE + C1_DT_SPACER + "T" * C1_DT_LEN
C1_TSO = C1_HANDLE + "GGG"       # ordered as an all-RNA oligo
C1_PCR = C1_HANDLE

# Modifications as printed in Supplementary Table 5.
C1_DT_MOD = "/5BiosG/"
C1_PCR_MOD = "/5BiosG/"
C1_TSO_MOD = "all bases are ribonucleotides"

ATAC_QPCR_S5 = nx.ADAPTOR_S5
ATAC_QPCR_S7 = nx.ADAPTOR_S7
INDEX_LEN = 8

# C1 harvest volume printed in the preprint supplement (media-6 lines 1603-1615).
# An earlier audit recorded ~3.5 µL from a search-index snippet of the publisher
# Supplemental Methods PDF; that PDF returned HTTP 404/403 on 2026-10-17, so the
# later value is unverified. No graph state depends on either volume.
HARVEST_UL_PREPRINT = 5.5
HARVEST_UL_PUBLISHED = 3.5


def _seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def c1_dt_oligo() -> list[Segment]:
    """C1-P2-T31, exactly as Supplementary Table 5 prints it (5' /5BiosG/)."""
    return [_seg("C1 handle", C1_HANDLE, "tso"), _seg("CG", C1_DT_SPACER),
            _seg("poly(T)", "T" * C1_DT_LEN)]


def c1_tso_oligo() -> list[Segment]:
    """C1-P2-RNA-TSO, as printed; every base is ordered as a ribonucleotide."""
    return [_seg("C1 handle", C1_HANDLE, "tso"), _seg("GGG", "GGG", "tso")]


def c1_pcr_oligo() -> list[Segment]:
    """C1-P2-PCR-2, as printed (5' /5BiosG/): the bare handle."""
    return [_seg("C1 handle", C1_PCR, "tso")]


def c1_cdna() -> Construct:
    """Representative full-length cDNA after template switching and C1 PCR.

    The transcript body is a placeholder; both terminal handles derive from the
    shared sequence on the oligo-dT and TSO.
    """
    return Construct([
        _seg("C1 handle, oligo-dT end", C1_HANDLE, "tso"),
        _seg("CG", C1_DT_SPACER),
        _seg("poly(T)", "T" * C1_DT_LEN),
        _seg("cDNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        _seg("untemplated CCC", "CCC", "tso"),
        _seg("C1 handle, TSO end", revcomp(C1_HANDLE), "tso"),
    ], name="ASTAR full-length cDNA")


def nextera_library(insert_name: str = "insert") -> Construct:
    """Dual-indexed Nextera library used for either ASTAR modality."""
    lib = Construct([
        _seg("P5", P5, "p5"),
        _seg("i5", "N" * INDEX_LEN, "cbc", placeholder=True,
             feature=feature("sample_i5", "sample_index", "unknown")),
        _seg("s5", nx.S5, "s5"),
        _seg("ME", nx.ME, "me"),
        _seg(insert_name, "XXXXXXXX...XXXXXXXX", placeholder=True),
        _seg("ME'", nx.ME_RC, "me"),
        _seg("s7'", nx.S7_RC, "s7"),
        _seg("i7'", "N" * INDEX_LEN, "cbc", placeholder=True,
             feature=feature("sample_i7", "sample_index", "unknown")),
        _seg("P7'", revcomp(P7), "p7"),
    ], name=f"ASTAR {insert_name} library")
    problems = sp.verify(lib, SEQ_PRIMERS)
    if problems:
        raise ValueError(f"invalid ASTAR {insert_name} library: " + "; ".join(problems))
    return lib


def atac_library() -> Construct:
    return nextera_library("accessible genomic DNA")


def rna_library() -> Construct:
    return nextera_library("cDNA")


def tagmented_pair(left: str, right: str, insert: str) -> Construct:
    """Top-strand end identities; use only as the gap-filled PCR template."""
    ends = {"s5": (nx.S5, nx.S5_RC), "s7": (nx.S7, nx.S7_RC)}
    if left not in ends or right not in ends:
        raise ValueError("Tn5 end must be s5 or s7")
    return Construct([
        _seg(f"{left} entry", ends[left][0], left),
        _seg("left ME", nx.ME, "me"),
        _seg(insert, "XXXXXXXX...XXXXXXXX", placeholder=True),
        _seg("right ME reverse complement", nx.ME_RC, "me"),
        _seg(f"{right} entry reverse complement", ends[right][1], right),
    ], name=f"{insert} {left}/{right} Tn5 end class")


def tagmented_end_state(left: str, right: str, insert: str) -> Scene:
    """Show Tn5 end classes without drawing an unfilled 9-bp gap as a duplex."""
    sc = Scene()
    sc.strand("end identity", list(tagmented_pair(left, right, insert)),
              label="Tn5 ends; 9-bp gaps not drawn")
    sc.labels("end identity")
    return sc


T5_T7_ENDS = LoadedEndPool(
    (LoadedEnd("s5", nx.ADAPTOR_S5), LoadedEnd("s7", nx.ADAPTOR_S7)), nx.ME)


def atac_primer_states():
    """The published v2 Ad1/Ad2 families extend into the mosaic ends."""
    return (
        Construct([Segment("P5", P5), Segment("i5", "N" * INDEX_LEN, placeholder=True,
                                               feature=feature("sample_index_i5", "sample_index", "unknown")),
                   Segment("ATAC forward binding arm", nx.S5 + nx.ME[:10])],
                  name="v2 Ad1"),
        Construct([Segment("P7", P7), Segment("i7", "N" * INDEX_LEN, placeholder=True,
                                               feature=feature("sample_index_i7", "sample_index", "unknown")),
                   Segment("ATAC reverse binding arm", nx.S7 + nx.ME[:7])],
                  name="v2 Ad2"),
    )


def end_combination_geometry(retained, s5_same_end, s7_same_end, pcr_step, primers):
    return EndCombinationGeometry(
        primers,
        (EndProductGroup(retained, (("s5", "s7"),), library_eligible=True),
         EndProductGroup(s5_same_end, (("s5", "s5"),), library_eligible=False),
         EndProductGroup(s7_same_end, (("s7", "s7"),), library_eligible=False)), pcr_step)


SEQ_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2", "R2"))


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    atac_forward, atac_reverse = atac_primer_states()
    atac_primers = (PCRPrimer(atac_forward.name, atac_forward.top(), len(nx.S5) + 10),
                    PCRPrimer(atac_reverse.name, atac_reverse.top(), len(nx.S7) + 7))
    rna_primers = (PCRPrimer("N5xx", nx.n5xx_primer("N" * INDEX_LEN), len(nx.S5)),
                   PCRPrimer("N7xx", nx.n7xx_primer("N" * INDEX_LEN), len(nx.S7)))

    cell=graph.input("single_cell","one cell in a Fluidigm C1 chamber",
                     MaterialKind.BIOLOGICAL,primary=True)
    transposome=graph.input("atac_transposome","s5/s7-loaded ATAC transposomes",
                            MaterialKind.ADAPTER,chemical_state=T5_T7_ENDS)
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged_dna=graph.product("tagged_dna","tagmented accessible genomic DNA",
                             MaterialKind.MOLECULAR,
                             state=tagmented_end_state("s5","s7","accessible genomic DNA"))
    cellular_rna=graph.product("cellular_rna","RNA retained in the same chamber",
                               MaterialKind.MOLECULAR)
    atac_s5_same_end=graph.product("atac_s5_same_end","s5/s5 ATAC tagmentation product",
                                MaterialKind.MOLECULAR,
                                state=tagmented_end_state("s5","s5","accessible genomic DNA"))
    atac_s7_same_end=graph.product("atac_s7_same_end","s7/s7 ATAC tagmentation product",
                                MaterialKind.MOLECULAR,
                                state=tagmented_end_state("s7","s7","accessible genomic DNA"))
    graph.react("atac_tagment","Tagment accessible chromatin in the intact single-cell reaction",
                StepKind.TAGMENTATION,
                ((cell,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),
                (tagged_dna,cellular_rna,atac_s5_same_end,atac_s7_same_end),
                geometry=end_combination_geometry("tagged_dna","atac_s5_same_end",
                                                  "atac_s7_same_end","atac_index_pcr", atac_primers),
                reason="The strand is an end-class map in PCR-template orientation; "
                       "the immediate staggered duplex is outside this view.",
                relations=(MolecularRelation.END_COMBINATIONS,))
    graph.mark_terminal(Terminal(atac_s5_same_end.id, Disposition.UNRESOLVED,
                                 "Physical recovery of this same-end fragment class is unassigned."))
    graph.mark_terminal(Terminal(atac_s7_same_end.id, Disposition.UNRESOLVED,
                                 "Physical recovery of this same-end fragment class is unassigned."))
    dt=graph.input("biotin_dt","biotinylated C1 oligo-dT primer",MaterialKind.OLIGO,
                   state=tuple(c1_dt_oligo()))
    rt=graph.input("reverse_transcriptase","SuperScript IV reverse transcriptase",
                   MaterialKind.CATALYST)
    first=graph.product("first_strand","biotinylated first-strand cDNA",MaterialKind.MOLECULAR)
    graph.react("reverse_transcribe","Reverse-transcribe polyadenylated RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((cellular_rna,InputRole.TEMPLATE),(dt,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(first,))
    tso=graph.input("tso","all-RNA C1 template-switch oligo",MaterialKind.OLIGO,
                    state=tuple(c1_tso_oligo()))
    switched=graph.product("switched_cdna","representative switched duplex cDNA",
                           MaterialKind.MOLECULAR,state=c1_cdna(),inferred=True)
    graph.react("template_switch","Install the second C1 handle",StepKind.TEMPLATE_SWITCHING,
                ((first,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(switched,))
    c1_primer=graph.input("c1_primer","biotinylated C1 PCR primer",MaterialKind.OLIGO,
                          state=tuple(c1_pcr_oligo()))
    pre_pol=graph.input("preamp_polymerase","on-chip cDNA PCR polymerase",MaterialKind.CATALYST)
    amplified=graph.product("amplified_cdna","biotinylated full-length cDNA",
                            MaterialKind.MOLECULAR,state=c1_cdna())
    graph.react("cdna_preamp","Amplify cDNA for five on-chip cycles",StepKind.PCR,
                ((switched,InputRole.TEMPLATE),(c1_primer,InputRole.STRUCTURAL),
                 (pre_pol,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.symmetric(
                    switched.state,PCRPrimer("C1-P2-PCR-2",C1_PCR),
                    statement="The published overview describes duplex cDNA. Both ends of the "
                              "representative switched duplex can bind the single Table 5 primer."))
    mixed=graph.product("mixed_modalities","mixed tagmented DNA and biotinylated cDNA",
                        MaterialKind.MOLECULAR)
    chamber_source = "Published ASTAR-seq Methods, on-IFC then off-IFC processing, PMC7397874 line 162"
    graph.react("combine_modalities", "Carry both co-present products out of the C1 chamber",
                StepKind.GENERIC, ((tagged_dna, InputRole.TEMPLATE),
                                   (amplified, InputRole.TEMPLATE)), (mixed,),
                changes_molecule=False, source=chamber_source,
                reason="The products share one chamber output before streptavidin separation.")
    beads=graph.input("streptavidin","streptavidin beads",MaterialKind.SELECTION)
    bead_cdna=graph.product("bead_cdna","streptavidin-bound biotinylated cDNA",
                            MaterialKind.MOLECULAR, state=amplified.state)
    atac_fraction=graph.product("atac_fraction","unbound tagmented genomic DNA",
                                MaterialKind.MOLECULAR, state=tagged_dna.state)
    graph.react("separate","Separate RNA and ATAC products with streptavidin",
                StepKind.AFFINITY_CAPTURE,
                ((mixed,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                (bead_cdna,atac_fraction))
    gap_pol=graph.input("gap_fill_polymerase","ATAC gap-fill polymerase",MaterialKind.CATALYST)
    filled=graph.product("filled_atac","gap-filled ATAC DNA",MaterialKind.MOLECULAR,
                         state=tagmented_pair("s5","s7","accessible genomic DNA"))
    graph.react("atac_gap_fill","Fill the nine-base transposition gaps",StepKind.EXTENSION,
                ((atac_fraction,InputRole.TEMPLATE),(gap_pol,InputRole.CATALYST)),(filled,))
    atac_i5=graph.input("atac_i5","per-cell v2_Ad1.N i5 primer",MaterialKind.OLIGO,state=atac_forward)
    atac_i7=graph.input("atac_i7","per-cell v2_Ad2.N i7 primer",MaterialKind.OLIGO,state=atac_reverse)
    index_pol=graph.input("index_polymerase","Nextera index PCR polymerase",MaterialKind.CATALYST)
    atac_final=atac_library()
    indexed_atac = graph.product("atac_index_product", "Indexed ATAC DNA from one well",
                                 MaterialKind.MOLECULAR, state=atac_final)
    graph.react("atac_index_pcr","Index the ATAC fraction",StepKind.PCR,
                ((filled,InputRole.TEMPLATE),(atac_i5,InputRole.STRUCTURAL),
                 (atac_i7,InputRole.STRUCTURAL),(index_pol,InputRole.CATALYST)),(indexed_atac,),
                geometry=PCRGeometry.exact(
                    filled.state, *atac_primers,
                    statement="Published Supplemental Table 5 places the v2 Ad1 and Ad2 "
                              "3′ contacts across the entry sites and adjoining mosaic-end bases."))
    atac_workup = "ASTAR bioRxiv v1 supplement §2.4, historical ATAC library workup"
    peers = graph.input("peer_atac_indexes", "Indexed ATAC products from other wells",
                        MaterialKind.MOLECULAR, source=atac_workup)
    pooled_atac = graph.product("pooled_atac_indexes", "Pooled indexed ATAC products",
                                MaterialKind.MOLECULAR, state=indexed_atac.state)
    graph.react("pool_atac_indexed", "Pool indexed ATAC wells (historical recipe)",
                StepKind.POOL, ((indexed_atac, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled_atac,), changes_molecule=False, source=atac_workup,
                reason="The published Methods delegate downstream workup to Supplemental Methods. "
                       "The displayed pool is from the v1 supplement.")
    retained_atac = pooled_atac
    for step, medium, selected in (
        ("precipitate_atac", "Ethanol and sodium acetate", "Recovered ATAC DNA pellet"),
        ("minelute_atac", "MinElute column", "MinElute ATAC eluate"),
        ("ampure_atac", "AMPure XP beads", "Final pooled ATAC eluate"),
    ):
        selection = graph.input(step + "_medium", medium, MaterialKind.SELECTION, source=atac_workup)
        final_step = step == "ampure_atac"
        recovered = graph.product("atac_library" if final_step else step + "_retained", selected,
                                  MaterialKind.LIBRARY if final_step else MaterialKind.MOLECULAR,
                                  state=retained_atac.state)
        removed = graph.product(step + "_discarded", "Material outside the retained fraction",
                                MaterialKind.WASTE)
        graph.react(step, "Recover " + selected.lower() + " (historical recipe)", StepKind.CLEANUP,
                    ((retained_atac, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                    (recovered, removed), changes_molecule=False, source=atac_workup)
        graph.discard(removed, "Excluded by the historical ATAC library workup.")
        graph.declare_reviewed_scope((step, selection.id), atac_workup)
        retained_atac = recovered
    graph.declare_reviewed_scope(("pool_atac_indexed", peers.id), atac_workup)
    atac_lib = retained_atac
    graph.sequence(atac_lib, SequencingPlan(
        library=atac_final, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 50, "Read 2": 50},
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation="Published ASTAR-seq library sequencing reports HiSeq 4000 paired 50-base ATAC reads. "
                   "Physical sample-index widths do not establish the acquired index cycle mask.",
    ))
    heat=graph.input("heat_release","nuclease-free water, 90 °C for 10 min (preprint)",
                     MaterialKind.CONDITION)
    released_state = Scene()
    released_state.strand(
        "eluate sequence reference", [replace(segment, inferred=True) for segment in c1_cdna()],
        label="INFERRED — sequence reference for released cDNA",
    )
    released_state.note("eluate sequence reference",
                        "One sequence orientation is displayed. The physical strand form and biotin retention are unresolved.")
    released=graph.product("released_cdna","heat-eluted cDNA; released strand form not stated",
                           MaterialKind.MOLECULAR,state=released_state,inferred=True)
    spent=graph.product("spent_beads","streptavidin beads left after elution transfer",
                        MaterialKind.WASTE)
    graph.react("release_cdna","INFERRED — recover the heat eluate from the washed beads",
                StepKind.CLEANUP,
                ((bead_cdna, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (released, spent), changes_molecule=False,
                reason="Preprint Supplementary Experimental Procedures (media-6 lines 1618-1621) state only that cDNA was eluted in water at 90 °C for 10 min and transferred; both strands carry 5' biotin after on-chip PCR with the biotinylated primer, so neither the release mechanism nor the strand form of the eluate is stated. Published Supplemental Methods could not be retrieved.")
    graph.discard(spent,"eluate is transferred to a new plate; beads are not carried forward")
    c1_primer2=graph.input("c1_primer_2","C1-P2-PCR2 primer (biotin not stated in this step)",
                           MaterialKind.OLIGO,state=tuple(c1_pcr_oligo()))
    reamp_source = "ASTAR bioRxiv v1 supplement, §2.2, prepublication cDNA re-amplification"
    q5_stock = graph.input("cdna_pcr2_polymerase", "NEBNext Ultra II Q5 PCR Master Mix",
                           MaterialKind.MOLECULAR, source=reamp_source)
    q5 = graph.product("cdna_pcr2_enzyme", "Q5 polymerase in the re-amplification master mix",
                       MaterialKind.CATALYST)
    q5_other = graph.product("cdna_pcr2_mix_other", "Other constituents of the same master mix",
                             MaterialKind.MOLECULAR)
    graph.react("cdna_pcr2_mix_inventory", "Identify co-present re-amplification mix contributions",
                StepKind.GENERIC, ((q5_stock, InputRole.TEMPLATE),), (q5, q5_other),
                changes_molecule=False, source=reamp_source)
    graph.declare_reviewed_scope(("cdna_pcr2_mix_inventory",), reamp_source)
    reamp=graph.product("reamplified_cdna","re-amplified full-length cDNA",
                        MaterialKind.MOLECULAR,state=c1_cdna())
    graph.react("cdna_pcr2","Re-amplify eluted cDNA off chip, 9 + 11 cycles",StepKind.PCR,
                ((released,InputRole.TEMPLATE),(c1_primer2,InputRole.STRUCTURAL),
                 (q5,InputRole.CATALYST),(q5_other,InputRole.STRUCTURAL)),(reamp,),
                source=reamp_source,
                geometry=PCRGeometry.unavailable(
                    released.state, symmetric_species=True,
                    reason="The source names one primer. The physical eluate strand form and "
                           "occupied sites at the start of re-amplification remain unresolved."))
    reference = PCRGeometry.symmetric(
        c1_cdna(), PCRPrimer("C1-P2-PCR2", C1_PCR),
        statement="Both C1 sites pair on this reference if the eluate retains or "
                  "regenerates the duplex with both handles.",
    )
    graph.annotate(DetailView(
        "cdna_pcr2", "INFERRED — C1 contacts on the re-amplification duplex reference",
        reference.statement, state=reference.rows()[:-1],
    ))
    ampure=graph.input("cdna_ampure","20 µL AMPure XP per 25 µL reaction",MaterialKind.SELECTION)
    clean_cdna=graph.product("clean_cdna","AMPure-purified cDNA",MaterialKind.MOLECULAR,
                             state=c1_cdna())
    cdna_sup=graph.product("cdna_ampure_waste","AMPure supernatant and washes",
                           MaterialKind.WASTE)
    graph.react("cdna_cleanup","Purify re-amplified cDNA with AMPure XP",StepKind.CLEANUP,
                ((reamp,InputRole.TEMPLATE),(ampure,InputRole.SELECTION)),
                (clean_cdna,cdna_sup),changes_molecule=False)
    graph.discard(cdna_sup,"bead supernatant and ethanol washes removed")
    rna_transposome=graph.input("rna_transposome","Nextera XT transposome",MaterialKind.ADAPTER,
                                 chemical_state=T5_T7_ENDS)
    rna_tagged=graph.product("rna_tagged","tagmented full-length cDNA",MaterialKind.MOLECULAR,
                             state=tagmented_end_state("s5","s7","cDNA"))
    rna_s5_same_end=graph.product("rna_s5_same_end","s5/s5 cDNA tagmentation product",
                               MaterialKind.MOLECULAR,state=tagmented_end_state("s5","s5","cDNA"))
    rna_s7_same_end=graph.product("rna_s7_same_end","s7/s7 cDNA tagmentation product",
                               MaterialKind.MOLECULAR,state=tagmented_end_state("s7","s7","cDNA"))
    graph.react("rna_tagment","Tagment the separated cDNA",StepKind.TAGMENTATION,
                ((clean_cdna,InputRole.TEMPLATE),(rna_transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(rna_tagged,rna_s5_same_end,rna_s7_same_end),
                geometry=end_combination_geometry("rna_tagged","rna_s5_same_end",
                                                  "rna_s7_same_end","rna_index_pcr", rna_primers),
                reason="The strand is an end-class map in PCR-template orientation; "
                       "the immediate staggered duplex is outside this view.",
                relations=(MolecularRelation.END_COMBINATIONS,))
    graph.mark_terminal(Terminal(rna_s5_same_end.id, Disposition.UNRESOLVED,
                                 "Physical recovery of this same-end fragment class is unassigned."))
    graph.mark_terminal(Terminal(rna_s7_same_end.id, Disposition.UNRESOLVED,
                                 "Physical recovery of this same-end fragment class is unassigned."))
    neutralization_source = "ASTAR bioRxiv v1 supplement, §2.3, prepublication RNA-library recipe"
    neutralizer = graph.input("rna_neutralization_buffer", "Nextera XT NT Buffer",
                               MaterialKind.CONDITION, source=neutralization_source)
    neutralized = graph.product("rna_neutralized", "RNA-library tagmentation preparation after neutralization",
                                MaterialKind.MOLECULAR, state=rna_tagged.state)
    graph.react("rna_neutralization", "INFERRED — neutralize the RNA-library tagmentation reaction",
                StepKind.CHEMICAL_CONVERSION,
                ((rna_tagged,InputRole.TEMPLATE),(neutralizer,InputRole.CONDITION)),
                (neutralized,), source=neutralization_source)
    graph.declare_reviewed_scope(("rna_neutralization_buffer", "rna_neutralization"),
                                 neutralization_source)
    rna_i5 = graph.input("rna_i5", "RNA-library Nextera i5 primer", MaterialKind.OLIGO,
                         source=neutralization_source)
    rna_i7 = graph.input("rna_i7", "RNA-library Nextera i7 primer", MaterialKind.OLIGO,
                         source=neutralization_source)
    rna_npm = graph.input(
        "rna_npm", "Prepublication reference mix, 3.75 µL Nextera PCR Master Mix",
        MaterialKind.CATALYST, inferred=True, source=neutralization_source,
    )
    rna_programme = graph.input(
        "rna_index_programme", "Prepublication reference program, initial 5 min at 72 °C then 22 PCR cycles",
        MaterialKind.CONDITION, inferred=True, source=neutralization_source,
    )
    graph.declare_reviewed_scope((rna_npm.id, rna_programme.id), neutralization_source)
    rna_final=rna_library()
    rna_lib=graph.product("rna_library",rna_final.name,MaterialKind.LIBRARY,state=rna_final)
    graph.react("rna_index_pcr","Complete and index the RNA library",StepKind.PCR,
                ((neutralized,InputRole.TEMPLATE),(rna_i5,InputRole.STRUCTURAL),
                 (rna_i7,InputRole.STRUCTURAL),(rna_npm,InputRole.CATALYST),
                 (rna_programme,InputRole.CONDITION)),(rna_lib,),source=neutralization_source,
                geometry=PCRGeometry.unavailable(
                    neutralized.state,
                    reason="The actual RNA-library precursor is the neutralized transposition "
                           "product. Filled duplex capture and complete first-cycle geometry are "
                           "not established for this route."))
    filled_reference = PCRGeometry.exact(
        tagmented_pair("s5", "s7", "cDNA"), *rna_primers,
        statement="Canonical Nextera footprints on the selected class after gap filling. The preprint "
                  "places a five-minute 72 °C hold after addition of the indexing mix and before "
                  "the first denaturation. It does not show the completed product of the hold.")
    graph.annotate(DetailView(
        'rna_index_pcr', 'INFERRED — RNA-library primer sites after gap filling',
        filled_reference.statement, state=filled_reference.rows()))
    graph.sequence(rna_lib, SequencingPlan(
        library=rna_final, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 101, "Read 2": 101},
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation="Published ASTAR-seq library sequencing reports HiSeq 4000 paired 101-base RNA reads. "
                   "Physical sample-index widths do not establish the acquired index cycle mask.",
    ))
    graph.declare_reviewed_scope(("single_cell","atac_transposome","tn5","atac_tagment",
      "biotin_dt","reverse_transcriptase","reverse_transcribe","tso","template_switch",
      "c1_primer","preamp_polymerase","cdna_preamp","combine_modalities","streptavidin",
      "separate","gap_fill_polymerase","atac_gap_fill","atac_i5","atac_i7",
      "index_polymerase","atac_index_pcr","atac_library","heat_release","release_cdna",
      "c1_primer_2","cdna_pcr2_polymerase","cdna_pcr2","cdna_ampure","cdna_cleanup",
      "rna_transposome","rna_tagment","rna_i5","rna_i7","rna_index_pcr","rna_library"),SOURCE)
    return graph.require_publishable()
