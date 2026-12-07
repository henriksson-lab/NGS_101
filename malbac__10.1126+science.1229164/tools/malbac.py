"""MALBAC constructs stated in Zong et al. Science 2012.

The inspected original main article specifies a 27-nt common handle and N8 foot.
Exact handle bases and downstream preparation remain unassigned in this model;
the identified Supplementary Online Material has not been inspected in this round.
A capped main-article check cannot establish publication-wide absence.
"""
from __future__ import annotations

from chemdraw import Construct, Scene, Segment, complement_segments
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, MolecularRelation,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from topology import HairpinTopology

HANDLE_BASES = "GTGAGTGATGGTTGAGGTAGTGTGGAG"
HANDLE_NT = len(HANDLE_BASES)
RANDOM_NT = 8
PREAMPLIFICATION_CYCLES = 5
MELT_C = 94
ANNEAL_C = 0
EXTEND_C = 65
LOOP_C = 58


def seg(name: str, seq: str, **kw) -> Segment:
    return Segment(name=name, top=seq, **kw)


def handle(name: str = "common handle") -> Segment:
    return seg(name, HANDLE_BASES, tag="tso", inferred=True,
               note="Candidate 27-nt handle; assignment to the Science experiment is inferred")


def random_foot(name: str = "N8") -> Segment:
    return seg(name, "N" * RANDOM_NT, placeholder=True)


def random_primer() -> Construct:
    return Construct([handle(), random_foot()], name="MALBAC random primer")


def pcr_primer() -> Construct:
    return Construct([handle()], name="MALBAC PCR primer")


def semi_amplicon(insert_nt: int = 28) -> Construct:
    return Construct([handle(), random_foot(),
                      seg("genomic copy", "X" * insert_nt, placeholder=True)],
                     name="MALBAC semi-amplicon")


def full_amplicon(insert_nt: int = 28) -> Construct:
    left = [handle("left handle"), random_foot("left N8"),
            seg("genomic copy", "X" * insert_nt, placeholder=True)]
    return Construct([*left, *complement_segments([handle("right handle")])],
                     name="MALBAC full amplicon")


def loop_topology(insert_nt: int = 28) -> HairpinTopology:
    """The end-paired full amplicon with the inferred handle and symbolic insert."""
    loop_nt = RANDOM_NT + insert_nt
    return HairpinTopology(
        "looped MALBAC full amplicon",
        full_amplicon(insert_nt).top().replace("X", "N"),
        first_stem_start=0, second_stem_start=HANDLE_NT + loop_nt,
        stem_length=HANDLE_NT, colour="var(--c-tso)")


def unresolved_sequencing_library(genomic_interval: Segment) -> Construct:
    return Construct([
        seg("unidentified left platform arm","[PLATFORM ARM]",placeholder=True,
            inferred=True,note="downstream library-preparation choice unassigned"),
        genomic_interval,
        seg("unidentified right platform arm","[PLATFORM ARM]",placeholder=True,
            inferred=True,note="downstream library-preparation choice unassigned")],
        name="MALBAC downstream sequencing-library boundary")


def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1126/science.1229164"
    graph=ProtocolGraph("MALBAC",authority=source)
    genome=graph.input("genome","heat-denatured single-cell genomic DNA",
                       MaterialKind.BIOLOGICAL,primary=True)
    primer=graph.input("random_primer","27-nt-handle plus N8 random primer",
                       MaterialKind.OLIGO,state=random_primer(),inferred=True,
                       source=source+" (handle sequence inferred; length and N8 architecture published)")
    polymerase=graph.input("strand_displacing_polymerase","strand-displacing DNA polymerase",
                           MaterialKind.CATALYST)
    semi=graph.product("semi_amplicon","New semiamplicon and associated genomic parent",MaterialKind.MOLECULAR,
                       state=semi_amplicon(),inferred=True,
                       source=source+" (handle sequence inferred)")
    graph.react("first_extension","INFERRED handle — random-prime a semi-amplicon",
                StepKind.EXTENSION,
                ((genome,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST)),(semi,))
    semi_heat = graph.input("semi_heat", "94 °C source semiamplicon melting condition",
                            MaterialKind.CONDITION)
    released_semi = graph.product("released_semi_amplicon", "Representative released semiamplicon",
                                  MaterialKind.MOLECULAR, state=semi.state, inferred=True)
    genomic_parent = graph.product("melted_genomic_parent", "Genomic parent separated from the depicted semiamplicon",
                                   MaterialKind.MOLECULAR)
    graph.react("melt_semi", "Melt new semiamplicons off their original genomic templates",
                StepKind.THERMAL_TREATMENT,
                ((semi, InputRole.TEMPLATE),(semi_heat, InputRole.CONDITION)),
                (released_semi, genomic_parent), source=source)
    full=graph.product("full_amplicon",full_amplicon().name,MaterialKind.MOLECULAR,
                       state=full_amplicon(),inferred=True,
                       source=source+" (handle sequence inferred)")
    semi_parent = graph.product("semi_parent_after_copy",
                                "Semiamplicon parent available for later preamplification cycles",
                                MaterialKind.MOLECULAR, state=released_semi.state, inferred=True)
    graph.react("second_extension","Copy a semi-amplicon to install complementary handles",
                StepKind.EXTENSION,
                ((released_semi,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),
                 (polymerase,InputRole.CATALYST)),(full, semi_parent),
                source=source + " (Fig. 1 preamplification cycle)",
                reason="The original strand remains available to template later full amplicons.")
    continuing_parents = graph.product("recurrent_preamplification_templates",
                                       "Genomic and semiamplicon templates for later cycles",
                                       MaterialKind.MOLECULAR, state=semi_parent.state, inferred=True)
    graph.react("retain_preamplification_templates", "Carry both original template classes into later cycles",
                StepKind.GENERIC, ((genomic_parent, InputRole.TEMPLATE),
                                   (semi_parent, InputRole.TEMPLATE)),
                (continuing_parents,), changes_molecule=False,
                source=source + " (Fig. 1 preamplification cycle)",
                reason="The semiamplicon strand is the representative view. Genomic DNA supplies "
                       "additional semiamplicons and existing single-stranded amplicons supply full copies.")
    graph.mark_terminal(Terminal(continuing_parents.id, Disposition.UNRESOLVED,
                                 "Later repeating cycles and final parent fates are outside this representative view."))
    loop_temp=graph.input("loop_temperature","58-degree intramolecular annealing condition",
                          MaterialKind.CONDITION)
    looped=graph.product("looped_amplicon","looped full amplicon withdrawn from random priming",
                         MaterialKind.MOLECULAR,state=full_amplicon(),
                         chemical_state=loop_topology(),inferred=True,
                         source=source+" (handle sequence inferred)")
    graph.react("loop","Anneal complementary handles intramolecularly after each cycle",
                StepKind.FOLDING,
                ((full,InputRole.TEMPLATE),(loop_temp,InputRole.CONDITION)),(looped,),
                relations=(MolecularRelation.HAIRPIN_STEM,))
    pcr_primer_input=graph.input("pcr_primer","common 27-nt MALBAC PCR primer",
                                 MaterialKind.OLIGO,state=pcr_primer(),inferred=True,
                                 source=source+" (exact bases unassigned)")
    pcr_pol=graph.input("pcr_polymerase","PCR polymerase",MaterialKind.CATALYST)
    opened = graph.product("opened_amplicon", "Representative opened full amplicon",
                           MaterialKind.MOLECULAR, state=full_amplicon(), inferred=True)
    heat = graph.input("pcr_denaturation", "PCR denaturation conditions", MaterialKind.CONDITION)
    graph.react("open_loop", "INFERRED — open the annealed handles for PCR",
                StepKind.THERMAL_TREATMENT,
                ((looped, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (opened,))
    first_copy = PrimerExtension(
        opened.state, pcr_primer(), HANDLE_NT,
        "One common primer pairs to the candidate 3′ handle of the opened full amplicon.",
    )
    product_duplex = Scene.duplex(
        list(first_copy.product()), label="INFERRED — representative full-amplicon PCR duplex",
    )
    amplified=graph.product("amplified_genome","PCR-amplified MALBAC genomic DNA",
                            MaterialKind.MOLECULAR,state=product_duplex,inferred=True,
                            source=source+" (handle sequence inferred)")
    graph.react("pcr","Amplify full amplicons with the common handle primer",StepKind.PCR,
                ((opened,InputRole.TEMPLATE),(pcr_primer_input,InputRole.STRUCTURAL),
                 (pcr_pol,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.unavailable(
                    opened.state, reason="The main article specifies the common primer. The "
                    "reference checks the 3′ contact on the opened full-amplicon class. "
                    "Its same-species opposite contact would require a complementary daughter. "
                    "Candidate handle bases and occupancy on the study templates remain unverified.",
                    symmetric_species=True), source=source)
    graph.annotate(DetailView(
        "pcr", "INFERRED — first PCR copy from the opened common handle",
        first_copy.statement, state=first_copy.rows(),
    ))
    genomic_interval, = (segment for segment in amplified.state.strands["top"].segs
                         if "genomic copy" in segment.name)
    unresolved=unresolved_sequencing_library(genomic_interval)
    library=graph.product("library",unresolved.name,MaterialKind.LIBRARY,state=unresolved,
                          inferred=True,source=source+" (downstream kit unspecified)")
    graph.react("downstream_library_prep",
                "INFERRED — convert amplified DNA with the unassigned sequencing-library route",
                StepKind.MAGIC,
                ((amplified,InputRole.TEMPLATE),),(library,),
                reason="Figure 1 identifies amplification of the full-amplicon class. It does not specify which purified or allocated portion entered library preparation. The original SOM is still required to establish that handoff, the preparation chemistry and the run layout.",
                source=source+" (downstream preparation unresolved in this model)")
    graph.annotate(DetailView(
        "downstream_library_prep", "INFERRED — representative genomic interval before library preparation",
        "This interval comes from the modeled PCR duplex. Its physical endpoints and survival "
        "in the sequenced fragment remain unassigned.",
        state=amplified.state,
    ))
    graph.sequence(library,SequencingPlan(
        limitation="Downstream library preparation, physical primer sites and acquired run layout remain unassigned pending original SOM review."))
    graph.declare_reviewed_scope((
        "genome","random_primer","strand_displacing_polymerase","first_extension",
        "semi_heat","melt_semi","second_extension","retain_preamplification_templates","loop_temperature","loop","pcr_primer","pcr_polymerase",
        "pcr_denaturation","open_loop","pcr","downstream_library_prep","library"),source)
    return graph.require_publishable()

