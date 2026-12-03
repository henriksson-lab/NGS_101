"""Private Raji G4access end-prep precursor from the published library Methods."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Segment
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal


ARTICLE = "Esnault et al. 2023, doi:10.1038/s41588-023-01437-4, Methods: G4access library preparation"
KIT = "NEB E7645/E7103 manual, Version 6.1_5/20, Fig. 1 and NEBNext End Prep"
SCOPE = (
    "This precursor ends before adapter ligation. Study-specific adapter choice, "
    "index PCR, and sequencing-primer landing are unresolved."
)


def protocol_graph():
    graph = ProtocolGraph("G4access Raji workflow — end-prep precursor",
                          authority=ARTICLE, representation="published_instance")
    size_selected = graph.input(
        "size_selected", "50 ng of purified 0–100 bp Raji MNase fragments",
        MaterialKind.MOLECULAR, source=ARTICLE, primary=True)
    kit = graph.input("kit", "NEBNext Ultra II DNA E7645S End Prep Enzyme Mix",
                      MaterialKind.CATALYST, source=KIT)
    insert = Construct([Segment("size-selected genomic duplex", "NNN...NNN", placeholder=True)])
    product = graph.product(
        "end_prepped", "Polished genomic duplex with opposed 3′ dA overhangs",
        MaterialKind.MOLECULAR,
        state=dA_tailed_scene(repair_and_dA_tail(insert)),
        source=KIT)
    graph.react(
        "end_prep", "Repair the DNA ends and add 3′ dA in the E7645S end-prep reaction",
        StepKind.END_REPAIR,
        ((size_selected, InputRole.TEMPLATE), (kit, InputRole.CATALYST)),
        (product,), source=ARTICLE)
    graph.mark_terminal(Terminal(product.id, Disposition.UNRESOLVED, SCOPE))
    return graph


def selftest():
    from checks import Check

    check = Check()
    graph = protocol_graph()
    prepared = graph.materials["end_prepped"].state
    check("Both physical strands carry an opposed 3′ dA overhang",
          {(end.strand, end.polarity, prepared.strands[end.strand].segs[-1].top) for end in prepared.ligation_ends},
          {("top", "3-prime", "A"), ("bottom", "3-prime", "A")})
    check("Selected molecular precursor remains private", bool(graph.publication_problems()), True)
    check.report()


if __name__ == "__main__":
    selftest()
