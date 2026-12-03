"""Private molecular geometry for the custom oligos in CATCH-IT §3.2."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, panel, revcomp
from page import head, info
from illumina import PE_PCR_PRIMER_2, TRUSEQ_P5_FULL

PAGE_FILE = 'catch-it.html'

ADAPTER_1 = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"
ADAPTER_2 = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"

# Section 3.2 prints a penultimate phosphorothioate in each oligo, and
# a 5′ phosphate only on adapter 1. The strings encode base identity.
STEM_LENGTH = max(
    length for length in range(1, len(ADAPTER_1) + 1)
    if revcomp(ADAPTER_1[:length]) == ADAPTER_2[-length - 1:-1]
)


def adapter_scene():
    """Anneal the maximal complementary stem, leaving both forks and 3′ dT."""
    sc = Scene()
    sc.strand("PE adapter 1", [
        Segment("adapter 1 stem", ADAPTER_1[:STEM_LENGTH]),
        Segment("adapter 1 arm", ADAPTER_1[STEM_LENGTH:]),
    ], mod5="P")
    sc.anneal("PE adapter 2", [
        Segment("adapter 2 arm", ADAPTER_2[:-STEM_LENGTH - 1]),
        Segment("adapter 2 stem", ADAPTER_2[-STEM_LENGTH - 1:-1]),
        Segment("3′ dT", ADAPTER_2[-1:]),
    ], to="PE adapter 1", pair=("adapter 2 stem", "adapter 1 stem"),
              unpaired=("adapter 2 arm",))
    return sc


def ligated_scene():
    """Both adapter copies joined to one representative chromatin duplex."""
    def parts():
        return [
            Segment("adapter 2 fork", ADAPTER_2[:-STEM_LENGTH - 1]),
            Segment("adapter 2 stem", ADAPTER_2[-STEM_LENGTH - 1:-1]),
            Segment("adapter 2 dT", ADAPTER_2[-1:]),
            Segment("chromatin insert", "N" * 25, placeholder=True),
            Segment("insert dA", "A"),
            Segment("adapter 1 stem", ADAPTER_1[:STEM_LENGTH]),
            Segment("adapter 1 fork", ADAPTER_1[STEM_LENGTH:]),
        ]

    sc = Scene()
    sc.strand("ligated strand", parts())
    sc.anneal("reciprocal ligated strand", parts(), to="ligated strand",
              pair=("chromatin insert", "chromatin insert"),
              unpaired=("adapter 2 fork", "adapter 1 fork"))
    for strand in sc.strands:
        sc.junction(strand, "adapter 2 dT", "chromatin insert")
        sc.junction(strand, "insert dA", "adapter 1 stem")
    return sc


def primer_extension_sites():
    """Calculate the two ordered priming intervals on the chemical strands."""
    initial_site = "A" + ADAPTER_1
    if not PE_PCR_PRIMER_2.endswith(revcomp(initial_site)):
        raise ValueError("Reverse primer does not pair across the initial adapter junction")
    # Reverse-primer copying creates the complement of the adapter 2 arm.
    copied_site = revcomp(ADAPTER_2)
    if not TRUSEQ_P5_FULL.endswith(revcomp(copied_site)):
        raise ValueError("Forward primer does not pair to the copied adapter 2")
    return initial_site, copied_site


def render_page():
    initial_site, copied_site = primer_extension_sites()
    return "".join([
        head("CATCH-IT"),
        '<main class="wrap"><h1>CATCH-IT library preparation</h1>',
        '<p><a href="01_catch-it-ngs-preparation.html">Research notes</a></p>',
        info("Private preview of adapter geometry derived from Teves et al. 2012, "
             "sections 3.2–3.7. The chromatin insert is representative."),
        panel(adapter_scene().rows(), caption="Annealed paired-end adapter"),
        panel(ligated_scene().rows(), caption="Adapters ligated to the dA-tailed insert"),
        info(f"The reverse primer uses a {len(initial_site)}-base site on the ligated strand. "
             f"The forward primer uses a {len(copied_site)}-base site created by the first copy."),
        "</main>",
    ])


def selftest():
    from checks import Check

    check = Check()
    check("The printed adapters pair over a 13-base stem", STEM_LENGTH, 13)
    check("The two ordered primer footprints derive from the ligated product",
          tuple(map(len, primer_extension_sites())), (33, 33))
    check("The local preview renders both adapter states",
          "Adapters ligated to the dA-tailed insert" in render_page(), True)
    check.report()
