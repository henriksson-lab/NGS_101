"""Private molecular geometry for the custom oligos in CATCH-IT §3.2."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, panel, revcomp
from page import head, info
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PrimerExtension
import seqprimers as sp

PAGE_FILE = 'catch-it.html'
HISTORICAL_PE = ("https://support-docs.illumina.com/SHARE/AdapterSequences/"
                 "Content/OligoSeqsPairedEndDNA.htm")
READOUT = (
    sp.custom("Read 1", "PE Read 1 Sequencing Primer", TRUSEQ_READ1, HISTORICAL_PE),
    sp.custom("Read 2", "PE Read 2 Sequencing Primer", PE_READ2_PRIMER, HISTORICAL_PE),
)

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



def primer_extensions():
    """Track copying through both ordered 3′ PCR contacts."""
    native = Construct(ligated_scene().strands["ligated strand"].segs,
                       name="Representative adapter-ligated strand")
    initial_site, copied_site = primer_extension_sites()
    reverse = PrimerExtension(
        native, Construct([Segment("PE reverse PCR primer", PE_PCR_PRIMER_2)],
                          name="PE reverse PCR primer"),
        len(initial_site), "Reverse primer on the ligated native strand.")
    forward = PrimerExtension(
        reverse.product("Copy from PE reverse primer"),
        Construct([Segment("PE forward PCR primer", TRUSEQ_P5_FULL)],
                  name="PE forward PCR primer"),
        len(copied_site), "Forward primer on the first PCR copy.")
    return reverse, forward


def final_library():
    return primer_extensions()[1].product("Amplified CATCH-IT PE library")


def render_page():
    initial_site, copied_site = primer_extension_sites()
    reverse, forward = primer_extensions()
    return "".join([
        head("CATCH-IT"),
        '<main class="wrap"><h1>CATCH-IT library preparation</h1>',
        '<p><a href="01_catch-it-ngs-preparation.html">Research notes</a></p>',
        info("Private preview of adapter geometry derived from Teves et al. 2012, "
             "sections 3.2–3.7. The chromatin insert is representative."),
        panel(adapter_scene().rows(), caption="Annealed paired-end adapter"),
        panel(ligated_scene().rows(), caption="Adapters ligated to the dA-tailed insert"),
        info("The chapter transfers the bead-purified ligation eluate into Phusion HF PCR "
             "with the two printed primers, dNTPs and HF buffer. It specifies 12–18 "
             "amplification cycles. Both primer orders carry a terminal phosphorothioate bond."),
        panel(reverse.rows(), caption=f"PE reverse primer on the ligated strand ({len(initial_site)} bases paired)"),
        panel(forward.rows(), caption=f"PE forward primer on the first copy ({len(copied_site)} bases paired)"),
        sp.section(
            final_library(), READOUT, heading="Compatible historical paired-end primer sites",
            required_roles=(), show_read_content=False,
            intro="INFERRED — the Illumina legacy PE DNA oligo table gives the matching "
                  "sequencing primers. The placements show compatibility on the derived "
                  "amplicon. The sequencing-primer stock and read cycle count for the "
                  "chapter's libraries remain unassigned."),
        "</main>",
    ])


def selftest():
    from checks import Check

    check = Check()
    check("The printed adapters pair over a 13-base stem", STEM_LENGTH, 13)
    check("The two ordered primer footprints derive from the ligated product",
          tuple(map(len, primer_extension_sites())), (33, 33))
    read1, read2 = (sp.locate(final_library(), primer) for primer in READOUT)
    check("Legacy paired-end read primers land in opposite orientations",
          [(hit.strand, hit.free5) for hit in (read1, read2)],
          [("bottom", 0), ("top", 0)])
    check("The local preview renders both adapter states",
          "Adapters ligated to the dA-tailed insert" in render_page(), True)
    check.report()
