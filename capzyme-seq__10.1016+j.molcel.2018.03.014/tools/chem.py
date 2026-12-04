"""Private reference drawing for the in vitro CapZyme-Seq i107 ligation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, feature, panel
from page import head, info
from seqprimers import read_spec, read_spec_table

PAGE_FILE = "capzyme-seq.html"


def i107():
    return [
        Segment("i107 fixed RNA arm", "GUUCAGAGUUCUACAGUCCGACGAUC", "r1"),
        Segment("treatment barcode", "AGUC", "cbc",
                feature=feature("capzyme.treatment", "sample_index", "whitelist",
                                whitelist="CapZyme-Seq i105–i108")),
        Segment("molecular tag", "N" * 11, "umi", placeholder=True,
                feature=feature("capzyme.molecule", "umi", "random")),
    ]


def ligation_scenes():
    target = Segment("processed RNA", "[RNA body]", placeholder=True)
    before = Scene()
    before.strand("i107", i107())
    before.strand("substrate", [target], mod5="P")
    after = Scene()
    after.strand("product", [*i107(), target])
    after.junction("product", "molecular tag", "processed RNA")
    return before, after


def render_page():
    before, after = ligation_scenes()
    return "".join([
        head("CapZyme-Seq"), '<main class="wrap"><h1>CapZyme-Seq</h1>',
        '<p><a href="01_pending_review.html">Research notes</a></p>',
        info("Private preview of i107 ligation to one representative monophosphorylated RNA. "
             "The treatment assignment comes from the 2018 study and the oligo ordering "
             "from its companion protocol's Key Resources Table."),
        panel(before.rows(), caption="Single-stranded RNA adaptor and processed substrate"),
        panel(after.rows(), caption="i107 covalently joined to the RNA 5′ end"),
        read_spec_table((
            read_spec("Read 1", None,
                      "Bases 1–4 treatment barcode; 5–15 molecular tag; base 16 RNA 5′ start.",
                      "extract_then_include"),
        ), note="The 2018 associated manuscript reports high-output Illumina NextSeq sequencing "
                "with custom primer s1115. The total cycles and primer binding site remain open."),
        "</main>",
    ])


def selftest():
    from checks import Check

    check = Check()
    check("i107 ordering from the companion Key Resources Table",
          "".join(segment.top for segment in i107()),
          "GUUCAGAGUUCUACAGUCCGACGAUCAGUC" + "N" * 11)
    check("Preview renders the covalent junction",
          "i107 covalently joined to the RNA" in render_page(), True)
    check.report()
