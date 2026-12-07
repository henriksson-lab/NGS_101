#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H.parents[1]/"lib")]
from checks import Check, Source, have
from storage import sources_root
from chem import MiraclLoading, protocol_graph
c=Check(); c.section("MIRACL construction boundary")
try:
    MiraclLoading(1)
    rejected=False
except ValueError:
    rejected=True
c("ordinary loading is rejected by the MIRACL constructor", rejected, True)
guide = Source(
    sources_root() / "10x-chromium-single-cell-3-ge-v2" / "scg_CG000108_AssayConfiguration_SC3v2.pdf.txt",
    "https://www.10xgenomics.com/support/single-cell-gene-expression/documentation/steps/sequencing",
)
if have(c, guide, label="Chromium v2 vendor component orders"):
    source = guide.path.read_text().replace("rGrGrG", "GGG")
    graph = protocol_graph()
    for name in ("template_switch_oligo", "cdna_forward", "cdna_reverse", "si_primer_stock"):
        c(name + " guide order", graph.materials[name].state.top() in source.replace("-", ""), True)
    reverse_index = graph.materials["library_reverse"].state
    c("printed reverse index primer class", "-".join(part.top for part in reverse_index) in source, True)
    adapter = graph.materials["read2_adapter"].state
    long, short = ("".join(part.top for part in adapter.strands[name].segs)
                   for name in ("long", "short"))
    c("printed long Read 2 arm", long in source, True)
    c("printed short arm as drawn 3′→5′", short[::-1] in source, True)
c.report()
