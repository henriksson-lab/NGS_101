#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scnome-seq__10.7554+eLife.23203" / "tools"))

from page_parts import cool_priming, mark_and_convert, oligos
import nomecool
from sccool_graph import protocol_graph
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sccool-seq.html"
TITLE = "scCOOL-seq — accessibility and DNA methylation from one cell"


def render() -> str:
    graph = protocol_graph()
    plan = graph.sequencing["library"]
    library = graph.materials["library"].state
    sites = {primer.role: sp.locate(library, primer) for primer in plan.primers}
    if any(hit is None for hit in sites.values()):
        raise ValueError("compatible sequencing site missing")
    rows = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                     "First nine-base random primer tract, then converted genomic DNA", "include"),
        sp.read_spec("Index 1 (i7)", None, "Compatible sample-index region on the reference model",
                     "demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"],
                     "Opposite nine-base random primer tract, then converted genomic DNA", "include"),
    )
    return assemble_page(graph, (
        head(TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_sccool-seq.html">Research notes</a></p>',
        info('Guo et al., <a href="https://doi.org/10.1038/cr.2017.82">Cell Research (2017)</a>.'),
        '<p>scCOOL-seq measures chromatin accessibility and endogenous DNA '
        'methylation in the same mouse cell.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(rows, "HiSeq 2500. The analysis trims the first nine bases "
                           "of each mate. The historical index width and cycle mask remain open."),
        panel(duplex_rows(library, label="Inferred scCOOL-seq library"), cls="long",
              caption="Mates enter from opposite random-primer ends. The model shows "
                      "a compatible indexed library with unresolved study PCR and index geometry."),
        '<h2>How accessible GpCs and endogenous CpGs reach the same library</h2>',
        '<p>M.CviPI marks accessible GpCs before bisulfite conversion. After alignment, '
        'retained C at GCH sites reports accessibility and retained C at WCG sites '
        'reports endogenous methylation. Random priming marks the first strand with '
        'biotin for capture, then adds a different handle on the second strand.</p>',
        '<p>The article uses 13 PCR cycles with PE1.0 and an indexed reverse primer. '
        'Supplementary Data S1 uses 12 and names an NEB universal primer. It also '
        'specifies a longer heat-inactivation time for the accessibility-marking enzyme.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("first_strands", "converted_dna"),
            ("captured_strands", "cleaned_first"),
            ("dual_handle_products", "captured_strands"),
            ("amplified", "washed_second_strands"),
        )),
        '<details><summary>Oligo orders, source discrepancies and primer reference views</summary>',
        AnnotationSlot.INTRO,
        oligos(nomecool.SCCOOL), mark_and_convert(), cool_priming(),
        info(f"The conditional i7 model would read <code>{sites['Index 1 (i7)'].reads}</code> "
             "in reading orientation. The historical index mask remains open."),
        sp.diagram(library, plan.primers),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
