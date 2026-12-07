#!/usr/bin/env python3
from pathlib import Path
import sys
H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]
import r2c2 as R
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = H.parent / "r2c2.html"

def render():
    sirv = R.protocol_graph()
    human = R.protocol_graph(human=True)
    plan = human.sequencing["human_loaded_library"]
    return "\n".join([
        head("R2C2 library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>R2C2 &mdash; rolling circle to concatemeric consensus</h1>',
        '<p class="research-notes"><a href="01_r2c2.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1073/pnas.1806447115">Volden et al., <i>PNAS</i> (2018)</a>.'),
        info(R.CAVEAT),
        '<h2>Nanopore readout</h2>',
        sp.read_spec_table([sp.read_spec("Sequencing output", "variable length",
            "Concatemeric tandem copies used to compute one insert consensus", "include")],
            "Motor-mediated nanopore entry. C3POa detects splint copies and computes the "
            "repeated-molecule consensus. Repeat count and read length vary by molecule."),
        info(plan.limitation),
        '<h2>Human B-cell rapid workflow</h2>',
        handoff_section(human),
        info('The first view starts with size-selected circles. Earlier splint-mediated closure '
             'joins the matched ends of each amplified B-cell cDNA. Copying that circle '
             'produces tandem copies separated by the splint sequence.'),
        protocol_graph_panels(human, cls="long",
                              first_view=(("human_loaded_library", "selected_circle"),)),
        '<details><summary>SIRV E2 ligation workflow and final library reference</summary>',
        handoff_section(sirv), protocol_graph_panels(sirv, cls="long"),
        panel(R.final_rows(), cls="long",
              caption="Debranched tandem repeats receive the paper's ONT 1D ligation adapters. "
                      "Three repeat units are drawn; the molecular copy number varies."),
        '</details>', '</div>'])

if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8'); print(f'wrote {OUT}')
