#!/usr/bin/env python3
from pathlib import Path
import sys
H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]
import r2c2 as R
import seqprimers as sp
from chemdraw import Scene, annotation_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = H.parent / "r2c2.html"

def render():
    graph = R.protocol_graph()
    human = R.protocol_graph(human=True)
    return "\n".join([
        head("R2C2 library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>R2C2 &mdash; rolling circle to concatemeric consensus</h1>',
        '<p class="research-notes"><a href="01_r2c2.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1073/pnas.1806447115">Volden et al., <i>PNAS</i> (2018)</a>.'),
        info('A terminally matched DNA splint closes each full-length cDNA. Phi29 copies that circle repeatedly so one nanopore read contains several observations of the same molecule.'),
        info(R.CAVEAT),
        handoff_section(graph),
        '<h2>SIRV E2 ligation workflow</h2>', protocol_graph_panels(graph, cls="long"),
        '<h2>Final nanopore library</h2>',
        panel(R.final_rows(), cls="long",
              caption="Debranched tandem repeats receive the paper's ONT 1D ligation adapters. Three repeat units are drawn; the molecular copy number varies. ** marks adapter ligation."),
        '<h2>Human B-cell rapid workflow</h2>',
        handoff_section(human),
        protocol_graph_panels(human, cls="long"),
        '<h2>Nanopore entry</h2>',
        info('There is no sequencing primer. The motor-bearing adapter feeds a strand from the prepared concatemer through the pore; C3POa detects splint copies and computes the repeated-molecule consensus.'),
        sp.read_spec_table([sp.read_spec("Sequencing output", None,
            "concatemeric tandem copies used to compute one insert consensus", "include")],
            "Nanopore sequencing is primer-free; repeat count and read length are molecule-dependent."),
        '</div>'])

if __name__ == '__main__':
    OUT.write_text(render(), encoding='utf-8'); print(f'wrote {OUT}')
