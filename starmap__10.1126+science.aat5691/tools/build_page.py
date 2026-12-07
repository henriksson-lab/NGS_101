#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import starmap as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import sequencing_limitation
OUT=HERE.parent/"starmap.html"

def render():
    graph = M.protocol_graph()
    return "\n".join([
        head("STARmap chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>STARmap</h1>', '<p class="research-notes"><a href="01_starmap.html">Research notes</a></p>',
        info('Wang et al. use a padlock circle to encode the target gene and read the encoded '
             'sequence in the tissue. <a href="https://doi.org/10.1126/science.aat5691">Defining article</a>.'),
        '<h2>In situ sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec("Sequencing output", "6 imaging cycles",
            "A 5-base gene code decoded from spatial fluorescence at an anchored rolony", "include"),),
            "The original mouse visual-cortex experiment uses SEDAL ligation imaging."),
        sequencing_limitation(graph.sequencing["sedal_imaging_complex"]),
        info('The supplement gives 20–25 nt target half-lengths in the probe-design methods '
             'and 19–25 nt per probe arm in the Fig. S1A legend. Symbolic target arms preserve '
             'the unassigned exact values. Original Tables S1 and S2 remain unresolved.'),
        '<h2>From adjacent RNA-bound probes to an imaged rolony</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("sedal_imaging_complex", "hybridized_probes"),)),
        '<details><summary>Paired SNAIL recognition and probe topology</summary>',
        panel(graph.materials["hybridized_probes"].state.rows(), cls="long"),
        M.SNAIL_TOPOLOGY.folded_panel(
            'The same RNA-bound complex with the symbolic target and probe intervals. '
            'The primer probe supplies the splint and RCA primer. Both padlock ends dock on it.'),
        '</details>',
        '<details><summary>Alternative thick-tissue route</summary>',
        '<p>The supplementary thick-tissue protocol embeds and digests before ligation '
        'and rolling-circle amplification and uses 5′-amino primer probes and 1-base decoders. '
        'The selected graph follows the original thin-section and cell-culture order.</p>',
        '</details></div>',
    ])

if __name__=="__main__": OUT.write_text(render(), encoding="utf-8"); print(f"wrote {OUT}")
