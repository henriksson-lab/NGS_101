#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import ncats as N
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
OUT=H.parent/'ncats.html'

def render():
    graph=N.protocol_graph()
    return '\n'.join([head('nCATS targeted nanopore chemistry'),'<div class="wrap" data-protocol-complete="true">',
      '<h1>nCATS &mdash; Cas9-guided nanopore adapter ligation</h1>',
      '<p class="research-notes"><a href="01_ncats.html">Research notes</a></p>',
      info('Defining source: <a href="https://doi.org/10.1038/s41587-020-0407-5">Gilpatrick et al., <i>Nature Biotechnology</i> (2020)</a>.'),
      '<h2>Sequencing readout</h2>',
      sp.read_spec_table([sp.read_spec('Sequencing output',None,
          'native target strand from a Cas9-created adapter-bearing end','include')],
          'Read length follows the native molecule. The motor adapter controls pore entry.'),
      panel(N.final_rows(), cls='long',
            caption='The native target retains its sequence and base modifications. Adapter body bases are proprietary.'),
      '<h2>How target ends acquire the adapter</h2>',
      render_annotations(graph,AnnotationSlot.BEFORE_WORKFLOW),
      workflow_panel(N.workflow(), cls='long',
                     caption='Representative human GPX1 contact and native target end states'),
      '<details><summary>Full workflow and material outcomes</summary>',
      protocol_graph_panels(graph, cls='long'), '</details></div>'])
if __name__=='__main__': OUT.write_text(render(),encoding='utf-8'); print(f'wrote {OUT}')
