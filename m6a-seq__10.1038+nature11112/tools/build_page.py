#!/usr/bin/env python3
"""Build the m6A-seq library workflow and enrichment readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import m6a_seq as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "m6a-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS),
        panel(graph.materials["ip_loaded_library"].state.rows(),
              caption="INFERRED — regional cDNA library from the historical kit reference for the IP and matched input"),
        info("The study compares coverage from the antibody-enriched and matched-input "
             "libraries. Each 36-base sequenced stretch is extended to 100 bases in silico "
             "for this comparison. The signal localizes enrichment to RNA fragment intervals."),
        info(M.SEQUENCING_UNAVAILABLE),
        '<h2>From fragmented poly(A) RNA to separate IP and input libraries</h2>',
        info("Fragmented RNA supplies two aliquots. One proceeds directly to library "
             "preparation as the matched input. The other undergoes m6A antibody capture "
             "and competitive elution. The IP-derived route below illustrates the historical "
             "kit reference for both separately prepared cDNA libraries."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("fragments", "rna"),
            ("input_control", "recover_fragments_recovered"),
            ("bound", "ip_input"),
            ("enriched", "ip_washed"),
            ("ip_adapted_cdna", "recover_ip_eluate_recovered"),
            ("ip_amplified_cdna", "ip_ligation_cleanup_kept"),
        )),
        '<details><summary>Historical library kit and sequencing platform scope</summary>',
        info(M.CAVEAT), info(M.SEQUENCING_ENDING), '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
