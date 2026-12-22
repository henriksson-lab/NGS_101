#!/usr/bin/env python3
"""Build the scGRO-seq nascent-transcription readout page."""
from html import escape
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, handoff_section, render_annotations

OUT = HERE.parent / "scgro-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    readout = SequencingReadout(
        'loaded_library', caption='Design 3 library with INFERRED outer Illumina ends',
        reads=chem.READ_SPECS,
        after_html=(
            '<p>The table gives the published NovaSeq SP100 recipe. The deposited mouse stem-cell '
            f'run {chem.ARCHIVED_PAIRED_RUN} contains two variable-length mate files averaging '
            f'{chem.ARCHIVED_PAIRED_MEAN_LENGTHS[0]} and {chem.ARCHIVED_PAIRED_MEAN_LENGTHS[1]} '
            'bases per mate. The archive was clipped before submission and moves the cell barcode '
            'and UMI to the read name. It leaves the executed cycle counts and design-3 assignment '
            'for this run open. '
            f'<a href="{escape(chem.ARCHIVED_PAIRED_SOURCE)}">Paired NovaSeq metadata</a> · '
            '<a href="https://www.ebi.ac.uk/ena/browser/view/SRR25872287">Single-end NextSeq example</a></p>'
            '<details><summary>Read-through adapter sequences trimmed in analysis</summary>'
            f'<p>Read 1 can reach <code>{chem.READ1_TRIM}</code> on the template-switch side. '
            f'Read 2 can reach <code>{chem.READ2_TRIM}</code> on the cell-barcode side. '
            'In a bounded sample of the already clipped archive '
            f'({escape(chem.READ_THROUGH_SAMPLE)}), a few Read 1 records retain read-through '
            'past the Read 1 motif into <code>CCGAGCCCACGAGAC</code>. That is the complement of '
            'the Nextera Read 2 entry bases drawn 5′ of the published TSO footprint. The reads '
            'do not show whether the TSO or the i7 PCR primer supplies those bases. No Read 2 '
            'record is long enough to reach past the 22-nt adaptor arm, so the TruSeq Read 1 '
            'completion on the barcode side rests on the Read 1 primer that Illumina runs '
            'need there.</p></details>'
        ),
    )
    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true">',
        '<h1>scGRO-seq — single-cell sequencing of nascent RNA</h1>',
        info(chem.SOURCE),
        '<p>A nuclear run-on leaves a clickable 3′ end on nascent RNA. Individual sorted nuclei '
        'enter separate wells, where the 5′ azide on the design 3 adaptor reacts with the RNA alkyne. '
        'The resulting triazole links the cell barcode and UMI to the RNA. '
        'The genomic alignment of the captured RNA reports engaged transcription.</p>',
        '<p class="caveat">The outer library ends are inferred. The study prints the adaptor arm '
        'and the 3′ part of the template-switching oligo, which match the TruSeq Read 1 and '
        'Nextera Read 2 sites. It does not print its unique dual-index primers, so P5, P7, the '
        'indexes and the remaining read-site bases are drawn from standard Illumina sequences. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>Retained molecular route</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("clicked_rna", "sorted_cell"),
                                          ("fragmented_clicked_rna", "pooled_clicked_rna"),
                                          ("selected_cdna", "fragmented_clicked_rna"),
                                          ("pre_library", "selected_cdna"),
                                          ("dash_library", "cleaned_pre_library"),
                                          ("library", "dash_library"))),
        '<p>Both PCR rounds use unique dual-index primers. Supplementary Table 9 lists '
        'six cycles for the final PCR with separate annealing and extension. '
        'The main Methods call it a two-step program.</p>',
        readout.render(graph),
        '<details><summary>Adapter design variants, oligo orders and source limits</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO, collapse_detail_views=True),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>', f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
