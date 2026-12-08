#!/usr/bin/env python3
"""Build the EpiDamID library readout and retained route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import epidamid as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "epidamid.html"


def render() -> str:
    graph = P.protocol_graph()
    library = graph.sequencing["library"].library
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    return "\n".join((
        head(P.TITLE), '<div class="wrap" data-protocol-complete="true">',
        '<h1>EpiDamID — histone-targeted adenine recording with scDam&amp;T-seq</h1>',
        info(P.SOURCE),
        '<p>The sequencing library contains genomic and transcript-derived molecules '
        'from the same cells. DamID alignments locate the recorded genomic GATC '
        'sites, while CEL-Seq2 sequences support transcript counts.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        sp.read_spec_table(P.READ_SPECS, P.READ_SPECS_NOTE),
        panel(duplex_rows(library, label="DamID example", unpaired=unpaired),
              cls="long", caption='INFERRED — the representative DamID duplex carries '
              'the cell identifier region copied from the cited DamID2 adapter. The PCR '
              'primer sites are modeled. The exact sequencing contacts, acquired mate '
              'layout and study barcode set remain open.'),
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>The library workflow starts from cellular RNA and DNA carrying the assay '
        'mark. Transcript cDNA and DpnI-cut DNA get different cell identifiers and share '
        'T7 amplification. The detailed view follows a DamID fragment that retains its '
        'adapter-derived site through RNA fragmentation and random-primed copying. '
        'Indexing PCR completes the library.</p>',
        '<p>DamID2 is the adapter used here. The AdRt and AdRb entries in the study’s '
        'Key Resources table belong to a separate methylation check.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("adapter_ligated", "dpni_fragments"),
                                          ("ivt_rna", "pooled"),
                                          ("fragmented_rna", "cleanup_arna_eluate"),
                                          ("cdna", "cleanup_fragmented_arna_eluate"),
                                          ("amplified_damid", "primer1_copy"))),
        '<details><summary>DamID PCR contacts, source boundaries and oligo orders</summary>',
        info(P.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(P.oligos()), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
