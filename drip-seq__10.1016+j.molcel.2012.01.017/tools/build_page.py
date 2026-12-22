#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead
OUT=H.parent/"drip-seq.html"


def render():
    graph = chem.protocol_graph()
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p><a href="{chem.NOTES}">Research notes</a> · <a href="#sequencing-readout">Readout</a></p>',
        '<h2>How the reads are built</h2>',
        '<p>Restriction digestion leaves hybrid-containing DNA available to S9.6. '
        'Sonication after capture creates the fragments selected for adaptor ligation. '
        'The final route uses a legacy paired-end Y-adapter candidate supported by the archived reads. '
        'The study’s exact end treatment, amplification reagents and RNA fate after capture remain open.</p>',
        protocol_graph_panels(
            graph, annotations=True, collapse_precursors=True,
            first_view=(("sequencing_library", "extracted_nucleic_acid"),),
        ),
        SequencingReadout("sequencing_library",
            note="The archived NT2 DRIP reads disclose the inline CACAGT barcode and a legacy PE "
                 "adapter interval at the far end. The diagram shows an inferred complete library "
                 "consistent with that evidence.",
            caption=chem.FINAL_CAPTION,
            reads=(SourceRead("Read 1", "Run-specific",
                "Begins with CACAGT in barcode-bearing DRIP reads, then continues into DNA "
                "enriched by the hybrid antibody. The assay leaves the RNA strand identity open.",
                "extract_then_include"),),
            after_html="<p>SRR393964 also contains the RNase H control barcode ATGGCT. "
                       "The short adapter read-throughs support the adapter family and the "
                       "distal barcode orientation. The actual oligo orders remain open.</p>").render(graph),
        '<details><summary>Sequencing archive comparison</summary>',
        '<p>For SRR393964, the formal platform record says Genome Analyzer II and the '
        'run alias says GAIIx. The deposited lengths are 41 bases for that run and '
        '58 bases for the independent SRR393965 HiSeq 2000 run.</p>',
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
