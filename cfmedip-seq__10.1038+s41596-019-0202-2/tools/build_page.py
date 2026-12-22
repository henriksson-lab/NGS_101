#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, handoff_section, render_annotations

OUT = HERE.parent / "cfmedip-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>From adapter-ligated cfDNA to the methylation-enriched library</h2>',
        '<p>End repair and dA-tailing prepare the plasma fragments for the NEBNext '
        'hairpin adapter. USER opens the adapter before strand separation. The '
        '5mC antibody retains methylated single strands. The eluate supplies '
        'indexed PCR, followed by two-sided size selection.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("adapted", "cfdna"),
            ("user_opened", "ligation_clean"),
            ("enriched", "ip_sample"),
            ("pcr_tube_1_product", "pcr_tube_1"),
            ("library_library", "cleaned"),
        )),
        SequencingReadout("final_sequencing_stock",
            note="The recommended 75-base mates identify opposite ends of one enriched plasma "
                 "cfDNA fragment. Mapped fragment coverage reports 5mC enrichment. The indexed "
                 "PCR primer carries the sample identity; the study does not report the index "
                 "read, so the Index 1 primer site is a candidate.",
            caption="INFERRED — representative amplicon for the named E7335L option with the "
                    "NEBNext Index 1 primer as the Set 1 example and standard TruSeq primer sites",
            reads=(SourceRead("Read 1", "75 (recommended)", "Enriched cfDNA fragment", "include"),
                   SourceRead("Read 2", "75 (recommended)",
                              "Opposite mate of the enriched cfDNA fragment", "include")),
            after_html="<p>Procedure step 158 recommends PE75 for the immunoprecipitated samples. "
                       "The article separately reports single- and paired-end runs from 50 to 125 bases. "
                       "NEB lists ATCACG as the expected index read for the Index 1 primer.</p>").render(graph),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<details><summary>Input control, filler and spike-in evidence</summary>',
        '<p>The input-control aliquot is kept separately for QC and can also '
        'be sequenced. Lambda filler and the methylated and unmethylated spike-ins '
        'remain distinct from the adapter-bearing cfDNA.</p>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
