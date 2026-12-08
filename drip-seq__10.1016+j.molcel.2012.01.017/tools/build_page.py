#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
import seqprimers as sp
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_views import deposited_read_layouts
OUT=H.parent/"drip-seq.html"


def render():
    graph = chem.protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    library = graph.materials["sequencing_library"].state
    recovered_dna = Scene()
    for name in ("sequencing library DNA", "ligated adaptor region"):
        strand = library.strands[name]
        recovered_dna.strand(name, strand.segs, label=strand.label)
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> maps DNA fragments enriched by the S9.6 RNA:DNA-hybrid '
        'antibody. Two original NT2 runs deposit one read per spot. The assay leaves the '
        'RNA strand identity unresolved, and index acquisition is unassigned.</p>',
        panel(recovered_dna.rows(), cls="long",
              caption="Final DNA library and reported barcoded adaptor. The source leaves "
                      "the adaptor’s position, DNA ends and junctions unassigned."),
        '<h2>How the reads are built</h2>',
        '<p>Restriction digestion leaves hybrid-containing DNA available to S9.6. '
        'Hybrid capture determines which genomic DNA is enriched. Sonication creates '
        'the later fragment ends before size selection and barcoded-adaptor ligation. '
        'The fate of the captured RNA after pull-down remains open.</p>',
        protocol_graph_panels(
            graph, annotations=True, collapse_precursors=True,
            first_view=(("sequencing_library", "extracted_nucleic_acid"),),
        ),
        '<details><summary>Original NT2 read lengths and barcode limits</summary>',
        info(plan.limitation), sp.read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        deposited_read_layouts(plan),
        '<p>For SRR393964, the formal platform record says Genome Analyzer II and the '
        'run alias says GAIIx. The deposited read length comes from the run statistics.</p>',
        '</details>',
        '<details><summary>Source limits and research notes</summary>',
        info(chem.CAVEAT), f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
