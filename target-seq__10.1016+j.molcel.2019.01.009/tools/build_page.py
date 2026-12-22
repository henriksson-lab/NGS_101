#!/usr/bin/env python3
"""Build the native full-length TARGET-seq schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout

OUT = HERE.parent / "target-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    return "\n".join((
        head(chem.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info('Selected full-length 96-well HSPC route from '
             '<a href="https://doi.org/10.1016/j.molcel.2019.01.009">'
             'Rodriguez-Meira et al., <i>Molecular Cell</i> (2019)</a>.'),
        '<h2>How the libraries are built</h2>',
        '<p>Oligo(dT)-primed and template-switched cDNA is preamplified alongside '
        'independently primed genomic and cDNA targets. One aliquot is tagmented to make '
        'the transcriptome library. The other undergoes nested PCR to add CS1 and CS2, '
        'then barcoding PCR before samples are pooled.</p>',
        '<p>The published STAR Methods give a 15 µL transcriptome aliquot. The detailed '
        'supplement step 19 gives 14 µL, which this schematic follows.</p>',
        protocol_graph_panels(
            graph, cls="long",
            first_view=(("transcriptome_library", "heated_lysate"),
                        ("genotype_library", "geno_aliquot")),
        ),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<h3>Transcriptome · NextSeq</h3>',
        '<p>Read 1 measures transcript-derived sequence. Key Resources names Nextera XT v2 index sets A and C '
        '(FC-131-2001/2003). Supplement step 25 names FC-131-1001.</p>',
        SequencingReadout('transcriptome_library',
                          caption='Inferred common Nextera XT arms on a retained cDNA fragment').render_library(graph),
        '<h3>Targeted genotype · MiSeq</h3>',
        '<p>CS1 and CS2 prime reads into the representative genomic JAK2 target from opposite sides. The published run '
        'uses a mixture of CS1rc and CS2rc for the cell-index read. Placement of the index '
        'on the CS2 side is inferred from the same Access Array kit (100-4876) in a '
        '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC10641301/pdf/#page=37">'
        'later related protocol</a>.</p>',
        SequencingReadout('genotype_library',
                          caption='Inferred CS2-side index on a retained genotype amplicon').render_library(graph),
        '</section>',
        '<details><summary>Oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()),
        '</seq></details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
