#!/usr/bin/env python3
"""Build native PLAC-seq library workflow and paired-read interpretation."""
from pathlib import Path
from html import escape
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from chemdraw import protocol_graph_panels
from page import head, info, table
from protocol_views import SequencingReadout, SourceRead

OUT = HERE.parent / "plac-seq.html"


def render() -> str:
    spec = chem.SPEC
    graph = spec.protocol_graph()
    readout = SequencingReadout(
        "sequenced_library",
        caption=("INFERRED — amplified H3K27ac contact fragment with standard TruSeq single-index arms. "
                 "The i7 bases and index width are unassigned."),
        reads=(
            SourceRead("Read 1", "Unassigned", "Genomic DNA from one end of the enriched contact fragment. "
                       f'Nominal archive span {chem.NOMINAL_MATE_SPANS["Read 1"]} bases.', "include"),
            SourceRead("Read 2", "Unassigned", "Genomic DNA from the opposite end of the same fragment. "
                       f'Nominal archive span {chem.NOMINAL_MATE_SPANS["Read 2"]} bases.', "include"),
        ),
        after_html=(f'<p><a href="{chem.ARCHIVE_DESCRIPTOR}">{chem.ARCHIVE_RUN}</a> records two '
                    'application reads starting at positions 1 and 102 in its nominal 201-base spot. '
                    'NCBI identifies the two original compressed mate files. Stored read lengths average '
                    '100.39 and 100.38 bases, with variation in both mates. The acquisition '
                    'cycle settings and clipping history remain open. '
                    f'<a href="{escape(chem.ORIGINAL_ARCHIVE)}">Original NCBI file inventory</a></p>'
                    '<p>Downstream analysis aligns '
                    'each mate independently and pairs uniquely mapped ends.</p>'),
    )
    return "\n".join([
        head(spec.TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE),
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From proximity ligation to a protein-anchored library</h2>',
        '<p>The diagram follows the mouse F123 H3K27ac library deposited as '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2295898">GSM2295898</a>. '
        'Biotin fill-in and proximity ligation create the GATCGATC contact in fixed nuclei. '
        'After shearing, H3K27ac immunoprecipitation selects associated chromatin. '
        'Streptavidin captures the biotin-bearing DNA recovered after crosslink reversal, extraction '
        'and precipitation. On-bead end repair removes '
        'biotin from unligated ends. dA-tailing, ligation of an inferred TruSeq-type indexed adapter and '
        'P5/P7 PCR produce the contact copies. '
        'The PCR solution leaves the T1 beads and passes through two AMPure recoveries before sequencing.</p>',
        '<p>The extraction and precipitation follow published Data S1. The archived sample record '
        'leaves open which of its two pre-capture purification routes was used.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=True, first_view=(
            ("contacts", "nuclei"), ("sheared", "ligated_nuclei"), ("chip", "chip_input"),
            ("purified_chip_dna", "chip"), ("enriched", "purified_chip_dna"),
            ("end_repaired", "capture_workup_retained"), ("a_tailed", "end_repair_workup_retained"),
            ("adapter_ready", "tailing_workup_retained"), ("library_amplified", "washed_contacts"),
            ("amplicon_solution", "library_amplified"),
            ("spri_rebound_library", "amplicon_solution"),
            ("sequenced_library", "spri_rebound_library"),
        )),
        readout.render(graph),
        '<details><summary>Adapter and PCR primer evidence</summary>',
        info(spec.CAVEAT),
        '<p>Data S1 reports a changed capture bead amount and a qPCR-chosen PCR cycle count. '
        'Rao’s delegated PCR cites the Illumina Oligo Only guide 1003492 Rev. A. '
        '<a href="https://doi.org/10.1038/nprot.2009.68">Hodges et al., Table 1</a> prints '
        'the two named genomic DNA reference orders. Illumina’s February 2016 sequence guide '
        'prints the same orders under its legacy, unindexed Genomic DNA kit.</p>',
        table(("Reference primer", "5′ to 3′"), chem.REFERENCE_PCR_ORDERS.items()),
        '<p>Primer 1.1 matches the February 2016 TruSeq LT universal adapter sequence. '
        'Primer 2.1 shares 22 initial bases with the reverse complement of the Index 1 '
        'adapter in that guide, then differs, so it cannot extend on an indexed adapter. '
        'The schematic therefore draws the standard TruSeq indexed Y adapter with '
        'TruSeq-compatible P5/P7 enrichment primers, marked inferred. The adapter stock, '
        'sample index and primers used for this library remain open.</p>',
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
