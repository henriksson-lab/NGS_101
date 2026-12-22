#!/usr/bin/env python3
"""Build the molecule-focused Drop-ChIP schematic."""
from __future__ import annotations

import sys
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import dropchip as D
from chemdraw import Segment, oligo, panel, protocol_graph_panels
from protocol_views import SequencingReadout, SourceRead
from page import head, info

OUT = HERE.parent / "drop-chip.html"


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def oligos() -> str:
    return f"""<h2>Key oligos</h2><seq>
{oligo("representative barcode adaptor, forward strand", list(D.barcode_adaptor()))}
{oligo("SC-PCR1", [seg("", D.SC_PCR1)])}
{oligo("SC-PCR2", [seg("", D.SC_PCR2)])}
</seq>
{panel(D.adaptor_scene().rows(), cls="long",
       caption="Supplementary Table 2 fixes the forward order, and Fig. 2A gives the two unpaired G-rich regions.")}"""


def render() -> str:
    graph = D.protocol_graph()
    readout = SequencingReadout(
        "library", caption="INFERRED — Drop-ChIP library between TruSeq-class adapter arms with the read-backed GGTCCAGA i7 label",
        note="HiSeq 2500 reads opposite ends of the nucleosomal insert. Both mate barcodes are used to identify the cell. "
             f"The sample barcode is inferred to be {D.SAMPLE_INDEX_LABEL} from the matched 10_{D.SAMPLE_INDEX_LABEL} "
             "filenames and the distinct tags in neighboring libraries; TruSeq-arm technical reads place it beside the Read 2 arm. "
             "The source does not report index cycles. "
             "GEO lists a 200–1,000 bp size-selected library for this sample.",
        reads=(
            SourceRead("Read 1", 60, "Cell barcode at called bases 1–8, then TTAA and up to 48 genomic bases. "
                       "The upstream 11-base constant is outside the called interval.", "extract_then_include"),
            SourceRead("Read 2", 60, "11-base constant, cell barcode at bases 12–19, then TTAA and up to 37 genomic bases.",
                       "extract_then_include"),
        ),
        after_html=('<p>The three neighboring H3K4me3 libraries from the same preparation series carry different '
                    'eight-base filename tags. Each package lists two 60-base mates. '
                    f'<a href="{escape(D.NEIGHBORING_ARCHIVE)}">Original neighboring run records</a></p>'
                    '<p>In the previously checked <a href="https://www.ebi.ac.uk/ena/browser/view/SRR2078957">'
                    'SRR2078957</a> subset, the two predominant Read 2 prefixes were '
                    '<code>GGGGGGGATAC</code> and <code>CCCCCGGATAC</code> among pairs with a '
                    'published cell barcode and TTAA on both mates. Supplementary Fig. 2B '
                    'shows the latter in the depicted Read 2 orientation. Both prefixes are '
                    'within the barcode-derived region. The TruSeq-class adapter arms are inferred from technical read pairs in the same run; the source prints no adapter order.</p>'
                    '<p>The Methods report 11 initial dark cycles. Fig. 2B puts the Read 1 called interval '
                    'after the upstream 11-base constant, while Read 2 includes its constant. This supports '
                    'the inferred allocation of the 11 dark cycles to Read 1. The occupied primer sites '
                    'and full cycle recipe remain open.</p>'
                    f'<p>Genomic alignment excludes {D.ALIGNMENT_TRIM_5P} bases from the 5′ end '
                    'of each called mate. At the reported barcode positions, this also removes '
                    '11 genomic bases from Read 1 and leaves 37 called bases per mate for alignment. '
                    'The archive retains two 60-base mates. '
                    f'<a href="{D.BROAD_ALIGNMENT_PROTOCOL}">Broad alignment protocol</a>.</p>'),
    )
    return "\n".join([
        head("Drop-ChIP library chemistry"), '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true">',
        '<h1>Drop-ChIP &mdash; barcoded nucleosomal DNA for single-cell ChIP-seq</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/nbt.3383">Rotem et al., '
             '<i>Nature Biotechnology</i> (2015)</a>.'),
        '<p><a href="01_drop-chip.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From barcoded nucleosomes to the sequenced library</h2>',
        '<p>Both ends of the nucleosomal DNA receive the cell barcode before '
        'H3K4me3-associated chromatin is captured. PacI cuts the barcoded DNA '
        'on the ChIP beads. The copied SC-PCR product supplies the BciVI '
        'substrate for the Illumina library preparation. The sample barcode is '
        'introduced during that preparation.</p>',
        '<p>Supplementary Fig. 2A and the Methods show two intentional G-rich loops. '
        'The diagram uses the 60-base order in Supplementary Table 2. Figure 3A '
        'reports 64 bp. The BciVI motif yields a 3′ A overhang, while the Methods '
        'label it as 5′.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("retained_after_qc_allocation", "repaired_dna"), ("library", "retained_after_qc_allocation"),
        )),
        readout.render(graph),
        '<details><summary>Oligo orders and adapter evidence</summary>',
        oligos(),
        '<div class="caveat"><b>Published source discrepancies.</b> Fig. 3A calls the '
        'barcode adaptors 64 bp, while Supplementary Table 2 lists 1,152 forward strands '
        'of 60 nt; the model uses the listed sequences and cannot establish a four-base '
        'extension. Online Methods calls the BciVI product a 5′-end A overhang. '
        'The printed BciVI motif and the co-inventors’ earlier report support the '
        'modeled 3′-A overhang.</div>',
        '<p>Supplementary Fig. 2A prints two five-G sequences opposite five-G sequences. '
        'The flanking bases pair. Supplementary Fig. 2B shows the copied inner structures '
        'and leaves the ordered outer adapters open.</p>',
        '<p>The co-inventors’ earlier design independently gives the same representative inner '
        'barcode order. Its example describes BciVI-generated 3′-A ends. It uses its own '
        'PCR primers, so it does not identify the Drop-ChIP outer oligos.</p>',
        '<p>Technical read pairs in SRR2078957 carry TruSeq-class arms, a GGTCCAGA '
        'index beside the Read 2 arm and a complete P7 complement. Their mates lack the '
        'anchored nucleosomal barcodes. The diagram therefore draws standard TruSeq-class '
        'arms and outer P5/P7 PCR primers as an inference; Rotem et al. name only '
        '“Illumina adapters” and “Illumina primers”.</p>',
        '<p>The archived Broad companion protocol identifies the finishing reagents as Illumina '
        'adapters and Illumina primers. Its AMPure XP link identifies the original 000387v001 '
        'cleanup procedure. Drop-ChIP’s reported ratios govern the displayed bead recoveries.</p>',
        '<p>Illumina’s method references associate the Rotem study with both '
        '<a href="https://emea.illumina.com/science/sequencing-method-explorer/kits-and-arrays/drop-chip-scchip-seq.html">TruSeq ChIP</a> '
        'and <a href="https://emea.illumina.com/science/sequencing-method-explorer/kits-and-arrays/drop-chip.html">TruSeq RNA v2</a>. '
        'The historical TruSeq ChIP guide lists six-base stock indexes. The matched technical '
        'reads carry an eight-base sample label, which still appears in the original Drop-ChIP '
        'mate filenames. Earlier Broad rabbit RNA metadata records the same index on a separate '
        'library. Neither the paper nor the Broad protocol prints the Drop-ChIP adapter or primer orders.</p>',
        '<p>A contemporaneous zebrafish RNA study reuses GGTCCAGA in both i5 and i7 lists '
        'with its own distinct Nextera chemistry. '
        f'<a href="{D.SATIJA_INDEX_COMPARATOR}">Satija et al. index lists</a>.</p>',
        f'<p><a href="{D.PUBLISHED_REPRINT}">Version of record</a> · '
        f'<a href="{D.BROAD_LIBRARY_PROTOCOL}">Archived original Broad molecular biology protocol</a> '
        '· <a href="01_drop-chip.html">Research notes and read evidence</a></p>',
        '</details>', '</main>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
