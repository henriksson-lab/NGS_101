#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import methyl_hic as M
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead

OUT = HERE.parent / "methyl-hic.html"


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "sequenced_library",
        caption=("INFERRED — representative bulk daughter with standard TruSeq single-index arms around the "
                 "copied DpnII contact. The i7 bases and index width are unassigned."),
        reads=(
            SourceRead("Read 1", "unassigned", "One genomic end of the amplified contact fragment. Bisulfite-dependent base calls at covered CpGs support methylation analysis.", "include"),
            SourceRead("Read 2", "unassigned", "The opposite genomic end of the same fragment, with the corresponding methylation information.", "include"),
        ),
        after_html=("<p>The original F123 bulk replicate GSM3359960 has two genomic mates across three HiSeq 2500 runs. "
                    "SRR7770795 describes a nominal 200-base spot with mate starts at positions 1 and 101. "
                    "The deposited mean lengths range from 99.02 to 99.51 bases per mate across the three runs. "
                    "NCBI also records the submitted mate-file stems "
                    + ", ".join(f"<code>{stem}</code>" for stem in M.ARCHIVE_ORIGINAL_STEMS) + ". "
                    "The paper describes adapter and quality trimming during downstream read processing. "
                    f'<a href="{M.ENA_SPOT}">ENA spot metadata</a> · '
                    f'<a href="{M.ARCHIVE_RUNS.replace("&", "&amp;")}">NCBI read statistics</a></p>'),
    )
    return "\n".join([
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the bulk DpnII contact to the bisulfite library</h2>',
        '<p>Biotin retains the ligated contact through library preparation. '
        'An inferred cytosine-methylated TruSeq-type indexed adapter attaches to each dA-tailed end before bisulfite conversion. '
        'An independently sheared lambda control receives the same adapter stock and joins the conversion mixture. '
        'Bisulfite treatment and desulphonation turn unprotected cytosines into uracil. '
        'The protected adapter arms keep their sequence, so P5/P7 PCR copies the converted contact into DNA for sequencing.</p>',
        info('The article describes purified converted DNA. The bulk supplement '
             'recombines the column eluate and treated beads before PCR. The diagram '
             'shows desulphonation in the column fraction based on the named Gold kit. The supplement '
             'calls a separate bead-treatment reagent “dephos buffer” and leaves its identity open.'),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contact_ligation_out", "sample"), ("captured", "precipitate_out"),
            ("da_tail_out", "captured"), ("adapter_ligation_out", "bisulfite_aliquot"),
            ("convert_out", "adapter_ligation_out"), ("conversion_eluate", "convert_out"),
            ("purified_converted", "conversion_eluate"),
            ("amplified", "purified_converted"), ("sequenced_library", "amplified"),
        )),
        '<p>The published protocol specifies double AMPure size selection, mainly for fragments '
        'of 400–700 bp. The displayed fraction transfers are inferred from the two-sided selection. '
        'The retained library goes to pooling and cluster generation after qPCR and TapeStation '
        'assessment. The F123 flow-cell preparation mode remains open.</p>',
        readout.render(graph),
        '<details><summary>Bulk adapter evidence and comparison preparations</summary>',
        '<p>The bulk supplement names an “Illumina Adapter” and TruSeq PCR primers. The article and '
        'GEO describe cytosine-methylated Illumina TruSeq adapters, and conversion before PCR requires '
        'protected adapter cytosines. The schematic therefore draws the standard methylated TruSeq '
        'single-index Y adapter and TruSeq-compatible P5/P7 enrichment primers, marked inferred. '
        'The GEO line is repeated in all 48 samples, including Adaptase single-cell preparations, so it '
        'does not identify the bulk stock.</p>',
        '<p>Illumina’s 2015 oligo guide lists six-base single-index TruSeq LT and eight-base '
        'dual-index TruSeq HT alternatives. The diagram uses the single-index layout with an '
        'unassigned i7. The F123 index member, index width and primer stocks remain open.</p>',
        '<p><a href="https://web.archive.org/web/20150511051555id_/http://support.illumina.com/content/dam/illumina-support/documents/myillumina/ee4267b1-4dc8-4692-b7db-ac55b8637de3/genomic_dna_sample_prep_oligoonly_1003492_rev_a.pdf">'
        'Illumina 1003492 Rev. A</a> is the exact guide Rao cites for PCR. It names primers '
        'for its unindexed genomic-DNA workflow. Li uses TruSeq-named primers and KAPA Uracil+ '
        'after conversion.</p>',
        '<p>The March 2018 HiSeq 2500 system guide describes separate clustering options and '
        'configuration fields for an indexed run. The F123 flow-cell mode and original sample '
        f'sheet remain open. <a href="{M.HISEQ_GUIDE}">Illumina 15035786 v02</a></p>',
        '<p>The <a href="../scmethyl-hic__10.1038+s41592-019-0502-z/scmethyl-hic.html">'
        'single-nucleus scMethyl-HiC library</a> uses an independent Adaptase route. '
        'The WGBS and optional conventional Hi-C preparations are separate controls.</p>',
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
