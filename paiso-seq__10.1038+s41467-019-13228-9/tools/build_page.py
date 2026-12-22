#!/usr/bin/env python3
"""Build the 2019 bulk mouse-oocyte PAIso-seq readout and workflow."""
from pathlib import Path
from html import escape
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "paiso-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    library = graph.materials["loaded_smrtbell"]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>How the native RNA tail enters the library</h2>',
        '<p>Klenow copies the DNA guide to add a barcode and RT landing site beyond the original RNA tail. '
        'After USER cleavage, the extended RNA is recovered from the column and copied into cDNA. '
        'The cleaned cDNA is split for two independent bead size selections. The >200 bp and >2 kb '
        'fractions have overlapping size ranges and contribute equal molar amounts before hairpin closure.</p>',
        '<p>The archive describes 28 PCR cycles for bulk GV replicate 2 and also names BluePippin '
        'sizing before SMRTbell preparation. The published Methods specify the bead selections. '
        'The BluePippin cutoffs and its placement relative to the bead steps remain open. '
        f'<a href="{escape(M.BULK_REP2_ARCHIVE)}">SRA experiment SRX5904192</a></p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("digested", "rna"),
            ("cleaned_cdna", "eluted_rna"),
            ("select_200_out", "cleaned_cdna"),
            ("selected", "select_200_out"),
            ("library", "selected"),
            ("loaded_smrtbell", "library"),
            ("longcutoff_equimolar", "allocated_2000"),
        )),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(library.state.rows, cls="long",
              caption="2019 bulk mouse-oocyte SMRTbell with the BC3 sample barcode"),
        '<p>Both hairpins close the duplex into one circular molecule. '
        'The source illustrates the sequencing primer at the TSO-side hairpin and '
        'polymerase traversal through both strands. Both hairpins are drawn as the standard '
        'SMRTbell hairpin, and the primer is drawn at the standard 15-base loop contact '
        '(both inferred; the 2019 Methods print neither). ' + M.FIGURE_ONE + '</p>',
        sp.read_spec_table(M.READ_SPECS),
        '<p>Insert passes are separated from the hairpin intervals to make the consensus. '
        'The transcript-sense consensus is oriented from the TSO-derived handle through '
        'the isoform and copied RNA tail to the inline barcode and RT-derived handle. '
        'The BC3 barcode in that orientation is <code>' + M.revcomp(M.REPRESENTATIVE_BARCODE) +
        '</code>. The author’s analysis example matches it with the first six bases of '
        'the adjoining RT-derived handle, <code>' + M.BC3_TRIMMING_TARGET +
        '</code>. Guide pairing can obscure the original RNA’s last base.</p>',
        '</section>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>SMRTbell kit versions and sequencing limits</summary>',
        info(M.CAVEAT),
        '<p>The 2017 Sequel Iso-Seq checklist pairs blunt adapter ligation with '
        'MagBead loading. The September 2018 revision still specifies blunt ligation for '
        'its workflow and changes the loading recommendation to diffusion. These official '
        'revisions establish historical configurations. The PAIso-seq paper supplies the '
        'MagBead choice for its own library and leaves the adapter stock open. '
        '<a href="https://web.archive.org/web/20171030235150id_/http://www.pacb.com:80/wp-content/uploads/'
        'Procedure-Checklist-Iso-Seq-Template-Preparation-Sequel-Systems.pdf#page=13">2017 checklist</a> · '
        '<a href="https://web.archive.org/web/20200211124114id_/https://www.pacb.com/wp-content/uploads/'
        'Procedure-Checklist-Iso-Seq-Template-Preparation-for-Sequel-Systems.pdf#page=31">September 2018 checklist</a></p>',
        panel(M.c2_contact_reference().rows(), cls="long",
              caption="2014 blunt adapter and C2 primer reference"),
        '<p>The legacy C2 primer has a 5′ poly(A) region for MagBead loading. Figure 6 '
        'marks nine 2′-methoxy bases within its 15-base cap contact. PacBio does not print '
        'the Sequel Primer v3 or the 2019 adapter orders; the main diagram uses this standard '
        'contact as an inference. '
        f'<a href="{M.C2_GUIDE}#page=6">PacBio 2014 guide, Figures 5–6 and p. 31</a></p>',
        '<p>A May 2018 PacBio order acknowledgement for another institution documents the '
        '1.0-SPv3 bundle with Primer v2 for RS II and Primer v3 for Sequel. The 2022 companion '
        'protocol names that bundle. The 2019 Methods do not name the bulk library’s kit revision or primer. '
        f'<a href="{M.SPV3_PERIOD_ORDER}#page=1">PacBio acknowledgement, p. 1</a></p>',
        '</details>',
        '<details><summary>Deposited reads and consensus filtering</summary>',
        '<p>CCS 3.4.1 admitted inserts with one pass. Downstream tail analysis generally '
        'required at least ten passes. The paper describes the bulk SRA deposits as CCS, and the '
        'original SRA run aliases for both bulk replicates name CCS. NCBI lists the submitted '
        'GV rep.1 file as <code>GV-100ng.CCS.fastq.gz</code>. NCBI and ENA give different FASTQ '
        'names for GV rep.2. '
        'The later GSA GV rep.2 record identifies insert subreads and lists no associated adapter-scraps file. '
        'The original publication makes other data available on request. '
        'A complete polymerase read could show the native cap junctions if the relevant bases were called.</p>',
        f'<p><a href="{escape(M.BULK_REP1_ARCHIVE)}">SRA experiment SRX5586921</a> · '
        f'<a href="{escape(M.BULK_REP2_ARCHIVE)}">SRA experiment SRX5904192</a></p>',
        '</details>',
        '<details><summary>2019 guide and primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
