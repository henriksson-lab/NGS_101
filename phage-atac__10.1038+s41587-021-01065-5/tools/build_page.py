#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from page import head
from seqprimers import read_spec, read_spec_table

OUT = HERE.parent / "phage-atac.html"


def render_page():
    return "\n".join((
        head("PHAGE-ATAC"), '<main class="wrap"><h1>PHAGE-ATAC host chromatin</h1>',
        '<p>The selected archive sample is the human PBMC Channel 1 chromatin '
        'library. Its genomic fragments report chromatin accessibility.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', None, 'One end of an accessible chromatin fragment', 'include'),
            read_spec('Read 2', None, 'Opposite end of the accessible chromatin fragment', 'include'),
        ), 'The paired fragment ends support host genome alignment. A cell barcode '
           'assigns fragments to a cell. Individual index acquisitions remain open here.'),
        '<p>The host library archive SRR12588803 lists NextSeq 550 and three fixed stored '
        'fields of 34, 16 and 34 bases. The archive leaves the physical field roles open.</p>',
        '<p>The matched protein-tag count file is independently deposited. A shared cell '
        'barcode associates the two measurements.</p>',
        '<p><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4766872">'
        'PBMC Channel 1 ATAC archive record</a></p>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
