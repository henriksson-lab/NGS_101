#!/usr/bin/env python3
from pathlib import Path
import sys

H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]

from crispr_circle import READ_LENGTHS
from page import head, info
from seqprimers import read_spec, read_spec_table

OUT = H.parent / "crispr-circle-seq.html"
CONTROL = "SRR5439504"
CONTROL_URL = "https://www.ncbi.nlm.nih.gov/sra/" + CONTROL


def render_page():
    return "\n".join((
        head("CIRCLE-seq"), '<main class="wrap"><h1>CIRCLE-seq</h1>',
        '<p><a href="01_crispr-circle-seq.html">Research notes</a></p>',
        '<p>The study interprets paired reads from human genomic DNA to locate cleavage '
        'signals. The archived HEK293 control provides a separate library for comparison.</p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table(tuple(
            read_spec(role, length, "Genomic sequence from one end of the library fragment.", "include")
            for role, length in READ_LENGTHS.items()
        ), "The article reports paired 150-base MiSeq reads. The exact native sequencing "
           "primer and index acquisition remain open."),
        info("The selected control archive declares a paired library on MiSeq and "
             "lists one fixed 302-base stored read field. The archive leaves the allocation "
             "of that field to instrument reads unresolved."),
        '<details><summary>Control sample and source version</summary>',
        '<p>The associated manuscript leaves the accession as a placeholder. '
        'The published data statement identifies study SRP103697, which includes the '
        'selected HEK293 control.</p>',
        '<p><a href="' + CONTROL_URL + '">Selected control metadata</a> · '
        '<a href="https://doi.org/10.1038/nmeth.4278">Published article</a></p>',
        '</details>', '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
