#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from checks import Check
from presentation_audit import sequencing_end_problems

from build_page import render
import chem


def main():
    graph = chem.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    check = Check()
    check("source acquisition order and widths", tuple(plan.read_lengths.items()), (
        ("Read 1", 61), ("Index 1 (i7)", 8), ("Index 2 (i5)", 8), ("Read 2", 14),
    ))
    check("second-strand synthesis uses the purified RNA–cDNA hybrid",
          graph.steps["synthesize_reference_second_strand"].inputs[0].material, "clean_first_strand")
    check("v3 decoder widths", tuple(chem_part.length_bp for chem_part in (chem.BC1, chem.BC2, chem.UMI)),
          (8, 8, 6))
    fragmented = graph.materials["reference_recovered_arna_fragments"].state
    arna = fragmented.strands["tag-bearing aRNA fragment"].segs
    check("tag-bearing aRNA keeps both tags, UMI and copied RNA tract",
          all(part in arna for part in (chem.BC1, chem.BC2, chem.UMI, chem.RNA_TRACT)), True)
    cdna = graph.materials["reference_library_pre_pcr"].state.strands["copied cDNA"].segs
    check("PCR input keeps the same sense cDNA payload as the terminal", tuple(cdna),
          tuple(plan.library)[2:-1])
    readout = render()
    check("open finishing route precedes the sequencing readout", readout.index('class="sequencing-run"') >
          readout.index('amplify the recovered library cDNA'), True)
    check("native readout displays both software assignments for Index 2",
          all(text in readout for text in (chem.INDEX_TWO_CONTENT, "BC(1–8)")), True)
    check("standard P5/P7 termini satisfy the readout ends gate", sequencing_end_problems(readout), [])
    from checks import Source, have
    from storage import sources_root
    root = sources_root()
    tattikota = Source(root / HERE.parent.name / "Tattikota-2020-eLife-54818-vor.pdf.txt",
                       "https://pmc-oa-opendata.s3.amazonaws.com/PMC7237219.1/PMC7237219.1.pdf")
    carlin = Source(root / "carlin__10.1016+j.cell.2020.04.048" / "797597_media-1.pdf.txt",
                    "CARLIN (Bowling et al. 2020) supplementary Table S1, fetched by tools/get_sources.py")
    if have(check, tattikota, carlin):
        wanted = (chem.V3_T7 + chem.V3_HANDLE, chem.V3_HANDLE, chem.V3_LINKER, chem.V3_R1_ARM + "NNNNNN",
                  "AATGATACGGCGACCACCGAGATCTACACXXXXXXXX" + chem.V3_P5_CONTACT, chem.P7 + chem.V3_HANDLE)
        for label, src, drawn in (("Tattikota", tattikota, wanted[1:]),
                                  ("CARLIN Table S1 (library primers only)", carlin, wanted[3:])):
            text = "".join(Path(src.path).read_text().split())
            check(f"{label} prints the drawn v3 sequences", [seq for seq in drawn if seq not in text], [])
        check("Tattikota prints the v3 bead T7 region",
              chem.V3_T7 + chem.V3_HANDLE in "".join(Path(tattikota.path).read_text().split()), True)
    check("standard Nextera primers give the reported read slots",
          tuple(p.name for p in plan.primers),
          ("Nextera Read 1", "Nextera Index 1", "Nextera Index 2, reverse-complement workflow",
           "Nextera Read 2"))
    return check.report()


if __name__ == "__main__":
    raise SystemExit(main())
