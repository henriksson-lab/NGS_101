#!/usr/bin/env python3
"""Check complete source-printed endpoints and catalog-linked primers against originals."""
from pathlib import Path
import re
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
import tenx_5p_v3 as V
from checks import Check, Source, have
check = Check()
source_root = data_root() / "sources" / HERE.parent.name

def normalise(s):
    s = s.replace("rG", "G").replace("cDNA_Insert", "CDNAINSERT")
    s = re.sub(r"([NT])(\d+)", lambda m: m[1] * int(m[2]), s)
    return re.sub(r"[^A-Z]", "", s)

def model(parts):
    s = "".join(p.top for p in parts).replace("B", "N").replace("U", "N").replace("J", "N").replace("I", "N")
    return re.sub(r"X+", "CDNAINSERT", s)

original = Source(source_root / "CG000733_RevA.pdf.txt", "official defining 10x guide; reacquire via tools/get_sources.py")
if have(check, original, label="original guide source transcription"):
    lines = original.path.read_text().splitlines()
    bead = next(l for l in lines if l.startswith("5’-") and l.startswith("5’-" + V.PARTIAL_R1))
    endpoint = next(l for l in lines if l.startswith("5’-AATGAT") and "cDNA_Insert" in l)
    check("complete source-printed bead oligo", model(V.bead_tso()), normalise(bead))
    check("complete source-printed final GEX library", model(V.final_library()), normalise(endpoint))
predecessor = Source(source_root / "CG000331_RevE_predecessor.pdf.txt", "official predecessor guide; same cDNA Primers PN-2000089")
if have(check, predecessor, label="catalog-linked cDNA primer originals"):
    text = predecessor.path.read_text()
    for primer in V.cdna_primers():
        check(primer.name + " source transcription", "5’-" + primer.top() + "-3’" in text)
    check("predecessor Poly-dT RT Primer PN-2000007 transcription",
          "5’-" + "".join(p.top for p in V.inferred_rt_primer()[:2]) + "VN-3’" in text)
    check("predecessor Adaptor Oligos PN-2000094 long strand", "5’-" + V.ADAPTOR_LONG + "-3’" in text)
    check("predecessor Adaptor Oligos PN-2000094 short strand", "3’-" + V.ADAPTOR_SHORT[::-1] + "-5" in text)
index_graph = V.protocol_graph()
tt_primers = V.tt_index_primers()
check("index PCR uses the two assigned TT Set A primer families",
      tuple(index_graph.materials[key].state.top() for key in ("index_forward", "index_reverse")),
      tuple(primer.top() for primer in tt_primers))
check("TT Set A primer 3-prime arms match the standard read arms",
      tuple(primer.segments[-1].top for primer in tt_primers),
      (V.il.TRUSEQ_READ1[:24], V.il.TRUSEQ_READ2[:22]))
check.report()
