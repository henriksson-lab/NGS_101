#!/usr/bin/env python3
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from build_page import render_page
from checks import Check, Source, have
from chemdraw import Construct, revcomp
from presentation_audit import placeholder_outputs, sequencing_end_problems
import sci_plex as P
import seqprimers as sp
from storage import sources_root

checks = Check()
graph = P.protocol_graph()
checks("recovered pelleted nuclei are frozen, prepared and then copied",
       tuple(graph.steps[step].inputs[0].material
             for step in ("hold_pilot_pellet", "prepare_rt_nuclei", "sci_rna_rt")),
       ("nuclei_pellet", "stored_pilot_pellet", "rt_nuclei"))
checks("first-indexed transcript and hash are carried into well redistribution",
       tuple(graph.materials["second_round_wells"].state.strands), ("transcript", "hash"))
checks("paired extension and indexing take place after the pre-PCR cleanup",
       tuple(graph.steps[step].inputs[0].material for step in
             ("fill_pilot_tagged_end", "sci_rna_indexing")),
       ("pilot_pcr_input", "pilot_filled_duplexes"))
checks("indexed PCR has both contacts on each productive class",
       tuple(contact.strand for contact in graph.steps["sci_rna_indexing"].geometry.contacts),
       ("transcript complement", "transcript", "hash complement", "hash"))

for kind in ("hash", "transcript"):
    library = P.final_library(kind)
    checks(f"{kind} physical PCR termini agree with both ordered families",
           (library.top()[:len(P.P5)], library.top()[-len(P.P7):].upper()),
           (P.P5.top(), revcomp(P.P7.top())))
    checks(f"{kind} has four supported-compatible sequencing contacts",
           tuple(bool(sp.locate(library, primer)) for primer in P.SEQ_PRIMERS), (True,) * 4)
    for endpoint in ("indexed_pilot_well", "library"):
        tracked = Construct(graph.materials[endpoint].state.strands[kind].segs)
        checks(f"{kind} carries both ends through {endpoint}", tracked.top(), library.top())

hash_read = sp.locate(P.FINAL_LIBRARY, sp.NEXTERA["R2"], n=15)
checks("first 10 bases of Read 2 recover the ordered hash including the terminal anchor",
       hash_read.reads.upper()[:10], P.HASH_BARCODE)
checks("poly(A) follows the intervening B position in the modeled hash read",
       hash_read.reads.upper()[11:15], "AAAA")

root = sources_root() / HERE.parent.name
sci = Source(root / "NIHMS1595611-supplement-Supplemental_Materials.pdf.txt",
             "Published sci-Plex Supplementary Materials, two-level preparation pp. 4–5")
if have(checks, sci, label="recovered original sci-Plex methods"):
    pilot = sci.path.read_text().split("Preparation of sci-RNA-seq2 libraries")[-1]
    pilot = pilot.split("Preparation of sci-RNA-seq3 libraries")[0]
    checks("pilot read lengths transcribe reported NextSeq acquisition",
           dict((key, int(cycles)) for key, cycles in re.findall(
               r"(Read 1|Read 2|Index 1|Index 2):\s*(\d+) cycles", pilot)),
           {"Read 1": 18, "Read 2": 52, "Index 1": 10, "Index 2": 10})

cao = Source(root / "NIHMS956226-supplement-supplement_1.pdf.txt",
             "Cao et al. 2017 published supplementary methods, two-level indexing")
if have(checks, cao, label="cited Cao 2017 RT/PCR orders"):
    methods = cao.path.read_text().split("Sample processing", 1)[-1]
    methods = methods.split("sci-RNA-seq with three-level indexing", 1)[0]
    orders = re.sub(r"\s+", "", re.sub(r"(?m)^\d+$", "", methods))
    checks("Cao RT and PCR orders agree with the first-index and terminal families",
           [sequence in orders for sequence in (
               P.RT_HANDLE + "N"*8 + "[10bpindex]" + "T"*30 + "VN",
               P.P5.top().replace("N"*10, "[i5]"), P.P7.top().replace("N"*10, "[i7]"),
           )], [True] * 3)

rendered = render_page()
checks("every visible output carries sequence", placeholder_outputs(rendered), [])
checks("both final library panels match visible production ends", sequencing_end_problems(rendered), [])
checks.report()
