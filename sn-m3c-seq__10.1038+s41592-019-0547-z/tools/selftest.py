#!/usr/bin/env python3
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from build_page import render
from checks import Check, Source, have
from chemdraw import Construct, revcomp
from pcr import PrimerExtension
from presentation_audit import placeholder_outputs, sequencing_end_problems
from readout_order import early_output_views
import seqprimers as sp
import snm3c as M
from storage import sources_root

checks = Check()
graph = M.protocol_graph()
checks("computational mate trimming stays separate from the physical end",
       (M.RANDOM_PRIMER_TRIM_NT, M.ADAPTASE_TAIL_TRIM_NT), (25, 3))
checks("physical U persists on the original contact and becomes A in the RP-H daughter",
       (M.converted_contact().top().split("]")[1].split("[")[0],
        next(part.top for part in M.contact_copy_parts() if "DpnII junction" in part.name)),
       ("GATU", "AATC"))
checks("P5 binds the RP-H interval remaining on the full P7 daughter",
       graph.steps["library_pcr"].geometry.bindings()[0].anneal_nt, 18)
checks("extension from the actual P7 daughter derives the representative final sequence",
       PrimerExtension.matches_reference(graph.steps["library_pcr"].geometry.bindings()[0].product(),
                                         M.FINAL_LIBRARY), True)
checks("both ordered ends survive contact library production and submission",
       [Construct(graph.materials[key].state.strands["top"].segs).top()
        for key in ("amplified", "clean3", "submitted_pool")],
       [M.FINAL_LIBRARY.top()] * 3)
checks("each representative amplicon end carries its exact source PCR order",
       (M.FINAL_LIBRARY.top()[:len(M.P5_ORDER)], M.FINAL_LIBRARY.top()[-len(M.P7_ORDER):]),
       (M.P5_ORDER, revcomp(M.P7_ORDER)))
checks("compatible R1 reads the inline barcode; R2 enters at the inferred Adaptase stub",
       (sp.locate(M.FINAL_LIBRARY, sp.TRUSEQ["R1"], n=6).reads,
        sp.locate(M.FINAL_LIBRARY, sp.TRUSEQ["R2"]).covers[0]),
       (M.RP_INDEX, "Stub end beyond the P7 primer"))

supplement = Source(
    sources_root() / "snmc-seq2__10.1038+s41467-018-06355-2"
    / "s41467-018-06355-2_supp_41467_2018_6355_MOESM1_ESM.pdf.txt",
    "Luo 2018 published Supplementary Methods RP-H orders and Table 2",
)
if have(checks, supplement, label="cited published RP-H and PCR orders"):
    text = supplement.path.read_text()
    table = text.split("Supplementary Table 2. Sequence of library amplification primers")[1]
    checks("representative RP-H order agrees with P5L_AD002_H",
           "/5SpC3/" + M.RP_HANDLE + M.RP_INDEX + "(H1:33340033)" in text, True)
    checks("representative exact primers and the table's 10-base codes are transcribed",
           (M.P5_ORDER in table, M.P7_ORDER in table,
            bool(re.search(rf"{M.I5_CODE}\s+{M.I7_CODE}", table))), (True, True, True))

markup = render()
checks("visible retained outputs all have sequence", placeholder_outputs(markup), [])
checks("the sequencing view and retained route share both ends", sequencing_end_problems(markup), [])
checks("the sequencing readout follows both views of the molecular preparation",
       early_output_views(markup), ())
checks.report()
