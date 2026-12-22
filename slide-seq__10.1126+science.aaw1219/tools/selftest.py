#!/usr/bin/env python3
"""Published Table S1 decoding-primer transcription; construction is checked by the build."""
import re
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
from checks import Check, Source, have
import chem

check = Check()
supp = Source(data_root() / "sources" / HERE.parent.name /
              "science.aaw1219_supp_NIHMS1036108-supplement-1.docx.txt",
              "PMC6927209 NIHMS1036108 supplement-1.docx (published author-manuscript supplement)")
if have(check, supp, label="Published Table S1"):
    rows = {re.sub(r"\s+", " ", m.group(1)).strip(): m.group(2)
            for m in re.finditer(r"^(.+?)\s*\t/5Phos/([ACGT]+)", supp.path.read_text(), re.M)}
    check("ten decoding primers transcribed as printed in Table S1",
          {name: rows.get(name) for name, _ in chem.DECODING_PRIMERS}, dict(chem.DECODING_PRIMERS))
science = Source(data_root() / "sources" / HERE.parent.name / "aaw1219_Rodriques_SM.pdf.txt",
                 "Science-hosted aaw1219_Rodriques_SM.pdf (published Supplementary Materials)")
if have(check, science, label="Science Table S1"):
    text = science.path.read_text()
    table = re.sub(r"\s+", "", text[text.index("Table S1:"):text.index("Table S2:")])
    check("Science PDF Table S1 prints the modelled PCR primers, TSO and decoding primers",
          [seq in table for seq in (chem.TRUSEQ5, chem.SMART, chem.TRUSEQ_PCR_HANDLE,
                                    chem.TSO_DNA + "rG+GrG",
                                    *(name.replace(" ", "") + "/5Phos/" + seq
                                      for name, seq in chem.DECODING_PRIMERS))],
          [True] * (4 + len(chem.DECODING_PRIMERS)))
graph = chem.protocol_graph()
tagged = graph.materials["tagment_out"].state
filled = graph.materials["initial_extension_out"].state
pcr = graph.steps["library_pcr"]
plan = graph.sequencing["loaded_lane_pool"]
check("tagmentation's selected N7 tag is a 5′ end on the opposing strand",
      tagged.strands["N7-bearing opposing strand"].segs[0].top, chem.nx.ADAPTOR_S7)
check("the pre-cycle extension copies the N7 tag onto the bead-side strand",
      filled.strands["bead-side DNA"].segs[-1].top, chem.revcomp(chem.nx.ADAPTOR_S7))
check("both ordered primers bind their respective strands of the filled candidate",
      tuple(contact.anneal_nt for contact in pcr.geometry.contacts),
      (len(chem.TRUSEQ_PCR_HANDLE), len(chem.nx.S7)))
check("both PCR-derived ends reach the flow-cell library",
      (plan.library.top().startswith(chem.TRUSEQ5),
       plan.library.top().endswith(chem.revcomp(chem.N700_ORDER.top())),
       graph.materials["loaded_lane_pool"].state is graph.materials["library"].state),
      (True, True, True))
check("readout starts at the bead barcode, N700 index and opposite transcript end",
      tuple(chem.sp.locate(plan.library, p).reads_from for p in plan.primers),
      ("barcode block1", "N700 index", "Transcript bases across stagger"))

check.report()
