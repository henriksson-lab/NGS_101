#!/usr/bin/env python3
"""TT-seq source run-layout check; geometry is enforced by construction."""
import re
from pathlib import Path
from xml.etree import ElementTree
import build_page
import tt_seq
from checks import Check, Source, have
from presentation_audit import Presentation, sequencing_end_problems
from readout_order import early_output_views
from storage import sources_root

page = build_page.render()
check = Check()
graph = tt_seq.protocol_graph()
fragments = graph.materials["fragmented"].state
captured = graph.materials["captured"].state
eluted = graph.materials["eluted"].state
check("The illustrated 4sU fragment is retained through bead capture and DTT release",
      (captured.strands["labelled"].segs, eluted.strands["labelled"].segs),
      (fragments.strands["labelled"].segs, fragments.strands["labelled"].segs))
check("Sequential DTT elutions both contribute to the RNA taken into MinElute cleanup",
      (graph.steps["release"].inputs[0].material,
       tuple(port.material for port in graph.steps["purify_captured_rna"].inputs)),
      ("partially_eluted_beads", ("first_dtt_eluate", "eluted", "purify_captured_rna_selection")))
check("Only cleared DNase-treated RNA enters reverse transcription",
      (graph.steps["clear_dnase_reagent"].outputs, graph.steps["reverse_transcribe"].inputs[0].material),
      (("dnase_cleared_rna", "dnase_clearance_waste"), "dnase_cleared_rna"))
source = Source(sources_root() / Path(__file__).resolve().parents[1].name /
    "aad9841-Schwalb-SM.pdf.txt", "Schwalb2016 published supplementary Methods; user supplied identical copy2026-10-22")
if have(check, source, label="published acquisition recipe"):
    text = source.path.read_text()
    match = re.search(r"Paired-end (\d+) base reads with additional (\d+) base reads of\s+barcodes", text)
    observed = ({"Read 1":int(match[1]), "Sequencing output":int(match[2]), "Read 2":int(match[1])}
                if match else None)
    plan = graph.sequencing["library"]
    check("typed run lengths agree with published paired/index acquisition", dict(plan.read_lengths), observed)
for accession, label in tt_seq.ARCHIVE_BARCODE_LABELS:
    archive = Source(source.path.parent / f"ncbi_{accession}_experiment.xml",
                     f"Official NCBI SRA report for {accession}")
    if have(check, archive, label=f"Original paired metadata for {accession}"):
        run = ElementTree.parse(archive.path).find(f'.//RUN[@accession="{accession}"]')
        originals = [entry.get("filename") for entry in run.findall("./SRAFiles/SRAFile")
                     if entry.get("supertype") == "Original"]
        check(f"{accession} filenames identify the sample label on both mates",
              ([name.split("_")[-1] for name in sorted(originals)],
               all(f"_{label}_" in name for name in originals)),
              (["read1.fastq.gz", "read2.fastq.gz"], True))
        check(f"{accession} archive has exactly two fixed 50-base stored mates",
              [(read.get("average"), read.get("stdev")) for read in run.findall("./Statistics/Read")],
              [("50", "0"), ("50", "0")])
amplified = graph.materials["library_amplicons"]
native = graph.materials["library"]
check("The sequencing readout uses the same specimen retained after library PCR",
      native.state is amplified.state, True)
check("Late-cycle concentration results guide stopping of the retained library",
      ([port.material for port in graph.steps["stop_library_amplification"].inputs],
       graph.steps["allocate_library_load"].inputs[0].material),
      (["retained_pcr_product", "library_concentration_check"], "retained_library_stock"))
check("The native sequencing plan has no assigned primer sites",
      graph.sequencing["library"].primers, ())
presentation = Presentation()
presentation.feed(page)
presentation.close()
check("The open route reaches the HiSeq library",
      [diagram["groups"][-1]["label"] for _, diagram in presentation.open_workflows()
       if diagram["sequencing_endpoint"] == "true"],
      ["Present the retained library for HiSeq 1500 sequencing"])
check("The readout follows the retained route", early_output_views(page), ())
check("The readout passes the ends gate with generic inferred P5/P7 ends", sequencing_end_problems(page), [])
check.report()
