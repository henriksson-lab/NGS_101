#!/usr/bin/env python3
"""Check the representative MALBAC vendor handoff and original readout scope."""
from pathlib import Path
import sys
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

from checks import Check, Source, have
from build_page import render
from malbac import HANDLE_NT, ORIGINAL_FILE_GROUPS, ORIGINAL_RUN_ALIAS, RANDOM_NT, protocol_graph
from presentation_audit import measure, sequencing_end_problems
from storage import data_root, sources_root
import malbac as M

c = Check()
graph = protocol_graph()
c("Copying the melted semiamplicon uses a fresh addition of the same polymerase mix",
  (graph.steps["first_extension"].inputs[-1].material, graph.steps["second_extension"].inputs[-1].material,
   graph.steps["second_extension"].inputs[0].material),
  ("strand_displacing_polymerase", "fresh_preamplification_polymerase", graph.steps["melt_semi"].outputs[0]))
amplicon = graph.materials["released_full_amplicon"].state
c("The new and copied primer-derived N8 regions flank the genomic copy",
  (amplicon.segments[1].top, amplicon.segments[-2].top.upper()), ("N" * RANDOM_NT,) * 2)
c("The copied N8 lies outside the paired 27-base loop stems",
  (graph.materials["looped_amplicon"].chemical_state.second_stem_start,
   graph.steps["loop"].inputs[0].material),
  (len(amplicon.top()) - HANDLE_NT, "released_full_amplicon"))
vendor = graph.materials["vendor_submission"]
c("Vendor receives the representative amplified duplex",
  vendor.state is graph.materials["amplified_genome"].state, True)
layout, = graph.sequencing["library"].deposited_reads
c("Matched SW480 archive contains two deposited 90-base reads",
  (layout.accession, layout.reads), ("SRR611492", (("Read 1", 90), ("Read 2", 90))))
archive = Source(sources_root() / HERE.parent.name / "ncbi_SRX202787_experiment.xml",
                 "Original matched SRX202787 archive package")
if have(c, archive):
    run = ElementTree.parse(archive.path).find(f".//RUN[@accession='{layout.accession}']")
    filenames = [entry.get('filename') for entry in run.findall('./SRAFiles/SRAFile')
                 if entry.get('supertype') == 'Original']
    c("The matched archive lists one full original mate group and one listed mate 2",
      (run.get('alias'), tuple(tuple(name.rsplit('_', 1)[-1] for name in filenames if group in name)
                               for group in ORIGINAL_FILE_GROUPS)),
      (ORIGINAL_RUN_ALIAS, (('2.fq.gz',), ('1.fq.gz', '2.fq.gz'))))
markup = render()
c("The open route reaches the library presented for sequencing",
  measure(markup)["visible_workflow_routes"][-1]["end"], "library")
readout = markup.split('id="sequencing-readout"', 1)[1].split('<details>', 1)[0]
c("Deposit and later analysis are visible in order within the same readout",
  readout.index("Deposited read lengths") < readout.index("Later analysis of the deposited reads")
  < readout.index("35 bases from each mate"), True)
c("The read-backed TruSeq library supplies both library termini",
  sequencing_end_problems(markup), [])
plan = graph.sequencing["library"]
c("Both mates are placed on the TruSeq sites; the index read is not reported",
  (tuple(p.role for p in plan.primers), plan.acquired_roles, plan.unassigned_roles),
  (("Read 1", "Index 1 (i7)", "Read 2"), ("Read 1", "Read 2"), ("Index 1 (i7)",)))
reads = Source(data_root() / "reads" / HERE.parent.name / "SRR611492" / "SRR611492_1.head.fastq",
               "Bounded SRR611492 read sample (tools/sample_ena_reads.py)")
if have(c, reads):
    def motif_counts(path, motifs):
        seqs = [line for i, line in enumerate(path.read_text().splitlines()) if i % 4 == 1]
        return len(seqs), tuple(sum(m in seq for seq in seqs) for m in motifs)
    mate2 = reads.path.with_name("SRR611492_2.head.fastq")
    c("Read-through in the bounded sample supports the TruSeq arms and index, not the PE arm",
      (motif_counts(reads.path, ("AGATCGGAAGAGCACACGTCT", "AGATCGGAAGAGCGGTTCAG", "CAGTCAC" + M.TRUSEQ_INDEX_SEEN + "ATCTCG")),
       motif_counts(mate2, ("AGATCGGAAGAGCGTCGTGT",))),
      ((M.READ_SAMPLE["spots_per_mate"], (M.READ_SAMPLE["truseq_read2_arm_mate1"], M.READ_SAMPLE["pe_arm_mate1"], M.READ_SAMPLE["index_reads_mate1"])),
       (M.READ_SAMPLE["spots_per_mate"], (M.READ_SAMPLE["truseq_universal_mate2"],))))
c.report()
