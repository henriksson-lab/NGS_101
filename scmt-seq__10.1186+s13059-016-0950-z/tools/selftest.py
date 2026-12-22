#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
import illumina as il
import seqprimers as sp
from checks import Check
check = Check()
graph = chem.protocol_graph()
for key in ("ispcr_copy_tso", "ispcr_copy_rt", "preamp"):
    primer_ports = [port.material for port in graph.steps[key].inputs
                    if port.role is chem.InputRole.STRUCTURAL]
    check(key + " uses the same physical ISPCR primer", primer_ports, ["ispcr"])
check("preamplification uses the derived duplex",
      graph.steps["preamp"].geometry.template is graph.materials["ispcr_duplex"].state, True)
rna, dna = graph.sequencing.values()
check("both assembled final library strands start with P5 and finish with the P7 complement",
      tuple((p.library.top().startswith(il.P5), p.library.top().endswith(il.P7_RC))
            for p in (rna, dna)), ((True, True), (True, True)))
check("the nuclear read-through interval is the observed Index 3 and full P7 complement",
      dna.library.top().endswith(chem.revcomp(il.TRUSEQ_READ2) + "TTAGGC" + il.P7_RC), True)
check("the paired archive records preserve separate read lengths without assigning run cycles",
      tuple((p.acquired_roles, p.deposited_reads[0].reads, dict(p.read_lengths)) for p in (rna, dna)),
      ((("Read 1",), (("Read 1", 51),), {}),
       (("Read 1",), (("Read 1", 100),), {})))
check("QP1 and QP2 contacts are retained in both PCR rounds",
      tuple([port.material for port in graph.steps[step].inputs if port.role is chem.InputRole.STRUCTURAL]
            for step in ("dna_pcr1", "dna_pcr2")),
      (["dna_f", "dna_r"], ["dna_f", "dna_r"]))
check("both library read contacts lead into the tracked insert",
      tuple(sp.locate(p.library, p.primers[0]).reads_from for p in (rna, dna)),
      ("Transcript-derived cDNA insert", "Methylome insert"))
check.report()
