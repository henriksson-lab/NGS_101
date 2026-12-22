#!/usr/bin/env python3
"""Import-time source and construct validation for Drop-ChIP."""
from __future__ import annotations

import sys
from pathlib import Path
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import dropchip
from chemdraw import revcomp
from checks import Check, Source, have
from presentation_audit import measure, placeholder_outputs, sequencing_end_problems, split_graph_flows
from readout_order import early_output_views
from build_page import render
from storage import sources_root

check = Check()
graph = dropchip.protocol_graph()
plan = graph.sequencing["library"]
product = plan.library
names = [segment.name for segment in product]
dt, da = names.index("inferred adapter dT"), names.index("insert-derived dA")
check("ligation junction dT/dA bases survive cleanup and final PCR",
      (product.segments[dt].top, product.segments[da].top), ("T", "A"))
check("the inferred TruSeq-class arms bound the same inner interval the PCR consumes",
      tuple(product.segments[dt:da + 1]), tuple(graph.materials["cleaned_post_paci"].chemical_state))
check("the finished product carries the paired-strand Fig. 2B Read 2 interval",
      revcomp(next(segment.top for segment in product if segment.name == "right 11-nt constant")),
      "CCCCCGGATAC")
check("both BciVI 3′ A ends are marked and a compatible dT contact is verified",
      (tuple(end.polarity for end in graph.materials["da_insert"].state.overhangs),
       graph.steps["illumina_ligation"].geometry.cohesive_end_compatibility()),
      (("3-prime", "3-prime"), True))
check("each insert dA is joined to the inferred 5′-phosphorylated indexed adapter strand",
      tuple(strand.segs[[s.name for s in strand.segs].index("insert-derived dA") + 1].name
            for strand in graph.materials["adapter_ligated"].state.strands.values()),
      ("indexed paired core", "indexed paired core"))
check("the source-confirmed two mate lengths remain separate from the sample-index assignment",
      (plan.acquired_roles, plan.read_lengths), (("Read 1", "Read 2"), {"Read 1": 60, "Read 2": 60}))
check("the matched sample preserves two fixed read fields in the archive",
      (plan.deposited_reads[0].accession, plan.deposited_reads[0].reads),
      ("SRR2078957", (("Read 1", 60), ("Read 2", 60))))
alignment_source = Source(sources_root() / HERE.parent.name / "computational_analysis.php",
                          "Archived Broad computational analysis")
if have(check, alignment_source):
    check("the archived alignment syntax trims 23 bases from both paired inputs",
          f"--trim5 {dropchip.ALIGNMENT_TRIM_5P} -x mm9 -1 [read#1.fastq] -2 [read#2.fastq]"
          in alignment_source.path.read_text(), True)
sra_source = Source(sources_root() / HERE.parent.name / "ncbi_SRX1073795_experiment.xml",
                    "NCBI SRX1073795 original run metadata")
if have(check, sra_source):
    package = ElementTree.parse(sra_source.path)
    run = package.find(f".//RUN[@accession='{dropchip.MATCHED_ARCHIVE.accession}']")
    original_files = tuple(item.get("filename") for item in run.findall("./SRAFiles/SRAFile")
                           if item.get("supertype") == "Original")
    fields = tuple((int(read.get("average")), read.get("stdev"))
                   for read in run.findall("./Statistics/Read"))
    check("official archive records the labelled original pair and fixed lengths",
          (original_files, fields),
          (tuple(f"20130306_H3K4me3_10_{dropchip.SAMPLE_INDEX_LABEL}_L001_R{mate}_001.fastq.gz"
                 for mate in (1, 2)), ((60, "0"), (60, "0"))))
neighboring_archive = Source(sources_root() / HERE.parent.name / "ncbi-SRX1073796-SRX1073798-experiment-packages.xml",
                             dropchip.NEIGHBORING_ARCHIVE)
if have(check, neighboring_archive):
    packages = ElementTree.parse(neighboring_archive.path)
    for accession, label in dropchip.NEIGHBORING_SAMPLE_LABELS.items():
        run = packages.find(f".//RUN[@accession='{accession}']")
        originals = {item.get("filename") for item in run.findall("./SRAFiles/SRAFile")
                     if item.get("supertype") == "Original"}
        check(f"{accession} repeats {label} across its submitted mates",
              originals, {f"20130306_H3K4me3_{label}_L001_R{mate}_001.fastq.gz" for mate in (1, 2)})
check("the diagram models the two opposite retained barcode intervals and the i7 label",
      [(segment.name, segment.top) for segment in plan.library if segment.feature],
      [("left barcode", dropchip.REPRESENTATIVE_BARCODE[::-1]),
       ("right barcode", dropchip.REPRESENTATIVE_BARCODE),
       ("i7 sample label", dropchip.SAMPLE_INDEX_LABEL)])
check("The two Fig. 2A G:G regions stay unpaired in the native adapter",
      tuple(part.top for part in dropchip.adaptor_scene().strands["bottom"].segs
            if "G-rich loop" in part.name), ("GGGGG", "GGGGG"))
check("PacI acts on captured bead-associated chromatin",
      graph.steps["paci_digest"].inputs[0].material, "chip_captured")
check("The BciVI reaction uses the bead-purified dephosphorylated DNA",
      (graph.steps["clean_phosphatase"].inputs[0].material,
       graph.steps["bcivi_digest"].inputs[0].material,
       graph.materials["cleaned_phosphatase"].state is graph.materials["dephosphorylated"].state),
      ("dephosphorylated", "cleaned_phosphatase", True))
check("Ligation stop and carrier addition precede transfer of the aqueous chromatin",
      (tuple(port.material for port in graph.steps["stop_barcode_ligation"].inputs),
       graph.steps["recover_chromatin"].inputs[0].material,
       graph.materials["aqueous_chromatin"].state is graph.materials["barcoded_fragments"].state),
      (("barcoded_fragments", "ligation_stopping_buffer", "carrier_chromatin"),
       "stopped_ligation_emulsion", True))
check("Native and copied DNA stay distinct through the founding PCR route",
      (graph.steps["copy_sc_pcr2"].inputs[0].material,
       graph.steps["copy_sc_pcr1"].inputs[0].material),
      ("sc_pcr_single_strand", "first_sc_copy"))
check("HiSeq receives the retained duplex plus the analytical measurement",
      tuple(port.material for port in graph.steps["load_hiseq"].inputs),
      ("retained_after_qc_allocation", "dna_content_measurement", "matched_hiseq_2500"))
check("DNA content measurement leaves the production template unchanged",
      graph.materials["retained_after_qc_allocation"].state is graph.materials["library"].state, True)
page = render()
open_readout = page.split('id="sequencing-readout"', 1)[1].split("<details>", 1)[0]
check("the open retained route is connected with concrete sequence outputs",
      (split_graph_flows(page), placeholder_outputs(page)), ([], []))
check("the open production route connects repaired DNA to the retained library before readout",
      (tuple((route['start'], route['end']) for route in measure(page)['visible_workflow_routes']),
       early_output_views(page)), ((('repaired_dna', 'library'),), ()))
check("both archived barcode-derived prefixes stay visible in the readout",
      all(f"<code>{prefix}</code>" in open_readout for prefix in ("GGGGGGGATAC", "CCCCCGGATAC")),
      True)
check("the readout qualifies the inferred Read 1 dark-cycle allocation",
      "the inferred allocation of the 11 dark cycles to Read 1" in open_readout, True)
check("the open readout states the alignment trim separately from the retained archive mate lengths",
      'Genomic alignment excludes 23 bases from the 5′ end of each called mate. At the reported '
      'barcode positions, this also removes 11 genomic bases from Read 1 and leaves 37 called bases '
      'per mate for alignment. '
      'The archive retains two 60-base mates.' in open_readout, True)
check("the open readout distinguishes the inferred barcode position from its executed cycles",
      (f"The sample barcode is inferred to be {dropchip.SAMPLE_INDEX_LABEL}" in open_readout,
       "The source does not report index cycles." in open_readout),
      (True, True))
check("the inferred TruSeq-class arms satisfy the sequencing-ends gate",
      sequencing_end_problems(page), [])
check.report()
