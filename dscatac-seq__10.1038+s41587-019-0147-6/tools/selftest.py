#!/usr/bin/env python3
import sys
from pathlib import Path
from xml.etree import ElementTree
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import dscatac  # noqa:E402
from checks import Check, Source, have  # noqa:E402
from storage import sources_root  # noqa:E402

check = Check()
workbook = Source(sources_root() / HERE.parent.name / "20171216_ATAC_Bead_Structure.xlsx.txt",
                  "Publication-tagged Bio-Rad bead structure workbook")
if have(check, workbook, label="ATAC-v2.1 outer bead region"):
    heading, = (line for line in workbook.path.read_text().splitlines()
                if line.startswith("ATAC-v2.1\t"))
    check("The candidate P5 and pre-BC1 handle occur consecutively in the v2.1 order",
          dscatac.il.P5 + dscatac.BEAD_V21_HANDLE in heading, True)
source_dir = sources_root() / HERE.parent.name
table = Source(source_dir / "s41587-019-0147-6_41587_2019_147_MOESM8_ESM.xlsx.txt",
               "Published Supplementary Table 6, N70X index primer worksheet")
if have(check, table, label="candidate complete N70X orders"):
    orders = table.path.read_text().splitlines()
    for _, index_name, bases in dscatac.SAMPLE_INDEXES.values():
        check(f"Table 6 prints the candidate {index_name} order",
              f"{index_name}\t{dscatac.nx.n7xx_primer(bases)}" in orders, True)
archive = Source(source_dir / "ncbi-SRX5124220-SRX5124148-experiment-packages.xml",
                 dscatac.RUN_ARCHIVE)
if have(check, archive, label="original NCBI FASTQ filename labels"):
    packages = {package.find("EXPERIMENT").attrib["alias"]: package
                for package in ElementTree.parse(archive.path).getroot().findall("EXPERIMENT_PACKAGE")}
    for sample, index_name, _ in dscatac.SAMPLE_INDEXES.values():
        filename_labels = [entry.attrib["filename"].split("-", 1)[0]
                           for entry in packages[sample].findall(".//SRAFile")
                           if entry.get("supertype") == "Original"]
        check(f"{sample} uses its matching {index_name} label on all original FASTQ names",
              set(filename_labels), {index_name})
graph = dscatac.protocol_graph("dscATAC-seq")
tagged = graph.materials["tagmented_cells"].state
released = graph.materials["released_droplets"].state
check("Bead release leaves the representative tagmented genomic strand intact",
      released.strands["co-present DNA"].segs, list(tagged.segments))
check("Droplet disruption uses the named reagent and water",
      tuple(port.material for port in graph.steps["break_emulsion"].inputs
            if port.role is dscatac.InputRole.CONDITION),
      ("droplet_disruptor", "emulsion_water"))
check("First AMPure recovery begins in the disrupted emulsion",
      graph.steps["ampure_1"].inputs[0].material, "broken_emulsion")
check("Second PCR takes the cleared eluate from the captured material",
      (graph.steps["recover_ampure_1_eluate"].inputs[0].material,
       graph.steps["second_pcr"].inputs[0].material),
      ("bead_captured_amplicons", "cleaned_amplicons"))
final = dscatac.final_library("dscATAC-seq")
contact = dscatac.sp.locate(final, dscatac.CANDIDATE_READ1)
check("Candidate read contact ends immediately before BC1, with no 5′ flap",
      (contact.covers, contact.reads_from, contact.free5),
      (("Candidate pre-BC1 handle",), "BC1", 0))
for protocol, (_, index_name, bases) in dscatac.SAMPLE_INDEXES.items():
    index = dscatac.sp.locate(dscatac.final_library(protocol), dscatac.sp.NEXTERA["I1"])
    check(f"{protocol} candidate Index 1 starts at the reverse complement of {index_name}",
          (index.reads_from, index.reads[:8]), ("i7'", dscatac.revcomp(bases)))
expected = [part.top.upper() for part in final if not part.is_role_token()]
for material in ("droplet_amplicons", "cleaned_amplicons", "amplified_library", "loaded_library"):
    strand = graph.materials[material].state.strands["top"]
    check(f"{material} carries the final readout interval", [
        part.top.upper() for part in strand.segs if not part.is_role_token()
    ], expected)
    reamplified = material in ("amplified_library", "loaded_library")
    check(f"{material} " + ("starts at the inferred candidate P5 terminus after the second PCR"
                           if reamplified else "keeps the bead-side end open"),
          strand.segs[0].is_role_token(), not reamplified)
check.report()
