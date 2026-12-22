#!/usr/bin/env python3
from pathlib import Path
import sys
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from checks import Check
from storage import sources_root


if __name__ == "__main__":
    check = Check()
    graph = chem.SPEC.protocol_graph().require_publishable()
    strands = graph.materials["digested"].state.strands
    locus_a, locus_b = strands["locus A"], strands["locus B"]
    a_bottom, b_bottom = strands["locus A bottom"], strands["locus B bottom"]
    check("Locus A GATC overhang extends past its own top strand",
          (a_bottom.segs[0].top, a_bottom.end() - locus_a.end()), ("GATC", 4))
    check("Locus B GATC overhang precedes its own bottom strand",
          (locus_b.segs[0].top, b_bottom.col - locus_b.col), ("GATC", 4))
    plan, = graph.sequencing.values()
    copied = graph.materials["library_library"].state.strands["top"].segs
    index = next(part for part in plan.library if part.feature is not None)
    check("The sample index stays an unassigned placeholder on the inferred TruSeq arm",
          (index.placeholder, index.inferred, index.feature.encoding), (True, True, "unknown"))
    check("Sequencing plan and library drawing share the copied segments",
          tuple(plan.library.segments), tuple(copied))
    check("Index acquisition is not claimed as a deposited read",
          (plan.acquired_roles, plan.unassigned_roles), (("Read 1", "Read 2"), ("Index 1 (i7)",)))
    check("The sequenced library retains the eluted contact duplex",
          graph.materials["sequenced_library"].state is graph.materials["library_library"].state, True)
    check("The captured chromatin is cleared of RNA before reversing crosslinks, extraction and precipitation",
          tuple(graph.steps[step].inputs[0].material for step in (
              "digest_chip_rna", "reverse_crosslink", "extract_chip_dna", "precipitate_chip_dna", "junction_capture")),
          ("chip", "rna_digested_chip", "released_chip_dna", "aqueous_chip_dna", "purified_chip_dna"))
    check("Nominal archive spans are not assigned as acquisition cycles", plan.read_lengths, {})
    archive = sources_root() / HERE.parent.name / "SRR4081395.xml"
    if archive.is_file():
        run = ElementTree.parse(archive).find("RUN")
        check("Archive run matches the native H3K27ac sample",
              (run.get("accession"), run.get("alias"), run.find("EXPERIMENT_REF").get("accession")),
              (chem.ARCHIVE_RUN, "GSM2295898_r1", "SRX2059713"))
        spot = run.find("SPOT_DESCRIPTOR/SPOT_DECODE_SPEC")
        starts = [int(read.findtext("BASE_COORD")) for read in spot.findall("READ_SPEC")]
        starts.append(int(spot.findtext("SPOT_LENGTH")) + 1)
        check("The two archived mate spans follow the original nominal spot descriptor",
              tuple(right - left for left, right in zip(starts, starts[1:])),
              tuple(chem.NOMINAL_MATE_SPANS.values()))
    else:
        check.skip("ENA spot descriptor", "External archived metadata unavailable")
    original = archive.with_name("ncbi-SRX2059713-SRR4081395-experiment-package.xml")
    if original.is_file():
        run = ElementTree.parse(original).find(f".//RUN[@accession='{chem.ARCHIVE_RUN}']")
        files = {item.attrib["filename"] for item in run.findall(".//SRAFile")
                 if item.get("supertype") == "Original"}
        check("The NCBI experiment preserves the two original mate filenames",
              files, {"H3k27ac.25M.R1.rep1.fastq.bz2", "H3k27ac.25M.R2.rep1.fastq.bz2"})
        check("The stored mates vary in length in the original run metadata",
              tuple((read.get("average"), read.get("stdev")) for read in run.findall("Statistics/Read")),
              (("100.39", "1.85"), ("100.38", "1.98")))
    else:
        check.skip("NCBI original file inventory", "External archived metadata unavailable")
    reference = archive.with_name("PMC2990409_PMC2990409.xml")
    if reference.is_file():
        table = next(t for t in ElementTree.parse(reference).iter("table-wrap")
                     if t.findtext("label") == "TABLE 1")
        orders = {}
        for row in table.iter("tr"):
            cells = ["".join(cell.itertext()).strip() for cell in row]
            if len(cells) == 2 and cells[0].startswith("PCR primer "):
                orders[cells[0].removeprefix("PCR ").capitalize()] = "".join(
                    base for base in cells[1] if base in "ACGT")
        check("Displayed reference orders match Hodges Table 1", chem.REFERENCE_PCR_ORDERS, orders)
    else:
        check.skip("Hodges Table 1 reference orders", "External archived JATS unavailable")
    check.report()
