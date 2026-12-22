#!/usr/bin/env python3
"""Check transcribed predecessor oligos and original ChRO-specific source boundaries."""
import re
import sys
from pathlib import Path
from xml.etree import ElementTree
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
from checks import Check, Source, have
from chemdraw import revcomp
from protocol_graph import StepKind
import chem
from seqprimers import locate

check = Check()
base = data_root() / "sources"
bundle = base / HERE.parent.name
original = bundle / "PMC5502525_PMC5502525.xml.txt"
if not original.exists():
    original = base / "doi_10.1038+nprot.2016.086" / "nprot.2016.086_PMC5502525.xml.txt"
predecessor = Source(original, "Original Mahat2016 PRO-seq Table1 (separate from PRO-cap)")
if have(check, predecessor, label="Original PRO-seq Table1"):
    text = predecessor.path.read_text()
    table = text.split("Oligonucleotides required for PRO-seq and PRO-cap.", 1)[1]
    values = (
        re.search(r"VRA3\s+([ACGU]+-/Inverted dT/)", table)[1],
        re.search(r"VRA5\s+([ACGU]+)", table)[1],
        re.search(r"RP1\s+([ACGT]+)", table)[1],
        re.sub(r"\s+", "", re.search(r"RPI-n\s+([ACGTN\s]+)\s+DNA oligo", table)[1]),
    )
    for name, value, displayed in zip(("VRA3", "VRA5", "RP1", "RPI-n"), values, chem.OLIGOS):
        check("predecessor " + name + " agrees with original ordered sequence/modifications", value in displayed)
    check("VRA3 source end protection/phosphate remains explicit",
          "The 5′ end is phosphorylated" in table and "p" + values[0] in chem.OLIGOS[0])
    check("modeled VRA3 body agrees with original Table 1", chem.VRA3, values[0].split("-/", 1)[0])

article = Source(bundle / "s41588-018-0244-3_PMC6204104.xml.txt", "Original ChRO2018 Methods154–158")
if have(check, article, label="Original ChRO reaction order"):
    recipe = article.path.read_text().split("Chromatin Run-On and sequencing (ChRO-seq) library preparation.", 1)[1].split("Mapping ChRO-seq", 1)[0]
    source_captures = ("Nascent RNA was purified by binding streptavidin beads", "A second bead binding", "A third bead binding")
    graph = chem.protocol_graph()
    check("all three source captures survive graph assembly",
          sum(fragment in recipe for fragment in source_captures),
          sum(step.kind is StepKind.AFFINITY_CAPTURE for step in graph.steps.values()))

sheet = Source(bundle / "s41588-018-0244-3_41588_2018_244_MOESM3_ESM.xlsx.txt", "Original SupplementaryTable1 sample UMI column")
if have(check, sheet, label="Original sample-specific UMI assignments"):
    rows = sheet.path.read_text().split("## sheet Supplementary Table 2", 1)[0].splitlines()[2:]
    marked = {row.split('\t')[0] for row in rows if 'X' in row.split('\t')[6:7]}
    annotation = next(a.explanation for a in chem.protocol_graph().annotations if a.title == "Sample-specific six-base molecule identifiers")
    examples = ("UMU94-13_leChr", "GBM-88-04_Chr", "PDX-88-04_P57")
    check("public UMI examples are actually marked in original Table1",
          all(name in marked and name in annotation for name in examples))
graph = chem.protocol_graph()
ready = graph.materials['ready5'].state.strands['ligated RNA']
geometry_view = graph.steps['ligate5'].geometry.scenes[0]
presented = geometry_view.strands['ligated RNA']
check("5′ ligation retains the actual RNA precursor and its 3′ adapter",
      (presented.segs, presented.mod5, presented.mod3),
      (ready.segs, ready.mod5, ready.mod3))
retained_vra5 = graph.materials["third_rna"].state.strands["ligated RNA"].segs[0]
first_strand = graph.materials["cdna"].state.strands["molecule"]
submitted = graph.materials["jurkat_submitted_library"].state.strands["top"]
check("the copied VRA5 region follows the retained RNA into the submitted library",
      (first_strand.segs[-1].top, next(seg.top for seg in submitted.segs if "RPI 3′ footprint" in seg.name)),
      (revcomp(retained_vra5.top.replace("U", "T")),) * 2)
captured = graph.materials["first_rna"].state.strands["retained nascent RNA"]
adapted = graph.materials["third_rna"].state.strands["ligated RNA"]
check("the doubly adapted RNA carries both regions of the recovered run-on fragment",
      adapted.segs[1:-1], captured.segs)
check("the sequencing construct uses the actual submitted library intervals",
      tuple(graph.sequencing["jurkat_submitted_library"].library.segments), tuple(submitted.segs))
plan = graph.sequencing["jurkat_submitted_library"]
check("P5 and P7 ends persist from PCR through submission",
      (plan.library.top().startswith(chem.P5), plan.library.top().endswith(revcomp(chem.P7)),
       graph.materials["library"].state is graph.materials["jurkat_submitted_library"].state),
      (True, True, True))
hit = locate(plan.library, plan.primers[0])
check("Read 1 footprint reaches the original nascent RNA 3′-end copy",
      (hit.free5, "Nascent RNA 3′-end interval" in hit.reads_from), (0, True))
check("the i7 sample-index interval stays distinct from the single acquired RNA read",
      (plan.acquired_roles, len([part for part in plan.library if part.feature])), (("Read 1",), 1))
for accession, sample in chem.JURKAT_RUN_SAMPLES.items():
    original_run = Source(bundle / f"{accession}.xml", f"ENA original {accession} run descriptor")
    if have(check, original_run):
        run = ElementTree.parse(original_run.path).find("./RUN")
        spec = run.find("./SPOT_DESCRIPTOR/SPOT_DECODE_SPEC")
        check(f"{accession} Jurkat sequencing metadata matches the selected run",
              (run.get("accession"), sample in run.findtext("TITLE"), spec.findtext("SPOT_LENGTH"),
               [(read.findtext("READ_CLASS"), read.findtext("READ_TYPE"), read.findtext("BASE_COORD"))
                for read in spec.findall("READ_SPEC")]),
              (accession, True, str(chem.JURKAT_SPOT_LENGTH), [("Application Read", "Forward", "1")]))
check.report()
