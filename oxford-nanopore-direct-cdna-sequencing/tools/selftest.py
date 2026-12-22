#!/usr/bin/env python3
from pathlib import Path
import json
import build_page
from checks import Check, Source, have
from chemdraw import revcomp
from presentation_audit import measure, sequencing_end_problems
from storage import sources_root

M = build_page.M
c = Check()
graph = M.protocol_graph()
first_copy = graph.materials["first_copy_hybrid"].state
switched = graph.materials["hybrid"].state
readout = graph.sequencing["loaded_cdna_library"].library
c("The SSP is present during initial RT and supplies the copied region during switching",
  ([port.material for port in graph.steps["mix_ssp"].inputs],
   graph.steps["reverse_transcribe"].inputs[0].material,
   graph.steps["copy_ssp"].inputs[1].material),
  (["annealed", "strand_switch_primer", "strand_switch_buffer"], "rt_mix", "mixed_ssp"))
c("SSP-derived bases enter cDNA only after template switching",
  [segment.name for segment in first_copy.strands["first cDNA"].segs], [part.name for part in M.FIRST_COPY_PARTS])
c("Copied SSP is the opposite strand of the identified handle",
  switched.strands["strand-switched cDNA"].segs[-1].top, revcomp(M.SSP_HANDLE))
c("The loaded conditional read retains both VNP and copied SSP regions",
  (readout.get(M.VNP_HANDLE.name).top, readout.get(M.COPIED_SSP.name).top),
  (M.VNP_HANDLE.top, M.COPIED_SSP.top))
source_dir = sources_root() / "oxford-nanopore-direct-cdna-sequencing"
pychopper = Source(source_dir / "ont_pychopper_b72e7b0_cDNA_SSP_VNP.fas", M.PYCHOPPER_PRIMER_REFERENCE)
if have(c, pychopper, label="2019 ONT Pychopper recognition FASTA"):
    entries = dict(entry.strip().split("\n", 1) for entry in pychopper.path.read_text().split(">")[1:])
    c("Historical ONT recognition windows match the inferred SSP and VNP intervals",
      entries, {"SSP": M.SSP_MOTIF, "VNP": M.VNP_HANDLE.top + M.VNP_DT.top[:9]})
notebook_repository = (
    "https://raw.githubusercontent.com/FlorianBrnrd/elegans-trans-splicing/"
    "053459e186b7229a786088fa7552613a5e7ab2b8/notebooks/")
for filename, expected in (
    ("pre-processing.ipynb", M.SSP_MOTIF),
    ("SupFig3_notebook.ipynb", "AAAAAAAAAA" + revcomp(M.VNP_HANDLE.top[-18:])),
):
    source = Source(source_dir / f"gh_{filename}", notebook_repository + filename)
    if have(c, source, label=filename):
        notebook = json.loads(source.path.read_text())
        code_cells = ["".join(cell["source"]) for cell in notebook["cells"] if cell["cell_type"] == "code"]
        c(f"{filename} contains the displayed called-sequence evidence",
          any(expected in cell for cell in code_cells), True)
successor = Source(
    source_dir / "successor_ligation-sequencing-v14-direct-cdna-sequencing.html.txt",
    M.V14_PR2_SOURCE,
)
if have(c, successor, label="ONT V14 printed primer order"):
    c("The independently printed successor order supports the PR2 candidate",
      "/5Phos/" + M.V14_PR2 in successor.path.read_text(), True)
candidate = graph.materials["primed_cdna"].state
c("The candidate PR2 pairs to the terminal 22 bases of the first-strand SSP copy",
  (candidate.strands["PR2"].segs[0].top, candidate.strands["first strand"].segs[-1].top),
  (M.SSP_HANDLE[:22], revcomp(M.SSP_HANDLE[:22])))
c("The copied SSP terminus remains continuous in the PR2 intermediate",
  "".join(part.top for part in candidate.strands["first strand"].segs[-2:]), M.COPIED_SSP.top)
c("Primer extension consumes the represented annealed first strand",
  graph.steps["second_strand"].inputs[0].material, "primed_cdna")
duplex = graph.materials["duplex"].state
c("Extension starts from PR2 and copies the adjacent SSP base toward the transcript",
  [p.top for p in duplex.strands["bottom"].segs[:2]],
  [M.V14_PR2, revcomp(candidate.strands["first strand"].segs[-2].top)])
loaded = graph.materials["loaded_cdna_library"].state
c("Library loading uses the same flow cell after two priming-port flushes",
  ([port.material for port in graph.steps["second_prime_promethion"].inputs],
   [port.material for port in graph.steps["load_promethion"].inputs]),
  (["promethion_once_flushed", "second_promethion_flush"],
   ["promethion_load_mix", "primed_promethion"]))
c("The post-load hold carries the same cDNA into acquisition",
  ([port.material for port in graph.steps["hold_promethion_before_sequencing"].inputs],
   graph.materials["loaded_cdna_library"].state is graph.materials["promethion_loaded"].state),
  (["promethion_loaded"], True))
first, second = (loaded.strands[key].segs for key in ("top", "bottom"))
c("Both loaded cDNA strands start at the adapter dT seam next to their primer-derived interval",
  [(strand[0].top, strand[1].top) for strand in (first, second)],
  [("T", M.VNP_HANDLE.top), ("T", M.SSP_HANDLE)])
c("The AMX stock shows the inferred AATGT start, arm, dT and 22-nt partner",
  [part.top for strand in graph.materials["adapter"].state.strands.values() for part in strand.segs],
  ["AATGT", M.ont.ADAPTER_ARM, "T", M.revcomp(M.ont.ADAPTER_ARM)])
page = build_page.render(M)
c("Visible outputs carry sequence", measure(page)["visible_placeholder_outputs"], [])
c("Both source-supported entry orientations expose known ends on the displayed strand",
  sequencing_end_problems(page), [])
c.report(exit_on_fail=True)
