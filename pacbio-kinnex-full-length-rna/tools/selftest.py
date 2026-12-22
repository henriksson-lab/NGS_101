#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import data_root
import kinnex as K
from checks import Check, Source, have
from chemdraw import revcomp
from build_page import render
from presentation_audit import measure, sequencing_end_problems
c=Check(); c.section("Kinnex source transcription")
c("parallel orientation-specific PCR reactions", K.KINNEX_PCR_REACTIONS, 8)
c("array-formation incubation", K.ARRAY_FORMATION, (45, 60))
c("post-array repair incubation", K.DNA_REPAIR, (45, 30))
source_dir=data_root()/"sources"/"pacbio-kinnex-full-length-rna"
for name, declared, url in (
    ("mas8_primers.fasta", K.MAS8_REFERENCE_MOTIFS,
     "https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/REF-MAS_adapters/MAS-Seq_Adapter_v3/mas8_primers.fasta"),
    ("Kinnex_barcoded_adapter_indexes.fasta__Kinnex_barcoded_adapter_indexes.fasta",
     K.KINNEX_TERMINAL_BARCODES,
     "https://www.pacb.com/wp-content/uploads/Kinnex_barcoded_adapter_indexes.fasta_.zip"),
):
    source=Source(source_dir/name,url)
    if have(c,source,label=f"source transcription of {name}"):
        lines=source.path.read_text().splitlines()
        c(f"{name} original FASTA agrees with displayed sequences",
          dict(zip((s[1:] for s in lines[::2]), lines[1::2])),declared)
guide=Source(source_dir/"SMRT-Link-User-Guide-v13.1.pdf.txt",
             "https://www.pacb.com/wp-content/uploads/SMRT-Link-User-Guide-v13.1.pdf")
if have(c,guide,label="Iso-Seq v2 trimming reference transcription"):
    guide_text=guide.path.read_text()
    c("Iso-Seq v2 bc01 trimming reference matches original guide",
      f">IsoSeqX_bc01_5p\n{K.ISOSEQ_V2_BC01_5P_REFERENCE}" in guide_text)
    c("Iso-Seq v2 reverse-complemented 3-prime trimming reference matches original guide",
      f">IsoSeqX_3p\n{K.ISOSEQ_V2_3P_REFERENCE}" in guide_text)
insert = Source(source_dir / "Insert-Revio-SPRQ-polymerase-kit.pdf.txt", K.REVIO_SPRQ_INSERT_SOURCE)
if have(c, insert, label="Revio SPRQ component insert"):
    components = " ".join(insert.path.read_text().split())
    c("Revio SPRQ insert distinguishes Kinnex and Standard primer stock",
      ("Kinnex™ sequencing primer 103-179-000" in components,
       "Standard sequencing primer 102-797-700" in components), (True, True))
    c("Revio SPRQ insert supplies the polymerase and loading buffer in the graph",
      ("Sequencing polymerase 103-512-800" in components,
       "Loading buffer 103-485-400" in components), (True, True))
c.section("Retained closed library")
c("ordered bc01 primer has its source-specified barcode",
  K.ISOSEQ_FORWARD_PARTS[1], "ACTACAC")
c("transcript-sense 3-prime region pairs with the ordered reverse primer",
  K.INSERTS[0].get("Complement of Iso-Seq reverse PCR primer").top,
  revcomp(K.ISOSEQ_REVERSE_PRIMER))
c("illustrative circuit follows both strands and both caps",
  K.polymerase_cycle().top(), K.SMRTBELL.pass_sequence)
graph = K.protocol_graph()
c("Quantification of the separate PCR pool sample supplies the array-input allocation",
  (graph.steps["allocate_pool_qc"].outputs,
   tuple(port.material for port in graph.steps["select_array_input"].inputs),
   graph.materials["array_input"].state is graph.materials["pooled_clean"].state),
  (("pooled_qc_sample", "pooled_stock"),
   ("pooled_stock", "pooled_concentration", "array_volume"), True))
c("Separate library QC determines the retained input concentration before Q-primer annealing",
  (graph.steps["allocate_pre_abc_array_qc"].outputs,
   tuple(port.material for port in graph.steps["normalize_pre_abc_array_input"].inputs),
   graph.steps["anneal_sequencing_primer"].inputs[0].material,
   graph.materials["pre_abc_array_input"].state is graph.materials["library"].state),
  (("pre_abc_array_qc", "pre_abc_array_stock"), ("pre_abc_array_stock", "pre_abc_array_concentration"),
   "pre_abc_array_input", True))
bound = graph.materials["polymerase_bound_library"]
c("The two capped duplex rows persist into the bound library",
  [row.plain() for row in bound.state], [row.plain() for row in K.SMRTBELL.rows()])
c("Only the Q cap carries the bound complex label",
  tuple(cap.label for cap in bound.state[2].visual[1:]), ("A cap", "Q cap · bound"))
c("Run design uses Kinnex adapter finding and molecule consensus",
  graph.materials["run_design_library_type"].label,
  "SMRT Link library type Kinnex; molecule consensus mode")
for material in ("post_binding_bead_fraction", "post_binding_eluate", "bound_library_retained",
                 "plate_input", "sequencing_library"):
    c(f"{material} retains the bound Q-side complex", graph.materials[material].state is bound.state, True)
c("Revio SPRQ polymerase remains assigned to its exact stock",
  graph.materials["sequencing_polymerase"].label, "Revio SPRQ sequencing polymerase 103-512-800")
c("The separate SPRQ control enters only at final plate preparation",
  [(step.id, port.role.value) for step in graph.steps.values() for port in step.inputs
   if port.material == "sprq_sequencing_control"],
  [("prepare_plate_input", "spike-in")])
page = render()
c("The bound-complex cleanup is visible before the readout",
  0 <= page.find("Capture bound SMRTbells and remove excess polymerase")
  < page.find("Recover the bound complex in Loading Buffer") < page.find('id="sequencing-readout"'), True)
c("The Q-bound library leaves the cleanup beads in the SPRQ eluate",
  (graph.steps["elute_bound_library"].inputs[0].material, graph.steps["elute_bound_library"].outputs),
  ("post_binding_bead_fraction", ("post_binding_eluate", "spent_post_binding_beads")))
c("The prepared library reaches the Revio SPRQ plate before the readout",
  (graph.steps["load_revio_sprq"].inputs[0].material,
   graph.steps["load_revio_sprq"].outputs,
   0 <= page.find("Transfer the prepared library to the Revio SPRQ plate")
   < page.find('id="sequencing-readout"')),
  ("plate_input", ("sequencing_library", "plate_transfer_remainder"), True))
c("Open production outputs preserve known DNA", measure(page)["visible_placeholder_outputs"], [])
c("The unresolved closed hairpin boundaries remain flagged",
  [finding.rsplit(": ", 1)[-1] for finding in sequencing_end_problems(page)],
  ["closed template has unresolved hairpin junction sequence"])
c("PCR products and the assembled array preserve the ordered interface names",
  [(graph.materials[f"oriented_{i}"].state.segments[0].name.split()[0],
    graph.materials[f"oriented_{i}"].state.segments[-1].name.split()[0]) for i in range(1, 9)],
  [("A", "B′"), ("B", "C′"), ("C", "D′"), ("D", "E′"),
   ("E", "F′"), ("F", "G′"), ("G", "H′"), ("H", "Q′")])
ends = K.neighboring_interface(graph.materials["array_input"])
c("Compatible B′ and B overhangs occupy opposite rails",
  (ends.strands["A"].rev, ends.strands["B opposite strand"].rev), (False, True))
c("Both caps of each barcode come from its single named stock",
  [tuple(stock in K.terminal_adapter_index_view().strands[f"{index} {side} adapter"].label
         for side in ("forward", "reverse"))
   for index, stock in zip(K.KINNEX_TERMINAL_BARCODES, K.KINNEX_CAP_STOCKS, strict=True)],
  [(True, True)] * 4)
c.report(exit_on_fail=True)
