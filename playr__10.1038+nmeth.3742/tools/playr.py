"""PLAYR proximity-ligation/RCA assay model."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, MolecularState, Row, Scene, Segment, Workflow, revcomp, strand_row
from circular import circularize_ssdna, rolling_circle
from topology import ProximityCircleTopology, ProximityProbe

TITLE="PLAYR — proximity ligation assay for RNA"
SOURCE=('Defining source: <a href="https://doi.org/10.1038/nmeth.3742">Frei et al., '
        '<i>Nature Methods</i> (2016)</a>; reaction detail from '
        '<a href="https://doi.org/10.1038/s41596-018-0120-8">Frei et al., '
        '<i>Nature Protocols</i> (2019)</a>.')
LINKER="A"*10
PROBE1_INSERT_SITE="CTCAGTCGT"
PROBE1_BACKBONE_SITE="GACACTCTT"
PROBE2_BACKBONE_SITE="GACGCTAAT"
PROBE2_INSERT_SITE="ATCGTGACC"
PROBE1_TAIL=LINKER+PROBE1_INSERT_SITE+PROBE1_BACKBONE_SITE
PROBE2_TAIL=LINKER+PROBE2_BACKBONE_SITE+PROBE2_INSERT_SITE
INSERT="ACGACTGAGTTTGGTCACGAT"
BACKBONE="ATTAGCGTCCAGTGAATGCGAGTCCGTCTAGGAGAGTAGTACAGCAGCCGTCAAGAGTGTC"
INSERT_SPACER=INSERT[len(PROBE1_INSERT_SITE):-len(PROBE2_INSERT_SITE)]
DETECTION=INSERT
# Nature Methods Supplementary Table 1 (MOESM647 "PLAYR sequences") and Nature
# Protocols Table 1 write every detection oligo as "Z-" + the insert sequence; the
# Nature Protocols footnote defines Z as a 5'-C6-thiol (mass cytometry, metal X8
# polymer conjugate) or a fluorophore (flow cytometry).
DETECTION_5PRIME_MOD="Z (5′-C6-thiol for metal conjugation, or fluorophore)"
# MOESM647 also lists a universal "Backbone Detection" oligo.  It is not used in the
# drawn system-1 workflow.
BACKBONE_DETECTION="CAGTGAATGCGAGTCCGTCT"
if BACKBONE_DETECTION not in BACKBONE:
  raise AssertionError("backbone detection oligo must share the circle's sense to bind the RCA product")

def seg(name,seq,tag=None,**kw): return Segment(name,seq,tag,**kw)

TOPOLOGY=ProximityCircleTopology(
  upstream=ProximityProbe("Probe 2","N"*24,LINKER,"outer",PROBE2_BACKBONE_SITE,
                          "inner",PROBE2_INSERT_SITE),
  downstream=ProximityProbe("Probe 1","N"*24,LINKER,"inner",PROBE1_INSERT_SITE,
                            "outer",PROBE1_BACKBONE_SITE),
  inner=INSERT,outer=BACKBONE,inner_spacer=INSERT_SPACER,
  outer_body=BACKBONE[len(PROBE2_BACKBONE_SITE):-len(PROBE1_BACKBONE_SITE)],
  name="PLAYR adjacent probes and ligation-ready reporter circle")

def reporter_circle_template() -> Construct:
  return Construct([seg("target-specific insert",INSERT,"cbc"),seg("universal backbone",BACKBONE,"r3")],"PLAYR system-1 reporter circle")

CIRCLE=circularize_ssdna(reporter_circle_template(),five_prime_phosphate=True)

# PLAYR does not add a separate RCA primer: Phi29 extends the 3'-OH of a probe-pair
# member.  In the published orientation, Probe 1's complete 3' docking region spans the
# circle closure (insert then backbone in the probe, hence backbone then insert on the
# circular template).  rolling_circle() makes the unique landing site and product phase
# construction invariants rather than labels added by the page.
RCA_PRIMER=Construct([
  seg("Probe 1 insert-binding region",PROBE1_INSERT_SITE,"cbc"),
  seg("Probe 1 backbone-binding 3'-OH",PROBE1_BACKBONE_SITE,"r3"),
],"Probe 1 RCA-priming 3' tail")
RCA=rolling_circle(CIRCLE,RCA_PRIMER.top(),copies=3)

def hybridized_reporter_rows() -> list[Row]:
  """The two phosphorylated oligos docked on the probe tails, before T4 ligation."""
  return [
    strand_row(Construct([seg("target-specific insert",INSERT,"cbc")]),prefix="Insert 1  5′-p-",suffix="-3′"),
    strand_row(Construct([seg("universal backbone",BACKBONE,"r3")]),prefix="Backbone  5′-p-",suffix="-3′"),
    Row(chunks=[("Regional views of the two docked oligos. The folded topology shows both unsealed junctions on the probe pair.",None,False)]),
  ]

def rca_priming_scene() -> Scene:
  """Draw the circular template opened away from Probe 1's exact landing site."""
  template=Construct([
    seg("backbone remainder",BACKBONE[:-len(PROBE1_BACKBONE_SITE)],"r3"),
    seg("Probe 1 backbone template site",BACKBONE[-len(PROBE1_BACKBONE_SITE):],"r3"),
    seg("Probe 1 insert template site",INSERT[:len(PROBE1_INSERT_SITE)],"cbc"),
    seg("insert remainder",INSERT[len(PROBE1_INSERT_SITE):],"cbc"),
  ],"PLAYR reporter circle opened for primer placement")
  sc=Scene()
  sc.strand("circle",list(template),label="primer-binding site expanded from the circle above")
  sc.anneal("probe1",list(RCA_PRIMER),to="circle",
            pair=("Probe 1 backbone-binding 3'-OH","Probe 1 backbone template site"),
            label="Probe 1 3' tail")
  sc.arrow("probe1","Phi29 extends the probe's 3'-OH")
  sc.mark("circle","Probe 1 backbone template site","primer-binding site",
          through="Probe 1 insert template site")
  sc.footer("The covalently closed template is opened at a non-priming position only for sequence display.","circle")
  return sc

def rca_priming_rows() -> list[Row]:
  """Keep the closed topology visible above the sequence-resolved binding detail."""
  return [*CIRCLE.rows("closed reporter circle"),
          Row(chunks=[("Primer-binding junction expanded below",None,False)]),
          *rca_priming_scene().rows()]

def rolony(copies: int = RCA.copies) -> Construct:
  parts=[]
  for i in range(1, copies + 1):
    p1_insert=("Probe 1 insert-binding primer" if i == 1
               else f"Probe 1 insert-site copy {i}")
    p1_backbone=("Probe 1 backbone-binding 3'-OH" if i == 1
                 else f"Probe 1 backbone-site copy {i}")
    parts.extend([
      seg(p1_insert,PROBE1_INSERT_SITE,"cbc"),
      seg(p1_backbone,PROBE1_BACKBONE_SITE,"r3"),
      seg(f"backbone body complement {i}",revcomp(BACKBONE[len(PROBE2_BACKBONE_SITE):-len(PROBE1_BACKBONE_SITE)]),"r3"),
      seg(f"Probe 2 backbone-binding copy {i}",PROBE2_BACKBONE_SITE,"r3"),
      seg(f"Probe 2 insert-binding copy {i}",PROBE2_INSERT_SITE,"cbc"),
      seg(f"insert spacer complement {i}",revcomp(INSERT_SPACER),"cbc"),
    ])
  product=Construct(parts,"PLAYR RCA concatemer excerpt")
  if product.top() != RCA.unit * copies:
    raise AssertionError("drawn PLAYR concatemer drifted from rolling-circle construction")
  return product

def rolony_scene(*, compact: bool = False) -> Scene:
  sc=Scene()
  sc.strand("rolony", list(rolony(2 if compact else RCA.copies)),
            label="single-stranded RCA concatemer excerpt", mod3="…")
  return sc

def detection_scene(*, compact: bool = False) -> Scene:
  target = "Probe 2 insert-binding copy 2"
  parts = list(rolony())
  if compact:
      start = next(index for index, part in enumerate(parts) if part.name == target)
      parts = parts[start:start + 3]
      if "".join(part.top for part in parts) != revcomp(DETECTION):
          raise ValueError("The local readout must show the entire detection-probe contact")
  sc = Scene()
  continuation = "…" if compact else ""
  sc.strand("rolony", parts, label="RCA reporter", mod5=continuation, mod3=continuation)
  # Detection oligo is identical to the published insert; its complement occurs in the RCA product.
  sc.anneal("detection oligo", [seg("system-1 detection sequence", DETECTION, "r2")],
            to="rolony", pair=("system-1 detection sequence", target),
            label="Labeled detection probe", mod5="Z")
  return sc

def workflow(*, compact: bool = False) -> Workflow:
  w=Workflow(MolecularState("adjacent PLAYR probes on target RNA",
    (Row(chunks=[("Two adjacent target-bound probes expose the split docking site",None,False)]),)),track_graph=False)
  w.react("The insert and backbone dock on the neighboring probe tails",
    hybridized_reporter_rows(),name="ligation-ready insert/backbone on the probe pair",
    note="Frei 2016 Online Methods 'PLAYR protocol'; Nature Protocols reagent setup and Steps 23–24. Insert/backbone hybridization is a separate incubation before ligation.")
  w.react("Ligation closes the insert–backbone reporter circle",CIRCLE.rows("closed reporter circle"),name="RNA-dependent reporter circle",note="Both circle oligos and their probe-tail docking sequences are published.")
  if not compact:
      w.react("The bound probe supplies a 3′-OH to start copying", rca_priming_rows(),
              name="Probe-primed reporter circle (Probe 1 example)",
              note="The local view expands the compatible Probe 1 priming site on the closed circle.")
  w.react("The bound probe extends around the circle into tandem repeats",
          rolony_scene(compact=compact).rows(), name="single-stranded reporter RCA concatemer",
          note="Phi29 extends a member of the RNA-bound probe pair. The representative Probe 1 contact is shown separately.")
  w.react("Labeled probes bind copies of the reporter insert", detection_scene(compact=compact).rows(),
          name="Cytometry-ready reporter", note="Z denotes the 5′ detection label or the thiol used to attach the metal-polymer label.")
  return w
