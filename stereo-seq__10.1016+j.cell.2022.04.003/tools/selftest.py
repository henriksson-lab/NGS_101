#!/usr/bin/env python3
"""Guard Stereo-seq's local oligos against its actual author protocol."""
from pathlib import Path
from html.parser import HTMLParser
import re
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from storage import data_root
import stereo_seq as model
from checks import Check, Source, have
from chemdraw import MolecularState, Workflow, panel, workflow_panel
from presentation_audit import measure, sequencing_end_problems

class Rows(HTMLParser):
    def __init__(self):
        super().__init__(); self.rows=[]; self.row=None; self.cell=None
    def handle_starttag(self, tag, attrs):
        if tag == 'tr': self.row=[]
        elif tag in ('td', 'th') and self.row is not None: self.cell=[]
    def handle_data(self, data):
        if self.cell is not None: self.cell.append(data)
    def handle_endtag(self, tag):
        if tag in ('td', 'th') and self.cell is not None:
            self.row.append(''.join(self.cell).strip()); self.cell=None
        elif tag == 'tr' and self.row is not None:
            self.rows.append(self.row); self.row=None

check=Check()
data=data_root()
source=Source(data/'sources'/HERE.parent.name/'stereo.seq.html',
              'Original MOSTA author-linked protocol https://db.cngb.org/stomics/assets/html/stereo.seq.html')
if have(check, source, label='Original MOSTA protocol and primer table'):
    parser=Rows(); parser.feed(source.path.read_text())
    rows={re.sub(r'\s+', ' ', r[0]): re.sub(r'\s+', '', r[1])
          for r in parser.rows if len(r)==2}
    selected={'DNB library oligo1': model.MOSTA_CID_PRECURSOR,
              'Stereo-TSO': model.TSO,
              'cDNA PCR primer': model.CDNA_PCR_PRIMER,
              'Stereo-seq Library F-primer': '/5phos/'+model.LIBRARY_F[:-2]+'*C*A',
              'Stereo-seq Library R-primer': model.LIBRARY_R,
              'Stereo-seq DNB splint oligo': model.LIBRARY_SPLINT,
              'Stereo-seq sequencing primer1': model.READ1,
              'Stereo-seq sequencing primer2': model.READ2,
              'Stereo-seq MDA primer': model.MDA_PRIMER}
    check('local primer declarations preserve original author table and modifications',
          selected, {k:rows[k] for k in selected})
    flat=re.sub(r'\s+', '', source.path.read_text())
    check('short ligation input is the source phosphorylated capture oligo',
          '/5phos/'+model.CAPTURE_OLIGO in flat)
graph = model.protocol_graph()
circle = graph.materials["library_circle"].chemical_state
precursor = graph.materials["purified"].state.strands["F-strand PCR reference"]
check("bead recovery carries the same candidate strand used for closure",
      precursor.segs, circle.linear.segments)
check("the expression readout receives the repetitive DNA nanoball state",
      graph.materials["library"].state.strands["expression DNB"].repeat_template, True)
chip_repeat = graph.materials["decoded_dnb"].state
chip_workflow = Workflow(MolecularState("Chip nanoball", tuple(chip_repeat.rows())), track_graph=False)
chip_workflow.react("Retain the patterned nanoball", chip_repeat.rows())
chip_read = model.cid_repeat_view(model.chip_circle_reference(), show_primer=True)
chip_readout = '<section id="sequencing-readout">' + panel(chip_read.rows()) + '</section>'
check("the separate published SE25 CID read has matched boundaries inside the chip repeat",
      sequencing_end_problems(workflow_panel(chip_workflow) + chip_readout), [])
published = Source(data/'sources'/HERE.parent.name/'download.pdf.txt', 'Cell 2022 Key Resources Table')
if have(check, published, label='Original Cell article'):
    oligo1 = published.path.read_text().split('DNB library oligo1:', 1)[1].split('Sangon', 1)[0]
    check('the selected workflow uses the published CID precursor', ''.join(oligo1.split()), model.CID_PRECURSOR)
table = Source(data/'sources'/HERE.parent.name/'1-s2.0-S0092867422003993-mmc1.xlsx.txt', 'Cell Table S1')
if have(check, table, label='Publisher Table S1'):
    read_lengths = {row.split('\t')[6] for row in table.path.read_text().splitlines()
                    if row.count('\t') >= 7 and row.split('\t')[6].startswith('Read 1,')}
    lengths = model.REPORTED_READ_BASES
    check('all published Table S1 lengths agree with the reported read bases', read_lengths,
          {f'Read 1, {lengths["Read 1"]} bp; read 2, {lengths["Read 2"]} bp'})
check("reported base counts leave the instrument cycles open",
      (graph.sequencing["library"].read_lengths,
       tuple(read.cycles for read in model.READ_SPECS)),
      ({}, ("Unassigned", "Unassigned")))
amplification = graph.steps["amplify"]
check("cDNA amplification declares one shared primer stock",
      [port.material for port in amplification.inputs if port.role is model.InputRole.STRUCTURAL],
      ["cdna_primer"])
check("cDNA amplification checks one contact on the actual washed input",
      (amplification.geometry.availability, amplification.geometry.symmetric_species,
       amplification.geometry.template is graph.materials["processed"].state,
       tuple(contact.strand for contact in amplification.geometry.contacts)),
      ("strand_contacts", True, True, ("chip cDNA",)))
amplified_cdna = graph.materials["amplified"].state
check("the representative first PCR copy starts with the published primer",
      amplified_cdna.strands["daughter"].segs[0].top, model.CDNA_PCR_PRIMER)
check("the selected tagmentation aliquot carries that amplified cDNA state",
      graph.materials["tagment_input"].state is amplified_cdna, True)
selected = graph.materials["fragmented"].state
check("the selected F-side fragment retains the capture interval from its input",
      selected.segments[:4], graph.materials["tagment_input"].state.strands["template"].segs[:4])
check("the stopped and allocated fragments retain the same identifier-bearing interval",
      graph.materials["library_pcr_aliquot"].state is selected, True)
check("library F and the retained suffix reconstruct the published Read 1 primer site",
      "".join(part.top for part in circle.linear.segments[:3]), model.READ1)
read1_region = model.expression_repeat(circle, show_read1=True)
read1_template = read1_region.strands["expression DNB"]
check("the expression repeat carries the physical 25/15/10 layout",
      [end - start for start, end in (read1_template.span(part)
       for part in ("25-nt CID'", "capture handle'", "molecular identifier'"))], [25, 15, 10])
read1_primer = read1_region.strands["Read 1 primer"]
check("the candidate 3′ end reaches the first CID position on the repeated template",
      (read1_primer.rev, read1_primer.col), (True, read1_template.span("25-nt CID'")[1]))
chip = model.chip_linear_template().top()
check("the printed Read 2 oligo crosses the chip circle seal",
      model.READ2, chip[-12:] + chip[:16])
check("the modeled expression F/R ends do not contain the printed Read 2 landing",
      model.expression_read2_match(circle), False)
repeat = graph.materials["library"].state.strands["expression DNB"]
check("the displayed expression repeat copies the retained circle and adjacent seam",
      repeat.segs[1:-2], model.complement_segments(circle.linear.segments))
check("RCA leaves the native initiation site open and does not use the printed MDA primer",
      [port.material for port in graph.steps["form_dnbs"].inputs
       if port.role is model.InputRole.STRUCTURAL], ["expression_rca_primer"])
local_mda = model.expression_mda_reference(circle)
check("the exact MDA target appears in the complementary product and not the original circle",
      (local_mda.strands["Repeat window"].segs[1].top, model.revcomp(model.MDA_PRIMER) in circle.linear.top()),
      (model.revcomp(model.MDA_PRIMER), False))
from build_page import render
markup = render()
check("the expression readout shows the sample-resolved archive instrument",
      all(term in markup for term in (model.EXPRESSION_RUN, model.EXPRESSION_INSTRUMENT,
                                     model.EXPERIMENT_METADATA_URL)), True)
check("the expression readout keeps the trim-named run scoped to file labels",
      (f"Only the deposited filenames for {model.EXPRESSION_TRIM_NAMED_RUN} contain <code>read_trim</code>."
       in markup and "The trim coordinates, instrument submodel" in markup), True)
check("the visible expression workflow reaches the sequencing DNB handoff",
      measure(markup)["visible_workflow_routes"][-1]["end"], "library")
check("the open expression repeat declares the inferred Read 1 read boundaries",
      sequencing_end_problems(markup), [])
patent_duplex = model.tagmentation_duplex_reference()
check("the patent-compatible Tn5 transfer strand retains the published library R arm",
      patent_duplex.strands["Transfer strand"].segs[0].top, model.LIBRARY_R)
check.report()
