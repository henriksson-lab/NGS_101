#!/usr/bin/env python3
"""Check local stLFR source choices against the original order workbook."""
from pathlib import Path
import csv
import sys
from xml.etree import ElementTree
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'lib'))
from storage import data_root
import stlfr_chem as model
from chemdraw import revcomp
import chem
from build_page import render
from checks import Check, Source, have
from readout_order import early_output_views

check = Check()
data = data_root()
source = Source(data / 'sources' / HERE.parent.name / '324392_324392-2.xlsx.txt',
                'Original Supplement_0.xlsx, Cheng2018 doi:10.1038/protex.2018.116; recovered protocols.io attachment7 and bioRxiv324392 supplement2')
if have(check, source, label='Original stLFR order workbook'):
    sheets = {}
    for line in source.path.read_text().splitlines():
        if line.startswith('## sheet '):
            sheet = line.removeprefix('## sheet ')
            sheets[sheet] = []
        else:
            sheets[sheet].append([field.strip() for field in line.split('\t')])
    common = {}
    scope = 'common'
    for row in sheets['Common adapter sequences']:
        if row[0].startswith('For '):
            scope = row[0]
        elif len(row) > 1:
            common[scope, row[0]] = row[1]
    pairs = [('common', 'BeadCommonT', '/52-Bio/' + model.BEAD_COMMON_T),
             ('common', 'Bridge', model.BRIDGE_RNA),
             ('For BGISEQ-500', 'Transposon1T', '/5Phos/' + model.TRANSPOSON_1_T),
             ('For BGISEQ-500', 'TransposonB', '/5Phos/' + model.TRANSPOSON_B),
             ('For BGISEQ-500', 'PCR1', model.PCR1),
             ('For BGISEQ-500', 'PCR2', model.PCR2),
             ('For BGISEQ-500', 'BGI R2 Seq Primer', model.BGI_R2),
             ('For BGISEQ-500', 'BGI stLFR Barcode seq Primer', model.BGI_BARCODE),
             ('For BGISEQ-500', 'BGI MDA Primer 1', model.BGI_MDA1),
             ('For BGISEQ-500', 'BGI MDA Primer 2', model.BGI_MDA2),
             ("For 3' Branch Ligation", 'R1 Seq Primer Gap', model.R1_GAP),
             ("For 3' Branch Ligation", 'BranchT', '/5Phos/' + model.BRANCH_T),
             ("For 3' Branch Ligation", 'BranchB', model.BRANCH_B + "/3'dd/G"),
             ('For Gap Ligation', 'PCR2', model.ILLUMINA_PCR2)]
    check('selected common/branch oligos retain original ends and platform-specific primers',
          [(scope, name, sequence) for scope, name, sequence in pairs],
          [(scope, name, common[scope, name]) for scope, name, _ in pairs])
    for number, prefix, suffix in ((1, 'CTCTGG', 'TCTGCG'), (2, '', ''),
                                    (3, 'CCTTCC', 'TAGCATGGACTATGG')):
        rows = [r for r in sheets[f'Barcode{number} Top'] if len(r) == 4 and r[0] != 'Name']
        check(f'barcode set{number}: complete source members fit declared ten-base architecture',
              len(rows) == 1536 and all(len(r[2]) == 10 and r[1] == '/5Phos/' + prefix + r[2] + suffix for r in rows))
graph = chem.protocol_graph()
amplicon = graph.materials["amplified"].state
view = chem.dnb_reference(amplicon, show_contacts=True)
check("The candidate repeat carries the full 39-base Read 2 contact",
      view.strands["read 2"].segs[0].top, model.BGI_R2)
insert = amplicon.segments[-2]
circle = graph.materials["native_circle"]
check("The closed view keeps the retained PCR insert and an unresolved seam",
      (insert in circle.chemical_state.segments, circle.chemical_state.segments[0].placeholder),
      (True, True))
check("The co-barcode primer’s represented match is its terminal 23 bases",
      view.strands["co-barcode primer"].segs[-1].top, model.BGI_BARCODE[-23:])
check("The two workbook MDA primers face the PCR1-side strand",
      [revcomp(primer) in amplicon.top() for primer in (model.BGI_MDA1, model.BGI_MDA2)],
      [True, True])
check("The branch Read 1 Gap oligo remains incompatible with a bare end-to-end circle",
      chem.gap_read1_matches_direct_closure(amplicon), False)
page = render()
check("The sequenced repeat follows the open and folded production diagrams",
      early_output_views(page), ())
check("PCR cleanup is visible before the representative circle",
      page.index("Recover the amplified library by bead cleanup before circularization")
      < page.index('id="sequencing-readout"'), True)
check("Original step 81 routes the gel aliquot away from the bead-cleanup input",
      (graph.steps["pcr_gel_allocation"].outputs,
       graph.steps["pcr_cleanup"].inputs[0].material),
      (("pcr_gel_sample", "pcr_for_cleanup"), "pcr_for_cleanup"))
check("The open route depicts the reported single-strand circle before rolling-circle copying",
      page.index('data-chem-ligation-seam="true"')
      < page.index("Generate DNA nanoballs by rolling-circle replication"), True)
check("The published cycle total remains open despite a matching comparator total",
      all(text in page for text in ("Wang et al. report two 100-base genomic reads and 254 total cycles",
                                    "42 barcode cycles and 10 dual-barcode cycles",
                                    "exact allocation of the remaining cycles are open.")), True)
check("Readout reports both split-upload run sources without assigning per-mate cycles",
      (tuple(row.cycles for row in chem.READ_SPECS),
       all(f'{chem.ENA_XML_ENDPOINT}{accession}"' in page for _, accession in chem.ARCHIVE_RUNS)),
      (("Unassigned", "Unassigned"), True))
bundle = data / 'sources' / HERE.parent.name
co_deposit = Source(bundle / "cnsa-CNP0000066-experiment-metadata.tsv", chem.CNSA_EXPERIMENT_TABLE)
ena_sources = [Source(bundle / f"ena_{run}_original.xml", chem.ENA_XML_ENDPOINT + run)
               for run in chem.CNSA_RUNS]
if have(check, co_deposit, *ena_sources):
    with co_deposit.path.open(newline="") as stream:
        rows = {row["run_accession"]: row for row in csv.DictReader(stream, delimiter="	")}
    for (ena_run, cnsa_run), ena in zip(chem.CNSA_RUNS.items(), ena_sources):
        row = rows[cnsa_run]
        files = [(Path(item.get("filename")).name, item.get("checksum"))
                 for item in ElementTree.parse(ena.path).findall(".//FILE")]
        check(f"{ena_run} and {cnsa_run} identify the same submitted BGISEQ-500 pair",
              (row["instrument_model"], row["library_layout"], row["file3_name"], files),
              ("BGISEQ-500", "paired", "", [(row["file_name"], row["file_md5"]),
                                           (row["file2_name"], row["file2_md5"])]))
check("The candidate repeat retains explicit unresolved seam regions",
      [part.placeholder for part in view.strands["repeat"].segs][::len(view.strands["repeat"].segs) - 1],
      [True, True])
check.report()
