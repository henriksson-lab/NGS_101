#!/usr/bin/env python3
"""Published TSA library/run numerals without inferring an acquisition mask."""
import re
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
import chem as M
from storage import data_root
from checks import Check,Source,have
c=Check()
s=Source(data_root()/'sources'/H.parent.name/'jcb.201807108_PMC6219710.xml.txt','Chen2018 published Methods library preparation')
if have(c,s,label='TSA published library methods'):
 text=s.path.read_text();m=re.search(r'indexed adaptors with (\d+)-nt barcodes',text)
 c('physical adapter-barcode width',int(m.group(1)) if m else None,M.INDEX_LENGTH)
 m=re.search(r'sequenced for (\d+) cycles',text)
 c('reported sequencing cycles',int(m.group(1)) if m else None,M.REPORTED_CYCLES)
 m=re.search(r'million (\d+)-nt reads',text)
 c('reported output-read length',int(m.group(1)) if m else None,M.REPORTED_READ_NT)
graph = M.protocol_graph()
c('Sequencing consumes the pooled retained material', tuple(graph.sequencing), ('hiseq_library',))
c('HiSeq submission uses the pooled library', graph.steps['submit_hiseq'].inputs[0].material, 'pooled_library')
c('Library pool receives both retained stocks', tuple(port.material for port in graph.steps['library_pool'].inputs),
  ('input_for_pool', 'pulldown_for_pool'))
for lane in ('input', 'pulldown'):
    tailed = graph.materials[lane + '_tailed'].state.strands['top'].segs[0]
    recovered = graph.materials[lane + '_ligation_eluate'].state
    c(f'{lane} recovered ligation retains the source duplex interior',
      tailed in recovered.strands['ligated top'].segs, True)
    copied = graph.materials[lane + '_clean_library'].state
    top = ''.join(seg.top for seg in copied)
    insert_end = top.index(tailed.top) + len(tailed.top)
    c(f'{lane} archived Read 1 read-through follows the insert in the inferred TruSeq library',
      top[insert_end:insert_end + len(M.OBSERVED_READ_INTERVAL)], M.OBSERVED_READ_INTERVAL)
for layout in M.SON_ARCHIVE_RUNS:
    archive = Source(s.path.parent / f'sra-{layout.accession}-full.xml', 'Official NCBI run XML')
    if have(c, archive, label=f'{layout.accession} archive'):
        record = ET.parse(archive.path)
        stats = record.findall(f".//RUN[@accession='{layout.accession}']/Statistics/Read")
        c(f'{layout.accession} stores one fixed 100-base read on HiSeq 2000',
          (record.findtext('.//INSTRUMENT_MODEL'),
           [(field.get('average'), field.get('stdev')) for field in stats]),
          ('Illumina HiSeq 2000', [('100', '0')]))
c.report()
