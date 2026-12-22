#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import chem
from chemdraw import revcomp
from checks import Check,Source,have
from storage import sources_root
c=Check()
graph = chem.protocol_graph()
src=Source(sources_root()/HERE.parent.name/'s41592-019-0570-0_supp_NIHMS1537259-supplement-2.pdf.txt','published Supplementary Protocol C')
if have(c,src,label='published typical sequencing run'):
    text=''.join(src.path.read_text().split()).lower()
    c('selected source SR read length','sr'+str(chem.READ_LENGTHS['Read 1'])+'bpsequencing' in text,True)
manual = Source(sources_root() / HERE.parent.name / "source_pdf_152c651f9711fa747915.pdf.txt",
                "NEB Multiplex Oligos Index Primer Sets 1–4, v8.0")
if have(c, manual, label="Set 4 Index 37 primer order and read"):
    text = "".join(manual.path.read_text().split()).replace("-s-", "")
    reverse = chem.INDEX_REVERSE.top()
    c("Set 4 manual pairs the ordered primer with the expected read",
      reverse + "-3´" + chem.SAMPLE_INDEX in text, True)
sample = Source(sources_root() / HERE.parent.name / "geo_GSM4024125_sample.soft",
                "GEO GSM4024125 selected directional RNA sample")
if have(c, sample, label="selected sample index"):
    text = sample.path.read_text()
    c("GEO sample reports the same barcode", f"Barcodes used were: {chem.SAMPLE_INDEX}" in text, True)
c("ordered index and reported barcode orientations", revcomp(chem.INDEX_WORD), chem.SAMPLE_INDEX)
finished_pcr = graph.materials["kit_indexed"].state.top()
loaded = graph.materials["loaded_library"].state.top()
c("PCR product supplies library through cleanup and loading", loaded, finished_pcr)
c("P5 outer end comes from universal primer", loaded.startswith(chem.INDEX_FORWARD.top()), True)
c("P7 outer end and i7 come from indexed primer", loaded.endswith(revcomp(chem.INDEX_REVERSE.top())), True)
c.report()
