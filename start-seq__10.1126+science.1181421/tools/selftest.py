#!/usr/bin/env python3
"""Original library-order and nonphysical-fate regression checks."""
import gzip
import re
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from storage import data_root
import chem as M
from checks import Check, Source, have
c=Check()
root=data_root()/"sources"/H.parent.name
g=M.protocol_graph()
source_order=("5' polyphosphatase","5' terminator exonuclease","3' small RNA linker","purification on a gel",
              "alkaline phosphatase","tobacco acid pyrophosphatase","5' small RNA linker","reverse transcription","library amplification")
model_order=('treat_polyphosphate','digest_uncapped','ligate3','purify_linked3','dephosphorylate','decap','ligate5','reverse_transcribe','library_pcr')
for prefix,accession in (('five','GSM463298'),('three','GSM463299')):
    c(accession+' labels the selected untreated library input',
      accession in g.materials[prefix+'_nuclear_rna'].source and
      'untreated' in g.materials[prefix+'_nuclear_rna'].label)
    sample_path = root / ('geo-' + accession + '-self-full.txt')
    family_paths = (root / 'GSE18643_family.soft', root / 'GSE18643_family.soft.gz')
    source_path = sample_path if sample_path.is_file() else next(
        (path for path in family_paths if path.is_file()), sample_path)
    source=Source(source_path,'Original GEO sample or GSE18643 family SOFT record')
    if have(c,source,label=accession+' original extraction method'):
        if source.path.suffix == '.gz':
            with gzip.open(source.path, 'rt') as archive:
                text = archive.read()
        else:
            text = source.path.read_text()
        if source.path != sample_path:
            match = re.search(
                rf'^\^SAMPLE = {accession}\r?\n(.*?)(?=^\^|\Z)', text, re.M | re.S)
            if match is None:
                raise ValueError(f'{accession} not found in {source.path.name}')
            text = match[1]
        protocol=next(x.split(' = ',1)[1] for x in text.splitlines() if x.startswith('!Sample_extract_protocol_ch1'))
        positions=[protocol.index(token) for token in source_order]
        c(accession+' original enzyme/linker/gel order',positions,sorted(positions))
        ids=list(g.steps)
        positions=[ids.index(prefix+'_'+name) for name in model_order]
        c(accession+' model retains all source processing stages in order',positions,sorted(positions))
        c(accession+' original RNA interval retained',f'{M.RNA_RANGE[0]}-{M.RNA_RANGE[1]}nt' in protocol)
        processing=next(x for x in text.splitlines() if x.startswith('!Sample_data_processing'))
        c(accession+' 26 nt is explicitly a trimming rule','trimmed to 26nt' in processing)
        c(accession+' does not turn trimmed 26 nt into acquired cycle count',M.READ_LENGTHS.get('Read 1') is None)
    preparation=prefix+'_cap_enriched'
    c(accession+' nuclease digestion leaves one preparation',g.steps[prefix+'_digest_uncapped'].outputs,(preparation,))
    c(accession+' linker ligation receives the same preparation',g.steps[prefix+'_ligate3'].inputs[0].material,preparation)
c.report()
