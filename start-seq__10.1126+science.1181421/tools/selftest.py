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
        c(accession+' does not turn trimmed 26 nt into acquired cycle count',g.sequencing[prefix+'_loaded_library'].read_lengths.get('Read 1') is None)
    preparation=prefix+'_cap_enriched'
    c(accession+' nuclease digestion leaves one preparation',g.steps[prefix+'_digest_uncapped'].outputs,(preparation,))
    c(accession+' linker ligation receives the same preparation',g.steps[prefix+'_ligate3'].inputs[0].material,preparation)
plan = g.sequencing["five_loaded_library"]
inserts = M.role("RNA-derived insert")
_, _, v1 = M.standard_copying((M.STANDARD_LINKER_5, inserts, M.LINKER_V1))
_, _, v15 = M.standard_copying((M.STANDARD_LINKER_5, inserts, M.LINKER_V15))
left_end, right_end = M.PCR2.top(), M.sp.revcomp(M.PCR1.top())
c("Both compatible products retain the fixed PCR2 and PCR1 ends",
  tuple((product.template.top().startswith(left_end), product.template.top().endswith(right_end))
        for product in (v1, v15)), ((True, True), (True, True)))
c("The v1.5 linker contributes only the three extra junction bases",
  v15.template.top(), v1.template.top().removesuffix(right_end) + "ATC" + right_end)
c("Both standard read entries start immediately at the RNA-derived insert",
  tuple(M.sp.locate(product.template, plan.primers[0]).reads_from for product in (v1, v15)),
  ("5′ / 5′ / RNA-derived insert''", "5′ / 5′ / RNA-derived insert''"))
c("The measured 5′ library uses the product retained after PCR and recovery",
  plan.library is g.materials["five_library"].state
  and plan.library is g.materials["five_library_recovered"].state, True)
left, right = M.reciprocal_linkers(M.LINKER_V1)
_, gx1, gx2 = M.reciprocal_copying((left, inserts, right))
custom = g.sequencing["three_loaded_library"]
c("The reciprocal product carries the same outer PCR ends",
  (custom.library.top().startswith(left_end), custom.library.top().endswith(right_end)),
  (True, True))
c("The inferred reciprocal Read 1 entry starts at the copied RNA-derived insert",
  "RNA-derived insert" in M.sp.locate(gx2.product(), custom.primers[0]).reads_from, True)
c("Both sequencing materials retain the 90–190-bp gel-selected PCR product",
  tuple(g.sequencing[prefix+"_loaded_library"].library is g.materials[prefix+"_library_recovered"].state
        for prefix in ("five", "three")), (True, True))
c.report()
