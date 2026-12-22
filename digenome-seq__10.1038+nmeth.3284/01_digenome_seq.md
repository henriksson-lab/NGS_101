# Digenome-seq — research notes

Kim et al., *Nature Methods* (2015), [10.1038/nmeth.3284](https://doi.org/10.1038/nmeth.3284).

## Source scope and version boundary

This capped migration read two originals: the defining2015 published supplement
`41592_2015_BFnmeth3284_MOESM426_ESM.pdf` (identity, contents, supplementary figure
legends and Supplementary Note1 instrument scope), and the authors’2016 multiplex
Digenome-seq companion article, [10.1101/gr.199588.115](https://doi.org/10.1101/gr.199588.115),
PMC4772022 Discussion114 and Methods132–136. The defining2015 main Methods were
not inspected. No complete source audit or publication-absence conclusion follows.
Mandatory bundle-scraper hits were reviewed; targeted-validation primers in the
supplement do not establish whole-genome-library adapters or index geometry.

🟢 The2016 source describes RNaseA50µg/ml followed by DNeasy repurification,
Covaris400–500bp fragmentation,1µg DNA ligated with adapters using a TruSeq DNA
library prep kit, and HiSeqXTen WGS at30–40×depth. Its Discussion explicitly says
no PCR amplification precedes WGS. These are qualified as2016 companion-method
statements, not proof of the original2015 catalogue member or run recipe.
Supplementary Note1’s HiSeqX10 statement concerns knockout-clone WGS and is not
silently reassigned to the cleaved-genome samples.

## Source-owned model

The local native graph represents cell-free Cas9 cleavage, RNase/repurification,
unenriched fragmentation and a source-limited WGS finishing boundary. Independent
Cas9/shear and random-shear fragment classes occupy separate Scene rows.
`batch_ngs.truseq_library`, `protocol_model.da_tailed` and the unused legacy
workflow are removed.

The former explicit end-repair, size-selection, dA-tail and cohesive ligation
choices were generic kit assumptions. They now remain unresolved inside the named
library-finishing boundary, rather than assigning uninspected source chemistry.
The final construct has variable insert and unknown physical adapter/index ends;
no six-base index, single/dual-index format, dA junction, canonical arm or acquired
read mask is added. The2016 no-PCR statement remains explicit without choosing a
PCR-Free catalogue product. This corrects unsupported molecular exactness rather
than establishing that the sources omit these details.

## Deferred evidence

The original2015 main Methods, exact historical kit member and physical adapter
ends, detailed library processing, index architecture/member/width and acquired
run cycles remain deferred. Previously consulted2017 PCR-Free and2025 adapter
vendor references are historical candidate family sources; they are not used to
supply study-specific defaults in this migration. The2021 detailed protocol and
its applicability/version identity were not investigated. No new retrieval or
reference chase was performed.

## Defining 2015 sequencing-library follow-up

The published 2015 PDF includes the original Online Methods, “Whole-genome and digenome sequencing.” It describes Covaris fragmentation of 1 µg DNA, polishing to blunt ends with End Repair Mix, adapter ligation, and HiSeq X Ten WGS at Macrogen. These are the original library stages now used in the model. The paper's separate targeted-validation amplicons do not supply WGS library oligos. [Published 2015 PDF, Online Methods](https://cast.cau.edu.cn/Upload/PDFs/digenome-seq_%20genome-wide%20profiling%20of%20crisPr-cas9%20-20150327.pdf#page=8)

The same Methods prints Isaac clipping strings `AGATCGGAAGAGC*` and `GCTCTTCCGATCT`. The relevant citation is Raczy et al. for the aligner. Illumina's Isaac documentation identifies the motifs as standard adapter clipping parameters and uses the asterisk as syntax. They are computational parameters. Separately, Illumina's methods collection names the TruSeq library family for the original Digenome-seq paper, and the vendor's TruSeq adapter sequences contain the shared 12-base stem. Together these sources support showing the stem as a bounded inference in the ligation product. The substrate polish is documented as blunt, but the exact historical ligating ends and any intervening end conditioning remain open. No full reagent order, specific index format, index member or acquired run mask is assigned. [Raczy et al.](https://doi.org/10.1093/bioinformatics/btt314) · [Isaac adapter clipping documentation](https://github.com/Illumina/isaac2/blob/master/src/markdown/manual.md) · [Illumina Digenome-seq methods entry](https://support.illumina.com/content/dam/illumina-marketing/documents/products/research_reviews/dna-sequencing-methods-review-web.pdf#page=18) · [Illumina adapter sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm)

The 2016 companion's no-PCR statement remains evidence for that version. It is not applied as a categorical original 2015 claim. The 2021 protocol supplement in the local archive does not resolve 2015 kit selection. No public sequencing reads were examined.


## Vendor comparison for the WGS adapter contact

The TruSeq DNA PCR-Free workflow guide, document 1000000039279-00,
“Adenylate 3′ Ends,” states that opposed 3′ dA tails are added to the
blunt polished fragments and pair with a complementary adapter 3′ dT.
The WGS diagram includes that vendor contact as a reference. The 2015
study’s Online Methods establish blunt polishing and adapter ligation,
and the vendor methods collection assigns the TruSeq family. The
historical kit member and native junction remain unresolved.
[Illumina TruSeq DNA PCR-Free workflow guide](https://emea.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseq-dna-pcr-free-workflow/truseq-dna-pcr-free-workflow-reference-1000000039279-00.pdf)

## HiSeq library and the cited MiSeq deposit

The archived eight-page version of record places the cited accession
SRX743626 at the end of the Online Methods section on targeted deep
sequencing. The next section describes adapter ligation and HiSeq X Ten
sequencing at Macrogen. ENA identifies SRX743626 as paired genomic PCR
amplicons on MiSeq. All three ENA run rows in its study, SRP049277,
belong to that experiment. The public accession therefore supports the
validation preparation. The depicted HiSeq library still needs an
exact run or a study-specific reagent record for its occupied primer
sites, physical adapter termini and acquisition cycles.
[Published Online Methods](https://cast.cau.edu.cn/Upload/PDFs/digenome-seq_%20genome-wide%20profiling%20of%20crisPr-cas9%20-20150327.pdf#page=8)
· [ENA experiment](https://www.ebi.ac.uk/ena/browser/api/xml/SRX743626?download=false)
· [ENA study run report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP049277&result=read_run&fields=run_accession,experiment_accession,library_strategy,library_layout,instrument_model&format=tsv)

## Inferred TruSeq library route (2026-12-20)

Following the 2026-12-20 decision that standard Illumina chemistry may be
drawn inferred with the study's kit named, the schematic now completes the
WGS library from vendor documents. 🟢 The 2015 Methods report blunt polishing
with End Repair Mix and adapter ligation. 🟢 Illumina's methods collection
assigns the paper to the TruSeq family, and the 2016 companion (PMC4772022,
Methods) names a TruSeq DNA library prep kit and states that no PCR precedes
WGS. 🟡 The diagram therefore adds the TruSeq dA-tailing step (document
1000000039279-00, Adenylate 3′ Ends) and ligates a TruSeq single-index
Y adapter: universal adapter
`5′ AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T` and
indexed adapter `5′ P-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC[i7]ATCTCGTATGCCGTCTTCTGCTTG`
(document 1000000002694 v22, TruSeq Single Indexes). Each ligated strand
then runs from P5 to the P7 complement, so the library termini are
established without a PCR step. The TruSeq Read 1, Index 1 and Read 2
sites are computed on this construct.

🔴 Still open: the study's kit member (LT single index or HT dual index;
an HT adapter adds an i5 index between P5 and the Read 1 arm without
changing either terminus), the index bases, any post-ligation PCR or bead
cleanup in the 2015 preparation, and the acquired read and index cycles.
The inferred interval agrees with the Isaac clipping motifs printed in the
2015 Methods, which are computational parameters rather than read evidence.

## Unresolved-primer round (20 December 2026)

The remaining prose limit concerns the study's TruSeq adapter member and index. Re-checked:
2015 Online Methods (version of record, `.pdf.txt` lines 1281–1295: Covaris, polishing,
adapter ligation, HiSeq X Ten at Macrogen), the 2016 Genome Research companion (PMC4772022
JATS line 136: "ligated with adaptors using TruSeq DNA library prep kit … HiSeq X Ten") and
ENA SRP049277 (only MiSeq amplicon runs; the WGS reads are not in that project). 🔴 Neither
paper names the TruSeq adapter index, the index width, an i5 index or the HiSeq X Ten read
lengths, and no WGS run is linked from the sources to sample. The page keeps the inferred
TruSeq LT single-index layout with a placeholder six-base window and now says exactly which
values the papers do not report.
