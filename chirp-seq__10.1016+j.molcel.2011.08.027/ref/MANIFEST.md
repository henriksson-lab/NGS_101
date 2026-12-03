# Source manifest

Originals live outside the checkout at `/husky/henriksson/NGS101_papers/sources/chirp-seq__10.1016+j.molcel.2011.08.027`. Re-obtain using `python3 tools/get_sources.py --slugs chirp-seq__10.1016+j.molcel.2011.08.027`, then run `tools/scrape_primers.py` on that directory.

Inspected originals:

- [j.molcel.2011.08.027_PMC3249421.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3249421.1/PMC3249421.1.xml): Associated accepted manuscript, Methods86–124/overview; selected comparison only, subsequently obtained final PDF controls.
- [source_pdf_87b24b6fe07e40b97170.pdf](https://qulab.ustc.edu.cn/wp-content/uploads/2017/06/Genomic-Maps-of-Long-Noncoding-RNA-Occupancy-Reveal-Principles-of-RNA-Chromatin-Interactions.pdf): Published Molecular Cell44,667–678,18 November2011; rendered originalp1 title/DOI/date checked; Methods text1143–1275, probe design1148–1165, DNAelution1251–1263/library1271–1275.

- [Illumina Sample Preparation for ChIP, v1.0](https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/illumina-chip-seq-protocol-v1_pb_041007.pdf), introduction and section 4, pp. 1 and 5. Directly matches the historical kit part number and identifies primers 1.1 and 2.1 used for 15-cycle pre-gel enrichment. The sample record governs the route shown.
- [Illumina Adapter Sequences, document 1000000002694 v00](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf), p. 29, *Oligonucleotide Sequences for Genomic DNA*. Source for the kit primer bodies.
- [Johnson et al. 2007](https://www.bx.psu.edu/~ross/ComparGeno/WoldMyersGenomeWideChIPseq_Science2007.pdf), pp. 1498–1499, *ChIPSeq approach* and Fig. 1. The article points to standard Solexa/Illumina sample preparation and its supplemental methods.

Deferred/blocked targets:

- https://pmc.ncbi.nlm.nih.gov/articles/instance/3249421/bin/NIHMS340672-supplement-01.pdf: Actual supplement gated by existing PMC host cooldown; probe sequence TableS4 applicability uninspected.
- [Johnson et al. 2007 supplementary methods](https://authors.library.caltech.edu/records/d8xmw-t7s79/files/Johnson-SOM.revision1.pdf?download=1). Caltech identifies the file but retrieval through the available browser returned inaccessible. Native adapter assembly and remaining details stay open. No sequencing reads inspected.

The source-review JSON records actual manifest URLs and availability. This is a capped selected-source reading, not full publication review or confirmed absence.
