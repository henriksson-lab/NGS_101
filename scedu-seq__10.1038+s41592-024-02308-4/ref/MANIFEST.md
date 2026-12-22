# Source manifest

Originals remain outside the checkout. Re-obtain using `python3 tools/get_sources.py --slugs scedu-seq__10.1038+s41592-024-02308-4`; the standard tool validates originals and writes their text twins under the configured source archive. The mandatory primer scraper was run on each complete fetched bundle. Scraper hits are pointers, not evidence.

- https://pmc-oa-opendata.s3.amazonaws.com/PMC11239516.1/PMC11239516.1.xml — Published main54/150–188; single-pulse route, click/sort/digest/release/IVT/RT/PCR/read wording.
- https://pmc-oa-opendata.s3.amazonaws.com/PMC11239516.1/41592_2024_2308_MOESM1_ESM.pdf — Administrative reporting-summary identity/opening; not a chemistry recipe.
- https://pmc-oa-opendata.s3.amazonaws.com/PMC11239516.1/41592_2024_2308_MOESM2_ESM.pdf — Administrative peer-review header opened by glob and immediately counted; no chemistry adopted.

- https://pmc-oa-opendata.s3.amazonaws.com/PMC11239516.1/41592_2024_2308_MOESM4_ESM.xlsx — Supplementary Table 2, 384 forked adapter orders.
- https://pmc-oa-opendata.s3.amazonaws.com/PMC11239516.1/41592_2024_2308_MOESM5_ESM.xlsx — Supplementary Table 3, RP1 and RPI orders.
- https://doi.org/10.1038/s41588-022-01260-3 — cited sortChIC adapter original (ref. 15); `python3 tools/get_sources.py --doi 10.1038/s41588-022-01260-3` (PMC9925381 and Supplementary Note).
- https://assets.thermofisher.com/TFS-Assets/LSG/manuals/mp10338.pdf — Click-iT EdU Imaging Kits manual MP10338 (revised 29 July 2011). Saved by hand into the source directory with a MANIFEST.tsv row; not yet declared in catalogue/extra_sources.tsv.
- https://documents.thermofisher.com/TFS-Assets/LSG/manuals/dynabeads_myone_savC1_man.pdf — Dynabeads MyOne Streptavidin C1 MAN0008450 Rev. B.0 (also fetched for split-seq).
- https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR210/088/SRR21016688/ — matched reads; only the first 10,000 pairs were sampled, stored outside the checkout under $CHEM_DATA/reads/.

No accepted missing-information claim.
