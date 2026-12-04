# Source retrieval

Run `python3 tools/get_sources.py --slugs hi-c-original__10.1126+science.1181369`. Originals and conversions stay in `/husky/henriksson/NGS101_papers/sources/hi-c-original__10.1126+science.1181369/`; inspect its MANIFEST.tsv for original URL/version and actual failed requests.

Read: Associated author manuscript PMC2858594, main112–118 and Fig1caption320.

Deferred: Supplementary text and Supplementary Figures linked from PMC2858594, canonical requests returned PMC preparing-download gates.

- [Original Science Supporting Online Material](https://www.aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf),
  pp. 4–6, paired-end library preparation and alignment.
- [Illumina Adapter Sequences #1000000002694 v16](https://aphl.org/docs/default-source/global-health/illumina-adapter-sequences.pdf),
  p. 72, original manufacturer document mirrored by APHL. Cached as
  `illumina-adapter-sequences-v16.pdf` through the repository source
  fetcher, with the original URL and version in the external manifest.
