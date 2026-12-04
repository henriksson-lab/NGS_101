# Reference retrieval

Run `python3 tools/get_sources.py --slugs sprox-seq__10.1016+j.cell.2026.06.034`
and `python3 tools/scrape_primers.py /husky/henriksson/NGS101_papers/sources/sprox-seq__10.1016+j.cell.2026.06.034`.
Sources remain outside the repository.

- [Published Cell article](https://www.cell.com/cell/fulltext/S0092-8674(26)00754-3)
  and its [ScienceDirect counterpart](https://www.sciencedirect.com/science/article/pii/S0092867426007543).
  Retrieve the version of record and linked chemistry supplement. The
  recorded publisher failure is HTTP 403.
- [Author-hosted October 2025 preprint v1](https://taylab.uchicago.edu/uploads/9/1/8/0/91804060/2025.10.27.684659v1.full.pdf).
  Used to locate version-specific source targets. The published chemistry
  and oligo correspondence remain unverified.
- [D1 RNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9156297)
  and [D1 PLA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9156305).
  These records establish distinct libraries and their reported platforms.
