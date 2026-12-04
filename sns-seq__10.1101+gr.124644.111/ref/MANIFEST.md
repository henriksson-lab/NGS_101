# SNS-seq source manifest

Re-obtain with `CHEM_DATA=/husky/henriksson/NGS101_papers python3 tools/get_sources.py --slugs sns-seq__10.1101+gr.124644.111`. Originals/texttwins and URL/checksum/failure manifest remain externally at `/husky/henriksson/NGS101_papers/sources/sns-seq__10.1101+gr.124644.111/`. Do not copy originals into checkout.

- `gr.124644.111_PMC3205567.html.txt`: read; Published PMC fullarticle; Resultsinitialoverview and Methods1364–1380 Nascentstrandabundanceassay. NativeRNA-primer/lambdaexonuclease enrichment, duplexconversion andGAII acquisition. HTML original cached after XMLrouteHTTP500; no sourceversion substitution.
- `https://doi.org/10.1101/gr.124644.111`: unavailable; Main footnotes1411–1413 citeSupplementalMethods/Table1 andDataAnalysis at publisheroriginal. Exact supplementalfile identity not recovered by standardfetcher; publisherweb request returned403. Chemistry-relevant supplement remains unresolved, not confirmed absent.

Precise deferred source/kit identities and source-version limits are recorded in the research note.

- [Wang et al. (2004), DOI 10.1128/MCB.24.8.3373-3386.2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC381644/).
  Published HTML verified through the repository DOI fetcher and stored in
  the DOI-specific source directory. Inspect “Replication initiation
  analyses,” extracted lines 1139–1141. The source delegates the underlying
  extraction to its reference 4, which remains deferred.
