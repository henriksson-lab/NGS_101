# Sources

No third-party source files are committed. Re-obtain originals with:

```sh
python3 tools/get_sources.py --slugs nice-seq__10.1186+s13059-017-1247-6
python3 tools/scrape_primers.py /husky/henriksson/NGS101_papers/sources/nice-seq__10.1186+s13059-017-1247-6
```

Registered originals include the defining PMC5488340 article and S1–S17 DOCX,
NEB E7370 manual (fetched revision 9.1_1/23, not a historical study oligo assignment),
and original GSE97889 family metadata. The registered current E7370 product page returned
HTTP 403 during this audit. Sources, extracted text and embedded figure derivatives stay
under `$CHEM_DATA`, never in this directory. `catalogue/source_reviews/` records exact
reading locations, independent passes and actual remaining source/link obligations.
# Historical vendor originals

- [NEB E7370 v4.0 (June 2016), §1.2](https://studylib.net/doc/18513683/neb-%23e7370s---new-england-biolabs) gives the recommended adaptor and the separate oligo kits that supply it.
- [NEB E7335 manual (2016), Figure 1 and p. 5](https://manualzz.com/doc/23807359/new-england-biolabs-nebnext-multiplex-oligos-for-illumina...) gives the E7337A sequence and chemistry. These references establish the vendor recommendation and a compatible adaptor, while the study’s purchased oligo set remains unassigned.
