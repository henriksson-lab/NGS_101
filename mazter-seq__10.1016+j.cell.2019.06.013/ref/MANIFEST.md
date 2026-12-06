# MAZTER-seq source retrieval

Originals and extracted text live only under `$CHEM_DATA/sources/mazter-seq__10.1016+j.cell.2019.06.013/` (default external source store).

```sh
python3 tools/get_sources.py --slugs mazter-seq__10.1016+j.cell.2019.06.013
python3 tools/scrape_primers.py /husky/henriksson/NGS101_papers/sources/mazter-seq__10.1016+j.cell.2019.06.013/
```

The institutional publisher PDF and Elsevier publisher workbook are declared in `catalogue/extra_sources.tsv`. The library orders cited as Table S7 in the Methods appear in the `TableS6` worksheet of the mmc7 attachment. See the protocol note for inspected sections and the numbering discrepancy. The source store manifest records the failed publisher index and DOI attachment requests. [Publisher workbook](https://ars.els-cdn.com/content/image/1-s2.0-S0092867419306762-mmc7.xlsx)

- [NEB M0437M product reference](https://www.neb.com/en-us/products/m0437-t4-rna-ligase-1-ssrna-ligase-high-concentration), Product Information and Application Features. Confirms the reaction requirements for the exact catalyst named in the published Methods. The source supplies no study adapter order.
