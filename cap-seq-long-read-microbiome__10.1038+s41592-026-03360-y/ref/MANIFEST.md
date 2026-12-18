# CAP-seq version-of-record sources

Run `python3 tools/get_sources.py --slugs cap-seq-long-read-microbiome__10.1038+s41592-026-03360-y`.
The external bundle is under the matching slug in `$CHEM_DATA/sources/`.
The exact publisher PDF and supplements are registered in `catalogue/extra_sources.tsv`.

| Original | Locator and scope |
|---|---|
| [Nature Methods article](https://www.nature.com/articles/s41592-026-03360-y.pdf) | `s41592-026-03360-y.pdf.txt`. Version of record, 16 December 2026. User-supplied publisher PDF validated in external storage. Methods lines 3104–3171 and 3184–3201 reviewed. |
| [CAP-seq protocol v1](https://doi.org/10.17504/protocols.io.yxmvm8rp6g3p/v1) | `protocolsio_cap-seq-yxmvm8rp6g3p_v1.pdf.txt`. Printed DOI and exported protocol ID 316484 verified. Reviewed steps 31–58, including the rendered MDA recipe on page 9. |
| [Supplementary Information](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03360-y/MediaObjects/41592_2026_3360_MOESM1_ESM.pdf) | `41592_2026_3360_MOESM1_ESM.pdf.txt`. DOI on cover and Notes 1–3 reviewed. |
| [Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03360-y/MediaObjects/41592_2026_3360_MOESM4_ESM.xlsx) | `41592_2026_3360_MOESM4_ESM.xlsx.txt`. `Primers_&_sequences` sheet, lines 1–13. |
| [ABclonal RK20239 manual](https://img.abclonal.com/abclonal-manage/Datasheet/NGS/RK20239.pdf) | `RK20239.pdf.txt`. Revision N16D20v2.5. Component list and rendered Figure 1 (PDF page 6) reviewed for T50 adapter transfer and gap filling. |
| [NGDC project](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA047574) | Registered from the article's Data Availability. No read sampling during this pass. |

The [bioRxiv v3 manifest](biorxiv-v3.md) records the separate historical source bundle.
