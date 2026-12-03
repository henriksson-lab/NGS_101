# Sources

Run `python3 tools/get_sources.py --doi 10.7554/eLife.63632` for the original
article, supplements, linked bench protocol and vendor guides. Additional routes
are maintained in `catalogue/extra_sources.tsv`, including CG000338 Rev A,
CG000373 Rev A and the author protocols.io protocol.

Downloads and extracted text remain under `$CHEM_DATA/sources/`, not here.
The source-review ledger records exact locations, independent readings and
unresolved linked-source work. The oligo scraper is a reading aid; its output is
not publication evidence or page content.

The catalog-linked PN-2000094 and TT Set A drawings are in CG000317 Rev B p. 70.
The [original Rev B PDF](https://assets.ctfassets.net/an68im79xiti/1W6c5yj7FAiBQdOKabc6sc/06e962ecdff018fb20b6979859cf1f5e/CG000317_ChromiumNextGEMSingleCell3-v3.1_CellSurfaceProtein_RevB.pdf)
is fetched by the Prox-seq entry in `catalogue/extra_sources.tsv`. Its cached
copy under that protocol supplies the optional transcription guard.
