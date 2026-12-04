# Source retrieval

Run `python3 tools/get_sources.py --slugs multiplexed-ht-selex__10.1101+gr.100552.109`. Originals/texttwins remain under the external source store,with canonical URLs and version identity in MANIFEST.tsv.

- Unavailable: https://genome.cshlp.org/content/20/6/861.full.pdf — Defining published HT-SELEX PDF identified by primary publisher index; why: Standard DOI/PMC routes failed;verify exact returned published original within cap;no challenge bypass.; HTTP 403
- Unavailable: https://doi.org/10.1101/gr.100552.109 — journal article; no open full text found (publisher page only)
- Unavailable: https://pmc.ncbi.nlm.nih.gov/articles/PMC2877582/ — PMC article page: full text; host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after reCAPTCHA challenge page (5.7 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (5.7 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (5.9 h left; not requested) (5.5 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested)
- Unavailable: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2877582/fullTextXML — full-text JATS XML (Europe PMC); HTTP 500

See [source scope and pending originals](../01_chem.md).

- [University of Turin copy of the publisher version](https://cmb.i-learn.unito.it/pluginfile.php/13370/mod_folder/content/0/Biblio_htSELEX_GenomeRes2010.pdf?forcedownload=1) — journal pages 861–873 and printed DOI verified. External file `unito_Biblio_htSELEX_GenomeRes2010.pdf`.
- [Publisher Supplemental Table S3 landing page](https://genome.cshlp.org/content/suppl/2010/04/01/gr.100552.109.DC1) — redirected to login. Native ligand and primer sequences remain open.
