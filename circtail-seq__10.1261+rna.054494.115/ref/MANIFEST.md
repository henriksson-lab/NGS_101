# Source retrieval

Run `python3 tools/get_sources.py --slugs circtail-seq__10.1261+rna.054494.115`. Originals and extracted twins live under `/husky/henriksson/NGS101_papers/sources/circtail-seq__10.1261+rna.054494.115/`, outside the checkout.

- rna.054494.115_PMC4748824.xml — Published main PMC4748824; inspected Results60–78; Methods150–160: circularRNA/RT/PCR/recovery/QC/pooling/readout, optimization branch distinction.
- rna.054494.115_supp_supp_054494.115_SuppMaterial.pdf — Published supplementary material; inspected Whole SupplementaryMethod steps1–12 and TableS1, originalp2 rendered; normal/bold/case/NNwidths verified; FigS1 not read.

- Riley et al. 2014, DOI 10.1007/978-1-4939-1242-1_16, archived author manuscript
  PMC4265583. Recover with `python3 tools/get_sources.py --doi 10.1007/978-1-4939-1242-1_16`.
  Inspect §3.4 steps 5–7 in the JATS text, in the DOI-specific source directory.

Source checklist and cap are recorded in `catalogue/source_reviews/circtail-seq__10.1261+rna.054494.115.json`. Filenames alone are not provenance.
