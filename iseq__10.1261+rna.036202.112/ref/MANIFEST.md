# Reference source manifest

Re-obtain using `python3 tools/get_sources.py --slugs iseq__10.1261+rna.036202.112`. Sources stay in the external source root.

- Published main: https://rnajournal.cshlp.org/content/19/2/257.full.html — actual standard publisher HTTP403.
- PMC XML: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3543087/fullTextXML — HTTP500.
- PMC Cloud: https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC3543087. — no usable source returned.

- [Published issue article, PMC3543087](https://pmc.ncbi.nlm.nih.gov/articles/PMC3543087/) — read Preparation of the I-RNA and B-RNA and Library preparation and deep sequencing.
- [Published supplemental material](https://rnajournal.cshlp.org/content/19/2/257/suppl/DC1) — `SuppMaterialREV.pdf` (Supplemental Protocol and tables) and `Supp_Tab3REV.xls`, browser download 2026-12-20; read.
- [Version-of-record PDF](https://rnajournal.cshlp.org/content/19/2/257.full.pdf) — `RNA-2013-Cattenoz-257-70.pdf`, browser download 2026-12-20.
- [Illumina TruSeq Small RNA Sample Preparation Guide 15004197 Rev. A](https://genome.med.harvard.edu/documents/illumina/TruSeq_SmallRNA_SamplePrep_Guide_15004197_A.pdf) — November 2010, Indices A inventory and ligation/RT/PCR instructions.
- [Illumina TruSeq Small RNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm) — RA3, RA5 and indexed primer family.
- [Illumina TruSeq RNA Sample Preparation Guide 15008136 Rev. A](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq_rna_sampleprep_guide_15008136_a.pdf) — November 2010, the guide linked from Illumina’s FC-122-1001 support record. Checked the LT workflow and indexed adapter inventory.
