# Source manifest

Originals reside at `/husky/henriksson/NGS101_papers/sources/3p-seq__10.1038+nature09616`. Re-obtain with `python3 tools/get_sources.py --slugs 3p-seq__10.1038+nature09616`, then run mandatory scraper. No originals checked in.

Selected inspected originals:

- [nature09616_PMC3057491.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3057491.1/PMC3057491.1.xml): AssociatedAMoverview38–42/Methods3P-SeqLibraries84–86;explicitrecipe,notfinalversionequivalence.
- [nature09616_supp_NIHMS249209-supplement-1.doc](https://pmc-oa-opendata.s3.amazonaws.com/PMC3057491.1/NIHMS249209-supplement-1.doc): AssociatedAMsupplementcontentsinventoryonly,noadoptedchemicalclaims.
- [nature09616_41586_2011_BFnature09616_MOESM37_ESM.pdf](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature09616/MediaObjects/41586_2011_BFnature09616_MOESM37_ESM.pdf): Publishedsupplementkeywordinspectionforlibrarychemistryandselectedcaptioncontextonly;fullfigures/datauninspected.

Actual blocked/deferred targets:

- https://bartellab.wi.mit.edu/publication_reprints/Jan_Nature_2011.pdf: Identifiedfinalpublishedfirst-partyPDFstandardretrievalcurl60;notretried/bypassed.
- [Bartel Lab November 2010 3P-Seq protocol](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=2): inspected authors, article DOI, oligo list and steps 5b–6 in the indexed PDF. This is the earlier detailed protocol, distinct from V2. The exact reverse-primer contact and study-specific run details remain open.

ReviewJSONrecordsallactualmanifestURLs/unreadinventory. Noacceptedabsenceorfullversionequivalence.

Original acquisition and predecessor follow-up:

- [August 2010 Guo mRNA-Seq protocol](https://bartellab.wi.mit.edu/protocols/mRNAseq_ribosomeProfiling_protocol.pdf#page=12) —
  §§4.6–4.7 and the oligo list checked. Its sequencing primer is specified
  for its own adapter architecture.
- [SRX029176 experiment XML](https://www.ebi.ac.uk/ena/browser/api/xml/SRX029176) —
  original GSM612875 L2 wild-type sample, linked to GSE24924. The experiment
  layout and spot specification give one 36-base application read on an
  Illumina Genome Analyzer II. The ENA file report maps it to SRR070087.
