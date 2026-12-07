# FAIRE-seq

Giresi and Lieb (2009), Isolation of active regulatory elements from eukaryotic chromatin using FAIRE (Formaldehyde Assisted Isolation of Regulatory Elements). DOI: https://doi.org/10.1016/j.ymeth.2009.03.003

This entry models the paper's Illumina GAII sequencing branch of FAIRE, with the human cultured-cell fixation branch. Microarray LM-PCR, qPCR, and tissue-specific alternatives remain separate source branches.

## Source read and identity

🟢 Associated accepted author manuscript PMC2710428, Methods: FAIRE procedure, Crosslinking, Cell lysis, Sonication, Phenol/Chloroform extraction and DNA precipitation (text lines 41–71); Detection by DNA microarray (87–91, branch distinction); High-throughput sequencing (99–103). Manifest identifies an author manuscript, not a publisher version-of-record comparison.

## Preparation

1. 🟢 Human cultured cells: 1% formaldehyde, 5 min at room temperature; quench with 125 mM glycine, 5 min, and wash. Yeast's 30 min fixation is not silently used for human cells.
2. 🟢 Lyse with the stated detergent/glass-bead protocol and sonicate. The source checks 100–1000 bp bulk sonication fragments; the recovered FAIRE fraction is typically 75–200 bp. These are different points in the workflow, not contradictory insert measurements.
3. 🟢 Clear cellular debris by centrifugation. Perform phenol/chloroform extraction, recover the aqueous phase, repeat extraction, then chloroform extraction. Crosslinked protein-associated DNA preferentially partitions away from the aqueous FAIRE fraction. This is an enrichment, not an exact binary classifier of nucleosomes or sequence-specific occupancy.
4. 🟢 Sodium acetate/glycogen/ethanol precipitation and 70% ethanol wash. RNase A acts for 1 h at 37°C after resuspension. RNA digestion leaves debris in the same preparation until the subsequent spin-column or extraction/precipitation cleanup; it is not physically discarded at digestion.
5. 🟢 The source explicitly says the old overnight 65°C crosslink-reversal step can be omitted without detected change in downstream enzymatic efficiency. It is not added to this selected branch. The reversed-crosslink input control in the microarray branch is also not imposed here.
6. 🟢 Use 100–200 ng recovered FAIRE DNA for GAII library preparation: blunt with Epicentre ER0720, add A overhang with KL06041K, ligate double-stranded T-overhang Illumina adapters #1000521. Select 125–275 bp ligation products on 2% agarose; PCR with PfuUltraII and Illumina primers #1000537/#1000538.
7. 🟢 GAII, 36 bp genomic end reads. The paper's computational extension to 200 bp estimates signal density; it does not create 200 sequenced bases and is not a molecular reaction.

## Oligo and model boundaries

The scraper's sequence family belongs to the explicitly separate microarray LM-PCR linkers (5′-GCGGTGACCCGGGAGATCTGAATTC-3′ and 5′-GAATTCAGATC-3′). Those are not assigned to the Illumina sequencing branch. Historical Illumina product identities are source-positive, but their exact original polymer sequences, complete duplex geometry and run primers are unassembled in this pass. Source-known A/T terminal identities can be drawn without inventing adapter bodies.

🟡 The graph is a source-qualified partial molecular model and keeps protein-associated fractions and RNA debris separate from DNA strands. It does not demonstrate quantitative enrichment, absence of crosslinks, or a complete sequencing library sequence. No sample index or UMI is invented; unassigned run architecture is not an absence claim.

The article mentions one-page cell/tissue supplementary protocols, but their original attachment identity has not been resolved by the current JATS bundle. This is a real linked-source target; a source URL was not fabricated. Full publisher article, those original supplements and historical vendor library documentation remain deferred within the capped pass.

## Lineage

The article explicitly cites the original FAIRE report by Giresi et al. (2007), DOI 10.1101/gr.5533506. Component scope is formaldehyde/phenol fractionation for nucleosome-depleted DNA; the present 2009 Illumina preparation is not inherited merely from the assay name. LM-PCR microarray references establish a different branch and do not establish NGS adapter inheritance.

## 2026-10-30 bounded publication review: hold

The associated accepted manuscript was reinspected for identity, cell/tissue preparation, FAIRE extraction/precipitation/RNaseA and high-throughput sequencing (text99–103). The bundle scraper returned one candidate; microarray linker/PCR oligos are not the GAII sequencing oligos. This is one original, not a complete linked-source or absence review.

The actual required `unreviewed_original` item stays unaccounted. The manuscript explicitly names one-page cell and tissue supplementary protocols; neither is in the local manifest or was inspected here, and their filenames/direct attachment links are not encoded in this cached XML. No retrieval was attempted, so this is not an observed access failure. They are genuine cited documents, while the exact Illumina #1000521 adapter and #1000537/#1000538 primer bodies remain open component questions rather than invented missing disclosure documents. No unknown historical guide revision or URL is supplied.

The positive source paragraph identifies 100–200ng input DNA, Epicentre ER0720/KL06041K end processing, T-overhang adapter ligation, 125–275bp gel selection and PfuUltraII. Reported 36bp reads are extended to200bp computationally; neither physical200base reads nor paired acquisition follow from that analysis description. Source stock, reagent and analytical/loading fates still need review before publication. Existing construction/render smoke and scoped chemistry pass (16 unresolved,0 contradictory), but the normal gate remains false. Model/module and required item are unchanged; move on without a missing-information claim.


## Follow-up retrieval check

The [Illumina contents list](https://support.illumina.com/sequencing/sequencing_kits/genomic_dna_sample_prep_kit_oligo/contents_storage.html) confirms the adapter and PCR primer product numbers named in the GAII method. The matched [primary patent application](https://patents.google.com/patent/GB2485635A/en) describes the same numbered adapter as a non-indexed Y adapter. These checks do not assign the complete historical ordered strands or primer sites. The [publisher article page](https://www.sciencedirect.com/science/article/abs/pii/S1046202309000504) identifies the two bench supplements in the section preview, but the inspected responses do not provide their original files. The catalogue entry is disabled pending a source-backed repair.

The private GAII route shows the same representative genomic duplex before
and after dA tailing. Both 3′ dA ends are visible in the ligation step beside
the reported #1000521 adapter terminus. The exact ordered adapter and primer
strands, complete junctions and source obligations above remain open.

## Legacy GAII oligo reference and remaining publication gate

The [Illumina Genomic DNA oligo listing](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)
prints both adapter strands, both PCR primer bodies and the genomic DNA
sequencing primer. The [kit contents list](https://support.illumina.com/sequencing/sequencing_kits/genomic_dna_sample_prep_kit_oligo/contents_storage.html)
matches the study's adapter and PCR primer part numbers. The sequence
listing leaves the individual experimental lot and modifications unassigned.

The private workflow now carries a forked vendor-reference molecule through
ligation and gel selection. Its PCR views check reverse-primer pairing
across the adapter–dA junction and forward-primer pairing on the resulting
copy. The computed product is a reference for the FAIRE library. Exact
experimental primer occupancy and sequencing-primer assignment remain open.

The publication verifier still reports the one-page cultured-cell protocol
named by the manuscript as an unresolved authoritative source item. The
publisher's article preview identifies the bench supplements, but the
original cultured-cell attachment remains unread after retrieval attempts.
The entry remains disabled.

## Sequential aqueous transfers — 2026-12-04

The 2007 FAIRE original's Methods and Figure 1 describe recovery of aqueous
DNA after a phenol/chloroform extraction. That older implementation
back-extracts the organic fraction with TE and then re-extracts the pooled
aqueous fractions before microarray analysis. The 2009 cultured-cell
Methods retain TE back-extraction as a conditional branch for a large
interphase. Their standard path instead takes the first aqueous fraction
through another phenol/chloroform extraction and a final chloroform
extraction. The model now shows each fresh solvent addition and the
corresponding transfer and separated fraction, then continues to DNA
precipitation. The predecessor establishes the extraction principle.
The selected extraction order and GAII endpoint come from the 2009 method.
The one-page cultured-cell bench supplement and exact study sequencing
geometry remain open.
[2007 FAIRE original](https://pmc.ncbi.nlm.nih.gov/articles/PMC1891346/)
[2009 associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710428/)

## Conditional GAII read start

Illumina's Genomic DNA oligo listing, document 1000000002694 v22, gives the
legacy sequencing primer. Its entire sequence pairs with the bottom strand
under the forward primer-derived arm of the modeled library, with the read
starting at the representative insert. The private page now computes and
shows this conditional contact alongside the reported 36-base acquisition.
The study run primer, read orientation for individual library molecules
and original cultured-cell supplement remain unverified. No reads were
sampled.
[Illumina legacy Genomic DNA oligos](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)

## Founding PCR copies in the conditional GAII reference

The 2009 High-throughput sequencing Methods name adapter mix
1000521, primers 1000537 and 1000538, and PfuUltraII. The historical
Illumina Genomic DNA guide 11251892 Rev. A identifies those primers
as 1.1 and 2.1 and describes adapter-end PCR. The private workflow
now follows one strand in the denatured reference mixture through
the primer 2.1 copy, the primer 1.1 copy and a daughter duplex with
both contacts checked. Both copies represent one founding lineage
within the same PCR. Study occupancy across the selected pool,
the original cultured-cell attachment and the actual sequencing
primer remain open.
[Illumina guide, pp. 5–6 and 15](https://www.umassmed.edu/globalassets/deep-sequencing-core/protocols/11251892_genomic_dna_sample_prep.pdf)

### Bead-lysis recovery and sonication QC

The associated manuscript's Cell lysis and Sonication sections
(PMC2710428, text lines 51–61) describe draining the disrupted sample
through the bead tube into a cold receiver and flushing the beads with
additional lysis buffer before sonication. The workflow retains that
combined lysate for sonication and separates the post-clarification
agarose-sizing aliquot from material that enters phase extraction.
The manuscript describes the one-page attachments as bench copies.
The original cultured-cell attachment remains outstanding.

## Starting DNA mass and recovered gel fraction

The “High-throughput sequencing” section gives 100–200 ng of purified FAIRE DNA for library preparation and a 125–275 bp gel slice after adapter ligation. The graph now selects the input mass and follows the excised material through DNA recovery into PCR. The historical Illumina Genomic DNA guide separates gel excision from recovery and supports the latter as a conditional reference. The study's own size range and polymerase govern the selected route. Exact extraction supplies and the cultured-cell bench attachment remain open. The publisher's article record and CDN candidates did not expose a readable bench attachment. [Giresi and Lieb, High-throughput sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710428/) · [Illumina guide, pp. 13–14](https://www.umassmed.edu/globalassets/deep-sequencing-core/protocols/11251892_genomic_dna_sample_prep.pdf)

The study names Epicentre ER0720 for end repair and KL06041K for
addition of the 3′ dA overhang. The End-It manual states that ER0720
produces blunt DNA with 5′ phosphates. The period Solexa genomic DNA
protocol identifies KL06041K as exonuclease-minus Klenow. The schematic
shows the expected 5′ phosphate on each end-repaired strand and carries
those phosphates through 3′ dA addition into ligation. The exact study
lot and original cultured-cell bench attachment remain open.
[Epicentre End-It manual](https://studyres.com/doc/22634942/protocol-for-end-it%E2%84%A2-dna-end-repair-kit)
[Period Solexa genomic DNA protocol](https://www.umassmed.edu/globalassets/deep-sequencing-core/protocols/solexa-genomic-dna-protocol.pdf)

The study-named End-It ER0720 kit includes a separate buffer, dNTP mix
and ATP supply according to the Epicentre manual (EPILIT153 Rev. A).
The period Broad Institute Solexa protocol independently lists these
same components for ER0720. The private end-repair step now accounts for
each contribution to the known blunt, phosphorylated end state.
The exact cultured-cell bench attachment remains unresolved.

### Sonication QC before extraction

Cell lysis and Sonication in the associated manuscript checks a
cleared-lysate aliquot equivalent to 500 ng total genomic DNA on a 1%
agarose gel. The 100–1,000 bp criterion is for this bulk QC sample.
The remaining cleared lysate proceeds to phenol extraction. The later
125–275 bp library gel slice is a distinct preparative selection.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710428/)

🟢 Sonication starts after dispensing the recovered lysate into 300 µL portions in 1.5 mL tubes. The schematic follows a representative tube through sonication and clearing.

## Source follow-up

The publisher DOI resolves to PII S1046202309000504. The preview exposes the abstract. The linked one-page cultured-cell bench protocol remains inaccessible from the checked publisher preview and PMC article. The associated manuscript Methods identifies this attachment, so it remains a publication obligation. [Publisher preview](https://www.sciencedirect.com/science/article/abs/pii/S1046202309000504).

## Source follow-up

The associated manuscript’s DNA Precipitation section describes an optional agarose check on purified FAIRE DNA after the RNase/workup. The selected route follows the option to omit this check, which differs from the earlier cleared-lysate sizing QC and the later preparative selection of adapter-ligated DNA. The one-page cultured-cell bench attachment remains unrecovered. [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710428/).

## Source follow-up

The defining GAII library paragraph names Stratagene PfuUltra II #600670. Agilent document 600670-12 Rev G0 lists the polymerase and reaction buffer separately, with dNTPs added independently. The conditional PCR reference carries those components through the representative first copies and later cycling. The historical study formulation and the one-page cultured-cell bench attachment remain open. [Agilent instruction sheet](https://www.agilent.com/cs/library/usermanuals/public/600670.pdf).

## Source follow-up

The defining GAII paragraph calls for Epicentre KL06041K during dA tailing. The contemporaneous UMass Solexa Pipeline “A Tailing of the Fragments” section specifies the same stock plus separately added dATP and Klenow buffer. This supports the reference molecular contributor and reaction condition. The actual volumes, exact historical formulation and cultured-cell bench attachment remain open. [UMass Solexa protocol](https://cms-tenant2.umassmed.edu/globalassets/deep-sequencing-core/protocols/solexa-genomic-dna-protocol.pdf#page=2).

## Reference sequencing primer in the endpoint check

The [Illumina Genomic DNA ordering table, document 1000000002694 v22](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)
identifies the sequencing primer separately from PCR primers 1.1 and 2.1.
The acquisition declaration now checks its landing on the same legacy
Genomic DNA duplex depicted after PCR. This identifies a kit-reference
contact. The associated manuscript does not identify a study-run primer
order, and its original cultured-cell supplemental protocol remains open.

The main FAIRE methods describe optional agarose sizing after purification. The diagram separates this aliquot from the DNA allocated to the sequencing library. The original cultured-cell benchmark attachment remains open. [Giresi and Lieb, Phenol/Chloroform extraction](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710428/)


The source GAII handoff now follows the amplified library as a separate step. The associated Methods describe the reported GAII readout, while the named one-page cultured-cell supplement remains unavailable. [Associated Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710428/)

The two primer-copy views track the conditional GAII library from the
gel-recovered precursor. The first-copy detail shows the co-present
parental DNA. The acquisition diagram uses the same amplified
representative sequence carried to the Genome Analyzer II. The separate
cultured-cell attachment remains inaccessible through the routes
checked.


The legacy Genomic DNA sequencing primer can start an insert-facing read on the kit-reference amplicon. The actual acquisition declaration records the article’s 36-base genomic end read without assigning that vendor primer to the study run. The separate one-page cultured-cell procedure remains unavailable.

### GAII read length and analysis interval

The High-throughput sequencing section describes sequencing 36 bases at
the genomic end. F-seq uses the mapped interval extended to 200 bases in
software. The programmed cycle mask, study primer and mate acquisition
remain unassigned. The defining one-page cultured-cell bench attachment
remains open after checking the publisher article and attachment route.
[Giresi and Lieb, High-throughput sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710428/)
