# ProximID: source access boundary

Boisset et al., *Mapping the physical network of cellular interactions*, DOI10.1038/s41592-018-0009-z(2018).

🟢 Published mainidentity/abstract verifies the method name and joint physical-cell-interaction/single-cellmRNAsequencing aim. Published reporting-summary p1 says interacting doublets/triplets were sampled by mouth pipetting, with actual structure/cell/replicatecounts. These are positive preparative component facts, not a complete sequencing recipe.

🟢 PublishedSI1contains analysis/network/FISHvalidation figures1–8. PublishedSI2is a reporting summary. The actual finalmain response is a subscriptionpreview; it exposes no core dissociation/cell-assignment/library preparation Methods in this inspected response. The120MBconfigured cap prevented retrieval of actualSI3zip; its precise chemistry relevance was not inspected and is not assumed.

🟡 The initial capped pass kept this entry uncollected. The subsequent plate-route preview is described below. A predecessorCEL-seq2 or other library recipe is not supplied from secondary summaries. The needed original is the full publishedmain at https://www.nature.com/articles/s41592-018-0009-z. No source absence, global method completeness or three-source absence audit is claimed.

## Selected source scope

- s41592-018-0009-z_41592_2018_9_MOESM1_ESM.pdf: Published SI1identity/Fig1–8 captions: analysis/network/FISHvalidationcontext, notorderedNGSpreparation.
- s41592-018-0009-z.html: Published finalNatureidentity/abstract read; fullMethods blockedbysubscriptionpreview.
- s41592-018-0009-z_41592_2018_9_MOESM2_ESM.pdf: Published reportingsummary p1samplecounts/blinding confirms mouth-pickingdoublets/triplets; remainingmaterial/animal/studycontext. Coresequencingprotocolnotverified.

Capped positive/component review only; ordinary unread references and unavailable sources do not establish source absence.


## Recovered published Methods and 384-well route

The [Hubrecht-hosted published article](https://www.hubrecht.eu/app/uploads/2017/11/NATURE_METHODS2018.pdf) contains the full Methods and data availability on PDF pages 8–9. The manually dissected bone marrow and fetal liver cells were collected with TRIzol and processed as dried pellets using the cited Grün method. The intestinal 384-well route instead delegates to Muraro et al. The plate can contain intact picked doublets or triplets, so the assigned barcode identifies a well and its sorted or picked content.

The [Muraro article](https://doi.org/10.1016/j.cels.2016.09.002) STAR Methods page e2 provides a 24-base dT capture tail and 4-base random molecular and 8-base well barcode intervals, with T7 and TruSeq small RNA regions. It describes reverse transcription, second-strand synthesis, pooling with aqueous-phase separation, in vitro transcription, and sequencing library preparation. The private preview follows the intestinal plate route. The precise ProximID plate oligo orders, and downstream library junctions remain open. The Muraro paper delegates further details to Hashimshony CEL-Seq2 and the named TruSeq small RNA system. The separate Grün route and these originals remain follow-up work. ProximID cites GEO GSE89379; no public reads were sampled.

The plate preview now separates first-strand synthesis, duplex formation, pooling,
oil separation, and T7 transcription. The representative cDNA retains the
well barcode and UMI as structural features. The pooled duplex is shown entering
T7 transcription, as described in Muraro's Results and STAR Methods. Full
capture-primer orders, the downstream CEL-Seq2 and TruSeq small RNA dependencies,
and their applicability still require review.

## Delegated library preparation

Muraro's STAR Methods name the CEL-Seq2 procedure and TruSeq Small
RNA library primers for the plate method. The CEL-Seq2 original
Additional file 4 separates amplified RNA fragmentation and recovery,
adapter-tailed random-primed RT, indexed PCR using RP1 and RPIX, and
post-PCR bead cleanup. The provisional ProximID graph follows those
operations from its existing amplified RNA output. The guide supports
the order and primer families. Exact historical kit orders, the plate's
index assignment, and occupied molecular contacts remain open. No study reads were sampled.
[Muraro et al., STAR Methods](https://www.hubrecht.eu/app/uploads/2017/11/CELLSYSTEMS2016-1.pdf#page=13) · [Hashimshony et al., Additional file 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4848782/#MOESM4)

### Selected intestinal libraries and read assignments

The intestinal plates JC68, JC71 and JC72 are deposited as GSM2772977–79,
linked to SRX3161822–24 and runs SRR6007366–68. GEO specifies nominal paired
75-base sequencing on NextSeq 500. Its processing records identify the first
eight bases of Read 1 as the well barcode and describe Read 2 as the mate
used for gene alignment. The reported RNA-derived bases beyond the Read 1
barcode and poly(T) are short. The SRA experiment records have variable
mate lengths, with means between 75.32 and 75.56 bases. The native UMI
sequencing cycles and separate index acquisition remain open.
[GEO GSE89379](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89379)

The inferred diagram follows a barcode-bearing amplified RNA fragment into
the retained library, with physical poly(U) in the RNA and its poly(A)
complement in the library RT strand. It shows an unassigned transcribed
leader in the RNA. This excludes the DNA promoter. The displayed
randomhexRT primer family uses the 21-base tail
`GCCTTGGCACCCGAGAATTCCA` followed by six variable bases, as printed in
the CEL-Seq2 reagents. The PCR product carries the copied well barcode,
UMI and transcript interval. Its newly contributed arms and occupied
primer contacts remain open. No public reads were sampled.
[CEL-Seq2 Additional file 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4848782/#MOESM4)

## Conditional RPIX contact

Illumina Adapter Sequences #1000000002694 v00 prints RP1 and the indexed
RPI family on p. 18. The terminal 20 bases common to the RPI candidates
are also the terminal 20 bases of the CEL-Seq2 randomhexRT handle. A
conditional daughter that copies that handle exposes its complementary
binding site. The preview checks this local match and leaves the founding
RP1 occupancy, the full amplified arms, the study-specific index member,
and any acquired index read open. [Illumina v00 original](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=18)
