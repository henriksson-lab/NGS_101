# SNS-seq

Defining DOI: https://doi.org/10.1101/gr.124644.111.

## Selected sources

- `gr.124644.111_PMC3205567.html.txt`: Published PMC fullarticle; Resultsinitialoverview and Methods1364–1380 Nascentstrandabundanceassay. NativeRNA-primer/lambdaexonuclease enrichment, duplexconversion andGAII acquisition. HTML original cached after XMLrouteHTTP500; no sourceversion substitution.
- `https://doi.org/10.1101/gr.124644.111`: Main footnotes1411–1413 citeSupplementalMethods/Table1 andDataAnalysis at publisheroriginal. Exact supplementalfile identity not recovered by standardfetcher; publisherweb request returned403. Chemistry-relevant supplement remains unresolved, not confirmed absent.

## Source-known preparation and physical readout

🟢 Published main Methods Nascentstrandabundanceassay1368–1380: genomic/nascentDNA isolated fromK562 orMCF7 asWang2004 withmodifications. Neutral5–30%sucrose/TNE,20h21000rpmSW40rotor25C;400–600bp fractions pooled,dialyzedagainstTE,precipitated. Source divides sample into twoaliquots and addsplasmidcarrier/positivecontrol to one. The model separates the aliquots BEFORE addingplasmid only to the control; controlidentity/fate remain unreviewed.

🟢 Phenol-chloroform/ethanol recovery,resuspend22µlDEPCwater→overnight37Clambdaexonuclease in32µlbuffer+2µlenzyme→95C10min→ethanol/resuspend50µlwater. RNA-primer protection is the enrichment principle from the originalResults, not a claim every RNA-primed molecule survives or every brokenDNA isremoved. Digestion generates physical fragments and does not itself dispose of them; actual ethanol workup is separate. No unsourcedPNK step or later0.5–2kb optimizedfraction is adopted.

🟢 KnownoriginPCR validates a source aliquot, not the preparativeNGS template. Source remainingnascentDNA is random-primed withDNApolymeraseIKlenow/DNAPrimeLabelingSystem1h37C, thenethanol/resuspend30µlwater.1µgdouble-strandednascentDNA is sequenced onIlluminaGenomeAnalyzerII/Solexa. Exact historicaladapter/end/run geometry is unassembled; no genericdUTP,USER,adaptersequence or sourcepaired-end claim is supplied. OriginalRNA and reactionremnants are not silently erased by DNAcopying. A local conditional exact-copy helper derives the DNApayload complement but does not predict priming positions/efficiency.

ShearedgenomicDNA is a separately prepared sequencingcontrol; nascent/controlRPKMratio is computational normalization, not barcode identity. Native RNAleader is not a UMI or sampleindex. Earlier microarray SNS and later Besnard2012/optimized2020 variants are not separate entries in this baselineadmission.

Open original targets: source SupplementalMethods/Table1/DataAnalysis, exact publisherfileidentity unresolved; source-citedWang2004 *The human β-globin replication initiation region consists of two modular independent replicators*, MolCellBiol24:3373–3386, and historicalDNAPrime/GAII methoddocuments. These are actual cited sources, not invented disclosurefiles. XMLfetchHTTP500 did not prevent reading availablePMC HTML; it is not a chemistrybarrier by itself.

## Review boundary

Mandatory whole-bundle oligo scraper run; nohits are not evidence of missingsequence. Capped source pass only, with source-linked targets above. No missingclaims accepted and no independentabsenceaudit. Source-owned private graph/preview remains incomplete, with explicitunreviewedSourceItems and no finishedmarker.

Independent critical review corrected the pre-addition carrier aliquot to share the original split state; plasmid appears only at its explicit addition step. Source also sequenced a separate sheared-genomic-DNA control. That independent library is outside this selected nascent-strand graph and is not physically pooled or inferred from the carrier aliquot.


## Bounded publication review — 2026-10-30

The source cell preparation is now typed biological, and the actual analytical known-origin validation aliquot is typed QC; it does not return to the library route. The named Klenow/DNA Prime supplies expose produced Klenow catalyst and random-primer functional contributions from one aggregate source inventory; this is not an asserted single premix, physical separation or invented independent fresh stocks. A nucleotide contribution is explicitly an inferred-required DNA-synthesis functional class, with formulation, doses, packaging, oligo bodies and copied products unassembled. The default external-input oligo guard does not inspect these produced unknown oligo components; its zero exact checks are not molecular validation. The source sample split remains before plasmid addition to only the companion control. K562 and MCF7 preparations and the independently prepared sheared-genomic sequencing control are not fabricated as one physical pool. Original required items `supplement` and `linked_isolation` remain exact and uncovered. Actual SupplementalMethods/Table1/DataAnalysis identity, Wang2004 modified isolation, DNAPrime applicability and historical GAII complete library production remain unresolved; the library handoff is not accepted as a reviewed producer. The 1µg source DNA input, stock allocations and complete sequencing-library finish still need that source scope.

No further originals were read or acquired during implementation. The capped review accepts no missing-information claim; normal publication gates remain unsatisfied.

## Nascent-DNA handoff review, 3 December 2026

The model draws a representative paired DNA span after Klenow extension and keeps the original RNA leader visible. The drawing leaves actual random-primer landing sites and product lengths open. The reported 1 µg of double-stranded nascent DNA enters the historical library handoff, with any unallocated balance kept separate.

## Cited pre-gradient isolation

The defining Nascent strand abundance assay cites Wang et al. (2004)
with modifications. Wang's “Replication initiation analyses” describes
boiling and rapid cooling before neutral sucrose fractionation. The
private model shows this as an inferred pre-gradient transition to
a preparation containing single nascent strands. It then follows the
defining study's 400–600 bp fraction collection, dialysis, precipitation
and sample split as separate operations. The companion plasmid is
added only after the split. Wang delegates the underlying DNA extraction
to Aladjem et al. (2002), Mol. Cell. Biol. 22:442–452, its reference 4.
That original remains deferred, along with exact extraction conditions
and the defining study’s adaptations.
[Wang et al. (2004)](https://pmc.ncbi.nlm.nih.gov/articles/PMC381644/)

The publisher’s supplement index was inaccessible. The Supplemental
Methods and historical DNA Prime/GAII library chemistry remain open. No sequencing reads were examined.
[Publisher supplement index](https://genome.cshlp.org/content/suppl/2011/08/02/gr.124644.111)


### Checkpoint 4360

The publisher lists the supplement at https://genome.cshlp.org/content/suppl/2011/08/02/gr.124644.111. The link could not be opened to inspect its contents. The main Methods identify a one-microgram duplex contribution and GA II sequencing. The model keeps unknown library preparation and submission separate.

## Matched nascent and control read layouts

The defining Methods and data-deposition statement link the original
K562 and MCF7 nascent-strand and independent genomic-control experiments
from GSE28911. The original K562 nascent record GSM716435 describes
the Illumina Paired-End DNA Sample Prep Kit and corresponds to paired
SRX059276 runs on Genome Analyzer IIx. Each of its four runs stores fixed
35-base forward and reverse reads. The independent K562 control GSM716436
is single-end, with 35 bases per deposited spot on average. The original
MCF7 records likewise distinguish paired nascent from single-end control
data. The original acquisition cycles remain open. The exact kit edition, native adapter
orders and occupied contacts remain unresolved. No reads were sampled.
[Nascent sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM716435)
[Matched control](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM716436)

The published-site accepted PDF, dated 2011-08-03, appends the early Supplemental Methods and Table 1. Its Sequence Alignment section maps to hg19 and its Replication Initiation Enrichment section describes non-directional random-primed reads. The final linked supplemental revision remains open. Wang et al. directly describe heat denaturation and neutral sucrose fractionation, and delegate the upstream extraction to an earlier source. The SNS-specific extraction modifications remain open. [Early supplement bound into the accepted PDF](https://genome.cshlp.org/content/early/2011/08/02/gr.124644.111.full.pdf) · [Wang et al. Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC381644/)

## Inferred historical paired-end library for K562

The selected sample record names the Illumina Paired-End DNA Sample Prep
Kit. The 2009 Illumina product guide, printed pages 62–65, describes
end polishing, addition of 3′ dA, adapter ligation, gel selection and
enrichment for the paired-end kit family. Illumina's adapter-sequence
reference, document 1000000002694 v22 page 100, gives the obsolete PE
DNA adapter, PCR and sequencing orders. The model uses those originals
to infer a representative preparation and keeps the study's kit edition
and native joined ends open. The Methods' listed locus primers belong to
a separate validation aliquot.
[2009 Illumina product guide](https://www.illumina.com/content/dam/illumina-marketing/documents/products/guides/2009_product_guide_dna_sequencing.pdf) · [Illumina Adapter Sequences v22](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf)

In the reference adapter, a 3′ dT pairs with an opposed insert dA.
Together with the donor arm, the dA gives a 33-base initiating site for
PE2.0. PE1.0 can pair after the opposite end has been copied. Both
sequencing primers are located on the resulting conditional duplex and
enter the copied nascent interval from opposite sides. The matched
deposit supports that paired layout. The individual acquired mate
lengths, instrument cycles and occupied study sites remain open.
No public reads were sampled.
