# Methyl-seq (Brunner2009): source access checkpoint

*Distinct DNA methylation patterns characterize differentiated human embryonic stem cells and developing human fetal liver*, DOI10.1101/gr.088773.108. Primary-index identity/NGS boundary verification remains in the discovery ledger.

## Bounded original retrieval

Canonical original retrieval produced no article/supplement text. EuropePMC fullTextXML returnedHTTP500; directPMC was not requested because the shared host is on a challenge cooldown. The exact primary publisherPDF returnedHTTP403. The explicit officialPMCCloud handler returned no usable file for PMC2694474; this is an availability observation, not proof of absent disclosure or an absent public dataset.

- https://genome.cshlp.org/content/19/6/1044.full.pdf — HTTP403
- https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC2694474. — No usable original returned by standard handler
- https://doi.org/10.1101/gr.088773.108 — Generic route found no open original
- https://pmc.ncbi.nlm.nih.gov/articles/PMC2694474/ — Existing host challenge cooldown; not re-requested
- https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2694474/fullTextXML — HTTP500

## Scope

Mandatory scraper0hits/0files, because no original text is cached. No original chemistry, sequence table or linked chemistry supplement has been inspected in this round. The indexed primary abstract/method overview used for discovery is not a completed source review. No graph, exact oligos, reagent conditions, enzymatic specificity, physical fraction fates or acquired-read geometry is supplied from an analogous method. This entry remains identity/access-only and uncollected; no accepted missing-information claim. Defining main and its published chemistry supporting information remain the actual original targets for a later bounded pass. The source cap is closed; no recursive retrieval or challenge workaround.

## Defining Methods recovered, 3 December 2026

The publisher's March 2009 early release of the paper is readable, and the final PMC article corroborates the Methyl-seq workflow and the placement of the first PCR before gel extraction. The local bundle still lacks readable source files. [Publisher early release](https://genome.cshlp.org/content/early/2009/03/09/gr.088773.108.full.pdf) · [Journal article at PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC2694474/)

The study prepares separate HpaII and MspI digest libraries, using reagents and adapters from the historical Illumina Library Construction Kit. Adapter ligation is followed by an initial PCR, gel extraction of 100–350 bp adapter-bearing products, a second PCR and Illumina 1G Genome Analyzer sequencing. The Methods' 25-nucleotide alignment input is an analysis setting. The results describe obtained sequence tags in a range of lengths. The HpaII 5′ CGG cut signature is a read filter and applies after sequencing.

The detailed source for Methyl-seq is Supplemental Protocol 1. Supplemental Protocol 2 is the separate meDIPSeq route. The historical adapter sequences, exact ligation intermediates and PCR footprints remain open pending the original supplement and the applicable vendor revision. The entry remains private.

The private model shows one selected fragment with opposed 5′ CG ends,
as derived from the HpaII and MspI cleavage specificity. It follows
the study order through the initial PCR, physical gel recovery and
the second PCR. Detailed preligation processing, exact adapters and
primer contacts remain open.
[NEB restriction specificity chart](https://www.neb.com/en/tools-and-resources/selection-charts/alphabetized-list-of-recognition-specificities)

### Native cleavage ends and historical kit comparison

The native digest drawing now includes the terminal `CGG` on each strand. The `CG` forms the opposed 5′ overhangs, and the next G stays paired to C on the other strand. This follows the documented `C/CGG` cleavage register and is consistent with the paper’s HpaII read filter. The read filter is downstream of sequencing. [NEB recognition chart](https://www.neb.com/en/tools-and-resources/selection-charts/alphabetized-list-of-recognition-specificities)

The 2007 Illumina *Preparing Samples for Sequencing Genomic DNA* guide, part 11251892 Rev. A, pp. 10–12, specifies fill-in and blunting, 3′ dA-tailing, and a 3′ dT adapter. A separate conditional drawing shows the end that the guide’s workflow would put into ligation and checks its A:T contact. The study names Illumina kit reagents but uses an initial PCR before gel extraction, unlike the guide’s standard order. The exact kit revision and applicability of the guide’s end treatment remain open. [Historical Illumina guide](https://www.seqanswers.com/filedata/fetch?id=307372)

The [publisher’s supplemental-material landing for Protocol 1](https://genome.cshlp.org/content/suppl/2009/05/01/gr.088773.108.DC1) was located from the published article footer. It did not supply the original supplement on this pass. The actual ligation chemistry and primer contacts remain unresolved. No sequencing files were sampled.

The cached version of record confirms that 100–350 bp describes the
adapter-bearing products selected after the first PCR. The schematic now
uses the modeled genomic duplex interior from the digest as the insert
carried through adapter attachment and both PCRs. Its end treatment
remains open pending Supplemental Protocol 1.
[Brunner et al., library construction and primary analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC2694474/)
The paper names SRA008154 for raw Methyl-seq data. NCBI RunInfo and ENA
read-run queries did not recover a matched HpaII run during this pass. The
25-base alignment setting and the 5′ CGG usable-read filter describe
downstream processing. Run cycles and occupied primers remain open. No reads
were sampled.
[Published sequencing and primary analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC2694474/)

## Associated adult-liver archive

The HAL adult-liver MethylSeq record (GSM1014210) links SRX002779. The
official record explicitly names adult-liver HpaII library #1 and declares
single-end Illumina Genome Analyzer sequencing. SRR013784, SRR013787 and
SRR013788 store fixed 28-base reads, and SRR013786 stores fixed 36-base
reads. The SRR013785 record has no read-length statistics.
The crosswalk to the original SRA008154 submission, individual acquired
lane cycles and any processing before deposit remain open. The paper’s
25-base alignment setting and 5′ CGG filter are downstream analysis
parameters. No reads were sampled pending original Supplemental Protocol 1.
[HAL record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1014210)
[Official SRX002779 XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX002779&rettype=full&retmode=xml)
