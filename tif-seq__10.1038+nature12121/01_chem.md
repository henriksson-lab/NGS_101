# TIF-seq — original 2013 paired transcript ends

Pelechano, Wei and Steinmetz, *Extensive transcriptional heterogeneity revealed by isoform profiling*, Nature (2013), DOI [10.1038/nature12121](https://doi.org/10.1038/nature12121).

Sources read: the published Supplementary Information MOESM98 (overview pp. 26–29, Table 2 p. 38), the version-of-record Methods (publisher p. 6, institutional copy), the associated accepted manuscript PMC3705217 (Methods lines 217–290), the published Supplementary Data container MOESM99, and the 2014 author protocol PMC4111111 (steps 75–110, Tables 1–2). The published supplement controls the A/B pooling order; the associated manuscript corroborates conditions. Mandatory bundle scraper output was checked against source text and rendered original Table S2 p39; the final Table 2 transcription was compared directly. The 2026-12-20 hold review (below) discharged the remaining graph holds.

🟢 The selected main path dephosphorylates non-capped RNA with SAP, purifies, removes caps with TAP, purifies, and ligates a DNA/RNA capping oligo with T4 RNA ligase 1. Column recovery and RNA integrity checking precede a physical split into two aliquots. Each aliquot undergoes oligo-dT SuperScript III reverse transcription, RNase cocktail/RNase H treatment, cleanup, and Phusion PCR with its own matching barcode pair. The published SI places NotI digestion before pooling the sticky-ended aliquots; the selected graph follows that ordering. The associated main instead pools before NotI. This main-version difference is preserved explicitly, not treated as a publication error or proof of whole-version equivalence. Exact pre-pooling digestion conditions/workup are left unassembled across these versions. Dilute T4 DNA ligation, exonuclease I/III treatment, physical workup, sonication, cleanup and biotin capture follow. Historical NEBNext/Illumina forked-adapter preparation, Phusion enrichment and gel size selection create the sequencing preparation. The associated main and published supplement state HiSeq 2000 paired-end 105-base acquisition.

🟢 Published Table 2 selected oligos, verbatim with modifications:

| Oligo | As written |
|---|---|
| 5oligocap | `dCdAdCdTdCdTrGrArGrCrArArUrArCrC` |
| 3cDNANotI_A | `TATAGCGGCCGCCTGGAGTTTTTTTTTTTTTTTTVN` |
| 3cDNANotI_B | `TATAGCGGCCGCCTCCACTTTTTTTTTTTTTTTTVN` |
| 5BioNotI_A | `TATAGCGGCCGCTA[BtndT]CACTCTGAGCAATACC` |
| 5BioNotI_B | `TATAGCGGCCGCTA[BtndT]ATCACTCTGAGCAATACC` |
| 3AmpNotI_A | `CATGTATAGCGGCCGCCTGGAG` |
| 3AmpNotI_B | `ACATGTATAGCGGCCGCCTCCAC` |

The capping oligo physically contains a DNA block followed by an RNA block. `[BtndT]` denotes an internal biotin-dT, not an extra sequence label or terminal biotin. The local constructors keep these distinctions. 🟡 The selected-copy helper computes complement and reverse block order after converting RNA alphabet for a DNA copy; it does not establish a complete RT register or whole PCR backbone. Full primer landing and exact barcode-coordinate feature mapping remain unassembled; the A/B tube controls are distinct from later sample multiplexing and from unique molecule identifiers. No inferred barcode meaning is attached to arbitrary sequence windows.

The RNA-PET comparison is described as conceptual similarity to an independently developed method, not documented recipe inheritance. The 2014 detailed TIF-seq protocol is a possible directly linked follow-up target, not another counted protocol and not imported here. Long-molecule enrichment and non-capped controls remain branches outside this graph.

The published supplement's overview prints `GCCGGCCGC` as the NotI recognition string, while its actual selected oligos contain `GCGGCCGC`. Its figure caption describes intermolecular ligation while the detailed overview and associated main describe dilute intramolecular circularization with intermolecular chimeras as contaminants. The model retains named NotI digestion with unassembled exact cut geometry and explicitly chooses the detailed intramolecular path; it does not silently turn the nine-base printed string into a corrected molecular recipe. No public schematic is promoted by this partial comparison.

No oligo, reagent or readout is claimed confirmed absent. Physical digestion fragments remain with the reaction until actual cleanup; computational chimera filters operate after acquisition and do not remove physical DNA during preparation.

Each barcoding PCR takes a recovered first-strand cDNA. The preview carries
the source RT primer's fixed sequence and variable anchor through RNA
digestion and cDNA recovery. A separate detail shows the 5BioNotI contact
that is possible if reverse transcription reaches through the capping
oligo. The actual copying extent and occupied contacts remain unresolved.

## Second primer contact in the full-length cDNA PCR

The published supplementary Table 2 supplies matching RT, 5BioNotI and
3AmpNotI oligos for each tube. In a reference path with complete copying
through the capping oligo, the 5BioNotI extension creates the complementary
site for the 3′ end of that tube's 3AmpNotI primer. The preview checks the
contact on the derived first PCR copy. This is a conditional full-length
example. The actual cDNA population and occupied PCR geometry remain open.

## Tube-specific amplicons and NotI cut products, 2026-12-04

Published Supplementary Information p. 27 prints the NotI recognition sequence as `GCCGGCCGC`. The Table 2 primer orders instead contain `GCGGCCGC`, which agrees with the manufacturer’s `GC/GGCCGC` cut site. The private page records the discrepancy and follows the ordered oligos. [Published Supplementary Information](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature12121/MediaObjects/41586_2013_BFnature12121_MOESM98_ESM.pdf) · [NEB NotI cut site](https://www.neb.com/tools-and-resources/selection-charts/alphabetized-list-of-recognition-specificities)

The selected A and B products now show their corresponding primer-derived amplicon ends, the internal biotin-dT on the incorporated 5BioNotI primer, and the two opposing 5′ GGCC overhangs after successful digestion. Each tube supplies its own cut preparation to the subsequent pool. Actual digestion completion, internal NotI sites in particular transcripts, complete circular products, final library primer geometry and study index acquisition remain open. No reads were sampled.

The circular cDNA workup follows the accepted manuscript's separate
organic extraction, ethanol precipitation and EB resuspension before
Covaris fragmentation. The published supplement confirms purification
between exonuclease treatment and sonication. The workflow retains the
selected circular product across the workup and leaves class-specific
carryover unresolved.
[Accepted manuscript Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3705217/)

GEO identifies GSM956493 and GSM956499 as YPD biological replicate 1
TIF-seq libraries. Their SRA experiments SRX157933 and SRX157939 contain
SRR518891, SRR518897 and SRR518898. All three are paired HiSeq 2000 runs
reporting 210 deposited bases per spot on average, consistent with the
published 105-base mates. GEO describes extracting and mapping both
transcript ends from the read pairs. Native primer positions, index
acquisition and exact barcode coordinates remain open. No reads were
sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39128)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX157933%2CSRX157939)

Published Supplementary Table 2 (p. 38) gives both mp1 fork arms.
The ligation panel shows the published mp1 example, including the 5′ phosphate
on mp1PE1 and the terminal phosphorothioate-linked dT on mp1PE2. Their six-base
pairing is computed from the orders. Sample-to-member assignments, captured
DNA termini and the sealed junction remain open.

The associated Methods distinguish AMPure XP recovery of the fragmented circles and elution in 20 µL EB from the subsequent biotin capture. The private graph follows the AMPure-bound fraction into elution, then transfers only the recovered fragment solution to M-280 capture. Exact bead recovery and full fragment sequence remain open.

The published supplement places RNA integrity assessment after the cap oligo has been ligated. The graph follows the analytical aliquot to the Bioanalyzer and the retained capped-RNA preparation to the A and B splits. The source leaves the assay threshold and aliquot amount open.

The published MOESM99 container includes intra-study result attachments. Supplementary Data 3 summarizes yeast transcript endpoints, and Supplementary Data 10 lists tandem gene pairs covered by bicistronic mTIFs. These three source rows are downstream results or packaging; they leave the historical library kit stock and final oligo placement open.

The institutional copy of the publisher PDF exposes the final Methods on p. 6 and corroborates the selected capped yeast route from RNA input to paired-end 105-base acquisition. The published supplement remains the source for the A/B pooling order. Supplementary Data 5 and 6 report yeast ORF coverage and downstream ORF relationships. The historical standard Illumina library protocol, exact kit orders and native read contacts remain open.

[Published Methods, institutional PDF](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/PelechanoTranscriptHeterogeneityNature2013.pdf#page=6)

## Separate NotI digest recovery before pooling

The published supplement establishes that A and B have their cohesive ends produced independently before pooling. The associated manuscript's library-preparation section supplies a reference heat inactivation and separate AMPure XP recovery for the NotI digests. Both private routes now preserve their own cut products across that qualified workup before pooling. The main-source scope does not resolve historical kit orders or native read contacts.
[Associated manuscript, library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC3705217/)

## Digest yield before ligation

The associated manuscript, Library preparation, says the NotI digests were purified and DNA yield was measured before the circularization recipe. The preview records the measurement for each separate preparation before pooling. The source does not identify a measurement method or allocation volume.
[Associated manuscript, Library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC3705217/)

## Source follow-up

The original Methods identify a 2% Invitrogen E-Gel SizeSelect cassette. The contemporary manufacturer Quick Reference MAN0006812 describes collecting the band in a liquid recovery well. The graph models withdrawal from that well instead of a separate extraction reaction. The exact gel-cassette lot and native sequencing contacts remain open. [Invitrogen E-Gel guidance](https://www.thermofisher.com/us/en/home/technical-resources/technical-reference-library/nucleic-acid-purification-analysis-support-center/nucleic-acid-gel-electrophoresis-blotting-support-getting-started.html).

## Reference dA-tailing step before the forked adapter

The later TIF-seq protocol specifies bead-associated end repair, then Klenow exo− dA tailing and a separate magnetic wash and resuspension before ligating the same printed mp1 forked reference. The private workflow now carries a duplex with opposing 3′ dA overhangs through the wash. Its selected fragment sequence and the historical reaction conditions remain open.
[Detailed protocol, steps 75–87 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4111111/)

## Reference forked adapter seal

Published Supplementary Table 2 gives the mp1 duplex's 3′ terminal T and opposite 5′ phosphate. The later author protocol uses those same oligo orders after dA tailing. The two orientations of the reference adapter now join to an unknown-base junction duplex with explicit 3′ A/T contacts and unpaired outer arms. The subsequent bead cleanup retains that selected molecular class. Native sealing, stock assignment and primer contacts remain open.
[Detailed protocol, Table 1 and steps 81–94](https://pmc.ncbi.nlm.nih.gov/articles/PMC4111111/)

### Checkpoint 4300 source follow-up

The final Methods on p. 6 describe paired-end HiSeq sequencing. The terminal graph step now identifies the transfer of the selected library into that acquisition, with both reported transcript-end reads assigned to sequence analysis. The native primer and fixed control geometry remain unresolved.

## Both chimera-control intervals in the retained reference library

The captured tube A example keeps the reconstructed NotI junction and
both adjacent A controls through its retained end-prepared duplex, mp1
adapter attachment and conditional enrichment. The copied library keeps
the base at the original biotin-dT position. The copied base carries no
biotin. The mp1 six-base paired interval is a distinct sample-multiplexing
feature, with no assigned run or index read.

The final source's Table 2 and the later author protocol's Table 1 show
the same two mp1 orders. The legacy vendor PE oligo table supplies
compatible candidate PCR and sequencing contacts for those specific
arms. The source's reference 37, Lefrançois et al. 2009, describes
a related multiplex design built on Illumina Genomic DNA adapters
with a different barcode region. This supports the design comparison.
The corresponding oligos and amplification procedure belong to
that ChIP study. The 2013 TIF-seq kit revision and native primer
assignments remain open.
[Published TIF-seq supplement](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature12121/MediaObjects/41586_2013_BFnature12121_MOESM98_ESM.pdf)
[Author protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4111111/)
[Cited yeast ChIP-seq method](https://doi.org/10.1186/1471-2164-10-37)
[Legacy Illumina PE oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

Whole-run SRA statistics for YPD biological replicate 1 identify two
fixed 105-base reads in every deposited spot of SRR518891, SRR518897
and SRR518898. These values corroborate the paper's separate paired
acquisition description. No reads were sampled.
[SRA YPD library 1](https://www.ncbi.nlm.nih.gov/sra/SRX157933)
[SRA YPD library 2](https://www.ncbi.nlm.nih.gov/sra/SRX157939)

The primary schematic follows the separately digested and pooled cDNA through circularization, junction capture and copying into the approximately 300 bp library fraction. The A/B controls belong to the insert; the mp1 multiplexing arm appears as a reference. The three selected YPD runs store fixed 105-base mates. [Published TIF-seq supplement](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature12121/MediaObjects/41586_2013_BFnature12121_MOESM98_ESM.pdf) [YPD SRX157933](https://www.ncbi.nlm.nih.gov/sra/SRX157933) [YPD SRX157939](https://www.ncbi.nlm.nih.gov/sra/SRX157939)

## Hold review, 2026-12-20

🟢 Associated manuscript lines 282–290: the forked barcoded adapters were added with "the standard Illumina DNA-Seq library generation protocol with some small modifications" (magnetic Dynabead separation instead of AMPure, NEBNext master mixes), followed by 20-cycle Phusion enrichment, 2% E-Gel selection of 300 bp libraries and HiSeq 2000 paired-end 105-base reads. Published SI p. 28 adds that reads were analysed only when both transcript ends and the chimera-control combination were identified.

🟢 The 2014 author protocol (PMC4111111) uses the same six mp forked adapter orders (Table 1), enriches with "Illumina oligo PE1.0" and "PE2.0" (step 95), and demultiplexes on the sample barcodes and removes them from the reads (step 110). Its RT/biotin oligos carry random barcodes and a different capping oligo, so only the library-stage components are used as corroboration.

🟡 Under the standard-vendor-chemistry rule (user decision 2026-12-20), the page draws NEBNext end repair and Klenow exo− dA tailing, the printed mp1 adapter, and Illumina PE PCR Primer 1.0/2.0 and PE Read 1/Read 2 sequencing primers from the Illumina paired-end oligo listing, all marked inferred. Both mates begin with the six-base mp barcode and the adapter T. The A/B controls lie inside the insert next to the former circle junction, so their read cycles depend on the sonication break positions; they are identified computationally, not at fixed cycles.

The cited oligo-capping protocol (SI ref. 28, Scotto-Lavino et al. 2006) is an attribution citation: the 2013 Methods specify every capping reaction and Table 2 prints the oligo. The gated associated-manuscript attachments 4–11 are copies of published Supplementary Data 3–10 (result tables), which were read from MOESM99.

The published supplement's Figure 1 legend calls the circularization "intermolecular", while its panel, overview, chimera-control logic and the Methods describe dilute intramolecular ligation. The page shows this beside the NotI recognition-string discrepancy.

Still open: the mp member used for each YPD run (only mp1 is drawn) and native occupied primer sites. No reads were sampled.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC3705217/) · [Author protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4111111/) · [Legacy Illumina PE oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)
