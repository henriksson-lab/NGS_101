# SSB-Seq (2014)

[Baranello et al., DNA Break Mapping Reveals Topoisomerase II Activity Genome-Wide](https://doi.org/10.3390/ijms150713111), IJMS15,13111–13122 (2014), PMID25056547/PMC4139894.

🟢 Published original read: main sections2.1–2.3/3.1–3.3/3.5/3.7 (text54–72/94–120), actualFigure1aPDFp3. PubMedidentity inspected separately. Two originals including that administrative identity; XML/PDF are representations of the same2014article. Mandatory bundle scraper found the two PCR primers, verified in mainExperimentalSection. No later2018chapter recipe is inherited. SSB nick translation and the paper's separate DSB TdT/biotin/S1 route are distinct physical preparations; only SSB is registered/modelled here.

## Source preparation

🟢 HCT116,8×10^7cells. Methods §3.1 specifies 20 µM etoposide at 37 °C for 20 min. The Figure 4 track example specifies 5 min. The graph follows the Methods exposure and shows the separate figure value. The exposure for each individual library remains open. Wash twiceice-coldPBS, lyse10ml10mMTris8/100mMEDTA/.5%SDS;200µgmlProteinaseK52°Covernight. Twicephenol/oncephenolchloroform/ethanol2Mammoniumacetate;5µgpancreaticRNase37°C1h, .5%SDS/200µgmlProteinaseK55°C1h, twicephenol/ethanol2Mammoniumacetate. Resuspend1mlTE/RT12hgentlerotation. Gel/NanoDropQC aliquots are distinct from production stock.

🟢 Select500µgDNA, nicktranslate16°C40s with1000UE.coliDNApolI,printed200µMdATP/dGTP/dCTP,20µMDigoxigenin11dUTP andprinted117µMddATP/ddGTP/ddCTP; per-base versus total concentration convention is unassigned. The dideoxy components are physical chain terminators, rather than buffer conditions. They constrain patch lengths without establishing exact nick positions, labeling completeness or all product end states. The paper distinguishes extendable3′OH nicks from blocked3′ends; this is not an assay for every genomic SSB. A separate500µgnegative-control reaction replaces DIG-dUTP with20µMdTTP; it is not pooled into the selected labeled preparation.

🟢 Stop with literal50µMEDTA, phenol/2×ethanol2.5Mammoniumacetate. Sonicate Bioruptor30×30smedium/30siceintervals,200–400bpaverage. Incubate10µgantiDIG4°Covernight, add60µlProteinGSepharose4h4°C. Retain/wash beads:1PBS/3NP40buffer/2TE,10minagitation then1500g4min each; resuspend200µlTE. Digest .5%SDS/200µgmlProteinaseK65°Covernight; QIAquickPCRpurification andquantify. Captured, rejected wash, incompletely labeled and carryover classes remain physically distinct; no perfect purification is asserted.

## Library and whole source primers

🟢 EpicentreENDRepair45minRT, sourceT4DNApolymerase+T4PNK1µl/0.25mMeachdNTP/1mMATP,33mMTrisacetate7/66mMpotassiumacetate/10mMMgacetate/.5mMDTT. Purify,15UKlenowexoMinus/.2mMdATP37°C30min for3′A. Ligate actual0.1µlIlluminaadaptoroligomix with1000UT4ligaseRT30min. A localScene preserves the source3′A; wholehistoricaladapter ends and all target ends remain unassembled. No matching modern Illumina adapter is substituted.

🟢 QIAquick,2%Egel/200–400bpband/MinElute12µl. SourcewholeFw `ACACTCTTTCCCTACACGACGC`; wholeRv `CAAGCAGAAGACGGCATACGAGC`. The model derives the matching canonical prefix but retains the sourceRvterminalC; no fullP7 is silently substituted.18cycles98°C30s/65°C30s/72°C30s, then2.5%agarose/220–500bpband/Qiagengelpurification. LoadIlluminaGenomeAnalyzer. Source data analysis aligns36bpreads, but precisephysicalrunmask/readlanding/indexing remain unassembled. Redundant-read removal is computational deduplication, not evidence of a UMI or a physical cleanup.

## Deferred source/model work

🟡 Exact historical adaptor mix, effective PCR geometry, DD-terminated product processing/recovery, offproducts and full read layout remain unassembled. Directly linked manufacturer instructions and the later detailed2018chapter remain ordinary unread originals, not unavailable disclosures or accepted absence evidence. No original SI/linked-source absence audit was attempted; the retrieved bundle is not proof that any needed sequence is absent. The distinct DSB route was inspected for boundaries only and is not automatically another collected entry. A future public page must preserve the20min/5min source difference.

## Nick translation and library-end follow-up

Figure 1A and Methods sections 3.3 and 3.5 distinguish polymerase-driven
nick translation from the subsequent library end repair and dA tailing.
The graph now represents nick translation as extension with the existing
DIG and chain-terminating nucleotide inputs. Patch length and exact
termination sites remain unassigned. The library preparation displays
both 3′ dA overhangs on a representative end-repaired duplex, with the
unknown insert shown as paired DNA. Historical adapter and PCR landing
geometry remain unresolved.

## Blunt intermediate in the sequencing-library preparation

Published Section 3.5 identifies the selected Epicentre END-Repair
product as blunt DNA. The model carries the phosphorylated blunt duplex
through purification into a separate dA-tailing reaction on the same
unknown genomic region. This is the selected ligation precursor. The
historical adapter mix, full PCR contacts, and fate of every nick
translation product remain open.
[Published SSB-Seq Sections 3.3 and 3.5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4139894/)

Section 3.5 sends the gel-recovered product directly to cluster
generation on the Genome Analyzer. Section 3.7 gives 36 bases as
the length of the aligned reads. The detailed loading allocation,
programmed instrument cycles and mate or index structure remain open.

### Historical Genome Analyzer adapter comparison

The [Illumina letter of 7 September 2012](https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=10) gives distinct genomic-DNA and paired-end DNA adapter stocks. For the genomic-DNA candidate, the 5′-phosphorylated A strand and the B strand form an inferred 12-base stem with a 3′ dT on B. The printed RV23 anneals to the terminal interval of A. Extending RV23 across a representative dA-tailed insert and B creates the site for the printed FW22.

The [same authors’ later chapter](https://pmc.ncbi.nlm.nih.gov/articles/PMC8057127/) repeats both exact primers and identifies the reagent only as Illumina adapter oligo mix in the materials and §3.5. The comparison remains conditional. The native stock, native primer occupancy, and programmed read configuration remain open. The 36-base alignment interval is a processed read length.

## Publication review (2026-12-21)

The study names only an Illumina “Adaptor oligo mix”. Under the
standard-vendor rule the model draws the Illumina genomic DNA adapter
from the 7 September 2012 letter (p. 10) as inferred 🟡: strand B
(ACACTCTTTCCCTACACGACGCTCTTCCGATCT, 3′ dT) and 5′-phosphorylated
strand A (GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG) form a 12-base stem. The
printed Rv pairs with the 3′ end of adapter A on the ligated strand;
the printed Fw is the first 22 bases of adapter B and primes only on
the first Rv copy, so the amplicon ends at the two adapter termini.

**Published discrepancy.** §3.5 calls Fw/Rv “Illumina primers”, but
Illumina’s genomic DNA PCR primers are longer
(AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT and
CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT). The printed Fw lacks the P5
flow-cell sequence required for cluster generation. The model keeps
the printed primers; if they abbreviate the vendor primers, the
library also carries P5. The schematic page shows this.

The genomic DNA kit was single-read and unindexed. One 36-cycle read
from the genomic DNA sequencing primer is inferred from the 36-base
aligned reads in §3.7 🟡.
