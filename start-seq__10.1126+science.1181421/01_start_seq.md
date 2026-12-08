# Start-seq

[Nechaev et al., Science (2010)](https://doi.org/10.1126/science.1181421) sequences short capped nuclear RNA. Its 5′-end libraries map initiation; separate custom libraries read RNA 3′ termini associated with promoter-proximal pausing. These are distinct library preparations, not the two reads of one asserted paired-end construct.

## Original deposited library routes

The defining [GSE18643 series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18643) links nine samples. The displayed examples are the untreated [5′-read sample GSM463298](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463298) and untreated [3′-read sample GSM463299](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463299). Their original extraction fields specify:

1. Select **25–100-nt nuclear RNA** on a gel.
2. Treat sequentially with 5′ polyphosphatase and Terminator 5′ exonuclease.
3. Ligate the branch-specific **3′ linker**, then gel-purify.
4. Treat sequentially with alkaline phosphatase and tobacco acid pyrophosphatase.
5. Ligate the branch-specific **5′ linker**, then reverse-transcribe and amplify with the named Illumina small-RNA kit reagents.

The 5′-read sample uses standard Illumina small-RNA linkers. The 3′-read sample specifies two custom linkers and a custom RT primer. No standard or later TruSeq oligos are substituted for that branch. The new protocol-owned graph expands this order explicitly; shared constructors no longer choose its adapters, RT/PCR formulation or endpoint.

Both displayed deposits use untreated S2 cells. The article says the 5′ and 3′ libraries were made from the same RNA samples, while GSM463298 and GSM463299 document separate preparations. The graph draws the library routes independently and leaves physical allocation unspecified. The original series SOFT archive supplies the untreated 3′ sample record used by the source checks. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3435875/) · [Untreated 3′ acquisition, SRX015111](https://www.ebi.ac.uk/ena/browser/view/SRX015111) · [GSE18643 family SOFT](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE18nnn/GSE18643/soft/GSE18643_family.soft.gz)

## Molecule fates and read processing

Terminator treatment creates a logical class of degraded RNA products. Their eventual recovery/removal is unresolved; enzymatic degradation is not an immediate physical discard of intact RNA. No complete depletion efficiency is asserted. Excising selected gel material is a physical separation, with the precise composition of excluded post-ligation material unassigned.

The original samples report **Illumina Genome Analyzer II**. Their reads were **trimmed to 26 nt** before alignment: this is a computational rule, not proof of acquisition cycles. Mappable reads from biological replicates were merged during analysis. Exact acquired masks, index reads and molecular primer sites remain unassigned.

The article's observed promoter-proximal pause-position interval is not an RNA gel-selection interval. The earlier repository used the former as a selection rule; the original GEO records resolve the RNA interval as 25–100 nt.

## Historical kit and successor boundaries

The [2007 Illumina Small RNA guide 11251913 Rev. A](https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/11251913_smallrna_sample_prep.pdf)
and [August 2010 guide 1004239 Rev. D](https://sapac.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_legacy/SmallRNA_SamplePrep_Guide_1004239_D.pdf)
list the 5′ SRA linker under the same part number, 1000595 (Rev. A pp. 4–5,
Rev. D kit inventory). An [independent 2008-era implementation](https://pmc.ncbi.nlm.nih.gov/articles/PMC3680220/)
prints the 5′ RNA linker body in “Illumina miRNA sequencing” and reports using
SRA RT and GX1/GX2 PCR primers, also named in the vendor guides. Its samples
were sequenced in May and December 2008, before the Start-seq deposit.

🟡 The standard-linker assignment on GSM463298 is inferred from that stock
continuity, its published body, and the depositor’s explicit use of the
standard Illumina small-RNA linkers. The inferred RNA body is
{{= chem.STANDARD_LINKER_5.top }}. The depositor reverses the manufacturer’s
ligation order, so the model keeps the study’s 3′-first order and uses the
standard 5′ linker only after TAP. The exact kit revision, distal adapter
chemistry, 3′ linker, and primers remain open. The custom branch in
GSM463299 supplies independent linker and primer roles. No public reads
were sampled.

[Henriques et al., Molecular Cell (2013)](https://doi.org/10.1016/j.molcel.2013.10.001) is a later study: its scRNA-seq section delegates the 3′ library method to Nechaev 2010 and adds synthetic capped spike-ins for selected experiments. Its short-RNA qPCR uses a distinct poly(A)/RT procedure; that is not assigned to the 2010 sequencing library. Its extended-methods original remains access-blocked.

## Original supplement and remaining work

The exact defining original is `NIHMS401007-supplement-supp_material.pdf`, identified by the PMC JATS. Current PMC download routes return a gate; the TDM Cloud record provides no attachment. The original published article also identifies the Science DC1 landing; its registered retrieval returned HTTP 403. The identified author ResearchGate SOM record currently offers request-only access, not the original file. No speculative PDF filename is counted as another original document.

The missing source remains an access blocker, not confirmed scientific absence. The remaining seven GEO samples, linked processing README, experiment metadata and other chemistry-relevant source children remain explicit obligations in the review. The above 5′ linker inference leaves the other ordered library reagents and run assignments open. No missing-information claim is accepted.

## Bounded pass 2026-10-17 (round breadth-first-19)

Re-read the defining PMC3435875 JATS main text (`science.1181421_PMC3435875.xml.txt` lines 36–60) and the GEO records used in that pass (GSM463298 and GSM463301 SOFT lines 1–43, extraction line 21, processing line 22); the full-bundle scraper found no oligo sequences (0 hits), and the model then left linkers, RT and PCR strands unassigned. The GEO extraction fields specify **10 µg nuclear RNA** extracted with Trizol from nuclei prepared by hypotonic lysis and centrifugation through a 2 M sucrose cushion. The article reports preparing the 3′ and 5′ libraries from the same RNA samples (JATS line 44). This pass used two examples with different conditions and kept their graph inputs independent. GSM463298 is titled `rep1+rep2`, which records merging of two biological replicates. The original supplement (NIHMS401007) and seven GEO records were deferred at that checkpoint.


[Illumina’s Small RNA v1 and v1.5 component reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)
independently lists the same 5′ RNA adapter body used in the model.
It lists a different 3′ adapter for each kit revision, so the common
5′ sequence leaves the study-specific 3′ stock unassigned.

The standard 5′-read preparation (GSM463298 extraction protocol) assigns
the first ligation to the Illumina small-RNA 3′ linker. Illumina’s historical
v1/v1.5 oligo reference documents a 5′ phosphate for v1 and 5′ adenylation
for v1.5. Both are consistent with attachment at the RNA 3′ hydroxyl.
The workflow now marks this single-strand junction while leaving the exact
kit and linker activation unassigned. The custom branch retains its own
unresolved linker stocks.
[Original sample methods](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463298) · [Illumina v1 and v1.5 oligo reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

For the standard 5′-read preparation, the Illumina v1/v1.5 reference
PCR Primer 2 has a checked terminal contact on the copied standard
5′ linker. This requires first-strand synthesis to reach that linker.
The study-era primer stock and opposite binding site remain open.
The custom 3′-read preparation has a separate primer assignment.
[Illumina v1/v1.5 oligo reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

### Acquisition of the two end-reading libraries

The previously reviewed experiment records linked from GSM463298 and
GSM463301 identify separate single-end Genome Analyzer II runs. The standard library reads
from the RNA 5′ end, and the custom library reads from the RNA 3′ end.
The 26-nt processing length does not establish a run cycle count. No
reads were sampled.
[5′ acquisition, SRX015110](https://www.ebi.ac.uk/ena/browser/view/SRX015110) · [3′ acquisition, SRX015113](https://www.ebi.ac.uk/ena/browser/view/SRX015113)

## Source follow-up

The original untreated 5′ sample GSM463298 delegates library amplification to the Illumina Small RNA cloning procedure. Rev D of the historical Illumina guide includes separate post-PCR 6% PAGE recovery of the amplified library. The preview adds this as a reference handoff for that branch. The native band, exact revision and applicability to the other sample’s custom linker route remain open.

## Source follow-up

Both official sample records, untreated 5′ GSM463298 and LacZ-depleted 3′ GSM463301, describe excision of the 25–100-nt RNA interval and subsequent extraction of that RNA before polyphosphatase. The graph now tracks the gel slice and recovered RNA separately from the spent gel. Extraction reagents remain open.
