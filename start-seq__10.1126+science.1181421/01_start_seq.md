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
standard 5′ linker only after TAP. The model shows the source-supported v1 and v1.5
possibilities for the standard branch and leaves the executed revision open.
GSM463299 preserves its separate custom linker and RT-primer roles. No public
reads were sampled.

[Henriques et al., Molecular Cell (2013)](https://doi.org/10.1016/j.molcel.2013.10.001) is a later study: its scRNA-seq section delegates the 3′ library method to Nechaev 2010 and adds synthetic capped spike-ins for selected experiments. Its short-RNA qPCR uses a distinct poly(A)/RT procedure; that is not assigned to the 2010 sequencing library. Its extended methods are documented separately below.

## Original supplement and reciprocal library

The exact 2010 Supporting Online Material was recovered from
EMBL-EBI. Methods pp. 3–4 name reciprocally complementary RNA
adapters and the corresponding DNA RT primer for the custom
3′-reading library. PCR follows the Illumina Small RNA kit
protocol. The visible candidate swaps the two standard v1
adapter arms and uses their reverse-complementary windows.
RT copies from the reciprocal 3′ arm, GX1 extends from the
reciprocal 5′ arm, and GX2 copies the GX1 daughter. Both
original kit PCR ends are present in the inferred duplex.
The compatible sequencing primer reads first from the original
RNA 3′ end in this orientation. Exact custom synthesis orders,
terminal modifications, and instrument cycle counts remain open.
[Original 2010 supplement](https://www.ebi.ac.uk/biostudies/files/S-EPMC3435875/NIHMS401007-supplement-supp_material.pdf) · [Illumina v1 and v1.5 orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

The original reports a 47–145-nt gel selection after standard
3′ ligation and 51–150 nt after custom 3′ ligation. Both routes
recover their 70–170-nt two-linker RNAs before RT and the
90–190-bp amplified DNA after PCR. Ethanol recovery and MinElute
purification precede the final EB eluate. No public reads were sampled.

The recovered [Henriques 2013 supplement](https://www.ebi.ac.uk/biostudies/files/S-EPMC3845087/NIHMS530973-supplement-01.pdf) documents
later qPCR oligos and scRNA-seq processing. These do not identify
the original 2010 custom stock orders.

## Bounded pass 2026-10-17 (round breadth-first-19)

Re-read the defining PMC3435875 JATS main text (`science.1181421_PMC3435875.xml.txt` lines 36–60) and the GEO records used in that pass (GSM463298 and GSM463301 SOFT lines 1–43, extraction line 21, processing line 22); the full-bundle scraper found no oligo sequences (0 hits), and the model then left linkers, RT and PCR strands unassigned. The GEO extraction fields specify **10 µg nuclear RNA** extracted with Trizol from nuclei prepared by hypotonic lysis and centrifugation through a 2 M sucrose cushion. The article reports preparing the 3′ and 5′ libraries from the same RNA samples (JATS line 44). This pass used two examples with different conditions and kept their graph inputs independent. GSM463298 is titled `rep1+rep2`, which records merging of two biological replicates. The original supplement (NIHMS401007) and seven GEO records were deferred at that checkpoint.


[Illumina’s Small RNA v1 and v1.5 component reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)
independently lists the same 5′ RNA adapter body used in the model.
The two 3′ stocks differ internally while providing the same PCR1 terminal site.

The standard 5′-read preparation (GSM463298 extraction protocol) assigns
the first ligation to the Illumina small-RNA 3′ linker. Illumina’s historical
v1/v1.5 oligo reference documents a 5′ phosphate for v1 and 5′ adenylation
for v1.5. Both are consistent with attachment at the RNA 3′ hydroxyl.
The open standard route shows the compatible v1 stock. The v1.5 variant is
shown separately. The actual study revision and custom linker activation remain open.
[Original sample methods](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463298) · [Illumina v1 and v1.5 oligo reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

PCR Primer 2 has a 21-base terminal contact on the copied 5′ linker.
PCR Primer 1 binds the GX2 daughter at the copy of the RT-primer region.
Both calculations apply to the compatible v1 and v1.5 standard products.
The custom 3′-read preparation has the inferred reciprocal contacts described above.
[Illumina v1/v1.5 oligo reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

### Acquisition of the two end-reading libraries

The previously reviewed experiment records linked from GSM463298 and
GSM463301 identify separate single-end Genome Analyzer II runs. The standard library reads
from the RNA 5′ end, and the custom library reads from the RNA 3′ end.
The 26-nt processing length does not establish a run cycle count. No
reads were sampled.
[5′ acquisition, SRX015110](https://www.ebi.ac.uk/ena/browser/view/SRX015110) · [3′ acquisition, SRX015113](https://www.ebi.ac.uk/ena/browser/view/SRX015113)

## Source follow-up

The original untreated 5′ sample GSM463298 delegates library amplification to the Illumina Small RNA cloning procedure. Rev D of the historical Illumina guide includes separate post-PCR 6% PAGE recovery of the amplified library. The recovered original now gives the native 90–190-bp band in both routes. The historical vendor guide remains a kit reference.

## Source follow-up

Both official sample records, untreated 5′ GSM463298 and LacZ-depleted 3′ GSM463301, describe excision of the 25–100-nt RNA interval and subsequent extraction of that RNA before polyphosphatase. The graph now tracks the gel slice and recovered RNA separately from the spent gel. Extraction reagents remain open.


## Compatible standard-library orders and fixed boundaries

The authors' GSM463298 extraction field assigns both linkers and the RT/PCR
reagents to the standard Illumina small-RNA kit. Illumina's v1/v1.5 component
reference prints the following orders in 5′→3′ orientation. The visible
route shows v1 as a compatible study model. The observed library revision
is open.

| Role | Ordered sequence and end modifications |
|---|---|
| 5′ RNA linker | `GUUCAGAGUUCUACAGUCCGACGAUC` |
| v1 3′ RNA linker | `P-UCGUAUGCCGUCUUCUGCUUGUidT` |
| v1.5 3′ linker | `/5rApp/ATCTCGTATGCCGTCTTCTGCTTG/3ddC/` |
| RT primer and PCR Primer 1 (GX1) | `CAAGCAGAAGACGGCATACGA` |
| PCR Primer 2 (GX2) | `AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA` |
| Small RNA sequencing primer | `CGACAGGTTCAGAGTTCTACAGTCCGACGATC` |

The RT primer contacts 21 bases in either 3′ linker. The primary v1 RT
product starts from the primer and does not carry the distal U or inverted
dT. GX2 binds the copied 5′ linker for 21 bases and adds the upstream
flow-cell sequence. GX1 copies the GX2 product. These contacts yield the
same outer 5′ and 3′ termini in both compatible variants. The v1.5
product includes three additional bases, `ATC`, between the sense insert
and the downstream PCR1-derived region. On both variants the kit
sequencing primer enters at the RNA 5′ end.
[Original GSM463298 methods](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463298) · [Illumina component orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

GSM463299 assigns the original study's independent custom 3′-read library.
The deposit specifically replaces both linkers and the RT primer while
retaining standard kit reagents for amplification. The standard PCR
orders are compatible candidates. The custom primer footprints, exact
terminal order and 3′ sequencing contact remain open pending download
request 189. No reads were sampled before the procedural sources were
resolved.
[Original GSM463299 methods](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463299)

## Linker ligase and linker labels (2026-12-20)

🟢 Supplementary Methods p. 2–3: both linker ligations add the RNA adapter with "1µl of 10x buffer for RNA ligase, 1µl of RNAse inhibitor, and 1µl of ssRNA ligase 1", 6 h at 20 °C; the 5′ linker is "treated with ssRNA ligase as above". The ligase inputs now name ssRNA ligase 1 instead of an unassigned formulation. The custom reciprocal linkers are not printed in the supplement or GEO records (GSM463301 calls them custom 3′ and 5′ small RNA linkers); their drawn windows stay inferred from the Illumina v1 small RNA linkers, now stated as such in the input names.
