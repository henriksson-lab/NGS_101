# cP-RNA-seq — capped source-qualified notes

Honda et al. (2015), Sex hormone-dependent tRNA halves enhance cell proliferation in breast and prostate cancers. DOI10.1073/pnas.1510077112. Same-method detailed protocol: Honda, Morichika and Kirino (2016), DOI10.1038/nprot.2016.025.

In the initial audit, the defining 2015 main and supplement could not be retrieved. standard EBI fullTextXML returnedHTTP500, the PMC page route is gated, and the standard public archive route supplied no validated2015 original. That is an access result, not evidence of missing chemistry.

🟢 In the initial audit, available and inspected: the associated accepted manuscript PMC4852555 of the2016 detailed cP-RNA-seq protocol, DOI10.1038/nprot.2016.025. Introduction explicitly identifies this as the detailed description of the previously developed method. The selected graph is an AM-qualified2016 route, not a reconstruction of the unreviewed2015 experiment, and does not claim final-version equivalence. Mandatory whole-bundle primer scraper returned zero candidate sequences; this does not establish absence. Historical TruSeq component sequences/revision remain unassembled.

🟢 Source2016 path: target-length RNA purification by15% denaturing PAGE →20µl of an example50µl preparation into CIP37°C40min →phenol/chloroform and ethanol recovery →fresh NaIO4, final10mM,40min on ice/dark →ethanol recovery →T4PNK with ATP37°C40min →phenol/chloroform/ethanol recovery →5µl of10µl recovered RNA into RA3 adapter ligation →STP stop →separately conditioned RA5/ATP/T4RNL mixture added directly →6µl of that ligation reaction into RTP/SSIII RT50°C60min →PCR mix added directly,11–15cycles with RP1/RPIX →native8%PAGE target band selection. No cleanup is inserted between RA3/STP/RA5 or RT/PCR. Physical remainders at the20/50µl,5/10µl and6µl transfers remain unresolved. Final nativePAGE elution/precipitation and actual sequencing setup remain outside the inspected steps and are an opaque interface.

🟢 CIP removes accessible5′/3′phosphates but leaves3′cP; periodate modifies exposed3′cis-diols; T4PNK then restores ligation-competent terminal chemistry for the cP-derived classes. Oxidized or resistant non-target RNA physically remains in the reaction until a separation. The model does not claim perfect specificity or actual molecular disappearance through selective amplification. SourceRPIX denotes multiplexed sample identity, not moleculeUMI.

The2016 article's HCl/CIP/PNK Northern validation is an independent analytical procedure, not a reagent or purification step inserted into the sequencing route. It remains unmodelled rather than conflated with production material. The source's apparent1st/2nd adapter and kit component identities are retained by name; no modern kit geometry is substituted.

🟡 Initial private source-qualified partial graph; no original2015 sample/instrument/read-cycle assignment, final2016 equivalence, full molecular endpoint or accepted absence claim. This is one method, not two entries based on the2015/2016 papers.

Open source scope:

- https://doi.org/10.1073/pnas.1510077112 — actual2015 defining article and source-indexed chemistry supplement; standard access failed.
- https://doi.org/10.1038/nprot.2016.025 — final published detailed-protocol original; associated manuscript scope explicit.
- PMC4852555 Procedure67–72 final nativePAGE recovery and actual acquisition are unreviewed parts of the same available original.
- Historical source-specific TruSeqSmallRNA kit revision/component geometry; no modern equivalence assigned.

The private preview now shows the two representative adapter junctions for the
2016 route. The accepted manuscript names kit RS-200-0012 and components RA3
and RA5. The sequences are inferred for that historical preparation from the
[Illumina TruSeq Small RNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm). The exact kit lot,
2015 preparation, and PCR and sequencing geometry remain open.

## Defining article and RA3 priming follow-up

🟢 The published 2015 article’s cP-RNA-Seq Methods was accessible in PMC.
It reports gel-purified 35–50 nt BT-474 RNA, sequential CIP, periodate and
T4 PNK treatment, and manufacturer-directed TruSeq Small RNA library
construction. It names HiSeq 2000 and reports the RA3 base string as the
3′ trimming target. The private preview now draws a separate 2015 input route
from size selection through the purified T4 PNK product. The Methods use
35–50 nt, while the Results describe 30–50 nt. The 2015 diagram uses the
Methods value. The detailed 2016 TruSeq procedure stays in its own panel.
The 2015 supplement PDF link remains inaccessible.
[2015 original Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4517238/)

🟡 The 2016 manuscript specifies RTP in the reverse-transcription reaction.
The Illumina TruSeq oligo table gives the RTP base string. Its 3′ end is
complementary to all 20 bases of RA3, and one 5′ base lies beyond that paired
interval. The private graph carries that candidate contact into the selected
first strand and retains the original RNA in the reaction view. The
historical kit revision and full PCR primer geometry remain open.
[Illumina TruSeq oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

🟢 The 2016 manuscript steps 67–72 also establish water recovery from crushed
gel, ethanol precipitation, resuspension, and an Illumina sequencing handoff
without a read-cycle assignment. The original paper identifies SRX1060214
for its 2015 library. No public sequencing reads were sampled.

## TruSeq RP1 and RPIX contacts, 2026-12-04

The 2016 associated protocol names RS-200-0012 and adds RP1 and a selected RPIX directly to the RT reaction. Illumina’s TruSeq Small RNA oligo table supplies the primer orders. A selected fully copied first strand carries the complement of the 21-base RA5-derived part of RP1. Its extension creates the complementary target for the common RPIX 3′ arm, leaving the index outside that local binding window. The inferred panels show these contacts and preserve the six-base index interval without assigning a study member. The original RNA remains in the reaction entering PCR, and the 2016 local RT and PCR conditions take precedence over the generic vendor procedure. Actual stock edition, full occupied PCR geometry and 2015 publication scope remain open. No reads were sampled. [Associated detailed protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4852555/) · [Illumina TruSeq Small RNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

## Published terminal chemistry

The final 2016 protocol confirms the reaction order and gel recovery.
The schematic follows both exemplar end classes through phosphatase,
periodate and kinase treatment. The cyclic phosphate persists through
periodate and becomes a 3′ hydroxyl after kinase treatment. In the
other exemplar, the 3′ cis-diol becomes a dialdehyde that remains
during kinase treatment. The 2015 study's printed 3′ adapter trimming
interval matches the TruSeq RA3 sequence used in the preview.
[2016 published detailed procedure](https://www.jefferson.edu/content/dam/academic/research/researcher-labs/kirino-lab/Paper_5.pdf),
[2015 original Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4517238/)

## Procedure coverage and the 2015 attachment

The 2015 study delegates its directional adapter and cDNA steps to
Illumina TruSeq Small RNA. The manufacturer's February 2014 guide
(15004197 Rev. F, pp. 11–17, 31–34) places RTP after both adapter joins
and identifies the index-specific RPI primer as part of amplification.
The vendor oligo listing and the 2015 article’s reported trimming region
support a folded conditional RTP–RA3 contact in the original human
BT-474 route. The historical lot and exact study revision, occupied
primers and index cycles remain open.
[2015 publisher PDF](https://www.pnas.org/content/pnas/112/29/E3816.full.pdf) ·
[Illumina Rev. F guide](https://www.utsouthwestern.edu/research/core-facilities/next-generation-sequencing/assets/truseq-small-rna-sample-prep-guide.pdf) ·
[Illumina oligo listing](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

The graph's source inventory now identifies the 2016 associated
manuscript's Procedure steps 1–72 by stage. It records the gel
purifications and three end-selection treatments separately from
the TruSeq adapter, RT and PCR stages. The manufacturer's oligo
listing supplies the conditional sequence reference. The 2015
PNAS Methods separately identify the 35–50 nt BT-474 input,
high-throughput library kit, HiSeq 2000 and 3′ trimming sequence.
The original 2015 appendix, `pnas.1510077112.sapp.pdf`, is linked
from PMC and the publisher. Both attachment routes remained
inaccessible during this pass. The original acquisition mask and
complete study-specific PCR geometry remain open.
[2015 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4517238/) · [Named SI Appendix](https://pmc.ncbi.nlm.nih.gov/articles/instance/4517238/bin/pnas.1510077112.sapp.pdf)

### Native PAGE handoff in the detailed procedure

The associated 2016 cP-RNA-seq procedure selects bands present in the full reaction and absent in the comparison lane without CIP/T4 PNK treatment. Steps 60–71 describe excision on a native gel, overnight elution from crushed gel, and ethanol precipitation of the collected aqueous fraction. The private schematic traces the excised material and eluate separately. Applicability to the exact 2015 preparation still depends on the defining supplement.

The 2016 accepted manuscript specifies overnight elution from crushed gel, spin
filtration, pellet recovery and dissolution for QC (steps 67–72 and 21–26).
Step 70 calls the precipitation ethanol precipitation, while the referenced
step 23 names isopropanol. The graph leaves the precipitation solvent
unassigned and distinguishes the subsequently specified ethanol wash.

The published 2016 protocol's PCR and gel-recovery steps now show a
conditional indexed duplex calculated from the two TruSeq primer
extensions. The diagram carries that representative DNA class through
band recovery to sequencing. The insert and index member remain
symbolic. The 2015 SI Appendix and native run geometry remain open.
[Published 2016 procedure](https://www.jefferson.edu/content/dam/academic/research/researcher-labs/kirino-lab/Paper_5.pdf)


Step 72 of the detailed procedure calls for a quality check before Illumina sequencing. The graph illustrates a separate analytical allocation and carries the retained library into sequencing. The source leaves the assay and allocation volume unassigned.

### The original BT-474 deposit

The paper cites experiment SRX1060214 for the 2015 BT-474 5′-SHOT-RNA
library. Its run SRR2064659 contains 50,220,564 single-read spots on HiSeq
2000, with one fixed 50-base application read per spot. The Methods identify the trimmed RA3-like
interval and the TruSeq Small RNA workflow; this supports the labelled
regional adapter inference. The unread 2015 appendix and unassigned
historical kit procedure block independent read analysis. The six-base
index in the separate 2016 procedure preview remains a symbolic kit example.
[2015 cP-RNA-Seq and Bioinformatics Analyses](https://pmc.ncbi.nlm.nih.gov/articles/PMC4517238/) ·
[ENA experiment SRX1060214](https://www.ebi.ac.uk/ena/browser/view/SRX1060214)

[NCBI fixed read layout for SRR2064659](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR2064659&rettype=full&retmode=xml)

## The 2015 BT-474 read and retained adapter interval

The principal view starts at size-selected, phosphatase-treated RNA
and connects terminal chemistry to directional adapter ligation, first-strand
DNA and the amplified duplex. The 2015 Methods report a 3′ adapter trimming
sequence that matches the vendor RA3 interval. Its conditional
complement now appears in the first-strand view. The inferred final duplex
includes the interval within the 3′ library span and preserves the approximate
55/35/63 bp dimensions from Figure 5B. The observed size and the trimming
evidence give no exact native primer order or occupied contact.

One fixed 50-base read is stored for the 2015 BT-474 HiSeq 2000 archive.
Analysis trims the adapter and compares the RNA-derived fragment to reference
tRNAs. The historical vendor comparison and the independent 2016 workflow
have separate disclosures. The original 2015 appendix and actual cycles and
index assignments remain open.
[Published 2015 article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4517238/) · [SRR2064659](https://www.ncbi.nlm.nih.gov/sra/SRR2064659)

## 2015 library route with standard kit chemistry — 2026-12-21

The 2015 PNAS article was read from its publisher-deposited PMC copy
(Results "Development of cP-RNA-seq", Fig. 5 legend, every Materials and Methods
section and every SI Appendix citation). The scraper finds only the RA3 trimming motif.

- 🟢 The cP-RNA-Seq Methods: 35–50-nt gel purification, CIP, 10 mM NaIO4, T4 PNK, then
  "directional ligation of adapters, cDNA generation, and PCR amplification ... using the
  TruSeq Small RNA Sample Prep kit (Illumina) according to the manufacturer's protocol";
  HiSeq 2000; cutadapt removes `5′-TGGAATTCTCGGGTGCCAAGG-3′`.
- 🟢 The SI Appendix is cited only for Figs. S1–S9 and Tables S1–S6 (RACE, Northern probes,
  siRNAs and qRT-PCR). It is outside the procedural scope of the library; both retrieval
  routes still serve challenge pages.
- 🟡 Under the 2026-12-20 standard-chemistry rule the 2015 graph now draws RA3, RA5, RTP,
  RP1 and RPI from the Illumina adapter table, marked inferred, with the kit named. RTP
  pairs with RA3, RP1 with the copied RA5 interval and RPI with the RP1-initiated copy.
  The study's RPI index member is not reported (placeholder). Read 1 uses the RA5-facing
  contact and starts at the RNA 5′ end; the archive SRR2064659 stores one 50-base read.
- 🟡 5′ phosphorylation after T4 PNK is inferred: the 2015 Methods do not mention ATP,
  but RA5 ligation requires a 5′ phosphate (the 2016 procedure adds ATP).
