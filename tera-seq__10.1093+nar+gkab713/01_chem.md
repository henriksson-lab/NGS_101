# TERA-seq — capped source-qualified notes

Ibrahim et al. (2021), TERA-Seq: true end-to-end sequencing of native RNA molecules for transcriptome characterization. DOI10.1093/nar/gkab713.

🟢 Published main Methods59–73/Results147,163 and the complete published SupplementaryTable1 were read. The supplementary PDF identity/Note pp1–2 was inspected as the third original; other figures/Table2 were not reviewed. Mandatory whole-bundle primer scraping completed. XLSX rich-text underlining was checked directly in the original workbook, rather than inferred from flattened extraction.

This is a native-RNA ONT preparation with optional terminal-chemistry selection. Six routes remain branches of one method:

- 5P: poly(A)-selected RNA, on-bead T4RNL1 addition of the5′RNA adapter, washes/water release and RNAClean recovery. This route does **not** subsequently enrich by streptavidin5′adapter capture; both adapted and non-adapted molecules are sequenced.
- 5OH: the corresponding3′phosphorylated adapter and RtcB are used on poly(A) RNA; no decapping step is invented.
- Cap: QuickCIP/washes →RppH decapping →EDTA/washes →5′adapter ligation. Noncapped accessible5P ends are first dephosphorylated.
- Cap&5P: RppH, without the CIP pretreatment, precedes5′adapter ligation.
- TERA3: rRNA/smallRNA subtraction by antisense biotinylated probes; retain the physical unbound fraction →3′adapter ligation →RNAClean →customRTA.
- 5TERA3: rRNA/smallRNA subtraction →RppH/EDTA/RNAClean →5′adapter ligation →MyOneC1 capture/washes →on-bead3′adapter ligation/washes →95%formamide release65°C5min/RNAClean →customRTA. The graph default selects this both-end route.

🟢 Source oligos, 5′→3′:

- 5′adapter: `/5PCBio/rArArUrGrArUrArCrGrGrCrGrArCrCrArCrCrGrArGrArUrCrUrArCrArCrUrCrUrUrUrCrCrCrUrArCrArCrGrArCrGrCrUrCrUrUrCrCrGrArUrCrU`; the5OH variant adds `/3Phos/`. PCBIO is photocleavable biotin. The identical Illumina-like base order is used here as **RNA**; it is not an Illumina sequencing primer or a sample identifier. Code imports the canonical base order, while retaining the locally established all-RNA substrate and end modifications.
- 3′adapter: `5Phos/rGrUrGrUrCrArGrUrCrArCrUrUrCrCrArGrCGG`. Its RNA block precedes two DNA G residues. No ordinary-DNA flattening is allowed by the local constructor.
- RTA-top: `/5Phos/GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC`.
- RTA-custom bottom: `GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCCCGCTGGAAGTGACTGACAC`. The final `CCGCTGGAAGTGACTGACAC` is underlined in the original and complements the3′adapter. The local Scene computes the source-known DNA duplex core alignment and retains the unequal free arms; it does not claim that the full RTA strands are mutual reverse complements or reconstruct the motor adapter.

🟢 All routes proceed through RTA ligation by T4DNA ligase →SSIII RT →RNAClean →sequencing-adapter ligation by T4DNA ligase →RNAClean/21µl. RT creates a companion DNA strand: native RNA remains the sequencing substrate. One microliter is consumed for the source Qubit DNA-HS assay; the retained fraction is acquired with MinION/R9.4FLO-MIN106 for48or72h. No PCR, cap-selective perfect purity, photocleavage step or computationally selected physical fraction is invented.

🟡 Historical SQK-RNA001/RNA002, oligo-dT kit and cited antisense-probe components remain named, source-scoped interfaces. Complete enzyme/end chemistry, motor architecture and exact molecule-specific read success remain unassembled. Source short16nt5′adapter is explicitly reference-only/not recommended in TableS1 and is not the model default. No public promotion, accepted absence or inherited whole ONT recipe.

Deferred source scope:

- HistoricalSQK-RNA001/SQK-RNA002 originals and corresponding motor/RTA details; exact product/version applicability unreviewed.
- Published reference9/43 antisense-probe subtraction component originals; source main establishes retained unbound fraction, not full probe chemistry.
- SupplementaryTable2 and supplementaryFigures1–6 remain unreviewed; no absence or independent irrelevance conclusion.


## Custom RTA nick and sealed product, 2026-12-03

The Methods and Supplementary Table 1 support two distinct ligations for
TERA3 and 5TERA3. T4 RNA ligase 1 joins the mixed adapter’s phosphorylated
RNA 5′ end to an eligible native RNA 3′ end. The attached adapter retains
its terminal two DNA bases through recovery.

The 20-base complementary arm of the custom RTA bottom strand pairs across
the attached adapter. That alignment places the mixed adapter’s DNA 3′ end
next to the phosphorylated 5′ end of the RTA top strand. The model now
shows the splinted nick and the sealed local DNA–DNA junction entering
reverse transcription. Exact historical RTA and motor-adapter geometry in
other branches remain open.

## 5′ monophosphate adapter contact

The published TERA-Seq library Methods and Supplementary Table S1 distinguish
two photocleavable-biotin RNA adapters by their 3′ ends. For the T4 RNA ligase 1
branches, the private model now shows the free adapter 3′ hydroxyl adjacent to
the eligible native RNA 5′ monophosphate and the sealed RNA junction. The
adapter retains its distal 5′ photocleavable biotin. This local reference
leaves transcript identity, other end classes and ligation occupancy open.
For the 5′ hydroxyl branch, the model shows RtcB joining the adapter’s 3′
phosphate to the eligible native RNA’s 5′ hydroxyl on the poly(A) beads.
The sealed RNA junction retains the adapter’s distal 5′ photocleavable biotin.
The study Methods and Results specify the on-bead reaction and Supplementary
Table S1 gives the adapter modification. Step 2 of the
[NEB M0458 RNA ligation protocol](https://www.neb.com/en/protocols/2016/10/13/typical-protocol-for-rna-ligation-m0458)
confirms the donor and acceptor chemistry. The exact study-era instructions
are unverified, so the model keeps the study’s on-bead handling without
assigning vendor reaction settings to the experiment.


## RTA-primed hybrid at sequencing-adapter ligation

Main text describes first-strand synthesis after RTA ligation, cleanup of
the RNA/cDNA hybrid, and sequencing-adapter ligation. The historical
[ONT SQK-RNA002 guide, DRS_9080_v2_revR_14Aug2019](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/direct-rna-sequencing-sqk-rna002-DRS_9080_v2_revR_14Aug2019-minion.pdf.pdf)
shows these steps in its overview and identifies RMX as the sequencing
adapter supplied with that kit. TERA-seq used RNA001 and RNA002 and keeps
its custom RTA for TERA3 and 5TERA3. The graph uses the co-present RTA
priming strand and carries the native RNA and its cDNA through cleanup
into sequencing-adapter ligation. The study's time and temperature differ
from the kit guide, so the model retains the study's settings.

```
{{scene: chem.splinted_rta_scene(sealed=True, copied=True)}}
```

Full motor-adapter order, physical
junction and allocation of kit versions to individual libraries remain
open.

The study's Cell Culture and RNA Preparation sections identify endogenous
human HeLa RNA. Its library-preparation Methods put the Qubit measurement
on a separate aliquot after the final cleanup. The acquisition input keeps
the verified native RNA/cDNA interval from the post-ligation preparation
through this split. The actual motor contact remains open.

## Antisense depletion before native-end tagging

In TERA3 and 5TERA3, the graph shows hybridization of the custom
biotinylated DNA probe pool to targeted RNA, then binding and magnetic
separation with streptavidin beads. The retained material includes RNA
with and without poly(A) tails. The local probe–RNA duplex has unknown
sequence and extent. The published RNase H comparison is outside this
production route. [TERA-Seq Methods and Results](https://doi.org/10.1093/nar/gkab713)

The cited Akron3 Methods describe hybridization before capture and
supply the operation order. The exact TERA-Seq probe inventory remains
open. The full cited Nature Protocols procedure remains behind publisher
access controls.
[Akron3 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5889319/) ·
[Akron-seq protocol](https://doi.org/10.1038/s41596-019-0151-9)

## Custom RTA preparation in the private preview

The published TERA3 Methods (PMC8599856 JATS line 69) describe
annealing separately supplied custom RTA top and bottom oligos.
The 5TERA3 route uses the same custom RTA. The private page shows
both original oligos forming the Table S1 duplex and follows that
stock into the splinted ligation and reverse-transcription steps.
The visible sequence check passes. The exact native motor adapter
and study-specific historical kit assignment remain open, along
with full procedural-source coverage for publication.

## 5TERA3 source inventory and two-end continuity

The published 5TERA3 procedure and Supplementary Table S1 now
qualify the graph's explicit steps from RppH decapping through
5′ ligation, capture, on-bead 3′ ligation and formamide release.
The shared library preparation Methods support the TERA3/5TERA3
RTA, reverse-transcription and sequencing handoffs. The selected
two-end molecule retains its 5′ adapter and biotin on the depicted
RNA through 3′ ligation, custom RTA attachment and RNA/cDNA formation.
The TERA3-only branch remains singly tagged. The inventory covers
the documented operations and leaves the exact historical kit,
motor chemistry and remaining delegated source review open.

## Library quantification and acquisition

After the post-ligation RNAClean XP recovery, the published Methods allocate
1 µL of each library to the Qubit DNA HS assay. The private graph separates
that aliquot from the material retained for direct RNA sequencing, then
records the assay on the analytical branch. Both fractions initially carry
the same modeled RNA/cDNA interval. The study assigns the native RNA
library to MinION with an R9.4 flow cell. Exact historical motor-adapter
geometry remains open. [Published library preparation Methods](https://doi.org/10.1093/nar/gkab713)

### Motor-ligation cleanup before Qubit

Published Methods lines 65 and 69–73 specify RNAClean XP recovery
and a 21 µL Elution Buffer step after motor-adapter ligation. The
historical RNA002 manual steps 24–32 separate bead capture, two
Wash Buffer rinses and transfer of the clear eluate. The graph
now shows these reference fractions and routes the source library
eluate into Qubit allocation. The RNA002 guide supplies the
conditional wash sequence. It does not assign that kit to a specific
TERA library or establish the occupied motor junction. The article
also reports RNA001. Its exact applicable vendor original and the
outstanding delegated RNA depletion details remain open.
[ONT RNA002 DRS_9080_v2_revR_14Aug2019, steps 24–32](https://crtp.ccr.cancer.gov/sf/wp-content/uploads/sites/2/2024/08/direct-rna-sequencing-sqk-rna002-DRS_9080_v2_revR_14Aug2019-minion.pdf.pdf#page=8)

### Mass-based flow-cell allocation

The published TERA-seq Methods quantify one microliter of each cleaned
library by Qubit DNA HS. The discussion of sequencing bias states that
libraries were loaded based on total sample mass, without prior size
selection. The model now uses the analytical estimate as a condition
for allocating retained library to the flow cell. It keeps both the
assayed aliquot and any stock outside loading separate. The study's
exact loading mass, kit-to-library assignment and running mixture
remain open.
[Published TERA-seq Methods and discussion](https://pmc.ncbi.nlm.nih.gov/articles/PMC8599856/)

The 5TERA paths use Thermo Fisher Dynabeads Oligo(dT)25 (61002), identified in the defining Methods and reagent table. The capture panel shows a representative poly(A) register with the bead-bound dT25. The native tail length, occupied register and historical instruction revision remain open. [Thermo Fisher product instructions](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0019067_DynabeadsOligo_dT25_PI.pdf)

Supplementary Table 2 and official PRJNA673166 RunInfo match 5TERA3 replicate 1 to HeLa SRX9413821/SRR12961083 on MinION. The reported raw-read count equals the 1,721,453 deposited spots, and its layout is single-read direct RNA. The historical adapter geometry, motor interface and programmed run details remain open. No reads were sampled.

[NCBI RunInfo SRX9413821](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX9413821)

The duplicate PMC Cloud PDF and JATS entries resolve to the already cached defining VOR. Its library-preparation section identifies the RNA001 and RNA002 families. The apparent additional sources were duplicate serializations. The exact study kit-to-library assignment and occupied motor junction remain open.

### Checkpoint 3760 source follow-up

The published 5TERA3 procedure recovers double-adapted RNA in formamide/EDTA, captures it on RNAClean XP, then elutes it into a separate water fraction before ligation of the custom RTA. The graph now preserves the adapted species across these separate physical states into the RTA input. Historical motor-adapter assignment remains open. [Published 5TERA3 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8599856/)

### Checkpoint 3780 source follow-up

The 2021 defining TERA3 Methods specify storing annealed custom RTA as frozen aliquots. The graph allocates material from the annealed duplex into the selected ligation contribution and separately records the stored aliquots. The authors’ later protocol corroborates the custom oligo orders for this comparison. Historical commercial kit assignment and motor interface remain open. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8599856/) [Later author protocol, §2.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12013618/)

### Checkpoint 3800 source follow-up

In the defining capped-RNA route, oligo(dT) beads receive three Washing Buffer B washes after phosphatase treatment, then a separate ThermoPol exchange before RppH. The graph now keeps that final buffer exchange explicit while the captured RNA continues into decapping. The historical motor junction remains open. [Published capped-RNA Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8599856/)

### Checkpoint 3840 source follow-up

Supplementary Table S1 and the defining TERA3 Methods identify the custom RTA bottom strand. The graph now carries its actual ordered sequence as the co-present RT primer in the same ligation mixture. Its 3′ arm is the contact already computed on the mixed RNA/DNA adapter. The RNA001/RNA002 kit priming strand and motor junction remain open. [Published Methods and Supplementary Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8599856/)

### Checkpoint 3860 source follow-up

The original 5P route elutes RNA from oligo(dT) beads, binds the eluate to fresh RNAClean XP and collects a separate water elution before RTA ligation. The graph now separates those material states and keeps the explicitly reported 1.8× rebinding and 9.5 µL recovery scoped to the 5P path. Historical motor-adapter assignment remains open. [Published 5TERA Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8599856/)

### Motor-ligation preparation and recovered native RNA

The main Methods place RNAClean XP recovery between sequencing-adapter
ligation and loading. The schematic now shows the represented native
RNA/cDNA hybrid in the ligation mixture, then carries that selected
population to the eluate. Recovery of other reaction components, the
occupied adapter junction and the exact historical kit assignment remain open.
[Published TERA-seq library Methods](https://doi.org/10.1093/nar/gkab713)

## Cited depletion inventory and selected acquisition

Supplementary Table 2 in the cited Akron3 study gives eight
3′-biotinylated rRNA probes and eight for capped small nuclear
RNAs. That table describes the predecessor's depletion stock.
TERA-Seq Methods and Results cite both the Akron3 paper (reference 9)
and the detailed Akron-seq protocol (reference 43) for subtraction
before library preparation. They also cite reference 43 for DNase
treatment. The study's exact probe membership and locally applied
details remain open because the applicable full protocol section
remains gated.

For HeLa 5TERA3 replicate 1, the native RNA with ligated terminal
tags and the custom RTA separates the RNA path from its companion
cDNA. The original SRR12961083 record describes a variable-length
MinION read. Its mean is 462.66 bases and its standard deviation is
415.90 bases across 1,721,453 archived records, matching the
Supplementary Table 2 count. This describes the deposit. The kit
option used during basecalling leaves the historical physical
sequencing adapter unassigned. No reads were sampled.

[Akron3 Supplementary Tables 1–2](https://pmc-oa-opendata.s3.amazonaws.com/PMC5889319.1/NIHMS938868-supplement-2.pdf) ·
[Cited Akron-seq protocol](https://doi.org/10.1038/s41596-019-0151-9) ·
[5TERA3 replicate 1 SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR12961083&rettype=full&retmode=xml)

The default readout distinguishes variable-length native RNA from the companion cDNA. It reports 3′-to-5′ acquisition, with terminal adapters used to identify both ends in basecalled reads. The exact matched archive records one stored read per spot. The historical motor kit and its contact remain open. [Published 5TERA3 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8599856/) [Selected HeLa archive SRR12961083](https://www.ncbi.nlm.nih.gov/sra/SRR12961083)

## Re-enable attempt (2026-12-20)

The published Methods delegate DNase treatment, rRNA and small-RNA subtraction, and streptavidin enrichment to reference 43, the [Akron sequencing Nature Protocols paper](https://doi.org/10.1038/s41596-019-0151-9). That paper is not in PMC or Europe PMC, and the publisher page is paywalled from this network. Only its Reporting Summary could be retrieved. The pending hold therefore stays and the protocol stays disabled. The ONT SQK-RNA002 motor adapter is standard vendor chemistry and no longer needs an exact kit revision under the 2026-12-20 rule.
