# Nano-tRNAseq — source-qualified partial preparation

[Defining paper](https://doi.org/10.1038/s41587-023-01743-6), *Quantitative analysis of tRNA abundance and modifications by nanopore RNA sequencing*.

Two published originals were inspected: mainPMC10791586 (publishedCCBY, not AM), actualFig1PDFp3 and Methods202/206; actualTableS25 inMOESM3. One source slot remains unused. No modernRNA004 constructor or failed strategy is inherited.

🟢 Both mature-tRNA ends receive preannealed RNA padding. The selected3′RNA:DNA adapter has{{= chem.sugar_count('rna3', 'RNA') }}RNA residues followed by **{{= chem.sugar_count('rna3', 'DNA') }}DNA A residues**; tokenize the rawrA-prefixed tail rather than counting printed terminalAletters in isolation. The5′RNAadapter is{{= len(chem.bases('rna5')) }}nt and endsrN; it is a complementary matureCCA/discriminator binding class, not a UMI. All-RNA3′padding and polyadenylation/DNA-only strategies are separate failed/optimization branches. SourceFig1b distinguishes nativeRNA transport from protective cDNA.

🟢 Deacylate biologicalyeasttRNA in10µlwater+95µl100mMTris9/37°C30min; sourceZymoR1016 retention≥17nt with1.3×ethanol, TapeStationRNAHSQC. Anneal5′/3′padding1:1 in10mMTris7.5/50mMNaCl/1µlRNasin,50ngµl,75°C15s then.1°Cs to25°C. Prepare sourceRTAoligoA/B similarly. Add selected preannealed padding to tRNA at1.2:1 (average90nt assumption source-specific),50µl20%PEG/Rnl2buffer/4µl6mgml in-houseRnl2/1µlRNasin;RT2h. RNAclean2×/15min/70%ethanol/elute10min;RNAHSQubit.

🟢 Select200ng paddedRNA plusRTA1:2 (source~4.3pmolRNA/8.6pmolRTA),15µlQuickLigationbuffer/1.5µlT4DNAligase/.5µlRNasin,RT30min. Add25µl actualRTmaster (13µlwater/2µl10mMdNTP/8µl5×Maximabuffer/2µlMaximaHMinus) directly,60°C1h/85°C5min/4°C. RNAclean2×. RMXligation40µlQuickLigationbuffer/3µlT4DNAligase/6µlRMX,RT30min;RNAclean2×10min/two150µlWSBwash/elute20µlELB10min. Add17.5µlwater+37.5µlRRB;keepice. FLO-MIN106QC/priming/loading follow sourceSQK-RNA002. Actual stock selections/remainders and opaque RMX/motor/flowcell boundaries remain explicit; no sequence body or active enzyme dose borrowed from a newer kit.

🟢 TableS25 provides full5′RNA,3′RNA:DNA,RTA-A andRTA-B orders; the all-RNA3′adapter and3′RTtestadapter are comparators. All mixed-sugar residues and5P states remain literal. MaximaRT protects/linearizesRNA; reads remain nativeRNA, not cDNA sequencing.

Main Methods line 250 describes a 1-second adapter maximum and a 2-second
strand minimum. Extended Data Figure 4 gives a 2-second adapter maximum
and a 1-second strand minimum. These are computational thresholds.
Supplementary Table 7 assigns the latter custom thresholds to the two
cultured wild-type yeast runs. The exact acquisition settings for the
commercial input shown here remain open.

The private graph selects the source commercial total yeast tRNA branch, beginning with its actual deacylation input. Cell culture/extraction, synthetic tRNA manufacture, PAGE for LC–MS/MS and RT-validation RNase digestion are outside this branch. Full source oligos have typed sugar identities and complete ordering fixtures. Computed adapter pairing establishes only the local core: the RTA divergent arms remain unpaired, and the exact poly(A)/T10 register is unassembled. Known adapter 5P donor geometry is retained without claiming a complete sealed native tRNA product; the RNA5 5′ chemistry remains unassigned. QC and unused stocks have separate fates. One actual25µl master supplies the RT enzyme, nucleotides and buffer; no extra primer or fresh duplicate components are invented.

Source TableS25 orders (5′→3′), retaining modifications and sugar notation:

| Component | Verbatim ordering |
|---|---|
| 5′ RNA padding | `{{= chem.RAW['rna5'] }}` |
| 3′ RNA:DNA padding | `{{= chem.RAW['rna3'] }}` |
| RTA A | `{{= chem.RAW['rta_a'] }}` |
| RTA B | `{{= chem.RAW['rta_b'] }}` |

Local padding geometry; the target tRNA and sealed products are unassembled:

```
{{scene: chem.padding_scene()}}
```

Cropped RTA paired-stem fragments only; divergent arms and poly(T) tail are omitted from this view. Complete source oligos are listed above. The RNA poly(A) binding register is unassembled:

```
{{scene: chem.rta_core_scene()}}
```

## Source-qualified public preparation page

The page now publishes the selected commercial total yeast tRNA route, with a curator-written literal inventory linking the source-supported stages to the model. The two existing SourceItems describe the selected branch and computational-setting difference; neither was a broad missing-library obligation. Both remain declared and covered. Whole occupied tRNAs, ligation junctions, RMX/motor and modified-base read behavior remain unassembled, without an absence claim. The complete workflow and unresolved chemistry remain visible in a collapsed section.

Analytical TapeStation/Qubit allocations are typed as QC. Used and remaining padding/RTA stocks retain the same known source oligos and modifications. The three source RNasin contributions (1 µl padding anneal, 1 µl padding ligation, 0.5 µl RTA ligation) are explicit molecular inputs. The residue parser remains unchanged: terminal `rN` is one RNA residue, making RNA5 entirely RNA; it is not a molecular identifier. Source main250 versus Extended Data Fig4caption300 read-classification settings are disclosed on the page. No inferred occupied tRNA or example genome sequence is drawn.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read published Methods202/206 and visually inspected Figure1b in the original PDF. The figure explicitly distinguishes padding oligos, ligation to native tRNA, RTA, protective RT and sequencing-adapter addition. The complete modified source orders now appear on the public page as well as in these notes.

🟡 Visible product classes use the source intended padding order, retain separate native RNA and protective cDNA, and mark exact occupied joins/register/RT extent as unassembled. Initial commercial-tRNA aminoacylation is unassigned; deacylation is an actual transition. The 25 µl RT master is added directly to the 15 µl RTA reaction; the subsequent 3 µl ligase addition is distinct from the earlier 1.5 µl. Native RNA remains the sequencing substrate; no PCR or modern RNA004 chemistry is introduced. This is a bounded presentation pass, not complete reaction/source validation.


## RTA ligation and protective RT audit

Published Methods and Fig. 1b place RTA ligation after tRNA padding
and before protective RT. 🟡 The Table S25 oligos support a productive
register in which the RTA B ten-base dT tail pairs with the final
seven RNA adenosines and three DNA adenosines of RNA3. This places
the RTA A 5′ phosphate adjacent to the RNA3 3′ DNA end and leaves
the RTA B 3′ end pointing toward the tRNA for reverse transcription.
The representative product marks that ligation junction and the
start of the protective copy. The native tRNA sequence and actual copy
length remain open.

## Local RNA002 motor-adapter handoff

Figure 1b, steps 4–5, places the motor-bearing continuation at the distal end of the RTA A strand, which is already covalently attached to the padded tRNA. The historical [ONT SQK-RNA002 sequence-specific guide](https://nanoporetech.com/resources/research-area/human-genomics/document/ss-direct-rna-sequencing-sqk-rna002) names RMX as the adapter added to the recovered reverse-transcription preparation. The [NEB M0202 reference](https://www.neb.com/en-us/products/m0202-t4-dna-ligase) supports a 3′ hydroxyl–5′ phosphate joining reaction in a paired context.

Display scope (2026-12-20, sequencing-ends gate): the sequenced strand is now drawn from the published 5′ RNA padding to the RTA A 3′ end, both known from the Methods oligo orders and EP4345167A1. The RMX donor strand that continues from the RTA A 3′ end is carried as a labelled 3′ extension with order unassigned, instead of a placeholder segment inside the strand. The opposing-arm contact to the RTA A tail is unchanged. No RMX or motor base is drawn, so nothing here is invented. The native tRNA body between the padding arms stays an unresolved role token.

The model marks the inferred RTA A 3′ hydroxyl–RMX 5′ phosphate
junction after protective RT. The authors’ application EP4345167A1
Fig. 2C, step 4, shows the opposing adapter arm across the distal RTA A
segment. Paragraph [0078] identifies a hybridization region on that arm.
The RTA A order in published Table S25 and application Table 1 leaves
`TAGTAGGTTC` exposed beyond the paired RTA A/B core. The diagram shows
the inferred complementary interval, `GAACCTACTA` in 5′→3′ order,
in the RMX opposing arm of the loaded assembly.
[Published Figure 1b](https://www.nature.com/articles/s41587-023-01743-6/figures/1)
[Author application EP4345167A1](https://data.epo.org/publication-server/rest/v1.2/patents/EP4345167NWA1/document.pdf)

The local match leaves the complete native RMX strand orders,
the RNA-containing strand’s motor-bearing 3′ physical boundary, and
the first bases translocated through the pore unassigned. The separate
protective cDNA accompanies the RNA through the reported cleanup and
loading. No reads were sampled.

Page 2 of the historical SQK-RNA002 guide specifies that the molecule
passes through the pore 3′→5′ and the basecaller displays the read
5′→3′. The inferred physical path runs from the RNA-linked RMX side
through RTA A, the 3′ padding, native tRNA and the 5′ padding. The
opposing RMX arm supplies a local contact outside that covalent path.
[Oxford Nanopore RNA002 guide, p. 2](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/direct-rna-sequencing-sqk-rna002-DRS_9080_v2_revR_14Aug2019-minion.pdf.pdf#page=2)

Figure 1 of Sun et al.'s NEB comparison independently places RMX past
RTA on the RNA-linked strand and shows a shorter opposing arm for
the same SQK-RNA002 kit. Its poly(A)-enriched mouse RNA and reverse
transcriptases differ from the yeast preparation. The schematic
supports the arm placement and gives no oligo order, motor register
or evidence for the occupied yeast RNA structure.
[NEB RNA002 comparison, Fig. 1](https://www.neb.com/en-us/-/media/posters/document/induro-a-novel-reverse-transcriptase-for-nanopore-direct-rna-sequencing.pdf?hash=DCB2F796C9C740875D19635AEA70F124&rev=a288b7b9fa9b406c8a679f2f2338f408&sc_lang=en-us)

## Physical ligations and native RNA loading

The original Nano-tRNAseq Methods name the two adapter attachment
reactions: padding with T4 RNA ligase 2 and motor adapter attachment
with T4 DNA ligase. The graph now identifies each as ligation and
carries the representative native RNA and protective cDNA through
the loading allocation. The retained native RNA supplies the
nanopore strand. The protective cDNA, historical RMX body and full
occupied ligation geometry remain distinct from that readout.
[Published Nano-tRNAseq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10791586/)

### Flow cell handoff

The Nano-tRNAseq Methods specify the final water/RRB mix and delegate FLO-MIN106 quality control, priming, and loading to SQK-RNA002. ONT DRS_9080_v2_revR (14 Aug 2019) documents the pore check and distinguishes the two priming-port additions of Flush Buffer plus Flush Tether from transfer of the prepared library through the SpotON sample port. The historical guide provides reference volumes. The study does not identify a revision or a measured loading volume. [Historical SQK-RNA002 instructions](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/direct-rna-sequencing-sqk-rna002-DRS_9080_v2_revR_14Aug2019-minion.pdf.pdf)

After protective reverse transcription, the article uses the preceding
RNAClean XP cleanup procedure, which elutes in nuclease-free water. The
post-RMX cleanup retains the motor-adapted molecules on beads, washes the
pellet twice with WSB and releases the retained library into 20 µL ELB.
Adding the stated 17.5 µL water and 37.5 µL RRB gives 75 µL nominal loading
mixture. The measured transfer volume remains open.

ONT's October 2018 SQK-RNA002 safety sheet lists a distinct 45 µL RNA
sequencing-adapter stock alongside the reverse-transcription adapter,
wash, elution and running buffers. The stock list corroborates the reagent
roles and leaves the RMX strand orders, study lot and motor contact open.
[ONT SQK-RNA002 stock sheet, Chinese edition, §3](https://nanopore.yilimart.com/static/images/msds/Chinese%20MSDS%20-%20SQK-RNA002.pdf)

The productive padded-tRNA class now stays visible through cleanup and the QC and input allocations preceding RTA ligation. The native tRNA sequence and individual padding junctions remain unresolved.

## Physical library, alignment reference and signal classification

The authors’ June 2022 submission contains 42 tRNA references plus two
rRNA and two padding controls. All tRNA entries start with the 24-base 5′
padding and end with the 30-base RNA component of the 3′ padding. The final
three DNA adenosines in the ordered 3′ adapter, RTA and RMX are outside the
alignment reference. These endpoints describe the expected alignment
interval. Individual basecalled reads may cover less of that interval.
[Pinned alignment reference](https://github.com/novoalab/Nano-tRNAseq/blob/38b68e30fb66c108fb8602b0bb1bb55f95711c62/ref/yeast.tRNA.ext.fa)

The short-strand configuration in the same submission classifies an
adapter event with duration below two seconds and a strand event with
duration above one second. This matches the custom settings listed in
Table S7 for cultured wild-type runs 7 and 11. The script describes
signal classification. The exact configuration used on the commercial
total tRNA preparation pictured here remains open.
[Pinned MinKNOW settings](https://github.com/novoalab/Nano-tRNAseq/blob/38b68e30fb66c108fb8602b0bb1bb55f95711c62/conf/package/sequencing/sequencing_MIN106_RNA_short.toml)


## Cultured yeast comparison runs in ENA

The published Supplementary Tables 7 and 27 join cultured wild-type yeast
runs 7 and 11 to ENA samples ERS13428226 and ERS13428230. The ENA report
identifies MinION runs ERR10224971 and ERR10224975, respectively. Their
listed submissions are Oxford Nanopore native archives. Table 27 identifies
the deposited segmentation as custom. Table 7 reports the custom
adapter-maximum and strand-minimum pair as 2 seconds and 1 second for
both runs. The charted preparation begins with commercial yeast total
tRNA AM7119, and the archive comparison uses cultured wild-type extracts.
The kit supplier and sample-level comparison leave the physical RMX ends
and the settings of that commercial input unresolved.
[Published Supplementary Tables 7 and 27](https://pmc-oa-opendata.s3.amazonaws.com/PMC10791586.1/41587_2023_1743_MOESM3_ESM.xlsx)
· [ENA project PRJEB55684](https://www.ebi.ac.uk/ena/browser/view/PRJEB55684)

## Commercial input and acquisition scope

The selected input is the commercial total yeast tRNA named by catalogue number AM7119. The published Methods attribute it to Sigma-Aldrich. The 2008 manufacturer sheet 4382145B lists the same SKU as Ambion yeast tRNA purified from brewer’s yeast. The diagram identifies the material by SKU. The supplier attribution and lot used by the authors remain open. The Methods distinguish this material from the commercial R4018 tRNAᴾʰᵉ and cultured BY4741 RNA. [Published Methods, tRNA deacylation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10791586/) · [Ambion AM7119 product sheet](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/sp_7119.pdf)

The paper reports Guppy 3.6.1 high-accuracy basecalling. Supplementary Table 27 lists IVT samples, mixtures with commercial tRNAᴾʰᵉ and cultured yeast samples. No row identifies a run for AM7119 as the total-tRNA input. The first and last basecalls therefore remain unassigned for the chosen preparation. The physical leader end, 5′ padding chemistry and mapped reference limits are separate questions. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10791586/) · [Supplementary Table 27](https://pmc-oa-opendata.s3.amazonaws.com/PMC10791586.1/41587_2023_1743_MOESM3_ESM.xlsx)

### Leftover adapter stocks and ligation labels (2026-12-20)

🔴 The Methods (PMC10791586) give the annealing recipe and the amounts added to each ligation (padding at tRNA:padding 1.2:1; RTA at RNA:RTA 1:2), but not how much padding or RTA duplex is prepared or what happens to the remainder. The leftover-stock terminals now say exactly that. The RTA and RMX ligation volumes and times moved from the step labels into condition inputs.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The RTA A tail and RTA B 5′ arm carry notes identifying them as the RMX ligation contact and probable tether site (class d).

🔴 Still not published by ONT (class e): the RNA sequencing adapter strands (RMX for RNA001/002; RLA beyond the basecalled stretch for RNA004), the motor and the ligation register. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
