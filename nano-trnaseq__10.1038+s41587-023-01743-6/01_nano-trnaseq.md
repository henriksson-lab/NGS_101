# Nano-tRNAseq — source-qualified partial preparation

[Defining paper](https://doi.org/10.1038/s41587-023-01743-6), *Quantitative analysis of tRNA abundance and modifications by nanopore RNA sequencing*.

Two published originals were inspected: mainPMC10791586 (publishedCCBY, not AM), actualFig1PDFp3 and Methods202/206; actualTableS25 inMOESM3. One source slot remains unused. No modernRNA004 constructor or failed strategy is inherited.

🟢 Both mature-tRNA ends receive preannealed RNA padding. The selected3′RNA:DNA adapter has{{= chem.sugar_count('rna3', 'RNA') }}RNA residues followed by **{{= chem.sugar_count('rna3', 'DNA') }}DNA A residues**; tokenize the rawrA-prefixed tail rather than counting printed terminalAletters in isolation. The5′RNAadapter is{{= len(chem.bases('rna5')) }}nt and endsrN; it is a complementary matureCCA/discriminator binding class, not a UMI. All-RNA3′padding and polyadenylation/DNA-only strategies are separate failed/optimization branches. SourceFig1b distinguishes nativeRNA transport from protective cDNA.

🟢 Deacylate biologicalyeasttRNA in10µlwater+95µl100mMTris9/37°C30min; sourceZymoR1016 retention≥17nt with1.3×ethanol, TapeStationRNAHSQC. Anneal5′/3′padding1:1 in10mMTris7.5/50mMNaCl/1µlRNasin,50ngµl,75°C15s then.1°Cs to25°C. Prepare sourceRTAoligoA/B similarly. Add selected preannealed padding to tRNA at1.2:1 (average90nt assumption source-specific),50µl20%PEG/Rnl2buffer/4µl6mgml in-houseRnl2/1µlRNasin;RT2h. RNAclean2×/15min/70%ethanol/elute10min;RNAHSQubit.

🟢 Select200ng paddedRNA plusRTA1:2 (source~4.3pmolRNA/8.6pmolRTA),15µlQuickLigationbuffer/1.5µlT4DNAligase/.5µlRNasin,RT30min. Add25µl actualRTmaster (13µlwater/2µl10mMdNTP/8µl5×Maximabuffer/2µlMaximaHMinus) directly,60°C1h/85°C5min/4°C. RNAclean2×. RMXligation40µlQuickLigationbuffer/3µlT4DNAligase/6µlRMX,RT30min;RNAclean2×10min/two150µlWSBwash/elute20µlELB10min. Add17.5µlwater+37.5µlRRB;keepice. FLO-MIN106QC/priming/loading follow sourceSQK-RNA002. Actual stock selections/remainders and opaque RMX/motor/flowcell boundaries remain explicit; no sequence body or active enzyme dose borrowed from a newer kit.

🟢 TableS25 provides full5′RNA,3′RNA:DNA,RTA-A andRTA-B orders; the all-RNA3′adapter and3′RTtestadapter are comparators. All mixed-sugar residues and5P states remain literal. MaximaRT protects/linearizesRNA; reads remain nativeRNA, not cDNA sequencing.

Main250 describes custom1secondadapter/2secondstrand thresholds; ExtendedData4caption300 describes2secondadapter/1secondstrand thresholds. Both are retained as published computational wording, not a chemistry change or proven actual setting. Exact configuration used for a given run is unassembled; no physical70/140nt size-selection step is inferred. Full occupiedRNA/RTA/RMX/cDNA products, in-house enzyme production and exact historical kit internals remain unassembled, not confirmed absent.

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
start of the protective copy. The native tRNA sequence, actual copy
length and historical RNA002 RMX junction remain open.

## Local RNA002 motor-adapter handoff

Figure 1b, steps 4–5, places the motor-bearing continuation at the distal end of the RTA A strand, which is already covalently attached to the padded tRNA. The historical [ONT SQK-RNA002 sequence-specific guide](https://nanoporetech.com/resources/research-area/human-genomics/document/ss-direct-rna-sequencing-sqk-rna002) names RMX as the adapter added to the recovered reverse-transcription preparation. The [NEB M0202 reference](https://www.neb.com/en-us/products/m0202-t4-dna-ligase) supports a 3′ hydroxyl–5′ phosphate joining reaction in a paired context.

The model now marks the inferred RTA A 3′-OH and RMX 5′ donor and shows their selected sealed junction after protective RT. The complete RMX strand orders, paired register and motor assembly remain unresolved. The schematic retains protective cDNA alongside native RNA and uses the study's reported reaction and cleanup. No reads were sampled.

Figure 1b shows an opposing RMX arm alongside the covalent continuation
from RTA A. The ligation view now marks the RTA A 3′ acceptor and shows
that opposing arm as an unplaced component before and after attachment.
The loading state carries forward the recovered assembly, including the
separate protective cDNA. The RMX pairing register and motor placement
remain open.
[Published Figure 1b](https://www.nature.com/articles/s41587-023-01743-6/figures/1)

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

The productive padded-tRNA class now stays visible through cleanup and the QC and input allocations preceding RTA ligation. The native tRNA sequence and individual padding junctions remain unresolved.
