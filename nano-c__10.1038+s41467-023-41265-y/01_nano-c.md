# Nano-C — source-qualified partial preparation

[Defining publication](https://doi.org/10.1038/s41467-023-41265-y), published Nature Communications2023/PMC10497529. Closed three-original pass: main Methods231–245/Results113–121 and actualFig3PDFp5; published SI1actualFigS4p7 overview/comparison; published SupplementaryData4MOESM7 workbook firstsheet gRNA/probe sections, rawXML/text, particularlyA72/B75–B104. Mandatory whole-bundle scraper37sequences/3representations; largeData1 skipped by scanner, not an absence conclusion. No preprint, vendor or predecessor original adopted.

🟢 Nano-C captures DNA contacts through Cas9 viewpoint cutting and site-specific biotin-T7 probe annealing/extension, C1 capture, SbfI release and IVT. The native RNA carries a DNA-contact report; modality is DNA. This is a physical selection/linear-amplification boundary relative to MC-4C viewpoint inversePCR or Pore-C DNA readout. Viewpoint multiplexing, cellular perturbations and shared analysis software alone are not extra methods. Results/Fig3 describe up to15viewpoints; Methods warns more than12gRNAs reduced on-target reads. Preserve these respective scopes without forcing one fixed panel.

🟢 Source15million cells:2%formaldehyde10minRT/.125Mglycine; two20minice lyses in10mMTris8/10mMNaCl/.2%NP40/proteaseinhibitor; .5%SDS62°C10min/1%Triton quench. NlaIII400U37°C4h plus another400Uovernight,62°C20min inactivation;5µlHC-T4ligase/1×buffer/1%Triton/**10µg/µlBSA as printed**/16°C4h. ProteinaseK50µl65°Covernight, phenol-chloroform-IAA/ethanol recovery. Actual molecules can include branched/mixed concatemer classes; no pure linear or perfect contact-specific population is assumed.

🟢 Prepared gRNAs are inputs; their IVT/DNase/phenol/isopropanol production is outside this selected library graph. For each guide3300ng plus33pmolCas9, total25µlNEBuffer3.1/RT10min; combine with20µg3CDNA/water to250µl,37°Covernight/65°C30min. RNaseIf1250U37°C45min/70°C20min,1×AMPure/elute55µl; select53.5µl plus6.5µlFFPERepairBuffer/2µlRepairMix20°C15min/3×AMPure. Untransferred1.5µl is separate; repairedstock elution and its remainder are unassigned.

🟢 Probe first base is biotinylated (Data4A72). Representative chr3intra-TAD upstream and downstream whole ordersB75/B76:

```
TTAGACCTGCAGGTTAGATAATACGACTCACTATAGGGAGCTAGGGAGTAAAATACAACAAAGTTGTCAA
TTAGACCTGCAGGTTAGATAATACGACTCACTATAGGGAGATCGGCTAGAATTTGGCTACACAAACCAGT
```

The firstT carries biotin; do not replace this with an extra biotin nucleotide or an asserted terminal linker chemistry. Fixed linker/SbfI site/T7 promoter and terminal30nt target arm are modeled locally. The source calls SbfI recognition CCTGCA^GG and T7promoterTAATACGACTCACTATAGGGAG. Model annealing to an inferred complementary target arm is a conditional local geometry, not proof of whole occupied genomic molecules or polymerase products. These probes are not ligated adapters.

🟢 Mix.25µl of each40µMprobe, water to10µl; add28.5µl repairedDNA/10µl5×OneTaqbuffer/1µl10mMdNTP/1µlOneTaq. Values total50.5µl as listed; no water adjustment or source error claim.95°C8min/cool1°Cper15s to65°C/68°C5min/4°C, then dilute to200µl. C1beads5µl perprobe, washed/resuspended200µl Binding&Wash10mMTris7/1mMEDTA/2MNaCl; add all toDNA,RT30min mixing. Wash3×200µl1×Binding&Wash, then43µlwater+5µlCutSmart37°C20min. Source subsequently adds43µlwater/5µlCutSmart/20USbfI37°C20min to release boundDNA; wash disposal is a physical workup, not extraDNA production. Retain releasedDNA separately from residual bead-bound material;1×AMPure/elute11µl, select10µl for IVT and retain nominal1µl separately.

🟢 IVT10µlDNA+15µl2×T7RiboMAXbuffer+3µlEnzymeMix+2µl5Mbetaine+1µlinhibitor,37°C60min (listed31µl). Stock composition is not expanded into invented fresh nucleotide doses. Poly(A)tailingAM135037°C10min,100µlRNAClean/elute12µl; actualQubitRNAHS aliquot separate. SQK-RNA002 preparation remains partial: both adapter ligations15min, RT50°C30min plus1µlSUPERaseIn, final24µlRNAClean rather than40µl. Library loading and retainedstock are distinct, exact allocations unknown. FLO-MIN106/R9/MinIONMK2.0,48–72h. RNA is the pore substrate; stabilizing cDNA is not substituted as the readout. Whole historical kit adapters, ligases, RT supplies and readlanding are unassembled rather than borrowed from newer kits.

🟡 Full occupiedDNA/RNA products, exact transcript starts and tails, probe incorporation distribution, SbfI product ends, kit molecular inventory, selectedgRNAs/panel and full readgeometry remain unassembled. Source filtering of viewpoint/mapping/contactcount is computational, not physical enrichment or sequenceUMI assignment. SI4 is a comparison overview only; no complete chemistry/source or accepted absence audit is claimed. Main directly cited conventional3C/ref85 and RNAseq/ref86 plus historical vendor recipes remain ordinary unread targets. Data5/6 coordinate datasets were not opened as chemistry originals. No lineage inheritance is inferred from shared enzymes, probes or platforms.

The private graph explicitly represents the printed BSA as a molecular additive. One actual3µl T7EnzymeMix supplies its T7polymerase catalyst class and other co-present components without a fresh duplicate enzyme addition. Historical RNA002 first/second adapter oligo classes and positive RTenzyme/nucleotide classes are explicit, with whole sequences, modifications, doses and actual stock packaging unassembled. Decomposition of kit supplies is inventory bookkeeping, not evidence of a premixed kit stock. Representative known probe components retain source orderings; actual panel membership is unassigned. The external-input oligo guard therefore checks no exact probe or produced kit component; whole-probe source fixtures and computed conditional annealing checks supply narrower verification.

## Direct RNA library handoff — 2026-12-04

The [Oxford Nanopore SQK-RNA002 protocol](https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna002) identifies the first reagent as the reverse-transcription adapter (RTA). Reverse transcription uses the RTA-ligated RNA. The recovered RNA–cDNA material from the first bead cleanup is then the input to the RNA Adapter Mix (RMX) ligation. The final cleanup recovers adapted RNA for sequencing. This describes the sequencing handoff from already prepared, polyadenylated chromatin-derived RNA.

The available vendor protocol lists 16 µl beads for the final cleanup. The Nano-C article reports 24 µl and calls 40 µl its baseline. The Nano-C account retains the study's 24 µl and leaves the exact historical vendor reference for the 40 µl baseline unresolved. The current guide does not establish a publication error.

The graph now carries a representative poly(A) RNA interval through RTA
ligation and reverse transcription. The RNAClean recovery between RT
and RMX is a separate step, and the recovered RNA–cDNA region remains
visible through final cleanup and loading. The shown poly(A) interval
has a schematic width. The native tail length, adapter strands, and
ligation registers remain open.

## RNA002 first adapter contact

The Oxford Nanopore RNA002 sequence-specific guide prints the reference
RTA strands and identifies the standard B strand's terminal ten dT
bases. The private view checks its stem and poly(A) contact, then
shows a representative seal from the RNA 3′ hydroxyl to the
phosphorylated A strand. The study's exact kit revision, native tail
lengths, RMX receiving junction and complete read geometry remain open.
[Oxford Nanopore RNA002 guide](https://nanoporetech.com/document/ss-direct-rna-sequencing-sqk-rna002)

## SbfI release and the T7 template

The published Methods place the SbfI site between the probe’s first biotinylated base and its T7 promoter. The reference cut leaves a four-base 3′ overhang on each side. The diagram now carries the selected promoter-bearing DNA into bead cleanup and IVT, with the biotin-bearing linker retained on the residual bead side. Actual native cleavage occupancy and distal ends remain open. The RNA Qubit aliquot is now typed as QC material. [Published Nano-C Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10497529/) · [NEB SbfI cleavage](https://enzymefinder.neb.com/)

ENA PRJEB44135 identifies its Nano-C records as single-read MinION
runs and groups them separately from the study's Illumina libraries.
The SRA copy labels the Nano-C library source genomic. The defining
Methods specify that the contact DNA is transcribed and that the
resulting RNA is loaded using SQK-RNA002. The schematic uses that
source for the physical read substrate. Exact motor-adapter geometry
and the run for a particular viewpoint panel remain open.
No reads were sampled.
[Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10497529/)
[ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJEB44135)

### Checkpoint 3880 source follow-up

The RNA002 reference identifies RTA B as the oligo that pairs to the selected poly(A) window. The graph now carries that conditional priming strand from the same first-ligation preparation into reverse transcription. This is an existing component of the RNA–RTA mixture. Native kit revision, actual occupied register and RMX junction remain open. [Published Nano-C Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10497529/) [Oxford Nanopore RNA002 guide](https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna002)

## RNA002 retention, wash and recovery

The published Nano-C Methods use 24 µL RNAClean XP for the final
purification. The [RNA002 DRS_9080 v2 revR guide, steps 24–32](https://crtp.ccr.cancer.gov/sf/wp-content/uploads/sites/2/2024/08/direct-rna-sequencing-sqk-rna002-DRS_9080_v2_revR_14Aug2019-minion.pdf.pdf#page=8)
supports distinct bead retention, WSB wash, and ELB elution. The
private graph retains the study bead volume and the conditional motor
adapter region through the recovered RNA–cDNA preparation. The paper
compares 24 µL against a 40 µL baseline, while this guide version
describes 16 µL. The exact study guide revision and eluate recovery
remain open.

The native RNA loading reaction now explicitly consumes the reported FLO-MIN106 R9 flow cell. The published acquisition used a MinION MK 2.0 for 48–72 hours. Pore-entry and historical RNA002 adapter strands remain open. [Nano-C, Direct-RNA sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC10497529/)


The direct-RNA graph records the published acquisition interval as a run condition at the existing flow-cell handoff. This follows the library route described under Direct-RNA sequencing. Native adapter assignment and formation of the read-entry junction remain unassembled. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10497529/)

## The RNA002 splint continues into the stabilizing cDNA

The RNA002 sequence-specific vendor document also prints the standard
poly(dT) form of the RTA B strand. Its stem pairs to RTA A while its
terminal 3′ poly(dT) holds the RNA poly(A) end. In the conditional
Nano-C view, the RNA is sealed to RTA A and the same RTA B extends
into a regional complementary DNA interval. The whole extension
boundary, the exact study kit revision, and the receiving strand and
contact for RMX remain open. The Oxford Nanopore reference distinguishes
RNA translocation through the pore from 3′ to 5′ and the displayed
basecalled sequence from 5′ to 3′. The physical substrate is the
in vitro RNA copy of the contact DNA. No reads were sampled.
[Defining Nano-C Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10497529/)
[Oxford Nanopore RNA002 reference](https://nanoporetech.com/document/ss-direct-rna-sequencing-sqk-rna002)

### Representative upstream viewpoint in the sequenced RNA

Supplementary Data 4 row B75 gives the upstream probe arm after the T7 promoter in the source order. The inferred local SbfI product retains that arm with the promoter on the released DNA. The productive RNA therefore carries the downstream arm with physical U, and the final regional RNA drawing retains it. The model leaves the exact T7 start and native genomic sequence beyond the arm open. This branch demonstrates how a viewpoint sequence reaches Read 1 and leaves the remaining native panels and exact RNA002 RMX junction open.

## RNA002 adapter hold discharged — 2026-12-20

🟢 Published Methods (PMC10497529, line 245) use SQK-RNA002 "according to the
manufacturer’s instructions with minor modifications": 15-minute adapter ligations,
reverse transcription at 50 °C for 30 min with added SUPERaseIn, and a 24 µL final bead
cleanup. None of these changes the adapter chemistry.
🟡 Under the 2026-12-20 user rule for standard vendor chemistry, the RTA poly(A) contact
is drawn as an inferred vendor reference (ONT DRS_9080 v2 revR) with the kit named. No
exact study-era guide revision is required. Oxford Nanopore does not disclose the RMX
adapter strands, so the second ligation remains an explicit unavailable-geometry state.
The graph's `rna002_native_contacts` item is covered on that ligation. The page now
shows the workflow before the graph-driven readout.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The RTA free ends are relabelled: RTA A 3′ overhang = RMX ligation contact (Smith et al. 2019, class d) and RTA B 5′ tail = probable tether site (class d).

🔴 Still not published by ONT (class e): the RNA sequencing adapter strands (RMX for RNA001/002; RLA beyond the basecalled stretch for RNA004), the motor and the ligation register. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
