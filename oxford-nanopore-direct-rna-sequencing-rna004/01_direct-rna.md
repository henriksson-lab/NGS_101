# Oxford Nanopore Direct RNA Sequencing (SQK-RNA004)

## 1. What it is

SQK-RNA004 prepares native RNA for nanopore sequencing. The preparation retains the native RNA and adds a complementary cDNA for stability. The pore acquires the native RNA strand.

## 2. Sources and evidence

- 🟢 Oxford Nanopore, *Direct RNA sequencing (SQK-RNA004)*, DRS_9195_v4_revL_29June2026: https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna004 (local `.txt` twin). Sections read: overview line 286; workflow table lines 296–316; kit contents lines 440–470; RCS note line 498; materials lines 504–519; library prep lines 585–900 (RTA ligation, RT, RNAClean XP cleanup, RLA ligation, WSB washes, REB elution).
- 🟢 Oxford Nanopore, *Chemistry Technical Document* CHTD_500_v1_revAV_24July2026, §5 "Direct RNA Sequencing Kits" and §15 "Sequencing adapter sequences".
- The exact 2018 Garalde article was read from the University of Turin’s
  public copy of the published *Nature Methods* PDF. Its Figure 1 and
  Online Methods describe an earlier direct-RNA implementation with
  different preparation and sequencing reagents. The published supplementary
  yeast read analyses do not establish commercial RNA004 stock sequences.
  [Garalde et al., Nature Methods 15, 201–206 (2018)](https://cmb.i-learn.unito.it/pluginfile.php/13256/mod_folder/content/0/Biblio_Nanopore_NatMethods2018.pdf)

## 3. Library preparation as specified (🟢 unless marked)

1. Input: 300 ng poly(A)-tailed RNA or 1 µg total RNA in 8 µl (line 389). Total RNA, or an enriched sample (poly(A) or ribo-depleted), is accepted (line 208).
2. RTA ligation (lines 625–706): RNA + NEBNext Quick Ligation Reaction Buffer + diluted RNA CS (RCS) or water + Murine RNase Inhibitor + RT Adapter (RTA) + T4 DNA Ligase (2M U/ml; Quick T4 Ligase not recommended, line 567); 15 µl, 10 min at room temperature.
3. The schematic uses nuclease-free water in the optional RNA CS slot. When selected, the RNA CS control is yeast *S. cerevisiae* Enolase II, YHR174W (line 498), and enters the RTA ligation (lines 592–698).
4. Reverse transcription (lines 711–742): water, dNTPs and 5x Induro RT buffer, then 2 µl Induro Reverse Transcriptase; 60 °C for 30 min. Heat the completed reaction at 70 °C for 10 min and cool it to 4 °C before bead recovery. These reagents are added to the existing RTA ligation reaction. The RTA priming component is carried forward in the same reaction. The protocol lists RT as a required step and the only pause point (line 305). The technical document discusses bypassing RT as a separate shorter workflow with reduced output (line 453).
5. Cleanup (lines 757–810): 72 µl Agencourt RNAClean XP beads, 70% ethanol washes, elution in 23 µl nuclease-free water.
6. RLA ligation (lines 820–846): RT-RNA + NEBNext Quick Ligation Reaction Buffer + RNA Ligation Adapter (RLA) + T4 DNA Ligase; 40 µl, 10 min at room temperature.
7. Cleanup (lines 855–900): 16 µl RNAClean XP beads, two 150 µl Wash Buffer (WSB) washes with resuspension (free-adapter removal), elution in 13 µl RNA Elution Buffer (REB).
8. 🟢 Only the RNA strand is sequenced. The complementary cDNA strand is not sequenced but improves output (line 286; tech doc line 452).

## 4. Poly(A) capture and adapter evidence

- The vendor’s matching RNA004 workflow figure shows the RTA oligo(dT)
  paired at the native RNA’s 3′ poly(A) tail. The adjacent RTA arm joins that
  RNA end, and reverse transcription extends the oligo(dT)-bearing strand.
  The motor-bearing RNA Ligation Adapter (RLA) continues from the distal RTA
  arm on the RNA-bearing strand.
  [Official RNA004 workflow figure](https://nanoporetech.com/api/assets/f/196663/237x150/29836be2e2/direct-rna-workflow.svg)
- The A:T windows in the diagram represent the depicted contact and copied
  poly(A) interval. Exact commercial oligo lengths, bases beyond the
  homopolymer windows and precise ligation registers remain open. The
  same-kit sequence-specific guide prints orders for a custom replacement
  RTA, while the technical document publishes LA and RNA barcode adapter
  sequences for other reagent stocks.
  [RNA004 sequence-specific guide](https://nanoporetech.com/resources/document-repository/document/direct-rna-sequencing-sequence-specific-sqk-rna004)
  [ONT Chemistry Technical Document](https://nanoporetech.com/document/chemistry-technical-document)
- Source review covers the currently located historical original and its
  accessible supplementary reporting. The older assembly documents method history. Commercial RNA004 stock junctions remain open.

## 5. Molecular path and read orientation

The depicted endogenous mammalian RNA presents its poly(A)/3′ end to the
motor and pore. The pore acquires native RNA 3′→5′. The basecaller presents
the sequence 5′→3′. The stabilizing cDNA travels with the loaded preparation,
and the base calls come from native RNA. Before RLA ligation, Rev L uses one
ethanol wash on the RT beads and transfers the cleared RNA–cDNA eluate to a
fresh tube. The final recovered 13 µL is
split between a 1 µL Qubit analytical aliquot and the 12 µL MinION/GridION
loading stock. Exact commercial seam bases and the transcript-specific
last acquired 5′ nucleotide remain unassigned.
[Official RNA004 protocol, §§1, 3–5](https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna004)

For MinION/GridION, Rev L places two additions of the Flow Cell Flush and
RNA Flush Tether mix through the priming port. The separately prepared RNA
library enters through the SpotON sample port. The diagram keeps those
two fluid paths distinct. [Official RNA004 protocol, §4](https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna004)

Figure 1 of NEB’s E3440 companion module independently shows the continuous
RNA–RTA–motor-bearing RLA path and a shorter opposing RLA arm. Its published
human reference RNA comparison uses the RCS spike-in, GridION and Dorado
v1.1.1. The figure supports the arm geometry. Exact RNA004 stock oligo
orders and the junction coordinates remain open.
[NEB E3440 workflow and human RNA comparison](https://www.neb.com/en-us/products/e3440-nebnext-companion-module-for-oxford-nanopore-technologies-direct-rna-sequencing)

Dorado v2.2.0 identifies RNA adapter signal during signal pre-processing
and can trim it before the nucleotide decoder. The physical RNA 3′ attachment
site, the signal-trimming boundary and the last base reported on the 5′ side
of a molecule are distinct. The supplied kit sources specify the direction and
strand, with no universal terminal basecall position or demonstrated covalent
cleavage step in the selected route.
[Dorado v2.2.0, Signal pre-processing](https://software-docs.nanoporetech.com/dorado/2.2.0/basecaller/basecall_overview/)

Xie et al. used Universal Human Reference RNA experiment ERX12369345 as an
RNA004 basecalling comparator and report Dorado v0.8.3 with the
`rna004_130bps_sup@v5.1.0` model for that comparison. Their Supplementary
Table S1 identifies the input as Garvan project PNXRXX240011. Table S3
prints the Dorado benchmark command without an explicit trim override. The
published command leaves the trim for each acquired molecule open. ENA lists PromethION
run ERR12997170 with a submitted slow5 raw-signal archive and an empty FASTQ
field. The publication and deposit identify the sample and kit generation.
They leave its preparation revision and adapter geometry open. Raw reads
were not downloaded or sampled in this review.
[Xie et al., Methods, Datasets](https://www.nature.com/articles/s41467-026-68566-2) · [Published Supplementary Information, Tables S1 and S3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-68566-2/MediaObjects/41467_2026_68566_MOESM1_ESM.pdf) · [ENA ERX12369345](https://www.ebi.ac.uk/ena/browser/view/ERX12369345)

A separate Dryad dataset lists aligned and unaligned sequence BAMs for the
same PNXRXX240011 signal input and explicitly maps them to ERR12997170.
Its RNA basecalling command uses slow5-dorado 0.8.3 and RNA004 SUP v5.0.0
with no trim override. The deposited BAMs are products of that basecalling
analysis. The command alone leaves the retained boundary in each read open.
Only the file list and README were examined.
[Dryad dataset and README](https://doi.org/10.5061/dryad.c59zw3rm7)

Dorado v0.8.3, the version named for that UHRR comparison, also documents
detecting RNA adapters in the signal and applying any required trim before
nucleotide decoding. The generated signal boundary depends on each read and
the acquisition setup. The deposit does not identify a physical leader
sequence from that trimming model.
[Dorado v0.8.3, Signal pre-processing](https://software-docs.nanoporetech.com/dorado/0.8.3/basecaller/basecall_overview/#signal-pre-processing)

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The RTA is now drawn with bases: Oligo A `GGCTTCTTCTTGCTCTTAGG` + 3′ overhang `TAGTAGGTTC` (sequencing-adapter ligation contact, Smith et al. 2019) and Oligo B 5′ tail `GAGGCGAGCGGTCAATTTT` (probable tether site, matching the patent tether site) + paired arm + oligo(dT). These are the orders ONT prints in DSS_9197_v4_revK_29June2026 for a custom RTA that replaces the kit RTA (class a for the custom design), drawn inferred for the kit stock; the tail and overhang roles are class d. The RLA stock and ligated view note Dorado's RNA004 read-level adapter template `GGTTGTTTCTGTTGGTGCTG` (class b), most probably in RLA (class d).

🔴 Still not published by ONT (class e): the RNA sequencing adapter strands (RMX for RNA001/002; RLA beyond the basecalled stretch for RNA004), the motor and the ligation register. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
