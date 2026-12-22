# Seq-Scope-eXpanded: source-qualified expansion and partner switching

Anacleto et al. (2026), **Seq-Scope-eXpanded: spatial omics beyond optical resolution**. [Defining publisher page](https://www.nature.com/articles/s41467-026-69346-8). The operational source is the downloaded publisher originalPMC13000175.1, overview115 and Methods285–321. Its JATS metadata gives10February2026epublication. Earlier primary discovery recorded the publisher's18March2026version-of-record date; current publisher-body comparison failed with an identity redirect. **No equivalence to that later body or invented separate correction file is claimed.** Current-version verification remains open at the actual publisher URL. One chemistry original read, plus a failed publisher identity attempt; no SI or preprint chemistry adopted. Mandatory scraper10candidates/two sequence-positive files; selected main literals were checked directly.

🟢 This is an actual gel/anchor/thermal-transfer preparation, not simply larger spatial pixels. Fix10–16um sections4%formaldehyde10min, PBSwash, methanol−20°C20–30min, SSCwashes. Hybridize15mer LNA-dT anchor `/5Acryd/TT+TT+TT+TT+TT+TT+TT+T/3ATTO590N/` at printed2mM in2×SSC/30%formamide/yeasttRNA/dextransulfate/SUPERaseIn,37°C48h. Plus signs mark locked thymidines;5′acrydite/3′ATTO590 remain source properties.

🟢 After washes, embed using2MNaCl/12%sodiumacrylate/3%19:1acryl-bis/60mMTris. Source0.2%APS/0.2%TEMED starts polymerization without4-hydroxyTEMPO delay;1–2hRT. Clear with2×SSC/2%SDS/0.5%Triton/1%ProteinaseK37°C24h. This proteolysis is not nucleic-acid digestion. Wash and expand in0.1×SSC with15min/15min/~30min exchanges to measured plateau; pure water is not substituted. DAPI final30min is an imaging aid, not a sequencing index.

🟢 Trim and overlay gel on the independently prepared NovaSeq6000S4 Seq-Scope chip. Humid45°C30min changes hybridization partners: release from15mer LNA anchor (reportedTm~39°C) and capture by array30mer oligo-dT (>50°C). These source estimates do not prove thermodynamic yield, complete transfer or distortion-free expansion. Remove gel physically; residual targets/anchors remain an unresolved retained fraction. RNA-chip processing follows the cited **2024Seq-Scope reference15**, starting RT and omitting tissueProteinaseK because tissue is absent from the chip. No2021Seq-Scope constructor is silently imported.

🟢 A distinct TotalSeq-A protein route preserves source stain/postfix/expansion procedures. Its DNA tags prime extension on the **chip DNA template** through RT enzyme's DNA-polymerase activity; this is not RNA RT or ordinary extension of an array primer on RNA. Primary AT library elutes twice30ul0.1NNaOH5min, is neutralized with30ul3MKOAcpH5.5 and column-purified to40ul. AT-PCR uses source PS primers `TCTTTCCCTACACGACGC*T*C` and `CCTTGGCACCCGAGAATTC*C*A`, then1.8×AMPure30ul. Only3ul enters index-PCR;27ul stock remains separate. P5TR1 body after its10nt sample-index window is exactly `ACACTCTTTCCCTACACGACGCTCTT*C`; P7SR1 body is `GTGACTGGAGTTCCTTGGCACCCGAGAATTCC*A`. Whole-source fixtures include both windows and all fixed bases/PS marks. Printed100mM/10mM primer stocks are retained, not silently normalized. Source6–8indexPCRcycles depend on concentration; exact selected sample is unassigned.1×AMPure and preparative250bp gel extraction precede NovaSeqX.

The custom oYo-Link alternative is a separate source inventory: TR2-derived handle,10nt antibody barcode,10ntN9B UMI and32A tail with terminaltwoPSbonds. B is constrainedC/G/T, not unconstrainedN. It is not interchanged with TotalSeq-A SR2 primers. Full arrays/HDMI identity, source library/primer/read geometry and later-version comparison remain unassembled. RNA/protein branches are one method; spatial performance and complete chemical validation are not asserted.

## Gel-to-array transfer and RNA first strand

The defining Figure 1d and Methods place a 15-mer gel-bound Anchor590ST opposite the target poly(A) before heating, and an array-bound 30-mer oligo-dT opposite the target after transfer. The schematic now checks both regional pairing states, shows the detached anchor still in the gel, and retains the removed gel as a physical fraction. The poly(A) windows are representative views. [Defining article](https://doi.org/10.1038/s41467-026-69346-8)

The cited 2024 Seq-Scope protocol specifies an exposed 3′ array oligo-dT and RNA reverse transcription from that end. The first cDNA strand is drawn as a continuous extension of the array primer, retaining its HDMI spatial identifier. Exact chip coordinate words, product lengths, the later library steps and the full downstream read geometry remain open. [Cited 2024 protocol](https://doi.org/10.1038/s41596-024-01065-0)

## Transcriptome second-strand recovery

The selected route follows the published normal mouse liver
transcriptome preparation. The expanded Methods explicitly delegate
the RNA portion to the 2024 Seq-Scope protocol, with the tissue
Proteinase K step omitted. Part 3 steps 85–94 give the post-RT
wash, Klenow exo-minus secondary-strand extension, collection by
two alkaline elutions, and neutralization. The private workflow
keeps the original array-linked material separate from the
eluted cDNA, then purifies the eluate with AMPure XP.

The cited protocol prints Randomer v2 as
`TCAGACGTGTGCTCTTCCGATCTNNNNNNNNB`. The schematic shows its
ordering on a representative product retaining the copied
array dT, HDMI and TR1 regions. Actual randomer binding, extension
endpoints, optional T-Stopper use and later PCR and sequencing
geometry remain open.
[Expanded Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13000175/)
· [Cited 2024 Seq-Scope protocol, oligonucleotides and Part 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11896753/)

## Matched mouse liver reads

The original SRX31843185 XML identifies four NovaSeq X runs for liver
GSM9460488. The fixed stored pairs are 40/90, 32/86, 32/98 and 32/86 for
SRR36871373 through SRR36871376 respectively. These measurements do
not assign the instrument cycle mask. The delegated guide uses the
32-base array HDMI interval and assigns the opposite read to the
Randomer-derived UMI and transcript. The informative-strand view shows
those identifiers and keeps the separate sample index region open.
[Exact SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX31843185)

## Delegated protocol version, 2026-12-21

The RNA secondary strand, library amplification, indexing primers and size
selection are delegated to Kim et al. 2024, Nature Protocols
(DOI 10.1038/s41596-024-01065-0), Part 3. Only its NIHMS author manuscript
(PMC11896753) and the publisher ESM files are on disk. nature.com serves an
access page from this host. Without the published version the final library
ends stay open and the protocol stays disabled.

## Published Seq-Scope protocol and the RNA library, 2026-12-22

This section supersedes the 2026-12-21 hold above.

Source read: `user_seqscope_s41596-024-01065-0.pdf.txt`, Kim et al., Nature Protocols
20:643–689 (2025), doi:10.1038/s41596-024-01065-0, the published version (user download).
Sections: Reagents (oligonucleotides), Fig. 1 legend, Part 1 sequencing note, Part 3 Steps
85–159. Scraper: 9 hits, each checked in the text; the oligos match the author manuscript.

🟢 Seq-Scope-X Methods, "Standard procedure and library preparation": after gel removal "the
established Seq-Scope protocol was then followed, starting from the reverse transcription
step. All subsequent steps ... were strictly adhered to, except for the tissue digestion step
(Proteinase K treatment)".

🟢 Chip oligo (Reagents), verbatim: {{= chem.HDMI32_DRAI }}. 1st-Seq reads the HDMI with the
custom Read1-DraI primer; DraI (TTT^AAA) then exposes the oligo(dT) 3′ end, leaving the
array strand 5′-P7 handle–Read 1 region–HDMI32–linker–dT30-3′ (🟡 the cut position is derived
from the DraI site and the Fig. 1 statement that chip processing exposes oligo(dT)).

🟢 Part 3: RT from the array oligo-dT; secondary strand with Randomer v2
`TCAGACGTGTGCTCTTCCGATCTNNNNNNNNB`, Klenow exo−, NEBuffer 2, dNTPs and optional T-Stopper
`TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT/3Phos/` (37 °C, 2 h); two 0.1 N NaOH elutions, neutralization,
AMPure; library amplification PCR (KAPA HiFi, 13–15 cycles) with RPEPCR*F
`TCTTTCCCTACACGACGC*T*C` and RPEPCR*R `TCAGACGTGTGCTCTTCC*G*A`; AMPure; indexing PCR (8–9
cycles) with WTA1*F `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCT*T*C` and
WTA1*R*N705 `CAAGCAGAAGACGGCATACGAGATAGGAGTCCGTGACTGGAGTTCAGACGTGTGCTCTTCC*G*A` (index
replaceable: N706–N708 listed); Zymo DCC-25; 2% agarose, 400–850 bp; Zymoclean recovery.
Sequencing: ≥32 Read 1 cycles (HDMI), 50+ Read 2 cycles, 8 Index 1 cycles if multiplexed.

🟡 Final library (computed and checked against TruSeq R1/I1/R2 primers in the model):
P5–Read 1 region–HDMI32–linker–dT30–cDNA–Randomer UMI (VN8 on this strand)–Read 2–i7–P7.
Read 1 gives the HDMI; Read 2 gives the 9-base Randomer UMI and then the transcript.

Open: the liver libraries' index member (the N70x family is drawn as an 8-N placeholder) and
the run cycle masks (deposits store 40/90, 32/86, 32/98, 32/86). The TotalSeq-A branch is not
on the page and keeps its own unreviewed source item.
