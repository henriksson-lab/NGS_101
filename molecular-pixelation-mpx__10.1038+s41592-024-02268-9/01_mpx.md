# Molecular Pixelation (MPX)

Karlsson et al. (2024), **Molecular pixelation: spatial proteomics of single cells by sequencing**, [Nature Methods](https://doi.org/10.1038/s41592-024-02268-9).

🟢 Selected authority: published PMC11166577 main85 and Methods183–239; published SI MOESM1 original protocol Steps1–4/Appendix1, extracted lines180–1000. Third original MOESM3 was opened only at its administrative header, identifying it as peer-review information; its reviewer discussion is not chemistry authority. Three-original cap closed. Mandatory primer scraper ran on the fetched bundle; the initial200 candidates were low-scoring sequences in a source-data spreadsheet, not whole preparative oligos. The complete-bundle rerun returned611candidates acrossfourtextfiles; the remaining pointers were not treated as inspected originals or new sequence authority after the cap closed. No source sequence is transcribed from those hits. Actual source oligo tables and complete modification orderings remain uninspected within this cap, not absent.

🟢 MPX records local neighborhoods of antibody–oligonucleotide conjugates (AOCs) through two successive RCA-generated DNA-pixel contacts. Each pixel has repeated copies of a unique pixel identifier (UPI). Gap-fill ligation incorporates the contacting pixel identifier onto AOC reporters. A-pixel degradation separates the two rounds. The final reporter concept has an AOC UMI, a protein-identity barcode and two UPIs. A UPI labels a molecular neighborhood; it is not a preassigned cell barcode. Computational network reconstruction, cell assignment and filtering do not physically remove DNA from the preparation.

🟢 **Published instructions differ.** Main209 uses30min AOC staining, main213 uses15000cells and main217 uses30min USER. SI1 Step2 uses45min AOC staining; Step3 starts20000cells and uses15min USER. The selected graph uses the main-article values. These are genuinely different published instructions; neither is silently treated as a corrected or experimentally equivalent recipe. SI-only cleanup stock allocations below retain their own provenance. The public schematic selects this bounded physical preparation while retaining its molecular limits.

🟢 Main-selected cell preparation: cells in PBS are fixed1%PFA15minRT, washed once in PBS, blocked/quenched15min4°C in1%FBS/.1%BSA/1mgmlssDNA/50µgmlhumanIgG/125mMglycine/4mMEDTA/.04%ProClin300/PBS, then PBS washed. Main50µl staining uses80AOCs each5µgml, .2%BSA/2mMEDTA/PBS,30min4°C. Three washes precede20µgmlsecondaryantibody30min37°C and two further washes. Wash buffer is50mMNaCl/1mMEDTA/20mMTris pH8. Optional CD3 capping, rituximab and uropod perturbations are not imposed on this generic selected preparation. AOCs enter as preconjugated stocks: main231 names DBCO–azide conjugation and validation, while the exact chemical orderings and coupling reaction are unassembled.

🟢 Pixel-reagent preparation is separate from the cell preparation. Main235 circularizes300nMtemplateoligo with200nMpadlock/400UT4ligase/1mMATP in50µl33mMTrisAc7.9/10mMMgAc/66mMKAc/.1%Tween20/1mMDTT,37°C30min→75°C10min. ExoI10U/ExoIII20U37°C30min→85°C20min follows. This is enzymatic digestion, not an invented physical purification. Main239 RCA:75µl, final5nMcircularizedtemplate, phi29 7.5U, .75mMdAUGC **or** dNTPs, same buffer,37°C4min→65°C10min. rSAP1U37°C20min→65°C5min inactivates free nucleotides. Each A/B circle-preparation stock contributes a selected aliquot to final5nMtemplate/75µlRCA, and each RCA/rSAP stock contributes a selected aliquot to1nM/50µlhybridization. Exact transfer volumes, yields and remaining stock amounts are unassigned; four separate stock remainders are retained as unresolved rather than consumed in full. The selected text does not assign that nucleotide alternative to each individual pixel stock; no per-pixel formulation or exact RCA copy number is fabricated. Main cites supplementary oligo tables for these strands; actual sequences, ends, fold/closure and priming geometry await their own source pass.

🟢 In the main assay,15000stainedcells enter50µlhybridization with1nMApixels/2µMA-GFP/1µgµlshearedsalmonDNA/300mMNaCl/15mMMgCl2/20mMTris8/.05%Tween20,55°C15min; two washes. Gap-fill ligation containsTaqDNAligase40U/T4DNApolymerase3U/100µMdNTP/.5mMNAD+/1xrCutSmart,50µl37°C20min; one wash. The simultaneous copy-and-ligate operation is deliberately opaque in the graph until the complete substrate and sealed junction can be assembled. USER1U/50µlwashbuffer37°C30min cleaves A pixels; an actual wash follows. B pixels then use the corresponding B-GFP under the same hybridization/gap-fill conditions. A second USER reaction is not invented for B pixels. All recovered fractions retain uncertainty about carryover and reaction completeness.

🟢 A hemocytometer count precedes allocation of fewer than1000cells into15µl containinglambdaexonuclease10U/100µMdNTP/1mMNAD+/1xrCutSmart,37°C30min→75°C10min. Cleavage products remain in the reaction; exonuclease selectivity is not perfect physical purification. Whole15µl enters40µlQ5HotStartHiFiPCR with .4µMILM_p5_PCR/ILM_p7_PCR and8ntsampleindexes. Complete primer orderings, index-read masks and PCR cycle choice remain unassembled in the main-selected path. SI1 relates13/14/15cycles to1000/500/300cells; that does not assign a cycle count to an unspecified chosen aliquot.

🟢 Main specifies doubleAMPure and QubitHS. SI1 Step4 explicitly transfers30µl of40µlPCR to1.5×AMPure, retains10µl stock, washes twice180µl70%EtOH and elutes30µlTE; repeat cleanup and elute20µlTE. The graph identifies these allocations as SI-derived, and retains analytical Qubit material separately. PhiX is a separate physical DNA sequencing-library spike, contributing to the loaded DNA mixture via a structured spike-in role; it is not merely a buffer condition. Main loads.65nM with15%PhiX onNextSeq2000,44cyclesR1+78cyclesR2. Exact sample members/pooled volumes, whole reporter structure and read-primer landings remain unresolved.

Open source/model questions: whole AOC/GFP/padlock/pixel/PCR orderings and modifications; historical reagent identity; actual circle/RCA/gap-fill/ligation relations; branch-specific nucleotide formulation; intended main-versus-SI recipe selection. This bounded pass establishes positive preparation facts, not a complete chemistry validation or accepted missing-information audit.

## Public preparation scope

The public schematic covers the selected published preparation through its physical sequencing contribution. Its source inventory is a literal curator-written set of reviewed inputs and operations; adding graph targets cannot automatically extend review. Existing scoped source findings remain required and mapped locally, without exclusions or deletion. Full preparation, stock/analytical fractions and chemistry warnings remain visible in a collapsed workflow.

Main30minAOC/15000cells/30minUSER versusSI45min/20000cells/15minUSER; mainselected,SIcleanupseparatelyqualified. Full occupied molecular products, primer landing and unspecified read masks remain unassembled rather than silently supplied from another method or current kit.

The source RCA, gap-fill and Q5 preparations retain their known contributing functions explicitly. Each RCA supply inventory yields co-present phi29, nucleotide substrates and buffer; each gap-fill supply inventory yields the source ligase/polymerase, dNTPs, NAD+ and buffer. The actual Q5 master mix supplies polymerase, nucleotides and buffer. These are component views of the same source additions, not fresh independent enzyme/nucleotide doses. Aggregate gap-fill/RCA packaging and stock counts are unassigned. No occupied product, yield or per-base concentration convention is inferred.


## Visible molecular walkthrough — 16 November 2026

🟢 Published main Fig.1 and Methods describe independent A/B DNA-pixel production followed by two successive cell-surface neighborhood-transfer reactions. The visible walkthrough preserves main/SI differences and distinguishes exonuclease cleavage from physical washing.

🟢 Published MOESM4 workbook Table S5 oligos (original sheet14, A2:D12) supplies pixel, splint, RCA-primer, GFP, PCR and BC1 orders. The original modification columns distinguish 5′ phosphate and BC1 3′ Azido-PEG4. Source transcription tests check those raw workbook cells; Table S4 maps BC1 to CD274.

🟡 Two-repeat RCA excerpts are computed reverse complements with retained UPI feature identities. Their finite copy count, circle closure classes and reporter inventory drawings are explanatory. Exact occupied gap-fill geometry, final intact amplicon and read/index landing remain unassembled. This bounded presentation pass does not complete the source audit or promote chemistry validation.

## Checked A and B pixel-template closure

The published Methods section “Rolling circle amplification template preparation” and Table S5
(sheet 14, rows 2–5) establish each phosphorylated Pix_PL and Pix_PLT
splint. Both splints pair to adjacent terminal windows on the same
linear template. The A windows use both complete fixed arms. The B
windows include only the first 22 bases of its longer 5′ arm, leaving
the remaining bases with the loop. The diagram shows the aligned nick
and derives the closed backbone with the same UPI and arm order.

This resolves the pixel-preparation closure. The later GFP-mediated
reporter reactions still lack checked complete gap-fill and seal
trajectories in the graph.

## Gap filling and nick sealing in each pixel reaction

The published Methods specify one co-incubation with T4 DNA polymerase
and Taq DNA ligase for each A and B pixel reaction. The graph follows
extension with the dNTP class and nick sealing with the NAD⁺ cofactor
as molecular steps within one retained mixture. It preserves the wash
after each reaction and the USER treatment after the A round. Exact
gap length, occupied reporter contacts and final junctions remain open.
[Published molecular pixelation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11166577/)

## Two post-PCR bead cleanups

Supplementary Information Step 4, pp. 25–26, follows the material from PCR through two AMPure XP cleanups. Each round discards the binding supernatant and ethanol washes while retaining the bead fraction. The first TE eluate supplies the second round, and the second TE eluate supplies the quantification and sequencing branch. Residual beads leave the production route after each transfer. Exact size selectivity and recovery remain unassigned. [Published Supplementary Information](https://pmc.ncbi.nlm.nih.gov/articles/PMC11166577/#Sec33)

## Reporter order and paired reads

Figure 1a orders the intended reporter from the forward end as UPI-B, BS2,
UPI-A, BS1, UMI and protein barcode before the reverse end. The article
reports 44 and 78 cycles for the two mates. Pixelator uses the binding sites
for filtering and retains the protein barcode, UMI, UPI-A and UPI-B for
the neighborhood graph. [Published Figure 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11166577/)

The later Pixelgen v1.0 versus v2.0 kit comparison reports the same mate
lengths and names the fields read from each end. In that run, Read 1
covers 25 bases of UPI-B and 19 of BS2. Read 2 starts with the 8-base
protein barcode, then the 10-base UMI, 22 bases of BS1, 25 of UPI-A
and 13 of BS2. The page labels this layout as an inference for the original
paper. Exact original primer landings, sealed junctions and index
acquisition remain open. The exact Pixelator 0.12.0 source was not located
in the checked public release paths in that pass.

## Sequenced reporter and source-matched readback

The published Table S5 A_GFP is the 42-base BS2 region. It carries the
complete 22-base B-pixel binding arm at its 5′ end and the complete 22-base
A-pixel primer contact at its 3′ end with two shared bases. A_GFP copies
the 25-base A UPI and seals to the reporter’s phosphorylated BS1. In the
second round, the extended reporter binds through BS2 and B_GFP copies
four remaining B-arm bases and the 25-base B UPI before sealing. The
inferred productive reporter retains the source CD274 example, UMI and
3′ antibody attachment. It represents the supported join geometry within
the reaction mixture. [Published Figure 1 and Table S5](https://www.nature.com/articles/s41592-024-02268-9)

The P7 primer first copies the reporter’s AOC end. The P5 primer copies
that opposite strand, which restores the complete Read 1 contact and
produces the indexed duplex. The final library and bead-cleaned production
view carry the same PCR-derived P5 and P7 ends.

The author’s unstimulated PBMC dataset identifies two D21 samples from
the publication and reports 44/78 acquisition plus eight cycles each for
i7 and i5. The first 4,096 name-matched pairs from each sample reproduced
the exact Read 1 BS2 prefix and both Read 2 binding motifs in 3,365 and
3,402 pairs, respectively. Read 2 begins at the reverse complement of
the protein barcode. Reads with the CD274 BC1 and both expected binding
motifs occurred in each subset. Header calls were predominantly
`TACAGACT+CCTACTGA` in Sample01 and `AGATACGG+AGAACGAG` in Sample02.
The diagram represents Sample01 and shows the i7 sequence and the
eight-base i5 region. The i5 header value is reported separately because
its orientation relative to the ordered primer is unverified.
[Published D21 PBMC dataset](https://software.pixelgen.com/datasets/1k-human-pbmcs-v1.0-immunology-I/)

The linked UM00001 v1.01 vendor manual is readable in indexed publisher
text, including its workflow and index table. The deposited index pairs
are distinct from the kit presets in that table. The direct original
PDF path returns 404. The main article and its own supplementary protocol
govern the diagram’s experiment-specific reagents and cleanups.
[Pixelgen UM00001 v1.01](https://www.pixelgen.com/wp-content/uploads/2023/11/um00001-mpx-user-manual-v1.01.pdf#page=7)
[Pixelgen kit comparison](https://software.pixelgen.com/datasets/technote-mpx-v1-vs-v2/#sequencing)
