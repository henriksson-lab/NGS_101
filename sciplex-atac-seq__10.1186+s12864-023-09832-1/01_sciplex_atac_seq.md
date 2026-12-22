# sciPlex-ATAC-seq

## Source-supported end model for the two-level libraries

The two-level paper names indexed Nextera P5 and P7 primers in the
PCR that amplifies genomic and sample-hash DNA together. The linked
two-level protocol identifies the shared Nextera handles. Published
Table 4 supplies the complete transferred N5 and N7 families and the
sequencing recipes constrain the PCR-well windows to ten bases per
side. Together these sources support an inferred primer family
`P5–N10–S5` and `P7–N10–S7`. The paper prints separate oligos for
the three-level method. The terminal family is placed on each
strand through the two reciprocal PCR copies. The exact ordered
reagent stocks and studied well-specific members remain open.
[Booth et al., two-level Methods and Additional File 2, Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10696879/) ·
[Two-level protocol, step 7](https://www.protocols.io/view/sciplex-atac-2-level-cz56x89e.pdf)

The genomic path follows the transferred T5 and T7 arms into a
representative opposite-end fragment, then shows the gap-filled
duplex at the initial 72 °C extension and both terminal PCR additions.
The pre-extension tagmentation views retain the transferred strands;
short strands and exact recessed-junction geometry are outside those
partial views. The published two-level PCR mix includes Tween-20.
The water and BSA recipe is listed for the separate three-level route.

For the illustrated fully extended hash product, the capture T30 pairs
to hash A30, V pairs to the B boundary, and the degenerate N anchor
pairs to the last base of the 10-base hash. Extension copies the other
nine hash positions and the S7 handle. This alignment produces a
199-bp indexed product, matching the paper's separate hash gel band.
It is an inferred productive molecule. Exact extension efficiency,
source-specific modification choice, and the distribution of other
boundary classes remain open. The copied hash product has ordinary DNA
bases in place of the capture primer's original LNA modifications.

### Sequencer assignment and oligo geometry

The published T7 side is consistent with the physical direction of
the custom Index 1 primer. The physical contact of the listed Index 2
primer extends outward toward T5, through the 21-base spacer and then
toward P5. The published recipe reports P5, 21 dark cycles, then T5.
The diagram keeps the computed oligo contact distinct from that reported
order, leaving the acquisition orientation open across instruments.

The source's printed hash capture order places the 8-base UMI and
10-base capture-well barcode immediately after the standard Read 1
entry. The standard Index 2 contact in the inferred duplex reaches
the PCR P5 barcode. The paper describes these two barcode assignments
in the reverse order. Both are shown with the relevant read at the
sequencing view. Read 2 enters the sample hash and Index 1 enters P7.
[Booth et al., Sequencing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10696879/) ·
[Two-level protocol, steps 9–10](https://www.protocols.io/view/sciplex-atac-2-level-cz56x89e.pdf)

**Published version (authority):** Booth et al. (2023) "High-capacity sample multiplexing for single cell chromatin accessibility profiling", *BMC Genomics* 24:737, doi:10.1186/s12864-023-09832-1 (PMC10696879). It supersedes the preprint, bioRxiv doi:10.1101/2023.03.05.531201 (which named the catalogue directory until 2026-10-17; the directory is now named for the published DOI). Read: published JATS (local `s12864-023-09832-1_PMC10696879.xml.txt`) Methods "Hash labeling nuclei" (line 175), "Co-capture … two-level sci-ATAC" (lines 179–197), "Sequencing" (lines 249–263) and hash preprocessing (line 273); published Additional file 2 (`…MOESM2_ESM.xlsx.txt`) Supp_Table4 lines 779–803; and the author [two-level protocol](https://www.protocols.io/view/sciplex-atac-2-level-cz56x89e.pdf) linked by the article (local PDF text lines 94–274). Earlier reviews read the preprint; it is now history, not current evidence.

## Molecular boundary (two-level sciPlex-ATAC)

🟢 Nuclei permeabilized in cold lysis buffer (or OMNI/Pitstop variants) absorb an unmodified sample-specific ssDNA hash, ~0.5 pmol per 1000 cells, 5 min on ice; they are then fixed in 1% formaldehyde for 15 min on ice, pooled across samples, washed and flash-frozen (published line 175).

🟢 Thawed nuclei (5000 per well) receive a well-barcoded capture oligo (25 µM), anneal at 55 °C 5 min, chill, and are extended with NEBNext High-Fidelity 2X PCR Master Mix at 55 °C 10 min. Indexed Tn5 (96 combinations of 8 N5- and 12 N7-loaded complexes, unloaded Tn5 from Diagenode) then tagments at 55 °C 15 min; EDTA/spermidine stops it (line 179).

🟢 Wells are pooled, DAPI-stained and FACS-sorted in limited numbers into 12 µL reverse-cross-linking buffer (EB, SDS, proteinase K); cross-links are reversed at 65 °C for 13.5 h. One PCR with well-specific indexed Nextera P5 and P7 primers and NEBNext HiFi master mix (72 °C 5 min; 98 °C 30 s; 22 cycles) amplifies both hash and ATAC products (lines 179–191; protocols.io step 7). Pooled products are concentrated (Zymo) and separated on a 1% agarose gel: hash library 199 bp, ATAC ~200–3000 bp (line 197).

🟡 A representative full capture extension copies the source hash ID and upstream
S7 handle. The illustrated 3′ end is the reverse complement of the printed
S7 handle. The VN-anchor junction remains unresolved, and the original hash
and genomic templates remain separate molecular populations.

## Oligos (published)

🟢 Hash: `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG` + 10-nt hash ID + `B` + A30 (line 175).

🟢 Two-level capture: `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG` + N8 UMI + 10-nt well barcode + `TTT+TTT+…+TTTVN`, where `+` marks the following base as LNA (line 179).

🟢 Indexed Tn5 transferred strands (Supp_Table4 lines 781–800): eight `TCGTCGGCAGCGTCTCCACGC[8]GCGATCGAGGACGGCAGATGTGTATAAGAGACAG` and twelve `GTCTCGTGGGCTCGGCTGTCCCTGTCC[8]CACCGTCTCCGCCTCAGATGTGTATAAGAGACAG`; loading strand `/5Phos/CTGTCTCTTATACACATCT` (line 803).

The published Methods and linked two-level PCR step name the indexed P5 and P7 primers. The sequence model above gives the inferred fixed order and preserves the exact stock and members as open.

## Earlier read layout review

🟢 ATAC library: custom primers Read 1 `GCGATCGAGGACGGCAGATGTGTATAAGAGACAG`, Read 2 `CACCGTCTCCGCCTCAGATGTGTATAAGAGACAG`, Index 1 `CTGTCTCTTATACACATCTGAGGCGGAGACGGTG`, Index 2 `CTGTCTCTTATACACATCTGCCGTCCTCGATCGC`; Read 1 51, Read 2 51, Index 1 8 + 27 dark + 10, Index 2 10 + 21 dark + 8 cycles, giving T7:P7:P5:T5 (lines 249–259).

🟢 Hash library: standard primers; the text says Read 1 (18 cycles) reads the 8-nt UMI plus the PCR (P5) barcode, Read 2 (≥16) the hash ID, Index 1 (10) the P7 PCR barcode and Index 2 (10) the capture-oligo barcode (line 261).

🟡 **Apparent inconsistency in hash-read assignment:** by the printed capture-oligo sequence, the Nextera Read 1 site (`…AGATGTGTATAAGAGACAG`) is followed by the N8 UMI and the 10-nt capture well barcode, so 18 Read 1 cycles would cover UMI + capture barcode, while Index 2 would read the P5 PCR primer index. The page shows the conflict alongside the reported cycle counts.

## Published discrepancies shown on the page

🟢 Capture oligo: published Methods line 179 prints LNA `+` marks; the article-linked protocols.io two-level procedure (lines 147–149) prints plain T30VN. The page displays the published LNA form; which formulation each published sample used is unresolved. (The preprint's plain-T form is an ordinary revision difference and is not used.)

🟢 Gel windows: published 199 bp / ~200–3000 bp (line 197) vs protocols.io ~200 bp / 300–1200 bp (lines 229–231). The graph labels the published windows.

## Open questions

🔴 The three-level sciPlex-ATAC3 branch (published lines 199–209: TDE1, PNK, splinted N7/N5 T7-ligase ligations, indexed P5/P7 PCR) is a distinct molecule and not drawn. The sciPlex-RNA hash predecessor and sci-ATAC-seq/indexed-Tn5 predecessors (refs 17, 23, 53) remain unread within this pass.


## Historical native graph migration (2026-10-18, batch10)

The two-level route now has a native source-owned graph: hash labeling/fixation,
pooling and recovery, freezing, first-well allocation, capture annealing/extension,
indexed transposition, EDTA quench, FACS allocation, reverse crosslinking, initial
extension, 22-cycle PCR, pooling, column recovery and separate gel fractions.
Independent hashes and genomic DNA are never drawn as one covalent polymer.
Original capture molecules carry nine LNA-T residues (T4,7,10,13,16,19,22,25,28);
ordinary PCR daughters do not inherit LNA chemistry. Native complete primer ends,
gap completion and the VN-anchor junction remain explicitly unresolved.

Physical hash/UMI/first-well/PCR-well identifiers remain distinct. ATAC index reads
have eighteen acquired bases each, with intervening dark cycles retained in the
source recipe. Hash Read1/Index2 barcode assignments remain disputed as described
above. The graph preserves source acquisition without inventing exact primer landing
sites on an unassigned final molecule.

This pass read three originals: published Methods169–197 and Sequencing247–271,
published Additionalfile2 Table4 (779–804), and the article-linked two-level protocol
with printed ID87966 (created18Sep2023, modified4Oct2023; capture on pp3–4 and gel
selection step8). The original has no printed DOI. It was not replaced by the
superseded preprint. Linked predecessors, three-level chemistry and sample-specific
PCR primer sequences remain follow-up targets; no publication-absence claim is accepted.

## Earlier common PCR handle review

The defining Methods line 179 names indexed Nextera P5 and P7 primers for the two-level PCR. The linked two-level author protocol, ID 87966 step 7, says both library classes carry the corresponding Nextera handles. The companion views check their local S5 and S7 contacts on a copied hash and on a copied genomic fragment carrying opposite transferred adapter types from Table 4. The figures keep the hash and ATAC products separate. The actual first copies, 10-base PCR-well index members, complete physical primer orderings and occupied contacts remain unresolved. The separately printed three-level primers apply to a different route.

## Separate gel-extraction handoffs, 2026-12-04

Published Methods line 197 distinguishes excision of the 199-bp hash band and approximately 200–3000-bp ATAC region from their independent Nucleospin workups, eluted in 25 µL and 50 µL, respectively. The workflow retains those fractions as separate gel slices and models a separate recovered library and extraction reject for each. The linked two-level protocol step 8 uses Zymoclean recovery and gives a 50 µL EB elution. Its half-load choice and narrower cut windows remain outside the selected published path. The source does not assign individual co-eluting molecules, occupied PCR contacts, indexed members or study-specific acquired index assignment. No reads were sampled. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10696879/) · [Linked two-level protocol, step 8](https://www.protocols.io/view/sciplex-atac-2-level-cz56x89e.pdf)

### Earlier hash-template boundary

The published two-level Methods describe a shared initial extension before PCR cycling. Step 7 of the linked two-level protocol (ID 87966) states that hash and genomic templates carry Nextera P5 and P7 handles. For a full extension of the printed hash-capture oligo, its copied S7 handle supplies a terminal contact for the S7 annealing arm. The PCR input now checks that S7 contact on the retained representative capture strand. The conditional panel separately derives the ordinary DNA copy through the sample-hash window. It shows only the terminal window, leaving extension across the VN junction and LNA tract unassigned. The ATAC fragments remain separate molecular inputs. The complete indexed PCR primers and native first-cycle products are still unresolved. [Booth et al., two-level Methods](https://doi.org/10.1186/s12864-023-09832-1)

## Second-round well handoff

The published two-level Methods and author protocol steps 5–7 place
DAPI staining after pooling the first-round wells and before FACS.
The receiving plate is already loaded with elution buffer, SDS and
proteinase K. The graph follows the sorted nuclei into that stock
and carries the same reagent contributions into crosslink reversal
before PCR. DAPI is a sorting label. Exact molecular crosslink
occupancy and the PCR primer contacts remain open.
[Published two-level Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10696879/)
[Linked two-level author protocol](https://www.protocols.io/view/sciplex-atac-2-level-cz56x89e)

The published two-level Methods (PMC10696879, line 197) orders column
binding, elution in 100 µL EB, and electrophoresis on 1% agarose before
the two cut intervals are excised. The linked two-level protocols.io
export (steps 7–8) describes binding followed by recovery and verifies
the broad order. Its four-column example, separate gel cut ranges and
alternate extraction kit do not establish those details for the
published preparation. The graph follows the published cut windows and
keeps composition of removed column fractions open.

### Post-extraction library quantitation

Step 8 of the linked two-level author protocol measures the ATAC and
hash gel eluates with Qubit dsDNA BR. The graph shows each measurement
as inferred after the corresponding published Nucleospin workup. Each
retained library feeds its own acquisition. The published Methods leave
the final quantitation method and aliquot volumes unstated.
