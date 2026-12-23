# Stapleton synthetic long reads — two-end barcode pairing

Stapleton et al. (2016), *Haplotype-Phased Synthetic Long Reads from Short-Read Sequencing*, [10.1371/journal.pone.0147229](https://doi.org/10.1371/journal.pone.0147229), PLOS ONE 11:e0147229.

## Selected originals and scope

Three published originals: PMC4720449 main article Results/Figure 1 overview and Methods **Library preparation for synthetic long read assembly**, **Two-tube barcode pairing**, **Single-tube barcode pairing**, **Complexity determination**, **Library preparation … from mRNA**, and **Multiplexed sample preparation** (text 183–212); **S13 Table** (`s030.docx`) oligo inventory/key; and **S1 Note** (`s017.docx`) alternative barcode-pairing scope. All are published sources with assigned manifest URLs/hashes; the fetched preprint is excluded. The mandatory full-bundle oligo scraper was run and selected oligos verified against S13. Figure details and other supplements remain unreviewed, rather than confirmed absent.

One method includes genomic-DNA and mRNA front ends; these are not separate protocol-count applications. The module renders independent **DNA two-tube**, **RNA two-tube** and **DNA single-tube** source variants. They are not three preparations physically mixed in one experiment. S1 Note assigns the single-tube route to MG1655; multiplexed E. coli, mRNA and env used two-tube pairing, while other genome experiments did not use pairing. No source-specific performance estimate is turned into an invariant.

## Source preparation

🟢 Source genomic DNA is sheared to approximately 10 kb with g-TUBE, end-repaired with NEBNext, column-purified and **dT-tailed** with Klenow exo-, dTTP and PNK. This is not silently changed to the more familiar dA-tailing step. Barcode adapters are prepared separately by annealing Oligo 1 with Oligo 2 and Klenow extension, then ligated to the dT-tailed DNA. Optional gel purification precedes quantification and dilution to approximately 100,000 doubly ligated molecules. Oligo 1 contains a 16-base random molecule barcode; the separate N3 window is left functionally unassigned. Its two molecule-end instances need not have the same barcode value.

🟢 A **single primer species**, source Oligo 2, amplifies this preparation across eight LongAmp Taq reactions for the source 40-cycle program, followed by gel purification. It contains physical deoxyuracils. The model chooses the unambiguous S13 internal-dU variant for its reagent inventory and does not assert which unassigned alternative was used in a particular experiment. Other printed Oligo 2 alternatives, including `/3deoxyU/` within a longer written ordering string, are preserved as deferred source-specific notation/application questions; they are not silently converted to ddC or a nucleotide-free blocker.

🟢 USER treatment precedes fragmentase. The source calls this removal of priming regions; the model records physical digestion/cleavage products and does not reduce it to simple backbone-preserving base deletion. Fragmentase creates roughly one break **on average**, not exactly one break in every molecule. EDTA quench and 0.8× AMPure cleanup follow.

🟢 E. coli DNA ligase treatment precedes T4 DNA polymerase/Klenow treatment with **biotin-dCTP alone** for 10 min. Only then are dGTP/dTTP/dATP added for a further 15 min; the existing enzymes remain present. A 1× AMPure cleanup precedes dilute T4-ligase intramolecular circularization at 1 ng/µL for 16–48 h. T5 exonuclease digestion and column purification enrich circles; Covaris fragmentation to approximately 500 bp precedes streptavidin capture/washing. Neither perfect circle purity nor exact biotin incorporation positions are asserted.

🟢 Main bead-bound material undergoes end repair/wash, dA-tailing/wash, Oligo 3/4 adapter ligation/wash, then Oligo 5/6 lcPCR. The **PCR supernatant is retained and beads discarded**, followed by source alternatives 0.7× AMPure cleanup **or** 500–900 bp gel recovery. The alternatives are not silently combined into one recipe.

🟢 The **two-tube** route splits approximately 15% of captured beads before main end repair. This separate fraction undergoes SapI digestion/wash, Oligo 7/8 adapter ligation/wash and Oligo 6/9 lcPCR. Its supernatant is retained, beads discarded and the pairing library purified with 1.8× AMPure. The pairing library is physically mixed with main library at 1–5% of molecules for sequencing; computational barcode pairing subsequently links read groups, not DNA substrates. Oligo 9 must choose a different sequencer index from Oligo 5; unassigned N6 values do not imply that their concrete values are equal.

🟢 The **single-tube** route uses a mixture of two adapter sequencing-region variants and adds Oligo 10 during lcPCR. It has no invented 15% bead split or separate SapI branch. S1 Note explains selective amplification versus same-ended hairpin species qualitatively; full hairpin/copy geometry is not calculated here.

## mRNA front end and physical oligos

🟢 The published mRNA Methods explicitly replaces oligo-dT and TSO in its cited full-length RT procedure with Oligos 12 and 13, then enters the common source workflow at quantification. Exact cited predecessor reagents/version remain unreviewed; no current Smart-seq2 recipe is imported. Oligo 12's source T30VN is an anchored poly-dT primer with a separate molecule-barcode window. Oligo 13 retains its two rG and terminal locked-nucleic-acid G residues. These sugar and linkage annotations apply to the physical reagent; polymerase-made copies are not assigned inherited RNA/LNA or phosphorothioate chemistry by assumption. Full reverse-transcribed molecular products remain unassembled.

| Selected source input | Verbatim physical ordering notation |
|---|---|
| Oligo 2 selected variant | `{{= chem.PRIMER2.source_notation }}` |
| Oligo 3 | `{{= chem.OL3.source_notation }}` |
| Oligo 4 | `{{= chem.OL4.source_notation }}` |
| Oligo 6 | `{{= chem.OL6.source_notation }}` |
| Oligo 7 | `{{= chem.OL7.source_notation }}` |
| Oligo 8 | `{{= chem.OL8.source_notation }}` |
| Oligo 10 | `{{= chem.OL10.source_notation }}` |
| Oligo 12 | `{{= chem.RT12.source_notation }}` |
| Oligo 13 | `{{= chem.TSO13.source_notation }}` |

S13 independently defines **Index = 6-base Illumina TruSeq Small RNA multiplexing index sequence**. Its Oligo 5/9 notation uses `(Index)`. The molecule barcode, optional inline sample multiplexing index, and six-base sequencer index are distinct identifiers. Optional multiplexed adapters from S14 remain unassembled; they are not represented by relabeling the molecule barcode.

## Output, lineage and limits

🟢 Source Methods uses MiSeq, NextSeq or HiSeq with standard primer mixtures. Results reports 150×150 for the single-tube MG1655 example; that length is not assigned to every source variant. Full final molecular primer binding/read geometry is unassembled and the preview remains private despite the operational sequencing endpoint.

The publication explicitly describes modified full-length RT/Smart-seq2 ancestry for the mRNA front end only. LoopSeq later explicitly says it builds upon earlier academic work including this original, supporting broad conceptual ancestry without establishing equal adapters, enzymes or proprietary barcode-distribution mechanism. No BAsE-Seq, LoopSeq or Smart-seq constructor supplies hidden reactions.

Deferred at the time (superseded by the 2026-12-23 rebuild below): full strand/end/USER-cut/biotin/circle/ligation/read geometry and source graphics S1–S3/S12. S14 multiplexing oligos remain undrawn. No unavailable sequence/reagent is claimed confirmed absent.


## Bounded publication adjudication — 2026-10-30, batch 12

🟢 Actual genomic DNA dT-tailing/extended-barcode ligation, single-primer LongAmp PCR across8tubes, USER then fragmentase, E.coli ligase, biotin-dCTP-only fill then other nucleotides, dilute dsDNA circularization/T5/workup/Covaris/streptavidin capture and separate main/pairing library finishes are supported. Source physical oligos are available and modified nucleotide inventory is already partly modeled.

🟡 Original required unassembled_source remains uncovered: Remaining source/variant and exact polymer/read assembly, with explicit complete dU/USER-cut/barcode/circle/biotin-bound products, end geometry and sequencing-primer assembly. Default genomic two-tube graph has positive source order but these original molecular obligations are not assembled. Fixing run_pool K.LIBRARY alone or replacing this requirement by generic continuity is insufficient. Current reviewed-scope declaration also enumerates graph materials/steps at runtime, not an independent literal inventory.

The source explicitly adds50µM each dGTP,dTTP,dATP after the initial biotin-dCTP-only treatment. These later nucleotides are now typed as a physical molecular supply and structural contribution, rather than only a condition. No fresh T4/Klenow catalyst is introduced in that later stage. This contained typing correction does not assemble the preceding unknown biotin-bound products or waive the original broad source obligation.

Inspected original scopes: Published PMC4720449 main XML/PDF: Methods183–205 genomic/two-tube/single-tube preparations and RNA-front boundary; actual genomic reagents, eight-tube PCR,15percent bead split, main/pairing library1–5percent physical run pool; Published S13 Table s030 DOCX: All whole order/key rows in extracted text and actual original document.xml16-row table; selected Oligo2 internal-dU variant,PS/phosphate/RNA/LNA notation, six-base Index key; Published S1 Note s017 DOCX: Complete three-paragraph alternative pairing note: experiment-specific variant assignments and separate physical15percent two-tube bead fraction; computational barcode pairing not DNA ligation.

Remaining bounded physical/model work: Document model hold without broadening investigation. Retain exact required original source item. Replace graph-enumerating reviewed scope with literal independent source inventory only after reviewing actual modeled producer obligations; do not merely convert enumeration syntax while claiming unavailable molecular assembly. Preserve actual8tube LongAmp physical collection and prepared streptavidin bead stock, not scalar implicit whole-stock reactions. Source primer dose0.5mM is literal and must not be silently corrected to uM. Expose dTTP/dATP/biotin-dCTP/other dNTPs and BSA as actual molecular contributions distinct from enzyme catalyst labels/conditions; source whole oligo mods do not transfer automatically into newly synthesized products. Actual Bioanalyzer/qPCR fractions, selected run-pool contributions and untransferred main/pairing stock/loading remainders need explicit fates. Source main and pairing six-base indexes must differ, but exact sample values remain unassigned. Keep one-tube MG1655 route/its150x150 read example separate; do not infer generic two-tube read cycles or source experimental variant from a chosen adapter sequence. Cited SmartSeq2 originals belong to RNA branch and are not silently imported into selected genomic route.

The private preview remains private, and the original required source item remains uncovered. No requested scope was excluded, renamed or covered with an opaque library endpoint. Existing runtime source-inventory enumeration is recorded as technical debt, not accepted as an independent source inventory. Source documents deferred in the closed capped pass remain unreviewed; their information is not claimed absent. No new sources or architecture work were undertaken.

## Bounded physical-library review — 2026-12-03

Published genomic Methods specify that the single-primer LongAmp preparation
is split among eight tubes and recovered by gel purification. The shared
library graph now follows eight independent PCR inputs and their collected
products into that purification. The paper prints 0.5 mM for the Oligo 2
dose. The graph does not assign a per-tube DNA quantity or alter the printed
concentration. Source dTTP, dATP, adapter-extension nucleotides, biotin-dCTP
and BSA are explicit inputs. Streptavidin beads are prepared before capture.
[Published Methods](https://doi.org/10.1371/journal.pone.0147229)

The main and pairing preparations now have separate analytical, loading and
untransferred library fates. The two-tube sequencing pool takes the actual
loading contributions after the distinct library workups. The single-tube
path sequences its own loading aliquot. The current model leaves the
historical primer binding and read lengths unresolved across variants.

Published S1 Figure provides the one-strand illustrated adapter/read path
and shows the 16-base molecule barcode followed by the illustrated CC
spacer. The S13 ordering table supplies the oligo variants with their
individual spacers and modifications. The figure's single displayed strand
does not determine the complete USER-cleaved duplex, biotin fill product,
circle closure or final library. No public sequencing reads were sampled.
[S1 Figure](https://doi.org/10.1371/journal.pone.0147229.s001)
[S13 Table](https://doi.org/10.1371/journal.pone.0147229.s030)

## Genomic input to the LongAmp PCR

The source reports end repair followed by dT tailing. The preview draws the repaired target as a blunt duplex with unknown internal sequence and represents dT tailing with one inferred 3′ dT per strand at opposite ends. The selected Oligo 2 pairs across the last spacer base and the adjacent priming region of both modeled Oligo 1 variants. The adapter drawing computes the templated Klenow fill from the upstream Oligo 1 bases and preserves the physical deoxyuridines in Oligo 2. End chemistry outside that templated fill and the sealed adapter junctions remain unresolved. [Published Methods](https://doi.org/10.1371/journal.pone.0147229), [S13 Table](https://doi.org/10.1371/journal.pone.0147229.s030)

The eight genomic PCR aliquots show the selected doubly adapter-ligated DNA as a duplex with unresolved ends. The Methods identify one primer species for LongAmp amplification across the eight reactions. The checked adapter-preparation contact does not establish exact sites on the sealed PCR template. The selected PCR model retains its site limitation pending reconstruction of that template. The separately sourced RNA branch retains its own unresolved cDNA input geometry.

The bounded review covered the published genomic Methods and references 34–35, S13 Table Oligos 1–2 and the S1 Figure adapter and read caption. The original papers cited for single-primer PCR remain unread in this pass, as does the cited full-length RT original for the RNA branch. The Data Availability statement identifies the study BioProjects. Public reads remain deferred until the relevant original methods are reviewed and the study variants are matched to runs.

The published Methods distinguish main-library Bioanalyzer sizing and pairing-library gel and Bioanalyzer sizing from qPCR quantification of cluster-forming DNA. Both types of measurement use analytical samples separate from production contributions to the sequencing pool. The Methods leave analytical aliquot volumes and exact qPCR reagent orders open.

### Inferred human cDNA LongAmp contact

🟡 The mRNA methods hand doubly barcoded cDNA to the same LongAmp stage. The S13 physical Oligo 2, including its dU residues, pairs across its full length to the copied Oligo 13 tract on the selected first cDNA. An inferred daughter carries both barcode intervals into the pool of LongAmp products. The opposite initiating contact, products after USER treatment, and overall reaction occupancy remain open. [Published mRNA Methods and Supplementary Table S13](https://pmc.ncbi.nlm.nih.gov/articles/PMC4720449/)

## HCT 116 read roles

The default graph and private preview both follow the human HCT 116
mRNA-derived library. The authors’ HCT116 makefile uses both mates from
the main library and Read 1 from the separate barcode-pairing library.
The paired transcript fragments supply sequence for assembly. The
separate pairing file links the two end barcodes on the original
molecule. Exact public run assignment, acquired cycle settings and
native primer occupancies remain open. The paper’s Figshare item is the
assembled synthetic output. No short reads were sampled.
[Published human mRNA preparation and assembly](https://doi.org/10.1371/journal.pone.0147229) ·
[Authors’ HCT116 makefile](https://raw.githubusercontent.com/jstapleton/synthetic_reads/master/HCT116/makefile)

## Drawing-round triage (2026-12-22)

The graph hold `unassembled_source` stays open, and so does the private preview. Two problems remain.

1. The molecular route after the LongAmp PCR is still unassembled: USER cleavage of the Oligo 2
   region, the fragmentase break, E. coli ligase repair, biotin-dCTP fill, circle closure, T5
   digestion, Covaris shearing, streptavidin capture, end repair and dA tailing, ligation of the
   Oligo 3/4 adapter and the Oligo 5/6 PCR. The SapI / Oligo 7/8 / Oligo 6/9 pairing branch is
   also unassembled. So no final library has the known P5 and P7 ends that the readout gate
   requires.
2. 🔴 Read 2 acquisition is unresolved. 🟢 The 3′ region of printed Oligo 5 (S13 Table) is the
   TruSeq Small RNA RPI arm, `GTGACTGGAGTTC` + `CTTGGCACCCGAGAATTCCA`. That arm is copied from
   Oligo 4, `TGGAATTCTCGGGTGCCAAGG`. The Methods say only "standard Illumina primer mixtures".
   The standard TruSeq Read 2 primer shares only the first 13 bases of this arm, and its 3′ end
   (`…CAGACGTGTGCTCTTCCGATCT`) has no site on the Oligo 5-derived end. Even so, the authors'
   HCT116 makefile uses both mates of the main library. The source documents read so far do not
   say which primer produced Read 2, or which primer read the index from the same arm. A bounded
   read check of the study BioProject runs could show where Read 2 begins. That check was
   deferred because no reads were downloaded in this round.

Refs 34–35, cited for single-primer PCR, are attribution only. The Methods print the full PCR
(primer, polymerase, program), so those papers are outside the procedural scope. Ref 36
(Picelli et al. 2014, Nature Protocols) is on disk under the Smart-seq2 sources. The RNA branch
cites it for the RT and template-switching steps (pp. 174–175).

## Read check of Read 2 and mate structure (2026-12-23)

Bounded sample: the first 20,000 spots each of SRR1929996, the HCT116 mRNA main library, and SRR1930246, a 294,235-spot HCT116 run whose reads carry the pairing-library structure (BioProject PRJNA279401, sample SAMN03447176). Both are paired 2×150. The SRA lists HiSeq X Ten, but the read headers name a HiSeq 2500 flow cell (`HWI-D00238R`). The download script, reads and manifest are in `/husky/temp/stapleton_reads/`, outside the repository. The cited procedural sources (Smart-seq2 2013/2014 for the RT) were reviewed before sampling. Refs 34–35 are attribution only.

Main library (SRR1929996):

- 🟢 (read observation) Read 2 position 1 is T in 98% of usable reads. Insert follows. No 16-nt TruSeq Read 2 probe occurs in either mate.
- 🟢 (read observation) Read 1 positions 1–16 are near-uniform. Positions 17–21 read `ACAGG` in 13,725 reads (68.6%). The next bases are a junction, most often `AACTATTCC` or `AATAGTTCC`.
- 🟢 (read observation) Read 1 reads through, for short inserts, to `GATCGTCGGACTGTAGAACTCTGAAC` (from Oligo 12), a poly(T) tract, then `A`, then `TGGAATTCTCGGGTGCCAAGG` (Oligo 4). Next come `AACTCCAGTCAC`, the index as read (`ACTGAT`, the makefile's sample name) and `ATCTCGTATGCCGTCTTCTGCTTG`. Oligo 4 occurs in 13,269 Read 1 mates.
- 🟢 (read observation) Read 2 reads through, in 10,996 reads (55%), to `CTGT`, 16 bases, then `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT`. That is the reverse complement of Oligo 6 (P5 plus TruSeq Read 1).

Pairing library (SRR1930246):

- 🟢 (read observation) Read 1 is barcode, `ACAGG`, the priming-region remnant, then the second barcode. It reads through to standard TruSeq Read 2, the index `TAGCTT` (the makefile's PB sample name) and P7. TruSeq Read 2 occurs in 18,284 Read 1 mates.

Interpretation:

- 🟡 Main library: Read 2 begins at the base after `…CCGAGAATTCCA`, the shared 3′ end of Oligo 3 and of the Oligo 5 small-RNA arm. So the Read 2 sequencing primer ends at that arm's 3′ end, not at TruSeq Read 2. The physical primer is probably the Oligo 5 arm (`GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`), whether part of the instrument mix or spiked in. Only its 3′ end position is read-supported; the sources print no such primer. The main library's index read sits on the same arm.
- 🟡 Pairing library: it uses standard TruSeq Read 2 from Oligo 9, as printed.
- 🟡 Main library order: P5 – TruSeq Read 1 – molecule barcode – `AC` – priming-region junction – insert – dA – Oligo 4 – Oligo 5 arm – index – P7. Read 1 gives the barcode; Read 2 gives the insert from the Oligo 3/4 end.
- 🔴 Still open: the post-LongAmp molecular route is unassembled, so the page stays held. That route covers USER cleavage, fragmentase, E. coli ligase, the biotin-dCTP fill, circle closure, T5, Covaris shearing, streptavidin capture, end repair and dA tailing, Oligo 3/4 ligation and Oligo 5/6 PCR, plus the SapI / Oligo 7/8 / Oligo 6/9 pairing branch. The read motifs above, `ACAGG` and the `AACTATTCC` / `AATAGTTCC` junctions, constrain the circle junction. A rebuild should derive them from the USER-cleaved Oligo 1/2 and Oligo 12/13 ends rather than copy them from reads. The rebuild was not attempted in this round.

## Rebuilt route (2026-12-23)

Round 2026-12-23-stapleton-rebuild. The default graph and page now follow **genomic DNA with
two-tube barcode pairing**, the variant the S1 Note and S3 Fig describe. The HCT 116 mRNA front
end is a separate closed view that stops at the LongAmp product. The single-tube variant is a
closed view with a derived junction only. Newly read: published S2, S3 and S12 Figs (PMC Cloud
bucket PMC4720449.1; the manifest had listed them as manual) and the deposited S16 file.

🟢 Oligo 1 variant: S13 lists four. S1 and S3 Figs draw the TruSeq-region variant with a CC spacer
and CGCC end, so the model uses `{{= chem.OL1.source_notation }}`.

🟡 Adapter and ligation. Oligo 2 pairs over its full length with the second spacer C and the
priming region (computed). Klenow exo− extension copies the barcode, Read 1 region and N3. The
model adds one non-templated 3′ A, which pairs with the reported 3′ dT of the fragment. The
phosphorylated Oligo 1 joins the dT; the PNK-phosphorylated fragment 5′ end joins the A.

🟢/🟡 LongAmp PCR. One Oligo 2 species primes at both ends. Every product strand starts with an
Oligo 2 copy carrying three dU (computed geometry on the ligated input).

🟡 USER. Excision of the three dU leaves the Oligo 2 3′ G with a 5′ phosphate on one strand and a
28-base single-stranded priming region on the other (`{{= chem.PRIME }}`).

🟡 Staged fill. With biotin-dCTP alone, T4 DNA polymerase is inferred to remove the single-stranded
region back to the spacer C and replace that C with biotin-dC. The end becomes blunt …barcode–CC /
GG–barcode′. This is the S1 and S3 Fig end ("PCR primer annealing region is removed"). The added
dGTP, dTTP and dATP then fill the fragmentase ends.

🟡 Circles. A broken copy closes the break end onto barcode end b. An unbroken copy closes barcode
end b onto barcode end a: …barcode b–CC–GG–barcode a′… (S3 Fig). T5 removes linear DNA. Covaris
fragments that span a junction carry the biotin and are captured.

🟢/🟡 Main library. Bead-bound end repair and dA tailing precede ligation of the asymmetric Oligo 3/4
adapter at both ends. Oligo 6 primes on the internal Read 1 region of Oligo 1. Oligo 5 primes on the
Oligo 4 arm (S2 Fig). The final library is
P5–Read 1 region–barcode b–CC–sequence from the break–A–Oligo 4–index–P7.

🟢/🟡 Pairing library. SapI (GCTCTTC 1/4) cuts the Read 1 region on both sides of the barcode–barcode
junction. It leaves `{{= chem.GAT }}`-`{{= chem.CT }}`–barcode b–CC–GG–barcode a′–`{{= chem.AG }}`, with a
5′ GAT on each strand. This equals the S3 Fig SapI product. The 5′ ATC of Oligo 8 pairs with GAT.
Oligo 7 rebuilds TruSeq Read 1, and Oligo 8 plus AG rebuild the TruSeq Read 2 adapter sequence.
The Oligo 6/9 product is {{= len(chem.pair_library().top()) }} bp (paper: about 170 bp). Break-junction
fragments in the pairing tube have only one SapI site and are not amplified exponentially.
Barcode–barcode fragments in the main tube form the hairpin described in the S1 Note.

🟡 Readout. Main Read 1 uses TruSeq Read 1 (standard, inferred). Read 2 uses a contact ending at the
Oligo 5 small-RNA arm, and the index read uses its reverse complement. Both are inferred, with 3′
ends supported by the HCT 116 read check. The pairing library uses standard TruSeq primers. The
genomic two-tube read lengths are not reported.

🔴/observation. HCT 116 reads show ACAGG plus further priming-region bases at most junctions,
including pairing junctions (ACAGG–CCTGT). The derived end, like the S1 and S3 Figs, places the
junction directly after the spacer. The page states this as an observation. The physical origin of
the retained bases is unresolved.

HCT 116 mRNA. The copied Oligo 13 end equals the Oligo 1 TruSeq-region adapter with an AC spacer
(computed). The Oligo 12 end carries the small-RNA region and has no Read 1 region or SapI site. Only
the Oligo 13 barcode is read in the main library. In the pairing reads, most junctions join two
Oligo 13-derived ends.

Published discrepancies (register extra TSV): Oligo 2 printed at 0.5 mM; the Methods cite S15 Fig
for the single-tube protocol, but the S16 caption describes it; the deposited S16 file shows Env
count plots. Preprint Figure S15 shows the one-tube junction AC–GG. It is used only as corroboration.
