# NAIL-seq

[Published defining article](https://doi.org/10.1186/s13059-021-02390-3), *Transcription shapes DNA replication initiation to preserve genome integrity* (2021).

🟢 Three originals inspected: published PMC8188667 main Methods169–183; published Additionalfile1 original FigureS1c/d (renderedp1, captionp2); published Additionalfile5 TableS4 resource workbook, whole source adapter/primer rows verified in the original ZIP/XML. Mandatory whole-bundle scraper ran; relevant pointers were verified against those original documents. Other fetched workbooks and the later source references remain unreviewed.

## Selected sequential-label branch

🟢 K562 cells:5µMpalbociclib36h, wash with prewarmedRPMI1640 and release2.5h,10µMEdU15min, wash, then50µMBrdU15min. GM12878 uses1µMpalbociclib and3h release; this is a variant of the same method. EdU/HU-only and mES branches are not merged into the selected two-label route.

🟢 Harvest/PBSwash, genomic DNA extraction with ProteinaseK is delegated to reference70. PurifiedgDNA undergoes100µMbiotin-PEG-azide/2mMCuSO4/4mMTHPTA/10mMsodiumascorbate25°C1h, followed by DNA precipitation. The source explicitly says copper hydrolyzes gDNA into~200–400bp fragments: the graph does not add a sonication stage. Denature95°C5min, T4PNK37°C30min. Exact donor/stock recipe and product-end populations remain unassembled; a known intended5P class is distinguished from quantitative phosphorylation of every molecule.

🟢 Anti-BrdU(BU1/75) plus ProteinG beads first isolate the BrdU fraction. Actual supernatants are denatured again and incubated with streptavidinC1 to recover the EdU fraction. All enrichment steps areRT4h. FigureS1d separately tests antibody crossreaction: EdU crossreactivity becomes undetectable after click in that assay; this is not a proof of perfect specificity or zero mixed-labelled fragments in every sequencing sample. Computational EdU-minus-BrdU subtraction is not a physical subtraction/pool.

## Source adapter inventory

🟢 TableS4 BridgeAdapter1up: `5'P-CCACGCGTGCTCTACANNNTNNNNANNNNTNNNAGATCGGAAGAGCGTCGTGTAGGGAAAGAGT-NH2`; down: `5'-TGTAGAGCACGCGTGGNNNNNN-NH2`.

🟢 BridgeAdapter2up: `5'-ACTGGAGTTCAGACGTGTGCTCTTCCGATCT`; down: `5'-NNNNNNAGATCGGAAGAGCACACGTCTGAACTCCAGT-NH2`. The source5P and3′amines remain on the actual whole orderings. Exact local duplex relations can be computed from these strands, while full occupied ssDNA/adaptor geometry and sealed products remain unassembled. The N-rich bridge region is called barcoded in FigureS1; its study identifier purpose is left unassigned rather than automatically declared a UMI. Random6nt splint windows are not sample indices.

🟢 Source ligates both bridge types simultaneously on each bead-retained ssDNA fraction, at1µM each bridge/1600UT4DNAligase/15%PEG8000,RT≥4h. Wash ligated DNA, then tag with sourceP5-I5/P7-I7 as delegated to reference70. WholePCR/library steps and source stock quantities/cycles remain unassembled, not confirmed absent.

🟢 P5-I5: `5'-AATGATACGGCGACCACCGAGATCTACACACACTCTTTCCCTACACGACGC`; P7-I7-Index: `5'-CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGC`. Despite the P5-I5 name, its printed sequence has no variable i5 window; the model retains its fixed ordering. P7 has an explicitN6 sample-index window, without invented actual index values. SourceHiSeq2×150bp; exact primer landing/index runmask and whole library populations are not assembled.

## Deferred

Reference 70’s PCR subsection has now been checked. The delegated
extraction scope and historical reagent instructions remain open.
Table S4 contains separate ChIP-seq oligos. Figure S1 gating and antibody
assays are separate validation experiments. The two sequencing fractions
remain independent.

🟡 Local end geometry: Bridge1up5′P and Bridge2up unmodifiedDNA3′OH interpretation are typed splinted interfaces adjacent to the sourceN6 windows. This retains known adapter chemistry without claiming the occupied target strand, sequence-specific six-base pairing, source-target3′ends or whole sealed reporter. Source3′amine blocks remain on both Bridge1strands and Bridge2down.

## Local tagging-primer windows

The published Methods (PMC8188667 lines 179–183) and Additional file 5
Table S4 specify the bridge and tagging orders. The model checks the
P5 3′ footprint on Bridge-1 and the P7 3′ footprint on a representative
copy of Bridge-2. Each footprint is 20 bases. The historical tagging
recipe and native intermediate remain unassigned.

The cited [Yin et al. 2019 PCR subsection](https://pmc.ncbi.nlm.nih.gov/articles/PMC6434046/)
identifies I5/I7 amplification after washing the bridge-tagged DNA. Each
NAIL library now shows its own PCR with the source Table S4 primers and
a representative duplex carrying the primer-derived ends. This preserves
the fixed P5 end and six-position i7 window. The actual first-copy
geometry, study cycle count and loaded primer settings remain open.

## Representative doubly bridged strand

The published Methods specify simultaneous attachment of the two Table
S4 adapters to each captured ssDNA fraction. A compatible strand can
join the Bridge-2 donor's 3′ hydroxyl to its genomic 5′ phosphate,
and its genomic 3′ hydroxyl to the Bridge-1 donor's 5′ phosphate.
The private schematic marks both junctions and retains the Bridge-1
3′ amine through the wash into tagging PCR. The genomic ends and
corresponding splint pool members remain unassigned.
[Published Methods and Additional file 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC8188667/)

### Sequential thymidine-analog incorporation

The defining Methods distinguish EdU and BrdU exposures in released K562 cells, with an intervening wash. The preview now shows the successive populations of nascent DNA that carry the two thymidine analogs. Intracellular nucleotide pools, genomic positions and occupancy remain unresolved.

## Bridge splint contacts on the selected retained strand

Additional File 5 Table S4 gives a six-base terminal splint window on
each bridge. The conditional two-ended product now pairs each window
with the corresponding end of the captured strand. The genomic bases
and actual splint species remain unassigned.

## Interpreting the dual-label readout

Published Methods, “NAIL-seq” and “Defining E-B peaks from EdU/BrdU-labeled
NAIL-seq samples,” report separate paired-end libraries. The workflow
stitches the mates, trims adapters, and uses random molecular barcodes to
identify duplicates. The acquired index cycles and precise barcode
positions relative to the depicted ends remain unassigned. The inferred
BrdU final panel therefore gives the supported primer-derived ends and
leaves the interior and native read contacts open. The originating
capture determines the label class. Its chemical label is distinct from
the base reported by sequencing.

The matched GEO dual-label K562 replicate 1 names EdU GSM5322386 and
BrdU GSM5322387 as distinct fractions. Its linked SRA records each store
paired fixed 150-base reads on HiSeq 2500. The archive observation applies
to this pair. [EdU run SRR14585512](https://www.ncbi.nlm.nih.gov/sra/SRR14585512) · [BrdU run SRR14585513](https://www.ncbi.nlm.nih.gov/sra/SRR14585513)

## 2026-12-20 hold review: delegated extraction and bridge-to-library geometry

Sources: NAIL-seq Methods (PMC8188667, “NAIL-seq”, EdU-seq-HU and read-processing paragraphs),
Additional file 5 Table S4, and the delegated original ref. 70, Yin et al. 2019 *Cell Discov* 5:18
(PEM-seq, PMC6434046: Materials and methods, bridge adapter ligation, PCR amplification for Illumina
sequencing, supplementary oligo table).

- 🟢 Ref. 70 has no genomic-DNA extraction or Proteinase K recipe. The NAIL extraction is drawn
  only as the Methods report it. Neither source reports the T4 PNK buffer or phosphate donor.
- 🟢 Table S4: Bridge Adapter-1 = 5′-P core `CCACGCGTGCTCTACA`, a 17-base RMB and a tail that is
  the reverse complement of the TruSeq Read 1 arm, with an N6 splint on Bridge-1-down. Bridge
  Adapter-2 up is the 3′-OH TruSeq Read 2 arm, with an N6 splint on Bridge-2-down. Ref. 70 uses
  the same bridge core and N6 splint design.
- 🟡 Junctions: each N6 splint pairs with six bases at one end of the captured strand. The
  phosphorylated Bridge-1 core joins the strand's 3′ end and the Bridge-2 3′ OH joins its
  PNK-phosphorylated 5′ end.
- 🟡 First copy: the 3′ 20 bases of P5-I5 pair with the Bridge-1 tail. The copy runs through the
  RMB, the core, the genomic interval and Bridge-2. The 3′ 20 bases of P7-I7-Index pair with the
  copied Bridge-2 and add CAC, the six-base index and P7. The assembled library carries complete
  TruSeq Read 1, Read 2 and Index 1 sites. The read primers are drawn as inferred standard Illumina
  chemistry. Read 1 starts with the RMB, which the Methods use to collapse duplicates.
- Ref. 70 runs a nested Taq PCR with short I5/I7 primers before a P5/P7 tagging PCR. The NAIL
  orders already carry full P5 and P7, and the sibling EdU-seq-HU paragraph reports a single
  13-cycle tagging PCR with P5-I5 and P7-I7. The model therefore shows one tagging PCR. This is a
  method adaptation, not a published error.
- 🔴 The study's i7 index sequences and whether the index read was acquired are not reported. The
  i7 role is declared unassigned.

The `unassembled` hold is covered as modelled. The graph is publishable and the page carries the
graph-complete marker. Earlier statements here that these junctions and contacts “remain open”
are historical.
