# dsciATAC-seq — source note

The complete source audit and oligo transcription are retained in the companion
[dscATAC-seq / dsciATAC-seq research note](../dscatac-seq__10.1038+s41587-019-0147-6/01_dscatac-seq.md).

**Defining source:** Lareau CA *et al.* “Droplet-based combinatorial indexing for
massive-scale single-cell chromatin accessibility.” *Nature Biotechnology* 37, 916–924
(2019). doi:[10.1038/s41587-019-0147-6](https://doi.org/10.1038/s41587-019-0147-6).

dsciATAC-seq is the paper's combinatorial-indexing variant: a six-base barcode is placed
between s5 and the mosaic end during plate-based Tn5 assembly before droplet barcoding.

Graph (2026-10-17 bounded pass, Methods "Assembly of indexed Tn5 transposome complexes"
and "Species mixing controls", PMC10299900 lines 173–179): each indexed Read 1 adaptor
and the Read 2 adaptor are annealed to the 5′-phosphorylated, 3′-ddC ME complement
(1:1:2, 100 µM in 50 mM NaCl, 85 °C → 20 °C at −1 °C/min), diluted 1:1 in glycerol,
mixed 1:1 with 14.8 µM Tn5 for 30 min at room temperature; cells are tagmented with one
barcode per well (24-, 48- or 96-plex), pooled and washed in tagmentation buffer without
Tn5, then processed by the shared droplet workflow. Cells are loaded above Poisson, so a
droplet may hold several cells (distinguished by Tn5 barcode; BAP `--tn5-aware`) and
several beads. The in-droplet bead release, inferred gap fill, droplet PCR, emulsion
break, AMPure cleanups and second PCR follow the dscATAC-seq note.


## Indexed transposome precursor, 2026-12-03

The dsciATAC worksheet of published Supplementary Table 6 prints a
5′-phosphorylated ME complement with 14 ordinary nucleotides and terminal
dideoxy-C. Both indexed Read 1 and Read 2 adaptors therefore carry a
15-base distal ME duplex. The terminal C counts as a physical base in the
duplex. The separate end label marks its lack of a 3′ hydroxyl.

The graph shows those annealed inputs entering Tn5 loading before the
well-specific tagmentation. The displayed Read 1 barcode is a representative
member; the relative amounts and pairings of loaded complexes are unassigned.

## Copying the Tn5 barcode and adding the candidate N7 arm

The published two-level preparation uses the droplet workflow after
the well-specific tagmentation and wash. Supplementary Table 6 prints
the bead primer's terminal s5 sequence and the dsciATAC Tn5 order with a
six-base index between s5 and the mosaic end. In the conditional
representative, the bead primer extends across the copied Tn5 index
and genomic insert. The opposing Table 6 N7 candidate copies the
first bead daughter and places the sample index and P7 arm on the
retained lineage. The open workflow follows that interval through
droplet workup, the second PCR, purification and loading.

The displayed Tn5 index is the published `AAAGAA` example. The exact
kit N7 member, second-PCR oligo orders, bead-side 5′ end and custom
Read 1 priming site remain open. Bio-Rad's Ommition guide confirms
the order of the called barcode, Tn5 index, mosaic end and insert.
[Published article and Supplementary Table 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC10299900/)
[Bio-Rad Ommition guide](https://www.bio-rad.com/sites/default/files/2022-09/Bulletin_3408.pdf)


### Publication-era kit and deposited barcode workbook

Bio-Rad Ver A Tables 18–21 identify ATAC Primer Mix 16005990, and Tables 23–25 identify custom Read 1 stock 16005986 and the 118/8/0/40 layout. The deposited bone marrow BarcodeLogic workbook places the six-base Tn5 index between s5 and the mosaic end. It begins at BC1 and lists `CG` among the bead phase variants used for the drawing. The 40-cycle opposite mate is too short to reach the upstream bead-side arm. [Bio-Rad Ver A](https://web.archive.org/web/20200618221914id_/https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10000106678.pdf), [GSE123580 BarcodeLogic workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE123nnn/GSE123580/suppl/GSE123580_bonemarrow_BarcodeLogic.xlsx).

## Publication-era bead-side arm

The open readout shows a candidate 37-base Read 1 contact. The ATAC-v2.1
workbook puts that handle directly before BC1, the first called barcode
in the deposited layout. Bio-Rad prints the identical sequence as a
first sequencing primer for a separate cDNA embodiment. The full
candidate pairs to the copied handle and its 3′ end places cycle 1 at
BC1. The supplied 16005986 oligo order and the physical bead-side end
after release and re-amplification remain open.
[Bio-Rad WO2018027048A1, paragraph 0022, SEQ ID NO. 9](https://patentimages.storage.googleapis.com/10/03/48/a9892f59b31f75/WO2018027048A1.pdf#page=10)

The representative strand retains its selected inline Tn5 index through
pooling, washing, partitioning and bead release. This one carried
example represents its own well. The diagram then carries the library
to the NextSeq 550 at the reported 1.5 pM.

The study-linked BAP release includes the original ATAC Bead Structure workbook. Its ATAC-v2.1 row prints P5 and a fixed handle immediately upstream of BC1, following a uracil-bearing tether. The worksheet and the corresponding parser agree on both inter-barcode constants and all 192 seven-base barcode members, in the same order. The worksheet’s one-line v2.1 summary ends in the v2.0 terminal motif, while the v2.1 per-block row, published Table 6 and parser agree on s5. The diagram follows that verified s5 contact and carries the worksheet’s candidate P5 and fixed upstream handle through amplification. The precise release end, the outer physical boundary after the second PCR, and the complete custom Read 1 primer remain open. [Original bead workbook, v2 Beads](https://raw.githubusercontent.com/caleblareau/bap/7872481ecbf6b07a7b4aab7eac6c697c208b2a98/meta/20171216_ATAC%20Bead%20Structure.xlsx) · [Publication-tagged BAP parser](https://raw.githubusercontent.com/caleblareau/bap/7872481ecbf6b07a7b4aab7eac6c697c208b2a98/bap/barcode/modes/biorad_v2-multi.py)


## Droplet recovery and a longer-read kit comparison

The publication-era Bio-Rad guide names Droplet Disruptor 12008761 and
water as separate additions after the droplet thermocycling. It directs
AMPure XP binding in the upper aqueous layer while the oil stays in the
well. Both liquid layers are discarded after the beads are recovered.
The molecular route follows the recovered aqueous DNA into the first
AMPure eluate and subsequent amplification. Bio-Rad’s separate mixed-species
ATAC disclosure corroborates the order of droplet PCR, emulsion breakage,
second PCR and sequencing. The two re-amplification oligos remain open.
[Bio-Rad Ver A §7.1](https://web.archive.org/web/20200618221914id_/https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10000106678.pdf) · [Bio-Rad US11479816 B2, Example 3](https://patentimages.storage.googleapis.com/dc/7b/10/8a7c4dd75f8935/US11479816.pdf)

Suen et al. used the same SureCell library and index kits for perinatal
mouse testis and reported 150 bases per mate on HiSeq 2000.
The experiment inventory for GEO GSE164439 lists 300 bases per pair in
all eight runs. The selected P0 experiment SRX9806206 is listed as paired
genomic ATAC-seq. This is a separate longer-read comparison for adapter
read-through. The displayed dscATAC structure has 142 bases from the
opposite edge of the insert through the candidate P5 end when using the
CG phase block. Its dsciATAC counterpart adds six bases. A 150-base mate
would therefore require an insert of at most 8 or 2 bases respectively
to span the entire interval, even before any extra upstream bases. The
matched 40-cycle study mates provide no such span. No comparator reads
were sampled. [Suen et al. Methods](https://elifesciences.org/articles/75624#s4) · [GEO GSE164439](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164439) · [ENA SRX9806206](https://www.ebi.ac.uk/ena/browser/view/SRX9806206)

### Sample index in the marrow library

All 32 original mate filenames for GSM3507392 carry N701. Supplementary
Table 6 places `TCGCCTTA` between P7 and s7 in its N701 order. This inferred
sample index enters during droplet PCR and is distinct from the inline Tn5
barcode added before the cells are pooled. The retained fragment enters
the second PCR as a cleared AMPure eluate. The package reports 118-base
and 40-base mates. The separate index call, exact ordered kit oligos, and
physical bead-side boundary remain open. [Original SRA experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=6938207,6938135&retmode=xml)

## Library termini (ends gate, 2026-12-20)

- 🟡 The same inference as the dscATAC-seq note applies after the second PCR: the library starts at the first base of
  the candidate P5 and ends at the P7 cap after the Table 6 N7 oligo, with the AAAGAA Tn5 barcode inside. The ordered
  ATAC Primer Mix 16005990 and Read 1 stock 16005986 remain unassigned. The droplet amplicons keep the bead-side boundary open.
