# PAL-seq — retained-tail sequencing-template preparation

Subtelny and colleagues, *Poly(A)-tail profiling reveals an embryonic switch in translational control*, Nature (2014), DOI [10.1038/nature13007](https://doi.org/10.1038/nature13007).

This capped pass uses the associated accepted manuscript PMC4086860, Methods lines425–482 and rendered original p8, as explicitly qualified preparation evidence. The final first-party Bartel-lab PDF was requested through the declared standard route but failed certificate verification (`curl error 60`); no insecure transport or challenge workaround was used. The source follow-up below records the check of the final published version. This is a private incomplete graph, not a public schematic, complete source audit, or accepted absence review.

🟢 The method has a positive preparation boundary separate from post-sequencing fluorescence. An all-DNA 5′-phosphorylated, 3′-biotin capture adapter is splint-ligated to RNA poly(A) ends. Partial RNase T1 digestion, extraction/precipitation and gel recovery precede streptavidin capture. On beads, a 3′-phosphatase-deficient T4 PNK phosphorylates RNA 5′ ends; T4 Rnl1 adds a distinct mixed DNA/RNA 5′ adapter. SuperScript II then copies the retained native poly(A) tract and upstream RNA into cDNA. Base hydrolysis liberates cDNA, which is gel-purified, denatured, neutralized and applied directly to a flow cell. A preparative PCR step is not invented.

This retained-tail copying and direct flow-cell preparation differ from the 3P-seq tail-only RT/RNase H tail-shortening/release path. Shared analytical goals or an RNase T1 reference do not authorize importing the full 3P-seq recipe. Organisms, developmental stages and fluorescence settings are branches, not extra methods.

🟢 Selected associated-main oligos with physical modifications:

| Component | As written |
|---|---|
| Capture DNA | `p-AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGACACATAC-biotin` |
| DNA splint | `TTCCGATCTTTTTTTTT` |
| 5′ adapter, uppercase DNA/lowercase RNA | `C3.spacer-CAAGCAGAAGACGGCATACGAGTTCAGAGTTCTAcaguccgacgauc` |
| RT primer | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACG` |

Mandatory scraper output was verified in the original. In the trace-control RNA, an asterisk denotes an internal 32P label, as the text explicitly says; the scraper's phosphorothioate interpretation is not adopted. The model preserves the 5′ adapter's C3 block and physical RNA/DNA arms rather than flattening it into an ordinary DNA oligo.

🟡 A selected-copy helper computes the full dT tract and upstream reverse complement from an explicit native RNA body and tail length. This conditional sequence relation does not establish exact whole RT-primer landing or a quantitative tail-recovery claim. Canonical Illumina sequence pieces are imported locally only where the selected original actually supplies the matching sequence.

🟢 The source states cBot cluster generation, linearization, 3′ end blocking and primer hybridization before on-flow-cell Klenow extension with dTTP/biotin-16-dUTP. Genome Analyzer II then performs 36 cycles of ordinary sequencing by synthesis. Subsequent fluorescent streptavidin imaging provides tail-length quantitation calibrated against standards; this fluorescence is not a base-called tail sequence. The source describes a 35-base Arabidopsis analysis branch after excluding the first low-quality cycle. The incomplete graph retains this readout limit and does not fabricate full cluster geometry or fluorescence-to-length calibration.

Deferred work includes the directly cited 3P-seq partial-RNase-T1 conditions, historical SSII/flow-cell/primer originals, exact substrate/adapter geometry and post-acquisition imaging material fates. Physical fragments and free oligos stay in the reaction until an actual separation; no perfect specificity, complete recovery or accepted missing-information conclusion is asserted.

## Capture-adapter junction

The associated manuscript prints both strands needed to derive the splint
register. Its nine adapter-complementary bases abut eight bases that pair
with the terminal RNA poly(A) window. The model checks both arms and marks
the RNA 3′ hydroxyl opposite the adapter 5′ phosphate. The product retains
the upstream poly(A) remainder and the 3′ biotin. After on-bead PNK treatment,
the model marks the second ligation between the mixed adapter's RNA 3′ hydroxyl
and the captured RNA 5′ phosphate. The two-adapter product enters RT. Later
reactions remain private and source-bounded.

## Cluster Station handoff

The accepted-manuscript Methods (PMC4086860, pp. 8–9) describe moving the
clustered flow cell from the cBot to a Genome Analyzer Cluster Station before
extending the sequencing primer across the poly(A) region. The private model
carries that flow cell through the transfer and identifies the nucleotide mix
as a structural input to Klenow extension. The source's dTTP and biotin-16-dUTP
supply ordinary and labeled residues. Label incorporation per molecule and
the primer's exact binding geometry remain open. Sequencing and subsequent
fluorescent streptavidin imaging remain distinct readouts.

## Published RT primer register and cDNA recovery

The published Methods confirm the capture adaptor and SuperScript II primer
orders. The longest complementary segment at the primer's 3′ end spans 21
bases within the capture adaptor. In the conditional copy, synthesis crosses
the 15 upstream adaptor bases before reaching the terminal poly(A) window.
The graph carries the cDNA through base hydrolysis, denaturing PAGE, and
separate denaturation and HT1 neutralization. The published run reports 36
sequencing cycles after tail extension. Its exact flow-cell primer placement
and the linked RNase T1 source review remain open.
[Published article and Methods](https://bartellab.wi.mit.edu/publication_reprints/Subtelny_Nature2014.pdf#page=8)

## Recovery before streptavidin capture

The PAL-seq accepted manuscript cites Jan et al. for partial RNase T1
digestion. Jan et al. describes partial digestion of the adapter-ligated
RNA and recovery of terminal fragments. The PAL-seq manuscript separately
specifies phenol–chloroform extraction, ethanol precipitation, and
denaturing PAGE before capture. The private schematic now follows each
recovery and shows the representative adapter junction in the gel-selected
fraction. Exact RNA-class recovery and the sequencing primer site remain
open.
[PAL-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4086860/) ·
[3P-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3057491/)

## Conditional cluster primer and tail extension

For a selected complete adapter copy, the printed RT primer and the
copied capture-adapter tract together supply the standard Read 1
sequence immediately before the copied tail. The schematic now shows
a compatible legacy Illumina primer on the opposite cluster strand.
The extension copies a representative poly(A) window. Its bases are
shown as the T pairing class because the source reaction supplies both
dTTP and biotin-dUTP. The historical primer lot, occupied geometry and
individual biotin distribution remain open.
[Published PAL-seq Methods](https://bartellab.wi.mit.edu/publication_reprints/Subtelny_Nature2014.pdf#page=7),
[Illumina oligo table](https://studylib.net/doc/18346262/illumina-adapter-sequences)

### Flow-cell transfers before acquisition

Published PAL-seq Methods distinguish applying neutralized cDNA to the
flow cell, cluster generation on the cBot, extension on the Cluster
Station, and transfer to the Genome Analyzer II. The private model
now shows the cDNA loading step with the reported typical concentration
of 1.0–1.2 pM, and the transfer after tail-directed extension. The
extension and later biotin fluorescence readout remain distinct from
standard sequencing by synthesis. Exact cluster topology and study
primer occupancy remain open.
[Published PAL-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4086860/)

The preparation starts with two tail-length standard mixes and a distinct ³²P trace marker RNA added to the sample. Extended Data Fig. 1b distinguishes the length distributions of the standards from the nominal tail labels. Supplementary Table 1 reports alignment outcomes across libraries and does not specify their molecular preparation.

The associated manuscript’s PAL-seq Methods and the period cBot guide identify cluster amplification, linearization, 3′ end blocking, and sequencing-primer annealing before transfer to the Cluster Station. The graph now shows those operations separately. The guide provides reference reagent roles while the study-specific cleavage geometry, formulation and occupied stock primer remain open.

[Illumina cBot 15006165 Rev C, pp. 38 and 43](https://manualzz.com/doc/30599964/illumina-cbot-user-guide)

### Checkpoint 3820 source follow-up

The standard fetcher recovered the complete author-mirrored version of record. Its PAL-seq Methods distinguish 36 sequencing-by-synthesis cycles from three subsequent cleavage cycles that remove residual sequencing fluorophores. Fluorescent streptavidin imaging of tail incorporation follows on the same flow cell. The acquisition annotation keeps those cycles separate from the biological read length. Exact occupied primer and cleavage geometry remain open. [Published PAL-seq Methods](https://bartellab.wi.mit.edu/publication_reprints/Subtelny_Nature2014.pdf)

### Checkpoint 3840 source follow-up

The recovered version of record prints separate RNA and DNA segments of the 5′ adapter. The preview now computes their successive complements on a conditional first strand that reaches the entire adapter. The template’s 5′ C3 blocker contributes no copied base. Actual full-copy recovery and occupied cluster contacts remain open. [Published PAL-seq Methods](https://bartellab.wi.mit.edu/publication_reprints/Subtelny_Nature2014.pdf)

### Checkpoint 3860 source follow-up

The recovered version of record prints the trace RNA and marks the position of its internal ³²P label with an asterisk. The source RNA is now shown as a distinct stock in the standard-addition step. It serves the reported preparation monitor independently of the two tail-length calibration mixes. Its actual recovery remains unquantified. [Published PAL-seq Methods](https://bartellab.wi.mit.edu/publication_reprints/Subtelny_Nature2014.pdf)

### Checkpoint 4300 source follow-up

The publisher PDF Methods, “PAL-seq,” distinguishes the 36 SBS acquisition cycles from three subsequent cleavage cycles on the same flow cell. The preview now identifies the wash, block and background image before streptavidin fluorescence measurement. Occupied primer contacts and complete historical flow-cell geometry remain open.

The graph retains the physical flow cell through background imaging and the three streptavidin images. The first 100 nM image supplies the published tail-intensity signal. The previous background record and sequencing signal are used in computational correction, and the second 100 nM image checks saturation (published Methods, Calculation of poly(A)-tail lengths).

## HeLa insert-read archive and fluorescence measurements

GSM1316812 links to SRX451689 / SRR1146560. The official archive
reports one fixed 40-base read per spot, with zero length standard
deviation. The paper reports 36 cycles of base acquisition followed by
three cleavage cycles and separate fluorescence imaging. GEO lists
separate raw and normalized intensity files for the exact HeLa sample.
The relationship between the reported SBS length and 40 stored bases
remains open. The archive comparison does not assign extra bases to
cleavage or imaging. No reads were sampled.
[GEO HeLa PAL-only sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1316812) ·
[Official SRA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR1146560&rettype=full&retmode=xml)

## The same primer copies the tail and reads the insert

The February 2014 author protocol names an Illumina gDNA sequencing primer
on the clustered template. Its extension introduces biotin into the tail
copy. The author protocol then specifies an EDTA-containing HT2 wash to
stop extension and an HT1 exchange before the Genome Analyzer transfer.
The selected flow-cell template and tail-extended primer persist through
both exchanges. Insert base acquisition continues from that primer,
reading toward the original RNA's 5′ end. The exact ordered primer
sequence and occupied surface strands remain open.

Sequencing identifies the genomic location. After the sequencing dyes
are cleared, fluorescence at the same cluster provides the tail
measurement. The analysis subtracts background and calibrates the signal
against tail-length standards.
[February 2014 author protocol](https://bartellab.wi.mit.edu/protocols/PAL-seq%20Protocol.pdf)

## Publication review, 2026-12-21

🟡 Under the 2026-12-20 vendor-chemistry rule the standard Illumina cBot/Genome
Analyzer cluster chemistry and the Illumina genomic DNA sequencing primer named in
the author protocol (ACACTCTTTCCCTACACGACGCTCTTCCGATCT) are drawn as inferred,
with no exact historical cluster-kit stock. The retained cluster strand is computed
from the printed oligos: copy of the left adapter DNA arm (P7-bearing) and RNA arm,
the RNA insert, the poly(A) tail, the Read 1 site supplied by the RT primer and
capture adapter, and the copied P5 end. The sequencing primer extends through the
tail (dTTP and biotin-dUTP) before the 36-cycle insert read. 🔴 Insert bases and
individual biotin positions remain unassigned.
