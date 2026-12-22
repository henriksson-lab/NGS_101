# PacBio Kinnex full-length RNA

## 1. What it is

Kinnex full-length RNA converts full-length cDNA molecules into ordered multi-insert arrays, then encloses each array in a SMRTbell for PacBio HiFi sequencing and computational segmentation.

## 2. Source read

🟢 Pacific Biosciences, *Preparing Kinnex libraries using the Kinnex full-length RNA
kit*, document 103-238-700 Rev09, August 2026.

🟢 PacBio, [SMRT Link v13.1 user guide](https://www.pacb.com/wp-content/uploads/SMRT-Link-User-Guide-v13.1.pdf), pp. 100–102: the full-length RNA default is MAS-Seq Adapter v3 (MAS8) for segmentation and Iso-Seq v2 Barcoded cDNA Primers for primer trimming. The guide prints twelve 5′ primer-trimming references and a 3′ trimming reference in its example. Page 100 explicitly states that the 3′ entry excludes poly(T) and is written in reverse-complement; it is not a physical PCR or RT oligo ordering declaration. 🟢 The official [Kinnex data-release README](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/README.txt) names the source dataset and analysis workflow.

🟢 The README links PacBio's [Kinnex full-length RNA application note, 102-326-591 Rev03](https://www.pacb.com/wp-content/uploads/Application-note-Kinnex-full-length-RNA-kit-for-isoform-sequencing.pdf). Its p. 3 workflow text identifies Iso-Seq express 2.0 cDNA input, 5′ cDNA-level barcoding, four-plex Kinnex terminal-adapter indexing, and nuclease removal of partial arrays. This supports array topology but does not specify full primer or adapter arms.

## 3. Construct-changing operations

Conditions are from 103-238-700 Rev09, sections 2–7 (round 2026-10-17-breadth-first-14 re-read).

1. 🟢 Mix 300 ng total RNA with the Iso-Seq RT primer mix and heat 70 °C for 5 min. Add the RT buffer and RT enzyme mix and incubate 42 °C for 45 min. Then add Iso-Seq Express TSO 2.0 and incubate 42 °C for 15 min. Clean up with 1.3X SMRTbell beads.
2. 🟢 Run Iso-Seq barcode PCR with the Iso-Seq cDNA PCR mix, the cDNA amplification primer and one bc01–12 primer: {{= kinnex.ISOSEQ_PCR_CYCLES }} cycles of 98 °C 10 s, 60 °C 15 s, 72 °C 3 min. Clean up with 0.9X beads (0.86X for longer cDNA). Barcoded cDNAs may be pooled by equal mass to 55 ng.
3. 🟢 Run {{= kinnex.KINNEX_PCR_REACTIONS }} parallel Kinnex PCRs on aliquots of one master mix (Kinnex PCR mix + 55 ng cDNA). Each tube receives one of primer mixes A, B, C, D, E, F, G or HQ and runs {{= kinnex.KINNEX_PCR_CYCLES }} cycles of 98 °C 20 s, 68 °C 30 s, 72 °C 4 min. 🟡 The model splits each mix into upstream and downstream priming members because a PCR needs both; the mix composition is not printed.
4. 🟢 Pool exactly 23 µL of each of the eight products. Clean up with 1.05X beads.
5. 🟢 Combine 5 µg of the pool with one Kinnex adapter bc01–04 mix, Kinnex array and repair buffer, Kinnex enzyme and Kinnex ligase. The "Kinnex primer digestion/ligation" program (45 °C for 60 min) assembles the cDNA segments into a linear array. Add DNA repair mix directly and incubate 45 °C for 30 min. Clean up with 1X beads.
6. 🟢 Nuclease treatment (37 °C for 15 min) digests partial arrays (application note p. 3). A final 1X bead cleanup removes the digestion products with the supernatant. The model therefore records physical removal at the cleanup, not at the digestion.
7. 🟢 Section 7 anneals the **Kinnex sequencing primer**, a kit-specific reagent distinct from the standard primer, before polymerase binding.

## 4. Evidence boundary

🟢 PacBio’s [technical overview](https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-kits-for-single-cell-RNA-full-length-RNA-and-16S-rRNA-sequencing.pdf), p. 27, and its [Kinnex index FASTA](https://www.pacb.com/wp-content/uploads/Kinnex_barcoded_adapter_indexes.fasta_.zip) both give the terminal-adapter barcode cores: bcM0001 `ACAGTC`, bcM0002 `ATGACG`, bcM0003 `CACGTG`, bcM0004 `CATCGC`. The [multiplexing resource page](https://www.pacb.com/multiplexing/) links that archive to the Kinnex full-length RNA kit 103-072-000 and distinguishes these sample indexes from the A–H concatenation identities.

The array-formation reaction shows these cores as four alternatives. Rev09 step 5.1 selects one index per preparation, and the technical overview p. 27 places that same index in both terminal adapters. Individual sample assignments, physical barcode placement within an adapter and full arms remain open. The eight PCR populations are drawn separately in their pool and its cleanup, before the array-formation reaction joins them.

🟢 The official [MAS-Seq Adapter v3 (MAS8) FASTA](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/REF-MAS_adapters/MAS-Seq_Adapter_v3/mas8_primers.fasta), records A–H and Q, gives the short **analysis reference motifs** below. Its adjacent `MAS-Seq_Adapter_v3.barcodeset.xml` names `mas8_primers.fasta` as the BarcodeSet resource. The SMRT Link guide p. 102 explains that a segmentation FASTA is an ordered list of adapter recognition sequences. The guide's custom-FASTA *example* prints 16-base prefixes for A–E; the versioned MAS8 dataset FASTA gives 17-base A–H records and a 14-base Q record. These are different reference contexts, not evidence that the physical ligation junction or full PCR oligo has one length or the other.

| Motif | 5′→3′ analysis reference |
|---|---|
| A | `AGCTTACTTGTGAAGAT` |
| B | `ACTTGTAAGCTGTCTAT` |
| C | `ACTCTGTCAGGTCCGAT` |
| D | `ACCTCCTCCTCCAGAAT` |
| E | `AACCGGACACACTTAGT` |
| F | `AGAGTCCAATTCGCAGT` |
| G | `AATCAAGGCTTAACGGT` |
| H | `ATGTTGAATCCTAGCGT` |
| Q | `AGTAGCTGTGTGCA` |

🟢 The SMRT Link guide p. 101 and the linked [Iso-Seq v2 primer FASTA](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/REF-primers/IsoSeq_v2_primers_12.fasta) print twelve barcoded 5′ trimming references and a 3′ trimming reference. For example, the bc01 5′ reference is `CTACACGACGCTCTTCCGATCTACTACACGCAATGAAGTCGCAGGGTTGGG`; the 3′ reference is `AAGCAGTGGTATCAACGCAGAGTAC`. SMRT Link p. 100 requires the 3′ reference to exclude poly(T) and be reverse-complemented. The selected bc01–bc12 depends on the sample. These positive read-trimming sequences do not establish the complete supplied cDNA amplification or RT oligos.

The declaration does not assign complete physical Kinnex orientation-PCR oligos,
base-level segmentation-junction geometry, terminal-adapter arms or a loaded
sequencing-primer binding sequence. The short analysis references above are retained
as positive source information without substituting them for ordering specifications.
The closed-array model explicitly leaves its insert–adapter junction unresolved; empty
overhang strings do not mean a source-known blunt end. Placeholder widths are schematic,
not assignments of physical sequence length. No publication-absence claim is accepted.

### Actual MAS-Seq predecessor and commercial version boundary

The application note's p. 2 explicitly attributes concatenation to Al’Khafaji et al.,
[High-throughput RNA isoform sequencing using programmed cDNA concatenation](https://doi.org/10.1038/s41587-023-01815-7).
The original article (PMC12236355, body and Methods “Multiplexed array assembly of
cDNA libraries”) describes a **15-member research assembly** with dU-containing PCR
oligos, USER digestion and HiFi Taq DNA ligase. Its original Supplementary Information
Table 1 (PDF pp. 25–26) positively prints the sixteen boundary identities A–P and the
complete 5′-10x research PCR oligos, including internal U notation. These are substantial
physical-oligo disclosures in the research predecessor. They do not establish that the
commercial eight-member Kinnex primer mixes or Kinnex enzyme have the same formulation.
No research USER, biotin-selection or ligase recipe is transferred into this declaration.

The research paper's Code/Data Availability links name Longbow and the MAS-Seq paper
repository. Their original READMEs describe computational annotation, segmentation,
WDL pipelines, result data and demonstrations with research 10/15-member arrays.
Current pinned READMEs are scope evidence, not proof of equivalence to the paper's
historical software versions. The reporting summary names Longbow 0.6.4; the paper-data
README separately describes preprint 0.2.2 and final 0.6.3, with 0.6.6 for UMI correction.
These statements do not identify commercial Kinnex physical components, and reading the
READMEs does not prove that an entire repository lacks some sequence.

The source checklist preserves both original reading passes and these source/version
boundaries. Unassigned commercial component details are model questions; no hypothetical
inaccessible component-disclosure document is introduced to explain them.

### Historical analysis originals named by the reporting summary

The exact historical Longbow **v0.6.4** README and configured models were inspected,
including `model.py` and `model_utils.py`. The official tag resolves to commit
`9844452445cc803f814613e203eaf971814babbc`, also named for the WDL workflow in the
reporting summary. Its configured MAS15/MAS10 identities are computational
recognition sequences; the workflow reads BAMs, annotates ordered motifs and extracts
cDNA reads. This checks the named historical source rather than assuming that a current
README describes that version.

The named long-read-pipelines commit
`82bfe460778e56ac642942e62638d594f22bd6bf` includes the MAS15/5′-10x analysis workflow
and a BAM UMI-tagging script. It also positively contains an earlier **eight-member
research construct**, `cDNA_array_8x.gb`: its LOCUS dates it to 24 April 2020 and its
FEATURES annotate 10x primer sites, modified bases and ligation regions. The companion
alignment FASTA includes `ohA`–`ohH`, poly(T) and TSO references. For example, its
`ohA_10x_Adapter` starts `ACGTACAGTCTACAC...`, whereas the commercial MAS8 reference A
is `AGCTTACTTGTGAAGAT`. Both are positive source designs; an eight-member count alone
cannot equate their reagents, input handles or junctions. The annotated research GenBank
record is not silently promoted to a commercial Kinnex ordering specification.

The reporting summary's exact paper-data commit
`0c166c63ce4d8ee37c835c89c9693bb65becb51c` was also inspected: its README identifies
research SIRV10/15 arrays and links analysis outputs, while the selected R script consumes
count matrices for normalization and clustering. These source/version checks classify the
actual named resources; they do not assert that entire repositories lack other sequences.
Commercial component identity and physical geometry remain unassigned in this declaration.
Direct external readout-reference and documentation children still require original-source
scope checks; the historical file reads do not complete the linked-source audit.

## 5. Read layout

The Kinnex sequencing primer binds a terminal-adapter site whose bases remain unverified. Polymerase circles
the closed array repeatedly to produce HiFi sequence; ordered segmentation junctions split
that consensus molecule back into its eight full-length cDNA segments.

The 2026-12-03 recheck compared the original cached Rev09 step 5.1, the PacBio 103-343-700 Rev02 figure on p. 27, and the official index FASTA. The source-qualified index cores are shown in the visible ligation workflow. No public sequencing reads were analyzed.

🟢 The [PacBio Kinnex technical overview, 103-343-700 Rev02, pp. 18–21](https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-kits-for-single-cell-RNA-full-length-RNA-and-16S-rRNA-sequencing.pdf#page=18) shows how the ends become ligation-ready. Kinnex enzyme makes a one-nucleotide gap at a dU within each segmentation adapter, exposing a single-stranded overhang. Complementary ends on adjacent cDNA copies (illustrated as B and B′) determine their order. The two terminal adapters then join the corresponding outer overhangs. Page 19 applies the combined digest and ligation to the full-length RNA kit, matching Rev09 step 5.1. The one-nucleotide measurement describes the gap. Overhang polarity, length and bases, and the exact sealed junctions, remain unresolved in the model.

The full-length RNA training guide depicts eight segments between the
forward adapter at array end A and the reverse adapter at array end Q.
It describes those two adapters as a pre-mixed stock with the same
barcode on both adapters. The ligation view shows both barcode cores in
each alternative stock. Their exact positions within the adapter
strands and the occupied overhang bases remain unresolved.
[PacBio 103-344-700, pp. 26–28](https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-library-preparation-using-Kinnex-full-length-RNA-kit-training.pdf#page=26)

Rev09 §7 specifies primer annealing, polymerase binding, and bead
cleanup before a Revio or Vega run. The full-length kit training, 103-344-700
Rev02 pp. 26–28, shows distinct forward A-side and reverse Q-side hairpin
adapters closing the template. The selected index is between each loop and
its contact with the array. Page 28 shows the annealed and bound complex
at the reverse Q-side hairpin. The companion technical note identifies
103-179-000 as the Kinnex primer and specifies a single polymerase-binding
side. The primer bases, precise footprint, first copied base and both sealed
junction sequences remain open. The polymerase circuit traverses both array
strands on one covalently closed template. [PacBio procedure checklist, §7](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-Kinnex-libraries-using-the-Kinnex-full-length-RNA-kit.pdf) [PacBio full-length training, pp. 26–28](https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-library-preparation-using-Kinnex-full-length-RNA-kit-training.pdf#page=26) [PacBio technical note, pp. 2–3](https://www.pacb.com/wp-content/uploads/Technical-note-Concatenating-amplicons-using-Kinnex-kits.pdf#page=2)

## Eight PCR tube setups and transfers

Rev09 steps 4.1.3–4.1.7 prepare one cDNA master mix, allocate 22.5 µL to
each of eight tubes, and add 2.5 µL of a distinct primer mix (A–G or HQ)
to each tube. The schematic now follows each tube's own primer mixture
and master-mix aliquot into PCR. The two priming roles are inferred from
PCR. Their actual oligos and contacts remain open. Step 4.2.1 transfers
23 µL from each finished reaction into the common pool. Master-mix
overage and any PCR mixture left in the original tubes stay outside the pool.
[PacBio 103-238-700 Rev09, sections 4.1–4.2](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-Kinnex-libraries-using-the-Kinnex-full-length-RNA-kit.pdf)

After the 1.05X cleanup, a separate 1:10 dilution of the pool supplies
the Qubit measurement. The measured concentration determines the volume
of retained stock that provides 5 µg for the 39 µL array input. All eight
PCR product classes continue through this handoff. The checklist leaves
the volume of the original analytical sample open.
[PacBio 103-238-700 Rev09, §§4.2.15–4.2.16 and 5.1.1](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-Kinnex-libraries-using-the-Kinnex-full-length-RNA-kit.pdf#page=16)

The Rev09 first-strand synthesis and template-switch steps now show
the RT-primer-derived region, copied transcript and terminal
template-switch-derived handle on the same cDNA. Bead cleanup carries
that representative first strand to Iso-Seq amplification. The
ordered physical oligos and occupied PCR sites remain unassigned.

The workflow shows primer annealing (§2.2) before the RT enzyme enters (§2.3). The primer carried into first-strand copying comes from that same annealed mixture. Its exact sequence and occupied contact remain unassigned.

### Iso-Seq amplification primers and strand orientation

PacBio 102-326-636 Rev01 Figure 3 Example 2 gives the ordered IsoSeqX
bc01 forward primer `CTACACGACGCTCTTCCGATCTACTACACGCAATGAAGTCGCAGGGTTGGG`
and the reverse cDNA amplification primer `AAGCAGTGGTATCAACGCAGAGTAC`.
The diagram represents bc01, with its `ACTACAC` barcode, among the kit's
twelve options. It uses the reverse complement of the physical reverse PCR
oligo on the transcript-sense strand of the duplex. The SMRT Link v13.1
guide describes a reverse-complement convention for the 3′ trimming
reference, while its IsoSeqX 3′ FASTA example spells the sequence in the
same orientation as the ordered reverse PCR oligo in Figure 3. The diagram
therefore uses Figure 3 to assign PCR strand polarity. Exact RT/TSO order,
PCR binding footprints, poly(A) extent and array junctions remain open.
[PacBio 102-326-636 Rev01, Figure 3](https://www.pacb.com/wp-content/uploads/Technical-note-Concatenating-amplicons-using-Kinnex-kits.pdf#page=2) [SMRT Link v13.1, pp. 100–101](https://www.pacb.com/wp-content/uploads/SMRT-Link-User-Guide-v13.1.pdf#page=100)

### Eight-array interfaces and exact terminal-adapter stock identities

The full-length RNA training figure on p. 26 shows the contacts that form
in the array reaction. The A–G and HQ primer mixes produce eight distinct
pre-ligation duplexes with the regional end identities A/B′, B/C′, C/D′,
D/E′, E/F′, F/G′, G/H′ and H/Q′. After digestion the illustration puts each
left overhang on the lower rail and each right overhang on the upper rail.
The model carries B through H as the ordered internal joins and shows the
opposite-facing B and B′ ends before ligation. The rails describe the source
projection. Exact end bases, lengths, chemical polarities and covalent
junction sequences remain unresolved.
[PacBio full-length training 103-344-700 Rev02, p. 26](https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-library-preparation-using-Kinnex-full-length-RNA-kit-training.pdf#page=26)

The Rev09 full-length guide names concatenation kit 103-071-800. Its product
insert 103-293-300 Rev02 assigns the four premixed cap pairs to stocks
103-109-600, 103-109-700, 103-109-800 and 103-109-900 in bc01–04 order. Each
stock supplies one A-side and one Q-side cap carrying the shared library index.
The later 8-fold documentation uses the same bundle number, 103-072-000,
with concatenation kit 2.0 PN 103-836-400. Its product insert names the
same individual cap stocks and the same Kinnex enzyme and ligase. It changes
the repair mix from 103-110-000 to 103-837-500. The October 2026 training guide
103-916-000 Rev01 shows the separate 2.0 damage-repair program on p. 31. The
production diagram follows the original Rev09 repair mix and program. Shared
cap stock identifiers establish which paired reagent is supplied by each
version. They leave the hairpin arm bases and insert junctions open.
[Original concatenation kit insert](https://www.pacb.com/wp-content/uploads/Insert-Kinnex-concatenation-kit.pdf) ·
[Concatenation kit 2.0 insert](https://www.pacb.com/wp-content/uploads/Insert-Kinnex-concatenation-kit-2.0.pdf) ·
[Eight-fold training 103-916-000 Rev01, pp. 24 and 31](https://www.pacb.com/wp-content/uploads/Technical-overview-%E2%80%93-Kinnex-library-preparation-using-Kinnex-8-fold-prep-kit-103-916-000.pdf#page=24)

### Revio SPRQ primer, complex recovery and sequencing

The illustrated acquisition follows section 7 of the full-length RNA kit
checklist 103-238-700 Rev09 on Revio SPRQ. Before annealing, section 6.2
uses a separately diluted 1 µL eluate sample for Qubit measurement. The
checklist recommends an additional size measurement on the analytical
aliquot and calls for normalizing the retained 25 µL input below 60 ng/µL
when needed. This is the concentration check on the closed array before
polymerase binding. [PacBio Rev09, printed p. 20](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-Kinnex-libraries-using-the-Kinnex-full-length-RNA-kit.pdf#page=20)

Page 3 points to the Revio SPRQ
polymerase package 103-520-100. PacBio's product listing identifies its
reagent box as 103-496-900 with cleanup beads 102-158-300 supplied separately
in the package. The box insert 103-548-900 Rev02 names distinct Kinnex and
Standard primers (103-179-000 and 102-797-700). Section 7 uses the Kinnex
primer with annealing buffer 102-797-600, then binds SPRQ polymerase
103-512-800 with polymerase buffer 102-797-800. The manufacturer’s training
shows the primed and bound complex on the outer Q loop, beyond the barcode
relative to the insert. This is a relative placement from the vendor schematic.
The occupied bases, primer polarity within the illustrated loop and first
copied base remain open. The A and Q cap positions and their shared
six-base library index are source-supported. Full cap bodies and both
ligation junction sequences remain unresolved.

Standard-hairpin check (2026-12-20). 🔴 The classic SMRTbell hairpin in
`lib/pacbio.py` does not apply to the Kinnex caps and is not drawn. The vendor
documents show a distinct cap design: SMRT Link run design has its own
"SMRTbell Kinnex Prep Kit" adapter design, and selecting "Overhang – SMRTbell
Prep Kit 3.0" instead gives a missing-adapter rate above 95% (Kinnex kits
technical overview, Sequel IIe run-design note, p. 94; full-length RNA
training, p. 87). The caps are asymmetric (A-side forward, Q-side reverse),
carry a six-base index between loop and contact, and use a separate Kinnex
sequencing primer (103-179-000) rather than the Standard primer. The only cap
bases on disk are the four indexes in the Kinnex barcoded adapter FASTA
(bcM0001–bcM0004). The A and Q cap bodies, both seams and the Kinnex primer
bases therefore stay placeholders, and the closed-template ends gate stays
open. A PacBio disclosure of the Kinnex cap oligos, or adapter-containing
subread/ZMW reads from a Kinnex library, would resolve it.

The original Revio polymerase box 102-739-100 also lists part 103-179-000
in its separate Kinnex sequencing primer slot. The insert documents an
earlier polymerase kit with polymerase 102-797-300. The stock comparison
establishes the primer identifier and leaves the cap sequence and its
occupied Q-loop contact open. [PacBio original Revio insert 102-747-500 Rev07](https://www.pacb.com/wp-content/uploads/Insert-Revio-polymerase-kit.pdf)

In the post-binding cleanup, beads retain the polymerase-bound library
while excess polymerase is removed in the supernatant. The selected
SPRQ condition adds 25 µL of Loading Buffer 103-485-400 directly to the
wet beads without an ethanol wash. After magnetic separation, it transfers the
clarified eluate to a new tube and discards the spent beads (Rev09 steps
7.13–7.22). Section 7 measures a separate aliquot and uses its
concentration to prepare the retained eluate for the reagent plate. The
diagram follows the same primer–polymerase complex through this handoff. The
Rev09 Loading Calculator step recommends 130–160 pM. The Revio SPRQ
calculator instructions show the separately diluted sequencing control
103-508-800 added to the plate preparation. The SPRQ procedure makes a 26 µL
loading dilution from the sample, 1 µL of diluted control, and SPRQ loading
buffer. It then transfers 23 µL into the plate well. The bound complex is
carried through those transfers. The remaining dilution's fate is unspecified.
[PacBio SPRQ technical overview, pp. 35–37](https://www.pacb.com/wp-content/uploads/Technical-overview-Revio-system-ICS-v13.3-and-SPRQ-chemistry-training.pdf#page=35)

The illustrated SMRT Link run design selects the Kinnex library type and the
default Molecule consensus mode (103-343-700 Rev02 slides 26 and 28). The
v25.3 user guide describes two adapter-calling sequences for this library
type. Molecule consensus yields a HiFi read of the array. The terminal
adapter index groups array reads before segmentation. The Iso-Seq barcode
identifies each cDNA sample after segmentation. The software scope leaves
both physical cap sequences and the exact Q contact open.
The November 2024 troubleshooting guide reports that partial arrays can
remain in the HiFi output and measures the full-array fraction during read
segmentation. The depicted eight-member template represents a full array.
[PacBio Kinnex full-length RNA troubleshooting guide 103-552-100 v01, p. 1](https://pacbio.cn/wp-content/uploads/SMRT-Link-Kinnex-full-length-RNA-troubleshooting-guide.pdf#page=3)
[PacBio SMRT Link v25.3, Revio run design](https://www.pacb.com/wp-content/uploads/SMRT-Link-v25.3-user-guide.pdf#page=21) ·
[Kinnex demultiplexing options, p. 148](https://www.pacb.com/wp-content/uploads/SMRT-Link-v25.3-user-guide.pdf#page=148)
[PacBio Rev09 checklist, pp. 21–22](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-Kinnex-libraries-using-the-Kinnex-full-length-RNA-kit.pdf#page=21) ·
[PacBio Revio SPRQ consumables](https://www.pacb.com/products-and-services/consumables/hifi-sequencing-kits/) ·
[PacBio Revio SPRQ component insert 103-548-900 Rev02](https://www.pacb.com/wp-content/uploads/Insert-Revio-SPRQ-polymerase-kit.pdf)

PacBio’s October 2024 UHRR release includes two processing stages for
movie `m84039_241003_193617_s2`. The SPRQ release README identifies
Agilent UHRR total RNA 740000, full-length Kinnex preparation, a 24-hour
Revio SPRQ movie and on-instrument HiFi base calling. Its run inventory lists
`m84039_241003_193617_s2.hifi_reads.bam` and its PBI, which precede
segmentation. The separate Kinnex release lists segmented cDNA reads
and downstream primer-trimmed and clustered outputs, and its CCS report
identifies the same movie. The HiFi release is insert consensus, so the two
physical cap sequences and exact Kinnex primer footprint remain open. The
run predates the August 2026 Rev09 checklist and leaves the exact revision
of its own preparation unresolved. No sequence or PBI files were opened.
[PacBio Revio file format specification](https://pacbiofileformats.readthedocs.io/en/13.1/Primer.html#bam-everywhere)
[PacBio SPRQ release README](https://downloads.pacbcloud.com/public/revio/2024Q4/RNA/UHRR_kinnex_full_length/README.txt) ·
[PacBio SPRQ HiFi file inventory](https://downloads.pacbcloud.com/public/revio/2024Q4/RNA/UHRR_kinnex_full_length/Revio_SPRQ_UHRR/) ·
[PacBio Kinnex public release README, file descriptions](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/README.txt)

[PacBio adapter geometry and Run Design slides 20–28](https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-kits-for-single-cell-RNA-full-length-RNA-and-16S-rRNA-sequencing.pdf#page=20) ·
[PacBio UHRR2024 Revio SPRQ public file inventory](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/DATA-RevioSPRQ-UHRR2024/) ·
[PacBio UHRR2024 Revio SPRQ CCS metadata report](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/DATA-RevioSPRQ-UHRR2024/SL-UHRR2024-RevioSPRQ-CCS.pdf)
