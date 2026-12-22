# DNase Hi-C

Defining DOI: https://doi.org/10.1038/nmeth.3205

Ma et al. (online 2014; journal issue 2015), Fine-scale chromatin interaction maps reveal the cis-regulatory landscape of human lincRNA genes.

## Source scope

🟢 The laboratory-hosted publisher version of record and the associated accepted manuscript PMC4281301 were compared for the selected whole-genome route. The published Online Methods now govern that route. Publisher Supplementary Information MOESM45, Supplementary Note 2 (7983–8026), explains random fragmentation and in-gel ligation. Supplementary Table 23 supplies the bridge, blocker, sequencing adapter and library primer orders. The retrieval manifest identifies the associated NIHMS workbook as byte-identical to publisher MOESM57. [Version of record PDF](https://noble.gs.washington.edu/papers/ma2014fine-scale.pdf)

## Selected whole-genome route

1. 🟢 Select K562: 1% formaldehyde, 10min at room temperature; 0.125M glycine quench10min; PBS wash, detergent lysis. H1 uses2.5% formaldehyde and is a separate input condition.
2. 🟢 SDS treatment, nuclei collection/wash, RNase-containing DNase buffer, DNaseI digestion, then SDS/EDTA stop. Collect chromatin with AMPure, wash twice with80% ethanol. Fragmentation and RNase products remain until physical recovery. Publisher Note2 describes DNase products as5′ phosphate/3′ hydroxyl; genomic cut positions and complete strand geometries are unassigned.
3. 🟢 T4DNA polymerase/Klenow end repair, source SDS/PEG/NaCl bead workup; Klenow(exo−)/dATP tailing and recovery. Ligate T-tailed internally biotinylated bridge adapter together with a nonbiotin blunt blocker; the blocker is deliberately included because not every fragment acquires a dA end. It is not a sequencing index or assumed to vanish after ligation.
4. 🟢 PNK phosphorylation, then ligation in0.4% low-melting agarose,16°C4h then25°C1h. Crosslinked fragments and bridge-bearing/unligated/blocker classes remain a physical population; the model does not predict contact yields or assign every ligation a biological contact.
5. 🟢 Melt gel70°C10min; agarase at42°C overnight, concentration, ProteinaseK/SDS and crosslink reversal65°C overnight then55°C2h. Protein/agarose products persist until filtration/precipitation/QIAquick recovery; protease does not remove covalent DNA blockers.
6. 🟢 Source T4DNA polymerase with dATP+dGTP acts on dangling ends, EDTA stop/concentration, then Covaris fragmentation100–300bp and AMPure recovery. This is not immediate physical disposal of every unligated molecule. A detailed biotin-stripping mechanism and exact strand-resolved products are not reconstructed.
7. 🟢 Fermentas end repair, Klenow(exo−)/dATP, source Table23 sequencing-adapter ligation, each with stated bead workup. Capture biotin-containing DNA on prewashed streptavidin beads and wash. No perfect removal of all background or other DNA classes is assumed.
8. 🟢 Whole-genome branch: KAPA HiFi 9–11 PCR cycles with Table 23 indexed primers in approximately ten 100 µL reactions, pooled for AMPure fractionation. The published Methods report paired-end HiSeq 2000, with conflicting read lengths described below. The targeted branch instead uses pre-capture primers, NimbleGen SeqCap and further PCR.

## Oligo and model boundary

🟢 Biotin bridge oligos: /5Phos/GCTGAGGGA/iBiodT/C and CCTCAGCT. Blunt blocker: GCTGAGGGAC and CCTCAGC. The local model computes the antiparallel core from these source-written strands, retaining internal biotin and phosphate. The end-repair panel shows a blunt duplex with unknown insert bases. The dA-tailing output shows opposed 3′ dA overhangs alongside a separate residual blunt class. The bridge’s Table 23 bottom strand contributes a 3′ dT at the ligating end. The nonbiotin blocker offers a blunt ligating end. Exact covalent bridge/genome junctions remain open. Sequencing Adaptor-Hi includes a terminal phosphorothioate; Adaptor-Lo a5′ phosphate. Table23 PCR/barcode rows were inspected but full library/primer assembly and physical index-cycle orientation remain deferred. No barcode member is invented or copied from another Hi-C method.

🟡 Partial states preserve genomic populations, blocker-associated DNA and reagent debris until actual source separations. Unknown historical end-processing details and exact post-ligation duplexes remain explicit. The private preview has no finished-protocol marker and is blocked by an uncovered source item.

## Lineage and deferred work

The defining article explicitly replaces restriction-enzyme fragmentation of Hi-C with DNaseI; this is strategy-level ancestry, not inheritance of a restriction junction or adapter. Publisher Note2 contrasts TCC with the new in-gel approach, rather than claiming TCC reagent inheritance. Targeted capture is an optional branch and should not silently become the whole-genome route. Remaining original tables and figures, source-local bridge/genome ligation chemistry and complete run assembly remain deferred; no missing-information claim is accepted.


## Bounded publication adjudication — 2026-10-30, batch 11

🟢 Source whole-genome K562 route contains actual fixation/DNase/end-repair/dA-tail/biotin bridge+blunt blocker, PNK/in-gel ligation, protein/agarose digestion/workup, dangling treatment/shearing, separate sequencing-adapter ligation, prepared streptavidin beads,9–11cycle library PCR and PE150. Known whole sequencing adapters and primers are available in inspected S23; they must not remain generic placeholders in a future whole-order implementation.

🟡 The fetched published PDF verifies the selected whole-genome Methods. Native post-ligation strand assembly, the actual index member and index acquisition remain open.

Source scopes inspected: Associated accepted manuscript PMC4281301 XML/PDF: Online Methods114–158 K562 whole-genome fixation through library; three source end-prep tubes/in-gel handling; source approximately10–100ul PCR wording, Nanodrop and PE150; targeted capture separately excluded from selected whole-genome boundary; Published MOESM45 PDF: Supplementary Note2 original text7983–8026 / printedp36–37 DNase5P/3OH and in-gel proximity rationale; Associated S23 XLSX: Actual original sharedStrings XML and table text: all four bridge/blocker whole orders; sequencing adapter pair with top PS and bottom5P; indexed/universal PCR and separate pre-capture/blocking roles.

The associated accepted-manuscript first chromatin dA-tailing paragraph (Online Methods128) prints **0.15 mM dATP**, and also **3 µL of 20 mM dATP in 300 µL**. The latter quantities calculate to **0.2 mM**. These are different source descriptions within that inspected manuscript; the model does not select an intended concentration or assert a final-publication error. Its later library dA-tailing paragraph separately specifies 2 mM dATP and must not be substituted for the earlier reaction. The required VOR comparison remains incomplete.

Bounded remaining physical/model obligations: Retain existing required final-main comparison/post-ligation assembly hold; no source acquisition chase. Restore actual three-tube branch allocation through400ul end repair/300ul dA-tail/200ul bridge reactions and explicit in-gel collection/pool boundaries. Current scalar graph does not resolve actual array cardinality/fates. Expose physical dNTP/dATP/dGTP supplies separately from catalysts, BSA in actual prepared-bead wash, and GlycoBlue in actual DNA precipitation. Do not invent an independently added DNA-ligase dose from RapidLigationBuffer naming alone. Source dA-tail text prints0.15mMdATP and3ul20mM into300ul; the latter calculates0.2mM. Preserve both values as a source arithmetic/concentration discrepancy if this stage is published, without silently choosing. S23 whole Adapter-Hi ACACTCTTTCCCTACACGACGCTCTTCCGATC*T retains PS before terminalT; Adapter-Lo PO4-GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG retains5P. Known input pairing and bridge internal biotin do not establish complete genomic contact product or sample-index selection. Whole-genome PCR source literal approximately10–100ul reactions is ambiguous; do not infer10actual100ul tubes or borrow16tube targeted-route counts. Actual per-library PCR pool/QC and loading remainders need explicit source-qualified declarations.

The existing private preview and normal publication gate remain unchanged. No required source item is excluded or renamed, no unknown occupied molecule is invented, and this is not a confirmed absence claim. No source acquisition or architecture expansion was undertaken.

The private graph now computes the Table 23 Adaptor-Hi/Lo fork and its one-base
3′ dT overhang. It shows the two dA/dT ligation junctions on a representative
contact and retains the universal forward and example A1 reverse primer orders.
The study-specific index assignment remains unresolved.

## Published-version recheck and primer contacts

The bounded recheck covered the version of record Online Methods from fixation through whole-genome amplification (PDF pages 9–10), its read-processing paragraph (page 11), accepted manuscript Methods 114–158, and published Table 23 adapter and PCR rows after rerunning the bundle scraper. The published chromatin dA-tail paragraph retains the earlier concentration discrepancy. It states 0.15 mM dATP but also gives 3 µL of 20 mM stock in a 300 µL reaction, which calculates to 0.20 mM. The preview leaves the concentration unassigned. [Version of record PDF](https://noble.gs.washington.edu/papers/ma2014fine-scale.pdf)

The published whole-genome amplification subsection specifies 101 bases per paired-end read. Its mapping and processing subsection reports 150-base paired-end reads. The run metadata discussed below supports using the 101-base layout for the selected K562 replicate. The laboratory's study page lists FASTQ links for whole-genome K562 replicates. No reads were sampled in this pass while procedural kit sources and run assignments remain open. [Version of record PDF](https://noble.gs.washington.edu/papers/ma2014fine-scale.pdf), [Study data page](https://noble.gs.washington.edu/proj/dnase-hi-c/)

The conditional copying reference checks the example A1 primer's 21-base contact on Adaptor-Lo. The resulting copy exposes the complement of Adaptor-Hi for the universal primer. These checks cover one compatible path on the modeled ligated fork. The sample-specific index, actual genomic contact structure, and physical sequencing-primer geometry remain unresolved.

## Bead-bound DNA handoff

The accepted-manuscript Online Methods subsection on biotin pull-down and
whole-genome library amplification describes the DNA-bound beads as the
retained material after supernatant removal. They are resuspended in Binding
and Washing Buffer plus TE, transferred to a new tube, washed, and resuspended
in EB. The private model carries the bead–DNA preparation through transfer and
washing into the PCR input. No intervening elution is specified in this
description. Bound-fragment identity, residual background and exact PCR
geometry remain unresolved.

## Whole-genome PCR allocation and pooling

The whole-genome amplification subsection describes parallel PCR tubes
for each library, followed by pooling the products from that library
and AMPure XP size fractionation. The preview represents one PCR aliquot
and groups the other aliquots under the same reaction. Both groups
contribute to the pool before bead fractionation. The actual number of
tubes, their individual yields and the occupied primer sites stay open.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4281301/)


In the accepted Methods (PMC4281301, line 136), proteinase treatment
precedes GlycoBlue-assisted isopropanol precipitation. The recovered
precipitate then enters QIAquick purification before the dangling-end
treatment. These are separate physical recoveries. Exact carrier
carryover and the discarded molecular composition remain open.

The dangling-end treatment supplies T4 DNA polymerase and the two nucleotide substrates dATP and dGTP. The EDTA-stopped preparation is concentrated through the Amicon filter. TE lysis buffer is added to the retained DNA afterward, before Covaris shearing. [Associated manuscript, Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4281301/).

## Whole-genome library after PCR

The version of record specifies approximately ten 100-µL PCR reactions per whole-genome library, followed by pooling, AMPure XP fractionation and NanoDrop measurement. The private page now carries the checked conditional daughter duplex with the example A1 index through the final cleanup and library handoff. The measured material is tracked separately from the sequencing preparation. The selected K562 replicate is identifiable in GEO as GSM1370434 / SRX520273, and maps to SRR1248177, SRR1248178 and SRR1248179. NCBI SRA and ENA report a paired layout and 202 bases per spot on average for all three runs. This supports the 101-base layout from the library preparation Methods for the selected replicate. The mapping Methods report 150 bases. Physical index cycles and the actual index member remain open. The exact upstream contact assembly also remains open. No reads were sampled. [Version of record Online Methods](https://courses.cs.duke.edu/spring15/compsci662/pdf/ma.2015.pdf#page=10) · [K562 whole-genome replicate](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1370434)

[NCBI run metadata for SRX520273](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX520273)

### Sequencing-library dA-tail inputs

In the accepted Online Methods, the sheared and end-repaired
sequencing-library DNA receives Klenow exo-minus, dATP and NEBuffer 2.
The schematic now shows the incorporated nucleotide supply separately
from the catalyst and buffer. This is the second dA-tail operation,
immediately before sequencing-adapter ligation.
[Associated manuscript, library end repair and dA-tailing](https://pmc.ncbi.nlm.nih.gov/articles/PMC4281301/)

### Whole-genome library quantitation

The whole-genome library amplification Methods quantify the pooled,
AMPure-fractionated DNA on a NanoDrop-1000. A separate analytical sample
feeds the measurement, and the retained K562 library feeds paired-end
HiSeq sequencing. The source leaves the volume withdrawn for the assay
unspecified.

🟢 The associated Methods distinguish PBS wash, cold lysis-buffer resuspension, snap-freezing and thawing on ice before SDS lysis. Fixed chromatin stock is carried through these separate physical operations.

### One mature T-bridge ligation strand

The selected junction shows the Table 23 bottom-strand polymer sealed to the genomic 5′ end across the reported dA/dT contact. It leaves the genomic bases, the opposite sealing state, and the later in-gel proximity junction open. [Published Methods and Table 23 reference](https://noble.gs.washington.edu/papers/ma2014fine-scale.pdf).

The NanoDrop measurement follows the library size fractionation. The graph records the analytical material and the measured concentration as separate outputs alongside the retained sequencing stock.

The opposed bridge cores and the self-complementary overhang from the published Table 23 orders give the selected in-gel contact shown in the schematic. It marks the two internal biotin-dT residues and the two ligation bonds. The later Fig. 3a illustrates this product class alongside adapter-only alternatives. Native genomic partner identity, product recovery, and study index placement remain open. [Gridina et al., Fig. 3a](https://epigeneticsandchromatin.biomedcentral.com/counter/pdf/10.1186/s13072-021-00389-5#page=6)

The selected closed and biotinylated junction stays visible through agarose digestion, concentration, proteolysis and DNA recovery. The dangling-end treatment model retains that internal junction on the representative selected contact. Actual retention and the fate of other molecules remain open.

## Adapter workup before streptavidin capture

The version of record places the SDS stop and magnetic collection
before water elution. The water eluate, with the selected adapter contact
carried through the workup, is the input to streptavidin capture.
[Published Online Methods, p. 10](https://noble.gs.washington.edu/papers/ma2014fine-scale.pdf#page=10)

## Recovery before NanoDrop allocation

The version of record places AMPure XP fractionation between PCR
pooling and NanoDrop assessment. The [Agencourt AMPure XP
000387v001 protocol](https://www.zoology.ubc.ca/~rieseberg/RiesebergResources/wp-content/uploads/2012/03/AMPureXPProtocol.pdf)
provides the reference separation, wash and elution order. The
conditional duplex is carried through the retained material to
concentration sampling and sequencing. The study does not identify
the binding ratio or exact recovered size window in that paragraph.

The defining workup measures proximity-ligated DNA concentration after QIAquick recovery and before dangling-end treatment. The graph separates a pre-library NanoDrop aliquot from retained contact DNA and keeps it distinct from the final sequencing-library concentration check. [Ma et al., Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4281301/)

### Public read check of the bridge interval

For the selected whole-genome K562 library, the first 2,000 reads
from each mate of SRR1248177 and SRR1248178 were streamed from the
ENA FASTQs before the study's mapping-stage trimming. Every sampled
read was 101 bases. An exact match on either orientation to the
bridge tract derived from Supplementary Table 23 recurred in each
mate of both runs. The sampled reads support the bridge sequence
and the selected read length. Index acquisition, biotin placement
and the physical strand-end geometry remain outside this check.
[GEO sample GSM1370434](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1370434)
· [ENA experiment SRX520273](https://www.ebi.ac.uk/ena/browser/view/SRX520273)

The whole-genome library now gives each parallel PCR allocation the source 9–11-cycle program. The targeted-library precursor uses a separate 8- or 9-cycle route with truncated primers. The selected whole-genome route retains its original HiSeq 2000 paired 101-base handoff.

### Outer-adapter and index check in the deposited mates

The first 2,000 pairs of K562 run SRR1248177 were screened for exact
Table 23 Adaptor-Hi and Adaptor-Lo tracts, the common indexed PCR arm
and P7 tract, and each of the eight source index members with its
flanking PCR sequence. The screen checked both orientations and
read-end prefixes of at least 12 bases. Neither mate contained a
matching tract. The two 101-base genomic mate files can support the
internal bridge, but this subset did not expose an outer read-through
or an index context. The source-qualified adapter and primer candidates
remain the basis for the inferred schematic. [ENA run SRR1248177](https://www.ebi.ac.uk/ena/browser/view/SRR1248177)

## Capture beads and the eight-base index interval

The published whole-genome method washes MyOne C1 beads in B&W buffer,
then BSA, then B&W buffer again. The model now follows each retained bead
fraction and the final resuspension before biotin-DNA capture. The already
captured DNA remains on those beads through the subsequent washes and PCR
allocation.

All eight Table 23 orders place a distinct eight-base index between the
same P7 block and the same reverse primer arm. The sheet reports the
ordered index and its reverse complement. The legacy Illumina PE mate
primers have conditional contacts on the reconstructed duplex. The legacy
Multiplexing Index Read Sequencing Primer has no full match in either
known strand interval of that reference. The study-selected index member,
index primer and cycle mask remain unassigned. No additional reads were
sampled. [Published whole-genome Online Methods](https://noble.gs.washington.edu/papers/ma2014fine-scale.pdf#page=10) · [Illumina Adapter Sequences, p. 30](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=30)

## Whole-run evidence for the K562 paired readout

The original SRA experiment record for SRX520273 identifies the
whole-genome K562 library on HiSeq 2000. All three runs, SRR1248177,
SRR1248178 and SRR1248179, have two populated reads per spot.
Each mate has a mean of 101 bases, zero standard deviation and a
read count equal to the spot count. This confirms the deposited
lengths for the full selected experiment. The 150-base statement
has the scope of the general mapping Methods. The inferred final
duplex shows the computed legacy PE directions into the contact
fragment. Actual occupied primers and the acquired index remain
unassigned. No additional reads were sampled.
[SRA experiment record](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX520273&rettype=full&retmode=xml)

## One possible bridge seal with opposed strands retained

Supplementary Table 23 supplies the bridge oligos, and the published
whole-genome Methods describe bridge ligation to the dA-tailed DNA.
The inferred local scene shows the bridge dT paired to the genomic
dA and the conditional attachment of that bridge strand to the
genomic 5′ end. It keeps both opposed strands and the original
bridge biotin label. The opposite junction and native index
acquisition remain open. The selected K562 archive continues to
support paired 101-base genomic reads.
[Version of record](https://noble.gs.washington.edu/papers/ma2014fine-scale.pdf)

## Hold review for publication (2026-12-20)

The remaining hold covered the native strand and index assembly of the recovered library.
The version-of-record Online Methods for the whole-genome route were reread: bridge and
blocker ligation, in-gel ligation, sequencing-adaptor ligation, biotin pulldown and library
amplification. Supplementary Table 23 was checked against them. The library PCR uses "the
standard Illumina paired-end indexed primer pairs" printed in Table 23. The outer library and
read-primer contacts are therefore standard Illumina chemistry, drawn as inferred under the
user decision of 2026-12-20. No other procedural original is delegated for the library. The
one "previously described" citation in the Methods concerns H1 cell culture, which is outside
the selected K562 route. The 2021 Gridina cookbook is a later comparison, not a procedural
source. The hold is discharged as modelled at the sequenced library.

Open questions remain open on the page: the occupied strands of the recovered population,
the study index member and the index cycles. Reaction times, temperatures and amounts were
moved from step titles into condition inputs. The published read-length discrepancy
(101 versus 150 bases) is shown in the introduction. The first dA-tail dATP discrepancy sits
with the reference contacts in a labelled disclosure. Both remain declared in the graph.
The page now shows the workflow before the sequencing readout.
