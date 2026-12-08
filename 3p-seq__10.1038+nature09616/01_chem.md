# 3P-seq

Jan et al., *Formation, regulation and evolution of Caenorhabditis elegans 3′ UTRs*. The selected library is the original wild-type L2 preparation, SRR070087. [Defining article](https://doi.org/10.1038/nature09616)

## Selected library and readout

The version-of-record Methods and the November 2010 author protocol specify
the mixed RNA/DNA capture oligo, its terminal modifications, and the
preadenylated 3′ DNA donor with a C3 block. The published Methods direct
adapter activation to Lau et al. 2001. Their original Supplementary
Methods describe activating and purifying a different 5′-phosphorylated,
C3-blocked donor. The inferred 3P-seq preparation uses this activation
with the donor body ordered for 3P-seq. A separate expandable section
on the schematic shows the donor preparation.
[Defining Methods](https://bartellab.wi.mit.edu/publication_reprints/Jan_Nature_2011.pdf)
[November 2010 protocol, pp. 2 and 7–9](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf)
[Lau Supplementary Methods, p. 3](https://arep.med.harvard.edu/pdf/Lau01b.pdf#page=3)

The diagram follows an inferred library-forming first strand. Reverse
transcription copies across both adapter junctions and the same cDNA
reaches PCR after G-25 recovery. The printed forward primer has a 21-base
contact on this cDNA. The printed reverse primer pairs over its full
length on the resulting forward daughter. The Illumina gDNA primer
pairs over its full length on the selected library duplex and starts at
the RNA-derived boundary. The original L2 deposit reports one 36-base
application read.
[November 2010 protocol, pp. 8–9](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=8)
[Illumina genomic DNA oligos](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)
[Selected run SRR070087](https://www.ebi.ac.uk/ena/browser/view/SRR070087)

In the first 2,048 ENA FASTQ records, T was the most frequent first
base (938 records), consistent with the antisense read direction and
the expected T enrichment from poly(A). This was a file-prefix check
of deposited reads. GEO describes separate reverse complementation
and filtering for its processed tags. The deposited application read
starts beyond the modeled sequencing-primer footprint and provides no
flow-cell images or original cycle schedule. It does not establish
physical primer occupancy or the complete native library structure.
[GEO sample GSM612875](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM612875)
[ENA experiment SRX029176](https://www.ebi.ac.uk/ena/browser/api/xml/SRX029176)

## Earlier source audits

The entries below record earlier review states. The selected library
and readout above reflect the recovered originals and the matched-run check.

🟢 Associated accepted manuscript PMC3057491 overview38–42 and Methods3P-SeqLibraries84–86 provide explicit chemistry. The first-party final PDF standard route failed curl60; no certificate bypass/retry was used. Published final applicability remains unreviewed. Supplement1.doc was read only as an actual contents inventory, not a recipe. Published MOESM37 was keyword-inspected for library chemistry and selected supplementary figure-caption context; its figures/data were not fully reviewed. The mandatory full-cache scraper found331 candidates across five extracted sources, largely validation/biological sequences.

PolyA RNA is selected from30µg totalRNA. The source5′phosphorylated3′biotinylated adapter is written `p-agcguguagggcaccauGCACATAC-Biotin`: lowercase RNA, uppercase DNA. DNA splint `ATGGTGCCCTACACGCTTTTTTTTT` and RnlII support polyA-end ligation; organic recovery precedes partial RNaseT1 digestion and M280 streptavidin capture. Streptavidin capture uses B buffer, followed by one B-buffer wash, two W-buffer washes at 50 °C, and equilibration in reverse-transcription buffer (Jan et al., 3P-Seq Libraries). Tail copying uses RT primer `GTATGTGCATGGTGCCCTACACGCT` and SuperScript III with dTTP as its sole nucleotide substrate. RNaseH releases tail-shortened RNA; DNA primer, mixed adapter, beads and cleaved RNA residues are retained until physical collection. Selected terminal-A counts are caller-supplied examples, not RNaseH yield predictions.

The released RNA receives a5′App DNA adapter with3′C3 spacer; its body matches canonical INDEX2_PRIMER_RC, with chemistry supplied explicitly here. Gel-purified75–300nt RNAs enter the cited strand-specific mRNA-seq protocol31. That predecessor/detailed historical protocol was not followed; exact later RT/PCR/read geometry remains opaque. A current/V2 lab protocol is not silently substituted. The source says Illumina reads begin at residues corresponding to RNA3′ends, with reverse-complemented reads used as tags. Later middle-image basecalling is described as a subsequent improvement, not forced into the original runs.

🟡 The printed splint supports a checked local register between a representative terminal poly(A) tract and the RNA arm of the mixed adapter. The modeled enrichment hands its retained fraction directly to this ligation. The full native tail and occupied fraction remain variable.

The tail-copying steps show the DNA primer annealing across both arms of
the mixed adapter, then extending toward the RNA 5′ end through the local
poly(A) window. The eight drawn adenylates and their complementary dTs
illustrate a variable tail. The bound primer stays in the preparation
between annealing and extension. The separate RNase H experiment on the
histone transcripts in Supplementary Figure 2 uses different oligos and
supplies no reagents for this library reaction.
[Jan et al., Methods and Figure 1a](https://pmc.ncbi.nlm.nih.gov/articles/PMC3057491/)

🟡 The local ordered mixed-adapter type cannot flatten to ordinary DNA. Selected tail-copying and RNaseH-release examples conserve actual residue inventory while keeping physical RNA separate from reported DNA bases. Nine local checks pass. The full source-review checklist remains incomplete; no accepted source absence or finished schematic is asserted.


The original library preparation Methods in Guo et al. describes 5′
phosphorylation after 3′ ligation and then 5′ adapter ligation. Its cited
Grimson protocol continues through reverse transcription, RNA hydrolysis,
neutralization and desalting, PCR, and gel purification. The diagram shows
this inferred finishing order. Grimson uses a different 3′ adapter, so its
RT primer sequence, PCR cycle count and final size window remain outside
the 3P-seq assignment.
[Guo et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2990499/) ·
[Grimson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3837422/).

## November 2010 original protocol follow-up

The authors’ journal-paginated reprint confirms the defining Methods and
points to the detailed protocol site. The linked Bartel Lab protocol is
dated November 2010 and identifies the same DOI. Its oligo table and
steps 5b–5d establish RNA 5′ phosphorylation, ligation of the ordered
Solexa RNA adapter, gel selection of doubly adapted RNA, and reverse
transcription with the listed Solexa primer. The local view now computes
an 18-base contact between that primer’s 3′ tract and the DNA adapter
ligated to the RNA 3′ end. The lab protocol also names separate Solexa
PCR primers and describes the final gel cleanup. Complete PCR and
sequencing contacts remain open.

Both the journal reprint and detailed lab protocol show nine terminal Ts in this splint. Step 6 identifies the Illumina
gDNA sequencing primer by role and the final article names deposit
GSE24924. Exact run geometry and primer landing remain unassigned. No read
sequences were sampled.
[Journal reprint](https://bartellab.wi.mit.edu/publication_reprints/Jan_Nature_2011.pdf) · [November 2010 protocol](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf)

## Earlier private schematic and local PCR contact

The private page follows splint-mediated capture, dTTP-only tail copying,
RNase H release, adapter attachment and the historical Solexa finishing
workflow. On a first strand that copied through the 5′ RNA adapter, the
printed forward PCR primer has a 21-base complementary 3′ arm. The
published detailed protocol’s reverse primer pairs over its full length to the calculated forward daughter. Both contacts remain conditional on a complete first strand.
[November 2010 protocol, pp. 2 and 8–9](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=2)

## Original L2 sequencing acquisition

The published MOESM37 supplement checks biological and computational
results. In this pass its sequencing-related passages did not resolve
the ordered reverse oligo or the original instrument schedule. The
November 2010 3P-seq protocol's oligo list gives the reverse PCR order verified in checkpoint 3800. The separate August 2010 Guo protocol,
§§4.6–4.7 and the oligo list, establishes its own sequencing primer
and construct with a different end architecture. That primer does
not supply the missing exact contact for 3P-seq.
[November 2010 3P-seq protocol](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=2) ·
[August 2010 Guo protocol](https://bartellab.wi.mit.edu/protocols/mRNAseq_ribosomeProfiling_protocol.pdf#page=12)

GSE24924 sample GSM612875 identifies the original C. elegans L2 wild-type
first run as SRX029176. The experiment XML specifies one forward
application read in a 36-base spot on an Illumina Genome Analyzer II.
The ENA run report matches this to SRR070087. The graph records this
selected acquisition; the defining article supplies its direction
relative to the RNA 3′ end. Exact primer landing, cycle timing and
other samples' run specifications remain open. The metadata did not
require examining any sequencing reads.
[Original GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM612875) ·
[ENA experiment XML](https://www.ebi.ac.uk/ena/browser/api/xml/SRX029176)

## The 5′ Solexa adapter ligation

The November 2010 Bartel Lab protocol’s oligonucleotide list and steps
5b–5d supply the 5′ RNA adapter and the finishing order. Guo et al.,
Methods, Small-RNA library preparation, confirms phosphorylation of the
3′-ligated RNA before 5′ ligation. The private model now follows that
prepared RNA into a single-strand ligation, with the Solexa adapter’s
3′ hydroxyl joining the phosphorylated RNA 5′ end. Both adapter junctions
stay visible after gel purification. The native RNA sequence remains
variable, and this repair leaves the exact reverse PCR contact and
sequencing primer placement open.

Publisher supplements MOESM38 and MOESM39 contain the cleavage-site
cluster and UTR result datasets, respectively. Their headers and archive
inventory identify the coordinates and UTR sequences as analysis output.


## Released RNA at the next copying junction

The defining Methods state that the recovered 3P-tag class has a terminal
adenylate. The schematic now carries that selected RNA from release and
precipitation through ligation of the preadenylated DNA adapter. It leaves
the number of remaining upstream adenylates unresolved. On the downstream
Solexa RT primer contact, a representative extension that reaches the RNA
first copies the intervening adapter sequence and then incorporates T
opposite that terminal A. The extent of copying farther into the RNA and
the final PCR contacts remain open.

### Conditional Illumina gDNA sequencing-primer contact

Step 6 of the November 2010 Bartel protocol names the Illumina gDNA
sequencing primer. The vendor's legacy genomic DNA oligo table gives
its 33-base order. The Solexa RT primer and the portion of the 3′ adapter
copied immediately after it together reconstruct that complete sequence.
On a complementary library copy, the primer therefore pairs up to the
RNA-derived boundary. The private page shows this conditional contact.
It leaves the native primer stock, the actual paired library and the
reverse PCR contact open. No reads were sampled.
[Bartel Lab protocol](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf)
[Illumina genomic DNA oligos](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)

### First PCR daughter and sequencing-primer contact

The printed Solexa forward primer has a 21-base terminal match on
a first cDNA strand that reaches the complete 5′ RNA adapter. The
model now computes that primer's daughter through both adapter
boundaries. On this conditional daughter, the Illumina gDNA primer
pairs immediately beside the RNA-derived nucleotide corresponding
to the retained terminal adenylate. The loaded primer and the
native final library remain unassigned. [Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3057491/) ·
[Bartel Lab protocol](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf)

The Springer MOESM40 archive contains the original nature09616-s4.html member. Its JavaScript builds annotated small-RNA locus and alignment summaries. The prior plain-text extractor masked most of that content. Direct inspection permits classifying the archive and HTML member as downstream results, leaving the reverse PCR and sequencing contacts open.

The linked November 2010 protocol lists the three existing Solexa primer orders and identifies the separate RT and PCR nucleotide additions. The indexed PDF remains readable and corroborates the orders. Direct HTTPS retrieval still fails server certificate validation, leaving the automated local source-text check without the PDF. [Bartel Lab oligonucleotide list](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=2)

### Checkpoint 3760 source follow-up

Published Figure 1a shows a 5′ hydroxyl on the selected RNA recovered from the RNase H supernatant. The graph preserves that end through attachment of the 3′ finishing adapter prior to the separate 5′ phosphorylation. The original figure was inspected from the bitmap embedded in MOESM33. MOESM34 and MOESM35 show UTR and cleavage-site analyses. [Published article and figures](https://www.nature.com/articles/nature09616)

### Checkpoint 3780 source follow-up

Bartel Lab’s November 2010 protocol, Step 5d on p. 8, separates post-PCR ethanol precipitation, selection of 150–375 bp DNA on agarose, and MinElute recovery. These workups now have separate graph transitions. The exact final-library contacts remain open, and the original PDF is still unavailable to the local source-oligo guard. [November 2010 protocol, p. 8](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=8)

### Checkpoint 3800 source follow-up

The standard fetcher recovered the November 2010 protocol and publisher reprint after the missing public TLS intermediate was verified against the system trust store. The lab PDF gives AATGATACGGCGACCACCGA for the reverse PCR primer. The extra G in the earlier repository transcription had produced an artificial mismatch. The corrected primer pairs over its full 20-base length on the conditional forward daughter. Actual template copying, occupied sites in the native PCR pool, and final acquisition remain open. Both original documents print nine terminal Ts on the splint. [Lab protocol, p. 2](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=2) [Author-mirrored journal reprint](https://bartellab.wi.mit.edu/publication_reprints/Jan_Nature_2011.pdf)

### Checkpoint 3820 source follow-up

Step 5d in the recovered lab protocol separates HEPES neutralization, a 30 µL allocation to the G-25 column, frozen retention of the rest, and transfer of 10 µL desalted material into the production PCR. These are explicit material handoffs. Actual occupied sites in the native PCR population remain open. [November 2010 protocol, p. 8](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=8)

### Checkpoint 3840 source follow-up

The recovered November 2010 protocol’s ordered Solexa primers permit computing a full conditional duplex after two successive extensions. The preview shows both primer-derived ends and a paired unspecified insert. The model accounts for the original finishing-primer orders in the PCR inputs. Its separate publication item for native occupied contacts and actual preparation remains open. [November 2010 protocol, pp. 2 and 8](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=2)

### Checkpoint 3860 source follow-up

The November 2010 protocol reserves 3 µL of assembled RT mixture before adding SuperScript III and freezes it for no-RT control PCR. The graph now tracks the separate control and keeps the selected production mixture on the reverse-transcription route. Its known primer is already present in both allocated fractions. [November 2010 protocol, p. 8](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=8)

### Checkpoint 4040 source follow-up

The rendered publisher slide MOESM36 contains only the MicroRNA targeting figure, with seed-match classes and conservation plots. The library graph instead follows the November 2010 protocol’s Steps 5b–5c, where phenol–chloroform extraction and precipitation yield a kinase-treated RNA pellet before the 5′ adapter is added. Only the stated Step 5c ligase buffer is identified as ATP-containing. Native PCR and full acquisition contacts remain open. [Publisher slide](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature09616/MediaObjects/41586_2011_BFnature09616_MOESM36_ESM.ppt) [Lab protocol](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf)

### Checkpoint 4300 source follow-up

The November 2010 3P-seq protocol prints both Solexa PCR primers and specifies ethanol recovery and preparative gel selection. The representative duplex already computed from the conditional first strand now remains visible at both recoveries and at the selected library handoff. Native reaction occupancy and whole library geometry remain open.

## Selection and sequencing in the private preview

The version of record's Methods report that 3P-seq begins at residues
corresponding to RNA 3′ ends. The 3P tags are reverse complemented before
alignment. Retained tags map uniquely and have at least two terminal adenylates,
including a nongenomic base. The 36-base application read displayed for
SRR070087 is a deposited length. The procedural suggestion to start cluster
identification with later images is qualified in both the final paper and
the lab protocol as a later improvement, with no cycle assignment inferred
for this run.
[Final article, Methods](https://bartellab.wi.mit.edu/publication_reprints/Jan_Nature_2011.pdf)
[Selected archive run](https://www.ebi.ac.uk/ena/browser/view/SRR070087)

The November 2010 lab protocol step 5d on PDF p. 8 prints two RT dNTP
volumes. Its materials list says 17 µL of 10× dNTPs and the RT procedure
says 7 µL. The graph retains the dNTP stock and leaves the volume open.
The separate PCR reaction has its own printed dNTP entry.
[Bartel Lab protocol](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf)

## Checked gDNA-primer read direction

Step 6 of the November 2010 lab protocol names Illumina’s gDNA primer and
describes antisense output with an initial T bias. The primer order in
Illumina’s genomic DNA oligo table lands in full on the retained inferred
amplicon next to the RNA-derived end. The computed first read base is the
complement of the terminal RNA adenylate. The optional image-cycle
permutation in Step 6 is an acquisition recommendation. The exact cycle
schedule and native primer occupancy remain open for SRR070087. No reads
were sampled.
[Bartel Lab protocol, page 9](https://bartellab.wi.mit.edu/protocols/3PSeqProtocol.pdf#page=9)
[Illumina genomic DNA oligos](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)
