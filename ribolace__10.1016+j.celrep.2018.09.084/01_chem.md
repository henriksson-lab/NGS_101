# RiboLace

Clamer et al. (2018), *Active Ribosome Profiling with RiboLace*. [Defining version of record](https://www.pure.ed.ac.uk/ws/files/76585519/1_s2.0_S2211124718315444_main.pdf)

## Ribosome-protected RNA handoff

The private preview starts from a quenched nuclease digest of mammalian lysate. The defining study reports this footprint workflow for HEK293 cells and mouse brain. Its STAR Methods subsection “Purification of active polysomes and ribosomes with RiboLace” specifies magnet-retained RiboLace bead complexes and discarded unbound supernatant. After two washes, SDS and proteinase K treatment and acid phenol–chloroform extraction yield the recovered RNA containing ribosome-protected fragments. That RNA is the material handed to the adapted footprint library protocol. Fractional recovery and exact insert sequence are unassigned.

The study’s parallel polysome workflow applies the beads directly to lysate and describes preparation of poly(A)-enriched RNA for whole-transcriptome sequencing. The private footprint preview follows the nuclease-treated route through extracted RNA. The reported 175-nt gel selection pertains to the amplified footprint library, downstream of that recovered RNA.

## Remaining source work

The full published article was recovered through Edinburgh Research Explorer after the publisher download route returned HTTP 403. The original cites Ingolia et al. (2012) for the adapted library and sequencing operations and Supporting Table S2 for its study-specific forward and indexed reverse PCR primers. Their applicability, local end geometry, primer sequences and read layout remain open. No missing-information claim has been accepted. [Cited protocol](https://doi.org/10.1038/nprot.2012.086)

## Release before footprint recovery

The published STAR Methods (p. e4) places resuspension of the washed
RiboLace complexes in inhibitor-containing W-buffer before SDS and
Proteinase K treatment and subsequent acid phenol–chloroform extraction.
The private preview now follows the complex through those steps. The
proteolysis products remain with the footprint RNA until extraction
separates the recovered preparation.

Ingolia et al. (2012), Fig. 1 and steps 18–64, describes an RNA-to-library
reference route using footprint end treatment, linker ligation, reverse
transcription, cDNA circularization, depletion, and PCR. The RiboLace
article calls its library preparation an adaptation and points to its own
primer Table S2. The exact local changes and the study primer orders
remain open. [Ingolia et al., corrected protocol](https://static1.squarespace.com/static/53dfd288e4b0c0da377c6bb5/t/5f2b12408e727253d550d1eb/1596658262260/nprot.2012.086.pdf)

## Adapted footprint library

The Key Resources Table names the mammalian ARTseq kit RPHMR12126 as well as
Ingolia et al. The private workflow shows the shared order from size-selected
footprints through 3′ end preparation, activated linker ligation, reverse
transcription, cDNA recovery, circularization, and PCR. It marks the inferred
ligating ends and cDNA topology and leaves exact oligo orders unresolved.
The two references handle rRNA depletion at different points. The kit depletes
RNA and Ingolia depletes circular DNA. The study's wet depletion procedure
remains unassigned, and its reported read filtering does not determine it.
The defining study names separate forward and indexed reverse PCR primers
in Table S2 and gives the final native PAGE and Bioanalyzer workups.
The published Table S2 body and exact acquisition geometry remain open.
[Corrected Ingolia protocol](https://courses.cs.duke.edu/spring15/cps262/pdf/ingolia.2012.pdf)

The Reagents section of the cited Ingolia protocol prints its
Linker 1 body and both terminal modifications. The private page
shows the corresponding reference ligation product, with the
original activation group consumed and the distal ddC retained.
The RiboLace material path keeps the actual linker unresolved.
[Ingolia protocol, Reagents](https://www.beyondsciences.org/wp-content/uploads/Ingolia-et-al.-2012-The-ribosome-profiling-strategy-for-monitoring-tra.pdf#page=6)

The published STAR Methods place selection of the approximately 175 nt
native PAGE band before DNA recovery and Bioanalyzer characterization. The
private graph now shows the band and recovered stock as separate physical
states. The elution procedure and Table S2 primer orders remain open.
[Published article](https://www.pure.ed.ac.uk/ws/files/76585519/1_s2.0_S2211124718315444_main.pdf)

The private model now follows the selected PCR duplex through native
PAGE recovery and the Bioanalyzer allocation. Its arms and insert use
symbolic widths. The original cites Table S2 for the primer orders.
Publication still depends on that table and the native library and
sequencing geometry.

## Selected footprint sequencing record

The author-deposited HEK-293 RiboLace sample GSM3068264 links SRX3849510.
ENA identifies its run SRR6900519 as single-end Illumina HiSeq 2500. The
run report gives 76,688,954 reads and 3,834,447,700 bases, yielding a mean
deposited length of 50 bases. The submission describes adapter and first-base
trimming, excluding reads shorter than 20 bases, and filtering rRNA and
tRNA matches. The neighboring HiSeq 2000 description in the published
STAR Methods covers whole-transcriptome libraries. Programmed cycles,
physical index read and occupied footprints remain open. No reads were
sampled.
[Matched GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3068264)
[Selected ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR6900519)

## Recovered Supplemental Table 2

The original Cell Reports supplement gives the activated linker and
terminal ddC, a short 5′-phosphorylated reverse-transcription primer, one
forward PCR primer and two RiboLace indexed reverse orders. The two Poly
Ribo-Seq alternatives belong to the separate comparator. The modeled
linker ligation consumes the 5′ activation group and physically retains
the terminal ddC. The printed RT oligo has only a two-base terminal
complementary window on the printed linker. The graph leaves the native
RT contact, full cDNA precursor and occupied circular PCR sites open.
[Publisher Supplemental Table 2](https://ars.els-cdn.com/content/image/1-s2.0-S2211124718315444-mmc1.pdf)

The original SRX3849510 archive for HEK-293 sample GSM3068264 confirms
that SRR6900519 has one populated, fixed 50-base field on HiSeq 2500.
The empty field and fixed stored length do not establish any index read
or complete acquisition mask. [Matched sequencing archive](https://www.ncbi.nlm.nih.gov/sra/SRR6900519)

## Library structure from the cited Ingolia method (2026-12-21)

Ingolia et al. (2012), Reagents (PMC3535016 JATS and the corrected
published protocol), print the oligos the RiboLace Table S2 reproduces:
🟢 Linker 1 `/5rApp/CTGTAGGCACCATCAAT/3ddC/` is identical; 🟢 the
Table S2 reverse primers have the Ingolia indexed-reverse architecture
(P7, six-base index, `GTGACTGGAGTTCAGACGTGTGCTCTTCCG`) extended by
`ATCT`; 🟢 the Table S2 forward primer is the Ingolia forward primer
`AATGATACGGCGACCACCGAGATCTACAC` without its last base.

🟢 The Ingolia RT primer is
`(Phos)-AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC-(SpC18)-CACTCA-(SpC18)-TTCAGACGTGTGCTCTTCCGATCTATTGATGGTGCCTACAG`.
Table S2 prints only `/5Phos/AGATCGGAAGAGCGTCGT/`, its first 18 bases.
As printed, that oligo pairs with only two bases of the
linker and has neither the forward- nor the reverse-primer site that the
Table S2 PCR primers need. This is recorded as a published discrepancy.

🟡 The page therefore draws the full Ingolia RT primer, marked inferred,
with the 18 printed bases at its 5′ end. The forward primer pairs with
{{= chem.FORWARD_CONTACT }} bases of the RT 5′ tract on the closed cDNA,
copies across the circle closure and stops at the spacer; the indexed
reverse primer pairs with the copied 24-base reverse site. The resulting
library is P5 – TruSeq Read 1 site – footprint – linker – TruSeq index
site – index – P7. Read 1 (TruSeq Read 1 primer) begins at the footprint
5′ end and runs into the linker, consistent with the authors' adapter and
first-base trimming of the deposited 50-base reads. Ribo-Seq 1 is shown;
Ribo-Seq 2 differs only in the index. The index read and programmed cycle
counts are not reported.
