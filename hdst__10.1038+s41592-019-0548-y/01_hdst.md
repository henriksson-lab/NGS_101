# HDST — research notes

## Post-release library finishing

The HDST paper explicitly follows Jemt et al. after USER release. Jemt gives the
reaction order and cleanup changes for the workstation and directs readers to
Ståhl's supplementary Methods for the oligo specifications. The post-release
HDST passage states no competing oligo orders. The model uses the delegated
orders as a supported reconstruction for the mouse olfactory-bulb preparation.
[HDST Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765407/)
[Jemt Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5111054/)
[Ståhl supplementary Methods, PDF pp. 7–9](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2025-00193%2F1019#page=8)

| Delegated oligo | Order, 5′→3′ |
|---|---|
| Ligation adapter | `[rApp]AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC[ddC]` |
| Second RT primer | `GTGACTGGAGTTCAGACGTGTGCTCTTCCGA` |
| InPE1.0 | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| InPE2.0 | `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT` |
| PCR Index | `CAAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTC` |

Truncated T4 RNA ligase 2 joins the adapter's preadenylated 5′ end to the
T7 RNA's 3′ hydroxyl. The second RT primer binds 31 bases of the adapter and
copies its three remaining 5′ bases as `TCT` before copying the transcript.
That creates the full 34-base InPE2.0/Read 2 arm. InPE1.0 pairs with the
20-base copied capture handle and adds P5. The indexed primer pairs through
its 13-base 3′ tail within the new Read 2 arm on the InPE1.0 daughter and
adds P7 and the sample index. Reciprocal copying gives both outer boundaries
of the retained duplex. InPE2.0 also fits the full Read 2 arm on the InPE1.0
daughter. The original specifies a separate analytical qPCR to choose the
production PCR cycle count.

The inferred primer contacts place Read 1 at the spatial-barcode end and
Read 2 at the transcript end. The delegated index primer specifies six
variable bases. The historical index member and acquisition remain open.
The study's physical and computational barcode dimensions are given separately below.

## Bead ligation follow-up, 2026-12-03

The first added barcode donor anneals to the 14-base helper across a 7+7 split.
The diagram places the donor's 5′ phosphate adjacent to the bead-linked 3′ end.
The second added barcode donor has a separate diagram with the actual prior
bead product. Its exact nick within the 16-base joined bridge stays open.

The [Ståhl 2016 Science supplement](https://s3-us-west-1.amazonaws.com/ptab-filings%2FIPR2025-00193%2F1019#page=6) was located in a public facsimile.
Its cDNA library preparation methods give the predecessor adenylated,
dideoxy-blocked ligation adapter and second RT and PCR primers. The production section above records the later component-by-component comparison.

## Active native migration, 2026-10-18

Source scope: Published PMC6765407 s41592-019-0548-y_PMC6765407.xml.txt Methods119–145 (bead synthesis/decoding/tissue/RT/release/readmask), original SI s41592-019-0548-y_supp_NIHMS1536533-supplement-1.docx.txt first SupplementFig1/2 captions1–9 (split-pool/opticaldecoding/computationalretention), directly cited Jemt2016 PMC5111054_PMC5111054.xml.txt49–51 (known native operation order/reaction cleanups) and89 (delegation to Ståhl2016SI; first RNAClean elution modification).

The protocol now owns18native operations. Three bead pools are covalently assembled with source completed bridges and physical15/14/15barcodes,UMI5,T20VN. SourcedU5/AmC6bead linkage and actualextendedssDNA persist before USER; released5′geometry and bead-remnant recovery remain unassigned. Actual paired T7promoter precedes IVT, new antisense RNA usesU/transcribedGGG, promoterDNA and originalRNA remain independent. Jemt source-known secondstrand/endrepair/IVT/RNAadapter/RT2 order and reaction cleanups are explicit; detailed enzymes/oligos/ends remain deferred. Actual recovered RT2ssDNA feeds PCR; no genericTruSeq/index8 shell. Public synthesis versus preprocessingmask15/15/16+UMI6 conflict remains unresolved; supersededpreprintUMI7 is not active authority. MOB125/175 and breast150/150 are independent runs, not a fabricated physical split.

Mandatory scraper: 24hits5files;5largefiles skipped (17MBxlsx,15MBxlsxtext,29MBxlsx,39MBxlsx,30MBxlsx). Oligohits used only as source pointers; precursor/bridges/widths checked against published Methods.

Deferred: Ståhl2016SupplementaryInformation explicitly delegated by Jemt2016 for detailed enzymes/adapter/RT/PCR strands and native end geometry; HDST selected vendor barcode/decoder members and experimental indexing scheme/acquisition; Exact USER5′junction and component-specific recovery of originals/copies/fragments.

This is a capped implementation/source pass, not a complete chemistry review or accepted missing-information finding. Historical source passes below retain their original scope; sources were frozen before implementation and no source expansion followed the cap.


Vickovic et al., *Nature Methods* (2019),
[doi:10.1038/s41592-019-0548-y](https://doi.org/10.1038/s41592-019-0548-y).

## Sources read

- 🟢 Defining article and Online Methods (PMCID: PMC6765407).
- 🟢 Jemt et al. automated Spatial Transcriptomics library preparation,
  [doi:10.1038/srep37137](https://doi.org/10.1038/srep37137).

## Bead oligo and decoding

🟢 The published precursor is
`/AmC6/UUUUUGACTCGTAATACGACTCACTATAGGGACACGACGCTCTTCCGATCT-Spatial_barcode_Pool1-Bridge1`.
It contains an amine coupling modification, five uracils for later USER release, a T7
promoter, an Illumina handle, the first 15-base spatial block and its bridge.

🟢 Two more split-and-pool ligations add 14/15-base barcode pools and bridges, producing
65 × 211 × 211 combinations on 2-µm silica beads. Online Methods "Bead production"
(JATS line 121): the precursor's bridge is 7 bp; `/Pho/Bridge2-Spatial_barcode_Pool2-Bridge3`
is ligated to Bridge1 through a complementary 14-bp `Bridge1'Bridge2'` helper with T4 DNA
ligase (NEB, manufacturer's protocol), added 2:1 over the precursor; the product's Bridge3
then accepts `/Pho/Bridge4-Spatial_barcode_Pool3` through a `Bridge3'Bridge4'` helper.
Pool 3 is followed by the UMI and 20 poly(dT)VN. Pool oligos were made on Illumina's
"Big Bird" synthesizer. 🟡 Bridge2 is therefore the last seven printed bases
(`CTAGAGC` of `GACTTGTCTAGAGC`); the helper bases are not printed and the
Bridge3/Bridge4 split is not stated. The model draws only this round-2 splinted donor end. The original Online Methods,
"Bead production" (JATS line 121), prints the ligated bridge sequences as
`GACTTGTCTAGAGC` (Bridge1Bridge2) and `TGATGCCACACTACTC` (Bridge3Bridge4), and
states that a **five-base** UMI and 20-base poly(dT)VN capture region follow the spatial
address. The individual barcode and decoder sequences were an Illumina product and are
explicitly described as proprietary; this does not apply to the two printed bridges.

🟢 Beads are randomly loaded into more than 1.4 million hexagonal 2-µm wells. Fourteen
successive FAM/Cy3/dark decoder-hybridization images identify all three barcode blocks and
therefore map every bead to an x–y well before tissue is applied.

## Capture and library construction

1. 🟢 Place a 10- or 16-µm frozen section on the decoded array, fix, H&E stain and image.
2. 🟢 Permeabilize (exonuclease I buffer 30 min 37 °C, then 0.1× pepsin pH 1 10 min
   37 °C; breast cancer: 14 U collagenase I 20 min before pepsin) and synthesize cDNA
   overnight at 42 °C with SuperScript III (RNaseOUT, 1× FS buffer, 5 mM DTT, 0.5 mM dNTP,
   50 µg/ml actinomycin D, 0.19 mg/ml BSA; JATS line 141). The
   bead-bound poly(dT) primer covalently links spatial address, UMI and transcript cDNA.
3. 🟢 Proteinase-K digest the section (1 h, 56 °C) and release barcode–cDNA molecules with USER for
   2 h at 37 °C at the five-uracil tract.
4. 🟢 In the cited Jemt et al. Spatial Transcriptomics workflow, released cDNA undergoes
   second-strand synthesis, end repair and T7 in vitro transcription (JATS lines 49–53;
   Fig. 1 caption, lines 308–310).
5. 🟢 Jemt et al. ligate a sequencing adapter to the amplified RNA, synthesize cDNA
   again and add sample indexes by PCR. Jemt's Methods delegate component orders to
   the Ståhl supplement. The post-release finishing section gives the matching
   contacts and inferred final library.

The recovered Salmén version of record shows RNA annealing to immobilized
poly(dT) before first-strand copying. HDST uses bead-linked poly(dT) for
the same contact. In the original microarray procedure, step 27B is the
mouse olfactory-bulb option and uses
exonuclease I buffer with BSA before pepsin. Steps 30B–31 remove the pepsin
and wash before SuperScript III copying at 42 °C. Step 30A uses a fluorescent
optimization mix. HDST specifies its own bead array, 10-minute pepsin
treatment and first-strand mixture, including 1% DMSO. Its independent
breast-tumor preparation uses collagenase I before pepsin. The drawn RNA
shows a representative paired poly(A) window. The actual tail length and
the RNA sequence opposite the VN anchor remain open.
[Salmén et al., Nature Protocols 13, 2501–2534, Fig. 1b and steps 27B–31](https://link.springer.com/content/pdf/10.1038/s41596-018-0045-2.pdf#page=19) ·
[Vickovic et al., RNA-Seq library preparation and sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765407/)

Salmén’s tissue-optimization probe prints the same fixed leader, T7
promoter, partial Illumina handle and dT20VN tail found in the HDST
capture construct. It has a distinct N8 interval. The diagram retains
the split-pool barcodes and five-base UMI specified by Vickovic.
[Salmén et al., Reagent Setup, p. 2513](https://link.springer.com/content/pdf/10.1038/s41596-018-0045-2.pdf#page=13)

The Salmén procedure strips tissue while retaining the first-strand cDNA
on its slide, then collects USER-released cDNA. HDST specifies its own
proteinase K treatment and USER cleavage at a bead-linked dU tract. The
exact HDST released 5′ boundary remains open.
[Salmén et al., steps 32–45](https://link.springer.com/content/pdf/10.1038/s41596-018-0045-2.pdf#page=21)

## Reads

🟢 Libraries were sequenced at 1.08 pM on a NextSeq 500 with v2 chemistry (JATS line 141);
index-read lengths are not stated. Mouse olfactory-bulb libraries used R1 125 and R2 175; breast-cancer libraries used
150 + 150. Read 1 positions 1–15, 31–45 and 61–76 were retained as the three-part spatial
barcode, and positions 77–82 are the six-base UMI. Read 2 is transcript sequence.

🟡 The published Online Methods disagree internally. "Bead production" (JATS line 121)
specifies barcode pools of 15/14/15 bases, ligated bridges of 14 and 16 bases, and a
**five-base UMI**. "Sequence preprocessing" (JATS line 145) extracts Read 1 ranges of
1–15, 31–45, 61–76 and 77–82, which are 15/15/16 barcode bases and a **six-base UMI**.
The model uses the explicitly described oligo synthesis lengths and printed bridge
bases for its physical construct, while the page quotes the published read mask separately.
The coordinate offset is unresolved; neither source value is silently repaired. The inferred library arms follow the cited finishing method and checked primer contacts.

🟡 The authors' earlier bioRxiv v2 Methods introduce a third UMI length: the bead
production passage (PDF text lines 220–235) says **seven bases**, whereas its own
preprocessing passage (lines 302–319) also selects positions 77–82, or six bases.
The model follows the final published bead-production value of five bases; neither
version establishes how the reported read coordinates align to that physical oligo.
