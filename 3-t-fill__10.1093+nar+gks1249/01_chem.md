# 3′T-fill — capped source-qualified notes

Wilkening et al. (2013), An efficient method for genome-wide polyadenylation site mapping and RNA quantification. DOI10.1093/nar/gks1249; corrigendum DOI10.1093/nar/gkt364.

🟢 The earlier curation pass inspected the published main PMC3597643, Figure 1 and Methods 42–59, Supplementary Table 1 and formal corrigendum PMC3695521. The ligation follow-up reread the main library methods and inspected Table 3 on the first page of File009.pdf. The bundle primer scraper was rerun for this follow-up.

🟢 The formal correction DOI10.1093/nar/gkt364 changes YPD glucose and YPGal galactose from1% to2% in the culture Methods. It does not correct a library oligo or T-fill reagent. The selected molecular graph starts from isolated DNase-treated RNA and does not perpetuate the erroneous growth composition.

🟢 Source path: 10µg total RNA with independently prepared polyadenylated Bacillus IVT controls → Mg-acetate fragmentation80°C5min →1.5×AMPure/12.8µl →11.2µl into biotinylated P5_dT16VN-primed SSII RT42°C50min →1.5×AMPure →RNaseH/DNApolI second strand16°C2.5h →0.8×AMPure →M280 streptavidin capture and washes →NEBNext end repair/wash →Klenow exo-minus dA tail/wash →P7_T1_Mpx/T4DNA ligase adapter ligation/wash →50µl bead suspension →24µl for18cycle Phusion PCR →1.8×AMPure →300bp eGel size selection. The1.6µl pre-RT remainder and26µl pre-PCR bead remainder remain unresolved physical material.

🟢 The cBot priming buffer is replaced with unlabeled dTTP, genomic sequencing primerV2, non-hot-start Phusion and TaqE; 60°C5min primes and fills through the poly(A) tract before labeled acquisition. Both polymerases remain declared; the main says Taq is crucial for complete filling. This is a preparative on-cluster extension, not a computational trimming trick or a relabeling of an ordinary poly(A)-containing read. Final acquisition is HiSeq2000; the barcode is read from the opposite paired-end direction. Exact run lengths/index coordinates and historical primer sequences are unassembled in this capped pass.

🟢 Supplementary Table 3, first page, lists both written 5′→3′ P7_T1_Mpx_06 strands. The top has the historical PE arm, barcode GCCTAA and a final dT preceded by a phosphorothioate bond. Its partner has a 5′ phosphate and is complementary through the barcode and PE arm. The graph derives the opposite strand and checks it against the separately printed sequence.

🟡 The representative adapter therefore has a one-base 3′ dT overhang. Its paired dA-tailed cDNA end is derived from the dA-tailing step in the main Methods. The ligated scene shows the bond between the cDNA 3′ end and the printed adapter 5′ phosphate. The other cDNA strand and any other ligation outcomes are outside this regional view. The physical ligation product enters the bead washes and then the source PCR aliquot.

🟢 The source name BioP5_dT16VN in Table 3 and the main Methods suggests dT16. The printed Table 3 sequence places 15 added Ts after the 58-base P5 PE arm, then VN. The P5 arm itself ends in T. The model displays the literal sequence with its 5′ biotin. Whether the source counted the P5-terminal T or printed a different count from the ordered oligo remains open.

The published Library preparation section names Illumina PE1.0 and PE2.0. Both primer orders are documented in Illumina’s historical PE DNA table (document 1000000002694 v22). The PCR step carries forward the representative ligated P7 region from Supplementary Table 3 into the bead aliquot. The full bead-bound duplex, occupied primer sites and complete amplicon remain unresolved. [Illumina paired-end oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

Historical cBot cluster-generation internals, the exact genomic DNA sequencing primer V2 identity and run geometry remain open. The detailed Methods supplement covers comparison pathways outside this bounded pass.
## PE2 binding register on the ligated P7 region

The Library preparation Methods name PE PCR Primer 2.0. Its
vendor-listed sequence pairs along the whole opposite P7 PE arm of
the selected Mpx 06 strand in Supplementary Table 3. The local
annealing view uses that same covalently joined strand from the
bead aliquot and shows the register after denaturation. The primer
points toward the barcode and cDNA. Whole-template occupancy, the
opposite PE1 register, and the final amplicon remain open.
[Published article and Supplementary Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/)
[Illumina historical PE primer table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

## Conditional PE1 contact and PCR cleanup

The new private preview checks the PE1 primer against the complement of
the Table 3 RT primer's P5 arm. This placement requires second-strand
copying to reach the P5 arm and leaves native occupancy unresolved.
The PCR product passes through AMPure recovery before the separate
300 bp eGel selection, as specified by the published Methods.
[Published article and Supplementary Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/) ·
[Illumina paired-end primer table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

## Duplex end preparation and acquisition

The selected cDNA is depicted as a blunt duplex after end repair and with a
single 3′ dA overhang at each end after Klenow treatment. The insert sequence
and length remain unspecified, and the drawing represents the intended
product class. The washed dA-tailed preparation feeds the P7 ligation.
Figure 1 identifies sequence 1 as the poly(A)-proximal cDNA read after
unlabeled fill and sequence 2 as the multiplexing barcode read. The exact
genomic sequencing primer V2 and cycle coordinates remain open.
[Published article, Figure 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/)

## Conditional cluster priming and dT fill

Illumina's legacy Genomic DNA sequencing primer pairs with the
complement of the P5-derived tract and faces the copied poly(A) tract.
The private schematic shows that compatible register before and after
unlabeled dT fill. The displayed tract length follows the selected
RT oligo and does not specify the occupied span on a study cluster.
The study names Genomic DNA Sequencing primer V2. The vendor table
labels the oligo as Genomic DNA Sequencing Primer and does not assign
the V2 reagent designation. Its identity and the exact acquisition
geometry remain open.
[Published 3′T-fill Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/),
[Illumina document 1000000002694 v01, p. 33](https://studylib.net/doc/18346262/illumina-adapter-sequences)


## BioP5 contact and the retained capture substrate

Published Supplementary Table 3 prints the 5′-biotinylated
BioP5_dT16VN first-strand primer. The private page shows its dT tract
paired to a poly(A) window and its VN anchor facing the adjoining RNA
bases. This represents one compatible register with an unassigned
anchor member and transcript sequence. The first cDNA retains the
biotinylated primer. A representative complementary cDNA strand
copied through the P5 arm remains paired during AMPure cleanup and
M-280 capture. The drawn window does not give a native RNA tail length.

### cBot buffer exchange and publication follow-up

The defining “3′T-fill reaction” Methods distinguishes loading the
library from exchanging the cBot priming buffer for the T-fill
solution. The graph now shows the displaced buffer as a separate
physical fraction and follows the surface-bound template in the
replacement solution into annealing and unlabeled extension.

Figure 1 identifies cDNA and multiplex-barcode read roles. The linked
GEO series GSE40110 and sample GSM985061 identify the 3′T-fill yeast
route. The checked study text and compatible legacy sequence reference
still do not establish which exact polymer was supplied as Genomic DNA
Sequencing primer V2 or its occupied site. The acquisition cycle layout
also remains open. The 2013 correction concerns the yeast culture sugars,
so it does not resolve this primer obligation. No reads were sampled.
[Original 3′T-fill study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/) ·
[3′T-fill study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM985061)

Main Methods, “The 3′T-fill reaction,” distinguishes loading the recovered
library onto the cBot from exchanging the buffer at the primer-annealing
stage. The private graph records the physical loading step and keeps
surface-template preparation unresolved. The period cBot guide (Illumina
15006165 rev. C, “Cluster Generation Workflow”) describes amplification,
linearization and blocking upstream of primer hybridization for its standard
runs. Its standard recipe does not identify this study’s run chemistry.

🟢 The published T-fill reaction describes sequencing the cBot-prepared clusters on HiSeq 2000 after primer annealing and unlabeled dT fill. The schematic uses those surface-bound clusters directly as the acquisition material. The historical V2 primer identity and complete native read geometry remain open.

## Reverse-side barcode in the YPGal replicate

GEO sample GSM985061 identifies the second YPGal replicate and gives
`GCCTAA(T)` on its reverse side. The original Table 3 PDF assigns
`GCCTAA` to P7 Mpx 06 in the 3′T-fill rows. Its final adapter dT sits
outside the six-base barcode. The same six bases appear under Mpx 03
in the separate 3′Internal P5 rows. An earlier review used that row
name in error. The diagram now carries the P7 Mpx 06 sequence from
the adapter through the inferred amplicon for the matched sample.

SRR539265 stores 101 bases for each mate across 26,103,334 spots.
Figure 1 assigns the cDNA boundary to Read 1 and the inline barcode
to Read 2. The programmed acquisition mask and native Genomic DNA
Sequencing primer V2 sequence and register remain open.

[Published article and Supplementary Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/) · [GSM985061 sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM985061) · [SRR539265 per-read statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR539265&rettype=full&retmode=xml)

### Checkpoint 3840 source follow-up

The published anchored RT primer ends in VN. On the representative opposite strand, the first template position beyond the copied tail is the complement of V, the B class. It excludes A, so it supplies no complementary next base for the dTTP-only extension. The panel places this class explicitly at the fill boundary. The exact ordered genomic sequencing V2 primer and native occupancy remain open. [Published Methods and Supplementary Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/)

### Checkpoint 3860 source follow-up

The defining 3′T-fill reaction assigns primer alignment and dT extension to the same five-minute cBot priming incubation. Both consecutive views now share its one condition. The historical Genomic DNA Sequencing primer V2 stock and native occupancy remain unassigned. [Published 3′T-fill reaction](https://pmc.ncbi.nlm.nih.gov/articles/PMC3597643/)

The published cBot method replaces the priming buffer with the complete
T-fill solution. The graph shows that stock at the exchange and tracks
its components into the shared priming and extension incubation. The
filled clusters proceed to HiSeq 2000, with the paired-end barcode
role from Figure 1. The compatible legacy primer in Illumina document
1000000002694 v01 has no verified identity match to the study’s
named V2 reagent. The exact V2 sequence and native read-cycle mask
remain unresolved.

The modeled DNA carried off the capture wash retains the BioP5-derived
arm and its 5′ biotin. End repair and A-tailing keep the same paired
copy in the diagram. The PE2 contact view uses the P7-ligated strand
from the actual pre-PCR aliquot. The full native PCR template and
opposite ligation remain open.


### Fill boundary and complementary strands

The display previously kept the symbol `V` on both DNA strands at the
anchor. The source RT order is `VN`, so the corresponding bases in
opposite 5′→3′ order are `NB`. The `B` is immediately beyond the poly(A)
tract, excludes A, and provides the first base where the compatible dT-only
fill stops. The drawing marks the start of Read 1 at that boundary. The
actual historical V2 primer order remains unresolved.

The P7-ligated state now carries the complementary cDNA alongside the
annealed adapter strand. The selected dA/dT contact and tracked covalent
junction remain visible. The seal on the other strand remains open in
the model. The exact SRR539265 record confirms both stored mate lengths
independently of the programmed HiSeq cycle mask.


### 2026-12-21 source and readout review

The PMC supplementary index page lists four attachments. All four are
now on disk: File006 (supplementary figures and methods), File007
(Table S1), File008 (Table S2, differential poly(A)-site usage; results
only) and File009 (Table S3, oligonucleotides). The index page itself
carries no chemistry.

Illumina Genomic DNA Sequencing Primer V2 is a standard Illumina
sequencing primer. Following the 2026-12-20 standard-chemistry rule,
the page draws it 🟡 as the published Illumina Read 1 / Genomic DNA
primer sequence (`ACACTCTTTCCCTACACGACGCTCTTCCGATCT`) with the kit
named, without an exact historical kit revision. Its exact V2 order
and register remain inferred.

The cluster strand is drawn full length, from the P7 adapter arm and
Mpx 06 barcode to the copied P5 arm. The Read 1 primer anneals at the
copied P5 site and the unlabelled dT fill stops at the `B` complement
of the anchor. The open workflow runs from the polyadenylated RNA to
the T-filled clusters; cleanup and transfer handling is folded into the
complete graph view.
