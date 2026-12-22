# DR-seq — research notes

## Sources read

- 🟢 Dey et al. 2015, DOI `10.1038/nbt.3129`, PMC author manuscript PMC4374170 (PDF text lines 68–92 main-text workflow; 330–435 Online Methods "DR-Seq" and sequencing; 439–470 bioinformatics) and the publisher Supplementary Information (MOESM36; Supplementary Fig. 3 legend lines 262–280; Supplementary Note lines 1358–1412).
- 🟢 The cited CEL-Seq publication and detailed protocol were checked in the separate CEL-Seq source bundle for the RNA adapter ligation. Teichlab's DR-seq reconstruction is useful for orientation, but it is not source evidence for Ad-1x bases or construct order.
- 🟢 Zong et al. MALBAC paper, DOI `10.1126/science.1229164`, for the looping/quasilinear mechanism.

## Shared amplification before the split

🟡 The working Ad-1x model is `CGATTGAGGCCGG` + T7 promoter `TAATACGACTCACTATAGGG` + RA5 `GTTCAGAGTTCTACAGTCCGACGATC` + an 8-nt cell barcode + dT24V. The DR-seq paper names Ad-1x and describes its cell-specific barcode and reverse transcription role, but it does not print this complete oligo. Its bases and length require verification in the cited original CEL-Seq material; the upstream reconstruction does not establish them.

🟡 The DR-seq paper prints `GTGAGTGATGGTTGAGGTAGTGTGGAG` as P2, which primes Ad-2-derived products. The main text (line 77) describes Ad-2 as a defined 27-nt sequence followed by 8 random nucleotides; the supplement (Supplementary Fig. 3 legend line 268; Supplementary Note line 1404, citing Zong et al.) says the 3′ end of Ad-2 is GGG or TTT. This published discrepancy is shown on the schematic. The working Ad-2 model keeps 8 variable positions, drawn as 5 random nt plus a named GGG-or-TTT terminal triplet; the complete Ad-2 primer mix is not printed in DR-seq.

🟢 Reagents (Methods lines 344–369): MessageAmp II first-strand reagents with ArrayScript, 42 °C, then 80 °C for 10 min; ThermoPol buffer and Ad-2; 94 °C 3 min; seven quasilinear cycles with fresh Bst large fragment plus Pyrophage 3173 exo- before each cycle; the 58 °C looping step is omitted in the first round. Seven quasilinear cycles randomly prime both genomic DNA and cDNA. Most short genome-derived products have Ad-2 at both ends; productive transcript-derived products have Ad-2 at one end and retain Ad-1x at the other.

🟢 The random priming coordinate—not a conventional UMI—is used as a length-based molecular identifier for RNA deduplication. The old page incorrectly presented the 8-nt Ad-1x cell barcode as an 8-nt UMI.

## Branch-specific finishing

🟢 The pool is split only after the shared amplification. The RNA aliquot receives P1 (`CGATTGAGGCCGGTAATAC`) for second-strand synthesis across the Ad-1x/T7 end in one PCR cycle; cells with non-overlapping barcodes are then pooled and column-purified before 13 hours of T7 IVT and aRNA clean-up without fragmentation. Genomic Ad-2/Ad-2 products lack that transcript-selective T7 architecture. Main text lines 89–90: 3′ Illumina adapters are ligated to the aRNA, followed by reverse transcription and PCR (details deferred to CEL-Seq, ref. 13).

🟢 The DNA aliquot is exponentially amplified with P2 (`GTGAGTGATGGTTGAGGTAGTGTGGAG`; Deep VentR exo-, 21 cycles), and 80 ng is re-amplified with 5′-biotin P3 (`GTGAGCTGGAGTTGAGGTAGTGTGGAG`; 4 cycles at 46 °C then 9 at 59 °C), sonicated to ~300 bp, and depleted of the biotin-bearing ends on MyOne C1 streptavidin beads (supernatant and two washes kept) before NEBNext Ultra library preparation with a different index per cell. P3 is the only primer listed for that PCR, so the model gives both product ends P3.

🟡 Printed P3 is not identical to P2: it differs at several internal positions near its 5′ end (computed on the schematic). The Methods do not explain this; both printed sequences are kept and the low first-cycle annealing temperature is recorded, without assuming a typo.

## Read layout

🟢 Methods lines 432–434: HiSeq 2500; DR-seq cDNA libraries 100 bp paired-end; gDNA and other cDNA libraries 50 bp or 100 bp paired-end (which length applies to which DR-seq gDNA library is not assigned). Lines 441–455: the left mate identifies the cell barcode; Ad-2 is trimmed from the right mate, which is mapped; the first right-mate coordinate after trimming is the length-based identifier.

🟡 The paper refers RNA library finishing to CEL-Seq and names NEBNext Ultra for DNA preparation. The cited CEL-Seq material specifies RA3, RTP, RP1 and RPIX from TruSeq Small RNA. Those named oligos support an inferred two-ended RNA library. The historical Illumina stock revision, study-loaded sequencing primer orders and RPIX member remain open. The genome panel shows inferred P5/P7 termini for a documented E7370 multiplex option. The study-selected oligo set and index values remain open.

## Open questions

- Complete Ad-1x and Ad-2 order sequences (CEL-Seq Hashimshony 2012 original and its supplement; MALBAC supplement not read).
- NEBNext Ultra adapter/index primers and which indices were used; gDNA acquired read length (50 or 100 bp).
- Whether the P3/P2 difference is deliberate.

## Native ownership migration, 2026-10-18

Read two originals: the published DR-seq article (PMC4374170 main workflow and Methods, PDF 69–93 and JATS 70–80) and its published supplement (Supplementary Figure 3 legend, publisher supplement 268–272; contextual published Ad-2 interpretation retained). Ran the cached-bundle oligo scraper and verified P1/P2/biotin-P3 against the original Methods. The cited CEL-Seq and MALBAC originals, historical kit manuals and source oligo orders were not followed in this capped pass.

Removed the shared multibranch Illumina endpoints and generic PCR finishers. Historical NEBNext Ultra DNA preparation is now an explicit bounded manufacturer operation; its actual end preparation, adapter/index and PCR recipe is not replaced with canonical TruSeq or a newer kit. The RNA branch follows the article's stated 3′-adapter ligation → library RT → PCR sequence, with exact historical CEL-Seq adapters/primers unassigned. Its PCR receives an actual single-strand library-cDNA Scene, distinct from the final library. DNA sample-index semantics retain the Methods' different index primers per single cell; the transcript barcode remains an Ad-1x cell identity, never a UMI.

Both halves of the quasilinear pool now retain genome- and transcript-derived populations. P2/P3 amplification does not imply physical modality purification; each PCR declares one physical primer species and uses its actual mixed incoming state, with first-cycle geometry unresolved. The initial RT product is an independent cDNA strand beside genomic DNA, rather than a primer/RNA docking view. Sonication produces a fragment population instead of an unchanged full P3 amplicon. Streptavidin depletion retains the source supernatant/wash DNA while excluding the biotin-labeled ends. DNA templates/nontranscribed carryover after IVT have unresolved recovery, rather than being presumed destroyed because only cDNA makes T7 aRNA. Previously labelled Ad-1x/Ad-2 working models and the published Ad-2 discrepancy remain explicitly inferred and are not promoted by this migration.

The RNA paired100 and DNA paired50-or100 HiSeq2500 alternatives are kept without assigning unreviewed index acquisition or exact native primer/read geometry. The source inventory is curator-written. No accepted missing-information claim or complete protocol review is implied.

### Independent component-inheritance correction

The later CEL-Seq library RT now has its own unassigned historical catalyst. ArrayScript/MessageAmp II is positively assigned to the initial cellular RT and is not reused as evidence for the later library RT. Both RT views explicitly leave the RNA template's subsequent physical disposition unassigned; a DNA product does not establish RNA destruction or removal. No new original was investigated for this implementation correction. The independent review otherwise found the mixed inputs, source physical fates, actual ss PCR precursor and vendor/geometry boundaries consistent within the stated source scope.

## Primer geometry in the two mixed aliquots

The DR-seq Methods (PMC4374170 PDF text lines 369–373 and 393–405)
print the P1, P2 and biotin-P3 primers. Both inward P2 footprints
check on the representative Ad-2/Ad-2 genomic molecule. A separate
local view checks the P1 footprint across the inferred spacer and T7
promoter on the Ad-1x-bearing strand. Both aliquots still contain
genome- and transcript-derived material. The full Ad-1x and Ad-2
working sequences remain inferred, and the mismatched P3 first cycles,
historical kit geometry and CEL-Seq finishing primers remain unassigned.


## Delegated RNA adapter ligation

DR-seq explicitly ligates a 3′ Illumina adapter to recovered, unfragmented
aRNA and delegates library preparation to Hashimshony et al. (PMC4374170
PDF text lines 89–91 and 387–390). The CEL-Seq detailed protocol identifies
RA3 and truncated T4 RNA ligase 2 (publisher document mmc4, text lines
303–318). The DR-seq diagram carries its own unfragmented aRNA into this
ligation and marks the reported 3′ attachment on the product. Illumina’s
TruSeq Small RNA oligo reference prints the RA3 base sequence for the
named kit family. The inferred DR-seq view uses that body and marks the
single-strand contact between the aRNA 3′ hydroxyl and RA3 5′ end. Exact
historical terminal modifications and the genomic junction base remain
unassigned.
[Illumina TruSeq Small RNA oligo reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm) The
CEL-Seq fragmentation step belongs to the predecessor's preparation.

## Terminal transcriptome library

The original CEL-Seq detailed protocol names the TruSeq Small RNA
RS-200 kit series. Its RA3 ligation, RTP reverse transcription and
RP1/RPIX amplification sections identify the reagents used here
as the reference for the procedure delegated by Dey et al.
Illumina document 1000000002694 v22 prints the reagent arms and
six-base RPIX index window.

The selected model carries both the Ad-1x barcode end and the Ad-2
sequence observed in the right mate. RTP copies the RA3-ligated
antisense RNA, RP1 binds the RA5-derived interval, and RPIX binds
the complementary RA3 arm of the RP1 daughter. Both opposing PCR
contacts are computed. The graph carries their product through
the two bead cleanups in the cited CEL-Seq protocol as an inferred
finish. The variable index member and study index acquisition
remain unassigned. Read 1 identifies the cell barcode and Read 2
is mapped after Ad-2 trimming. The displayed entry contacts are
inferred from the sequenced arms.

[CEL-Seq, detailed protocol](https://doi.org/10.1016/j.celrep.2012.08.003) · [Illumina TruSeq Small RNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

## Genomic DNA cleanup and Ad-2 depletion

The DNA sequencing Methods distinguish the analytical agarose gel
from P2 column purification and the 80 ng allocation for P3.
After P3 amplification and shearing, a column eluate supplies a
separate Bioanalyzer sizing sample and the streptavidin capture.
The first magnetic supernatant is saved while the bound DNA is
digested on the beads. Both subsequent bead washes are combined
with that supernatant. The recovered pool passes through a final
column before NEBNext Ultra library preparation. The schematic
keeps the digestion reagent and recovery by molecular class open.
[DR-seq Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC4374170/)


The original DNA Methods (PMC4374170 JATS line 76) name NEBNext Ultra
for finishing the purified, depleted fragments. NEB E7370 v9.1_1/23 §1
shows a distinct end preparation before adapter ligation. The graph uses
that operation as a conditional comparator. The later guide does not
establish the historical end geometry, adapter or occupied PCR sites.

The printed biotin-P3 primer now has a checked local 3′ contact on
each strand of the selected P2 duplex. One physical primer species
supplies both contacts. The upstream differences between P3 and the
P2-derived handle remain outside the checked footprint, and the
complete first-cycle extension geometry remains open.

The source-specified cell-specific index amplification consumes
adapter-bearing DNA from the historical NEBNext Ultra kit boundary.
The identity and pairing of the primers and any intervening adapter
treatment or cleanup remain open.


The February 2013 E7370 NEBNext Ultra manual cited by EPO
as XP055156837 is a period candidate. The original paper's DNA
library Methods (PMC4374170 PDF p. 8, lines 420–422) identifies
the NEBNext Ultra kit family and different index primers for each
cell. Its exact manual revision and separately supplied oligo
family are unassigned. The candidate manual's legacy publisher
URL terminates at the vendor's retired error page. Retrieving the
dated original would help establish period-compatible options.
Study-specific evidence is still needed to select the actual oligos.

## Genome library with the historical NEBNext Ultra kit

The study and the original [SKBR3 cell 3 deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1537117) name NEBNext Ultra and a distinct index primer per cell. The February 2015 [vendor procedure](https://doi.org/10.17504/protocols.io.cg5ty5), v1, identifies E7335 and E7500 as compatible multiplex oligo sets. The corresponding [NEB oligo guide](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5) prints the stem-loop adapter, universal primer and indexed primer orders for these options.

In the drawn reference, both dA-tailed genomic ends join a hairpin adapter. USER opens the loops before bead recovery. A first index-primer copy places the index and P7 tail on the daughter. A reciprocal universal-primer copy adds the P5 tail. Final bead recovery preserves the two-ended amplicon. The paired mates have opposing entry sites, and the illustrated i7 is an example of the cell-specific PCR index. The study reports paired 50- or 100-base reads. The exact February 2013 manual, historical stock choice, assigned index and loaded sequencing oligos remain open. No raw reads were sampled while the earlier vendor documentation is inaccessible.

The genomic sequencing branch can still contain cDNA fragments after physical workup. The study maps the mates to a genome with coding sequences masked to exclude reads that cannot be assigned uniquely to genomic DNA in this assay. [Original SKBR3 cell 3 data processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1537117)

## Delegated CEL-Seq library reagents (unresolved-primer round, 20 December 2026)

DR-seq Methods (PMC4374170 JATS line 74) end the transcript branch with "Library preparation
was performed as previously described" (ref. 13, Hashimshony et al. 2012). The detailed
CEL-Seq Protocol (Cell Reports supplement mmc4, T. Hashimshony, 16 July 2012; read in
`sources/cel-seq__10.1016+j.celrep.2012.08.003/j.celrep.2012.08.003_mmc4.pdf.txt`
lines 20–27 and 303–382) specifies:

- 🟢 (delegated) library RT: RTP (Illumina kit) annealed 70 °C 2 min, then SuperScript II
  (Invitrogen 18064-014) in First Strand Buffer/DTT/dNTP, 50 °C 1 h;
- 🟢 (delegated) PCR added directly to the RT reaction: PCR mix PML (Illumina kit), RP1 and
  "a uniquely indexed RNA PCR Primer (RPIX)", 98 °C 30 s, 12 cycles (11–15) of 98/60/72 °C,
  72 °C 10 min.

🟡 The model now names SuperScript II and PML (inferred, delegated scope) instead of
unassigned components, and carries both programmes as condition inputs. 🔴 DR-seq does not
report which RPIX index (TruSeq Small RNA RPI family) was used or whether an index read was
acquired; the six-base index window stays a placeholder with that statement. Because the
CEL-Seq PCR mix is added to the RT tube, the RNA template remains in the reaction carried
into PCR.
