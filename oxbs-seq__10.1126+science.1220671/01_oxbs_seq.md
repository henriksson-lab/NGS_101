# oxBS-seq — oxidative bisulfite sequencing

## Original 2012 mouse ES-cell oxRRBS

The exact corrected Science supplement was recovered from the archived
author-cited publisher URL. The cover identifies the 10 May 2012
correction and includes the restored Tables S1 and S2. Its oxRRBS
Methods specify MspI digestion, Klenow fill and dA tailing, then
ligation of methylated Illumina adapters. Gel selection retains
110–380 bp adapter-ligated DNA. The recovered material is filtered
into water and divided, with a 5 µL portion reserved for the
ordinary BS library. The other portion is denatured and oxidized.
Both aliquots receive the doubled FFPE bisulfite cycle, 18 cycles
of Pfu Turbo Cx PCR, and AMPure recovery.
[Corrected original Science supplement, PDF pp. 3–4](https://web.archive.org/web/20121021075630id_/http://www.sciencemag.org:80/content/suppl/2012/04/25/science.1220671.DC1/Booth-SOM.revision.1.pdf)

The original GAIIx run yields 40-base single-end reads. MspI-derived
CGG and its converted TGG counterpart explain the low-diversity start.
The authors use off-line image reprocessing for the first three bases.
The original cites Krueger et al. around the RRBS method. Its Materials
and Methods describes the processing algorithm but supplies no order
for the methylated adapter or the PCR primers used in Booth's library.
The figure shows the cut and fill boundaries and a compatible local
dA/dT contact. Both inferred PCR-derived outer windows and the shared
Read 1 footprint are traced below. The study-selected full orders remain open.
[Krueger et al. original, Materials and Methods](https://doi.org/10.1371/journal.pone.0016607)

### Historical methylated adapter and Read 1 evidence

The 2012 supplement names methylated Illumina adapters and Illumina
adapter-specific PCR primers without selecting an order number. Meissner
2008 Methods and Supplementary Figure S2 describe the earlier methylated
Illumina/Solexa adapters and EpiTect treatment. The E-MTAB-1042 submitter
protocol P-MTAB-25984 explicitly names Gu 2011 for preparation of both study
libraries. This named link resolves the printed reference-number ambiguity in
the Science supplement's oxRRBS paragraph. Gu distinguishes standard and paired-end
methylated adapter and PCR alternatives. Both use the same local T:A
ligation geometry, 12-base stem and inward Read 1 arm. The capped
2012 reconstruction now carries these shared historical windows through
the retained forked molecule, conversion and PCR and displays the
corresponding inferred Read 1 contact. C positions in the adapter
are 5mC in the comparator; ordinary bases are drawn after PCR copying.
[Meissner 2008 published article](https://link.springer.com/content/pdf/10.1038/nature07107.pdf) ·
[Meissner 2008 publisher supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fnature07107/MediaObjects/41586_2008_BFnature07107_MOESM261_ESM.pdf) ·
[Gu 2011 published protocol, Table 2 and Fig. 4](https://link.springer.com/content/pdf/10.1038/nprot.2010.190.pdf) ·
[E-MTAB-1042 submitter protocols](https://www.ebi.ac.uk/biostudies/files/E-MTAB-1042/E-MTAB-1042.idf.txt)

The Gu table gives these comparator orders 5′→3′, with lower-case
`c` for 5mC, `p` for 5′ phosphate and `x` immediately before the
last base for the phosphorothioate bond. The common adapter top strand
uses the same terminal bond as shown in the figure.

| Historical comparator | Order as printed |
|---|---|
| Shared methylated adapter top | `AcAcTcTTTcccTAcAcGAcGcTcTTccGATcXT` |
| Standard methylated adapter bottom | `pGATcGGAAGAGcTcGTATGccGTcTTcTGcTTG` |
| Paired-end methylated adapter bottom | `pGATcGGAAGAGcGGTTcAGcAGGAATGccGAG` |
| LPX1.1 and PE 1.0 | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCxT` |
| LPX2.1 | `CAAGCAGAAGACGGCATACGAGCTCTTCCGATCxT` |
| PE 2.0 | `CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCxT` |

The two forward PCR orders are identical and include the same 29-base
P5 interval. Four bases overlap the drawn Read 1 arm. The two reverse
PCR orders share 22 bases at their outer ends. The drawing shows the
outermost 21 on the displayed strand because the next base may overlap
the depicted stem in the standard architecture. The stem and that
21-base window are adjacent in the standard model, with 27 intervening
bases in the paired-end model. The two inferred outer windows appear at
PCR and persist through cleanup. Gu’s adapter oligos were custom ordered
from ATDBio. Booth names Illumina stock without identifying its catalog
number or the complete PCR orders.

The legacy Illumina RRBS guide 15021647 Rev. C identifies methylated
adapter kit ME-100-0010 and the PE 1.0/2.0 primers in Paired-End Sample Prep
Kit PE-102-1001/1002. Printed pp. 12 and 18 describe the addition of the
outer flow-cell sequences during PCR. Its two size ranges and reagent
details describe Illumina's own procedure. The original study used a
110–380 bp gel selection and named only the vendor for adapter and
primer stocks. The PDF deposited by UIUC to FAANG was re-exported in 2017
and preserves Illumina's printed Rev. C. It supports the paired-end
candidate chemistry and leaves the study's exact stock assignment open.
[Illumina 15021647 Rev. C, Table 1 and pp. 11–12 and 18](https://api.faang.org/files/protocols/assays/UIUC_SOP_Targeted_Control_Library_Production_Protocol_20170609.pdf)

The E-MTAB-1042 sample table assigns mouse J1 passage 20 RRBS and oxRRBS
to ERR104598 and ERR104599, and passage 14 RRBS and oxRRBS to ERR104600 and
ERR104601. All four report a single 40-base spot. The submitted protocol
reports deferred cluster calling at the first three positions and OLB 1.8
reprocessing. These metadata establish the selected library and read layout.
The exact EpiTect FFPE handbook revision and study primer and adapter orders
remain open. No reads were sampled.
[E-MTAB-1042 sample-to-run table](https://www.ebi.ac.uk/biostudies/files/E-MTAB-1042/E-MTAB-1042.sdrf.txt)
[Corrected original Science supplement, PDF pp. 3–4](https://web.archive.org/web/20121021075630id_/http://www.sciencemag.org:80/content/suppl/2012/04/25/science.1220671.DC1/Booth-SOM.revision.1.pdf)

The sections below describe the separate 2013 sonicated reference and
preserve the earlier source review history. The 2013 TruSeq catalog
number and its sequencing platforms apply to that implementation.

## Sources read

- 🟢 Booth *et al.*, “Quantitative sequencing of 5-methylcytosine and 5-hydroxymethylcytosine at single-base resolution,” *Science* (2012), DOI `10.1126/science.1220671` (defining paper).
- 🟢 Booth *et al.*, “Oxidative bisulfite sequencing of 5-methylcytosine and 5-hydroxymethylcytosine,” *Nature Protocols* (2013), DOI `10.1038/nprot.2013.115` (open author manuscript, PMCID: PMC3919000).

## Molecular interpretation

- 🟢 Genomic DNA is sonicated, supplied with conversion controls and prepared with the Illumina TruSeq DNA kit before conversion.
- 🟢 Potassium perruthenate selectively oxidizes 5hmC to 5fC. Bisulfite then converts unmodified C and 5fC-derived material to U, while 5mC remains protected.
- 🟢 Uracil-tolerant PCR copies original C and 5hmC as T; original 5mC reads as C.
- 🟢 A matched ordinary BS-seq aliquot reads 5mC + 5hmC as C. 5hmC abundance is calculated from the BS-minus-oxBS difference; it is not directly distinguished within one oxBS molecule.

## Final readout

The separately labelled 2013 reference endpoint carries 🟡 inferred TruSeq LT arms:
P5, the TruSeq Read 1 arm and the ligated dT on one side; the insert dA, the TruSeq
Read 2 arm, a 6-base i7 window and the P7 complement on the other. These are the
vendor-printed TruSeq Universal Adapter and single-index adapter strands (Illumina
Adapter Sequences #1000000002694, TruSeq Single Indexes) for kit FC-121-2001, drawn
under the 2026-12-20 standard-chemistry rule. The authors do not report which Set A
index they used, so the i7 window is a whitelist feature. Illumina's TruSeq kit
datasheet 770-2009-039 describes a "universal, methylated adaptor design", so adapter
cytosines are drawn unchanged through bisulfite conversion.

🟡 The PCR after conversion uses PCR Primer Cocktail 15031748 (Step 32). Illumina
does not print the cocktail's oligo orders. Because the cocktail enriches full-length
TruSeq LT products, the model draws inferred outer primers on the P5 and P7 ends,
using the P5[:20] and P7[:21] windows that KAPA prints for its P5/P7 library primers.
Step 35 names MiSeq or HiSeq but prints no read lengths or index-read setting, so no
read layout is assigned. The final construct illustrates genomic PCR signal;
control-derived products remain separately bounded.

## Implementation and recovered control oligos

The schematic's sonication/TruSeq preparation follows the authors' later 2013
detailed protocol. The defining 2012 Science article demonstrates oxRRBS. The
recovered original Science supplement governs the 2012 branch above. The
later implementation carries its own kit and index constraints.

🟢 The recovered 2013 Supplementary Table 2 (original Springer MOESM16, p. 1)
prints seven sequencing-control DNAs plus a digestion control, and the seven
primers Q3, Q6, Q7, Q8, DFP1, DRP1 and post-bisulfite DFP2. These synthesize
or assay control molecules; they are not the selected genomic-library adapter
primers. The table defines `5` as 5-methylcytosine. Its caption places 5mC
through modified primers and 5hmC through 5hmCTP incorporation during PCR.
The caption's literal statement that other “Cs and Gs” are 5hmC is ambiguous
for a displayed single strand; no guanine-conversion rule is inferred from it.
The control modifications need strand-aware reconstruction before a molecular
control model is added.

🟢 **Published caption discrepancy:** 2013 Supplementary Fig. 1b (original
Springer MOESM11, p. 1) describes DNA made by PCR with d5fCTP, then names
5hmC as the substrate in one conversion clause, while the opening and final
clauses describe 5fC. The model follows the main protocol and surrounding
caption, representing 5fC → U; the repeated 5hmC in that clause is an apparent
caption error; its intended wording remains unresolved.

The remaining recovered originals show Sanger conversion controls (Fig. 1),
HPLC confirmation of oxidation (Fig. 2), oxidant solution colors (Fig. 3),
TaqI digestion-control traces (Fig. 4), and a statistical coverage example
(Table 1). They do not replace Supplementary Table 2's control oligo identities
or establish the selected genomic-library PCR pair.

## Bounded curation round 2 (2026-10-16)

Inspected: Original detailed2013 protocol PMC3919000 JATS43,55,265–319, Steps8–19.

Added alkaline denaturation before ice-cooled perruthenate oxidation and corrected post-bisulfite state from T to U before PCR. Public notice records contamination-sensitive preparation and need for parallel nonoxidized BS control. Preserved2012oxRRBS versus2013TruSeq distinction.

Deferred: Defining2012original/SOM; full2013supplements and library primers; parallel BS branch, buffer-exchange/recovery graph stages. This capped pass does not establish a complete source review or publication-wide absence.

## Native graph migration (2026-10-18, batch03)

Inspected three originals: defining Science 2012 `22539555.pdf.txt` pp.934–937,
oxidation discussion and oxRRBS experiment (text 110–145, 470–488); published detailed
2013 PMC3919000 JATS Development 55, Steps 6–22 (255–378) and 32–36 (440–481);
2013 Supplementary Fig. 1b original MOESM11 p.1 caption. Mandatory bundle scraper
returned zero hits; this does not close image-based tables or establish absence.
The original Science SOM `booth-som.revision.1.pdf` remains a named deferred target.

The native graph explicitly selects the later sonicated 2013 reference implementation.
It does not stand in for the original 2012 oxRRBS construction. Step 8 delegates native
TruSeq preparation to a historical kit: this is an explicit unresolved boundary rather
than invented end-repair/dA/Y geometry. Sequencing controls (Step 7) remain separate DNA
molecules, bead cleanup reserves an ordinary BS aliquot (Step 9), digestion control is
added to the oxidation aliquot (Step 10), and water-equilibrated P-6 eluate recovery is
shown before and after alkaline denaturation/oxidation. Both denatured strand populations
feed oxidation. The digestion control persists through the oxidized/converted states;
control-derived amplification/QC fates remain separately unresolved, not discarded.

🟢 Both aliquots receive modified EpiTect FFPE bisulfite conversion (Steps 20–22).
For oxBS, original C and 5fC become U before PCR while 5mC is retained. For ordinary BS,
5hmC forms the stable methyl-sulfonate adduct described in Development 55; it does not
remain physically unchanged or become U. PCR then reports that adduct as C. The model
uses actual converted-strand scenes for native TruSeq primer-cocktail/PfuTurbo Cx PCR
(2 µl input in 50 µl, 12–15 cycles), followed by AMPure recovery (Steps 32–34).
No canonical genomic adapter/PCR primer or index width is inferred from kit compatibility.
The published Supplementary Fig.1b caption discrepancy remains visible publicly.

Deferred: original Science SOM and RRBS construction; exact historical TruSeq strands,
indices, native primer sites and acquired read layout; strand-specific control reconstruction
and Step 23–31 digestion QC. The prior recovered control-table history is preserved,
but that table was not re-read in this capped pass. No absence claim is accepted.

## Sequence review follow-up

Step 7 now shows the actual Q38 2:2 sequencing-control duplex as one example. Its 100-nt base sequence and Q3/Q8 primer orders were checked against the rendered 2013 Supplementary Table 2, MOESM16 p. 1. Both primer sites match the printed strand or its reverse complement. Each primer's `5` positions specify its 5mC sites. Step 1 supplies 5hmCTP as the only cytosine nucleotide, which assigns the copied cytosines as 5hmC on each newly synthesized strand outside its own primer. The display makes no G modification assignment. The spike-in view represents the prepared control before library adaptation, oxidation, or bisulfite conversion.

The 2013 reagent list identifies TruSeq DNA kit FC-121-2001. Illumina 15026486 Rev. C, Table 8, identifies it as TruSeq DNA LT Set A. The guide's Low Sample sections on end repair, A-tailing, ligation and enrichment describe blunt repair, complementary A/T ends and PCR Primer Cocktail 15031748. The author protocol replaces the final kit bead cleanup and defines a separate PfuTurbo Cx amplification after bisulfite. The selected index member, complete genomic adapter strands, and cocktail oligo orders remain open. The 2013 control and kit apply to the separately described sonicated reference. [2013 protocol](https://doi.org/10.1038/nprot.2013.115) · [Illumina TruSeq guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/TruSeq_DNA_SamplePrep_Guide_15026486_C.pdf)

### EpiTect column workup before library PCR

Steps 20–22 of the 2013 reference name the EpiTect FFPE procedure.
The period QIAGEN EpiTect handbook (09/2009, printed pp. 28–30)
specifies membrane binding, washing, on-membrane desulfonation and
elution. The matched BS and oxBS traces now show those operations
before amplification. The diagram shows uracil after desulfonation
and preserves the distinct 5hmC-derived product in the ordinary BS
branch. The study’s exact handbook revision is unspecified. The 2012 oxRRBS workflow remains separate.
[QIAGEN EpiTect Bisulfite Handbook](https://abcdocz.com/doc/261396/sample-andamp%3B-assay-technologies-epitect-bisulfite-handbook)


## Converted DNA allocated to PCR

Step 32 of the 2013 detailed protocol specifies a 2 µl contribution
from each converted DNA eluate per 50 µl PCR. The graph now allocates
those contributions separately from the retained eluates and identifies
the two primer roles in the same TruSeq cocktail. The printed PCR
recipe also specifies Pfu buffer, water, dNTPs and polymerase. The
historical primer orders and division of remaining eluates among QC
or other reactions stay unresolved.

### Final library QC for the 2013 reference workflow

The separately labelled 2013 TruSeq reference now carries the same
inferred adapter-terminal dT and insert-terminal dA through oxidation,
bisulfite workup and the two genomic PCR outcomes. Complete historical
adapter orders and the positions of native PCR contacts remain open.

Booth et al., Nature Protocols 2013, step 35, describes concentration measurement by qPCR or Qubit, size measurement by TapeStation or Bioanalyzer, and subsequent MiSeq or HiSeq sequencing. Both reference routes now allocate analytical material separately from the retained sequencing stock. This source applies to the 2013 whole-genome reference and leaves the 2012 oxRRBS instrument geometry outside this step. [Nature Protocols, step 35](https://pmc.ncbi.nlm.nih.gov/articles/PMC3919000/)

### Original 2012 EpiTect workup on both RRBS aliquots

The corrected Science supplement applies the EpiTect FFPE method to both
RRBS aliquots and runs the thermal program twice. The original molecule
is an adapter-ligated mouse ES-cell restriction fragment. The handbook's
FFPE label identifies the conversion procedure used for that substrate.
The period September 2009 handbook (kit 59104, printed pp. 26–31, Table 7)
and the separately verified May 2020 handbook (HB-0243-003, pp. 29–34)
both describe membrane binding and washing, Buffer BD desulfonation,
then washing and elution. The 2012 graph now shows those steps as an
inferred implementation of the cited workup. Its displayed U is a
sulfonated intermediate before the membrane step and deoxyuridine in the
recovered template before PCR. The exact study handbook revision remains
unspecified. [Corrected Booth 2012 supplement, oxRRBS Methods](https://web.archive.org/web/20121021075630id_/http://www.sciencemag.org:80/content/suppl/2012/04/25/science.1220671.DC1/Booth-SOM.revision.1.pdf) ·
[September 2009 handbook indexed copy](https://abcdocz.com/doc/261396/sample-andamp%3B-assay-technologies-epitect-bisulfite-handbook) ·
[May 2020 QIAGEN handbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs12957-023-03189-1/MediaObjects/12957_2023_3189_MOESM3_ESM.pdf)

The original stock and full PCR primer orders remain open. Both inferred
outer windows follow from the historical primer sets described above.
