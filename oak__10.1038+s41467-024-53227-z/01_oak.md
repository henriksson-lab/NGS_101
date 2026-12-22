# OAK — research notes

## Sources read

- 🟢 Wu et al. 2024, DOI `10.1038/s41467-024-53227-z`, PMC article, “OAK scRNA-Seq” and “OAK paired snRNA-Seq and snATAC-Seq” Methods. The [2024 bioRxiv v1 preprint](https://doi.org/10.1101/2024.01.23.576918) prints the same example RNA primers. The original extended-data figures, Supplementary Fig. 1, reporting summary, peer-review file and figure source-data workbook were checked separately in the source-review checklist.
- 🟢 The original 10x [CG000183 Rev A 3′ v3 guide](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000183_ChromiumSingleCell3__v3_UG_Rev-A.pdf) prints the 16-base bead barcode, **12-base UMI** and poly(dT) architecture. The later [CG000338 Rev F Multiome guide](https://cdn.10xgenomics.com/image/upload/v1666737555/support-documents/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevF.pdf) prints separate RNA and ATAC bead structures and final-library shells. The exact guide revisions used in OAK have not been established.

## Construct path

🟢 OAK stands for overloading and unpacking. In the RNA-only route, fixed cells enter overloaded Chromium droplets before reverse transcription. In the paired Multiome route, fixed nuclei undergo **bulk Tn5 transposition before GEM loading**; subsequent GEM reactions barcode RNA and tagged chromatin. The emulsion is broken without destroying the fixed carriers; cells or nuclei are mixed and redistributed into aliquots, where PCR introduces an aliquot-specific second index. The two identifiers together resolve cells that shared a droplet. The prior graph placed Tn5 after GEM RT; that was a repository modeling error, now corrected.

## Published RNA-library oligos

🟢 The defining paper's “OAK scRNA-Seq” Methods print the TSO recognition primer `AAGCAGTGGTATCAACGCAGAGT` and an example aliquot-index primer `AATGATACGGCGACCACCGAGATCTACACAACGTGATACACTCTTTCCCTACACGACGCTCTTCCGATCT` (the eight-base example i5 index is `AACGTGAT`). Subsequent library PCR uses a partial P5 primer `AATGATACGGCGACCACCGAGA` and an example i7 primer `CAAGCAGAAGACGGCATACGAGATCGCATGTTACGTGACTGGAGTTCAGACGTGT`. The JATS XML underlines the **10-base** example i7 index `CGCATGTTAC` (round 14 correction: an earlier note truncated it to eight bases), consistent with the 10 acquired i7 cycles. These are published RNA-route reagents, so a blanket claim that the aliquot primers are unavailable is incorrect.

🟢 The original 10x guides print generic 3′ v3 and Multiome bead and final-library structures. 🟡 The RNA-only page component uses the3′v3 guide's16basebarcode and12baseUMI; unverifiedMultiome widths/assembly remain unassigned. The page and shows the published OAK RNA runs as 28/10/8/90 cycles and ATAC runs as 50/8/24/49 cycles (R1/i7/i5/R2). The RNA-only and paired Multiome branches have separate graph paths. 🔴 The exact OAK-era 10x kit guide revisions and complete branch-specific PCR primer families remain unverified; no missing-information conclusion is accepted from the source bundle alone.

## Library-preparation steps (round 2026-10-17-breadth-first-14)

🟢 PMC11499997 JATS Methods (`.xml.txt` lines 185–205): RNA-only cells are reverse transcribed in droplets at 53 °C for 45 min, recovered with 125 µL recovery agent, washed twice in 3X SSC at 650 g, aliquoted (about 4,000 cells per aliquot) and frozen at −80 °C. Aliquots are heated to 80 °C for 5 min and first-strand cDNA is purified with Dynabeads Silane Viral NA (35 µL elution) before cDNA PCR with the TSO recognition and aliquot-index primers. Fragmentation, end repair/A-tailing and adapter ligation follow the standard Chromium protocol (3′ Library Kit v3 PN-1000095), then library PCR uses partial P5 plus the i7 index primer.

🟢 Multiome: 0.3% formaldehyde-fixed nuclei; 15 µL TDE1 (3 µL) / ATAC Buffer B (7 µL) reactions of 12,000 nuclei at 37 °C for 1 h; pooled and loaded on one channel; GEM barcoding and quenching by the standard Multiome protocol; same recovery/aliquoting. After the 80 °C release and silane purification, both modalities are pre-amplified for 10 cycles with 4 µL 10x pre-amp primers (PN 20002714) in NEBNext High-Fidelity 2X Master Mix, cleaned with 1.6X SPRI (40 µL EB). 10 µL goes to an ATAC PCR with 0.6 µL 100 µM partial P5 and 2.5 µL 10 µM 10x Sample Index N (PN 1000212): 98 °C 30 s, n × (98 °C 10 s, 67 °C 30 s, 72 °C 20 s), 72 °C 2 min, followed by double-sided size selection. The RNA library is made as in OAK scRNA-Seq. ATAC sub-libraries carry the aliquot identity in i7.

🟡 The graph now models the silane cleanups, actual sourceRNA-onlyss andmixedMultiome PCRsubstrates with fullnative first-cycle geometry unassigned, a warned vendor library-construction boundary, the source10cycle pre-amplification (mixspecies/nativegeometry unassigned), SPRI, the 10 µL ATAC split, ATAC index PCR and size selection, and declared read lengths. 🔴 Remaining open: the 10x pre-amp primer and Sample Index N sequences, the OAK-era Multiome bead/library-kit revision, and the standard-protocol fragmentation/ligation intermediates.

## Native graph migration — 2026-10-18 batch03

Two originals were inspected: the published2024 Methods and the already cited originalCG000183RevA Appendix54. The vendor reread is restricted to the3′v3 RNA-only bead/RT component: partialR1,16ntbarcode,12ntUMI,T30. These positive component facts remain in RNA-only native/end states and are not transferred to an unverifiedOAK-eraMultiome bead. MethanolRNA-only and formaldehydeMultiome fixation retain separate sourceconditions. Carrier RNA/chromatin/cDNA are independent molecular rows throughout localGEMrecovery/counting/aliquoting/frozenstorage/release. CommercialMultiome preamp uses two unassigned primer-binding roles from the namedmix, not one invented primer species. The source10µlATAC aliquot andRNApreparation aliquot both retain mixed cDNA/ATAC. Subsequent amplification compatibility does not establish modality purification. ActualssRNA or mixedpreamp precursors feed cDNA/ATACPCR; expectedfinalduplexes never supply those substrates. Source8ntaliquoti5/10ntlibraryi7 exampleprimers and positive28/10/8/90RNA plus50/8/24/49ATAC runscycles remain explicit. Full historicalMate/index/ATACpriming geometry and source-delegatedfragmentation/ligation/recovery remain bounded.

Curator-written local review targets identify the source/implementation scope; targets are not derived from graph contents. This capped pass does not establish publication-wide absence or complete missing-information review.

### Implementation review corrections

Implementation correction retains the installed source aliquot i5, P5 and full R1 primer arm in the cDNA-PCR product, with a distinct carried DNA population and bounded complementary-strand geometry. RNA-only Read1 explicitly retains the original3′v3 N16/N12 scope; Multiome native widths remain unassigned. These corrections reference the original source pass above; no additional originals were read.

## Representative RNA-only aliquot PCR

Published Methods (PMC11499997, JATS line 190) print the TSO recognition
primer and the example aliquot-index primer. The original CG000183 Rev A
Appendix p. 54 supplies the 3′ v3 bead handle. In the corresponding
representative RNA-only cDNA, the TSO primer pairs with the inferred copied
TSO site, and the aliquot primer pairs with the newly copied bead handle.
The resulting duplex has two checked inward sites. The precise
template-switch junction, whole native PCR population, historical Multiome
geometry and later library preparation remain open.


## Multiome pre-amplification primer stock

The archived PMC PDF and JATS Methods print PN 20002714 for the 4 µL pre-amplification primer addition. The publisher PDF p. 9 currently prints PN 2000207 for that step. The same Methods use PN 2000207 for Nuclei Buffer earlier in the workflow. The delegated 10x CG000338 Rev A guide names PN 2000207 as Nuclei Buffer and names PN 2000271 as Pre-Amp Primers in step 4. The component table also lists a separate PN 2000274 Pre-Amp Mix in one kit size. These sources identify different catalog entries and leave the tube used in the study unverified.

The mixed RNA-derived cDNA and ATAC fragments still enter a single 10-cycle pre-amplification. The graph derives both primer roles from one commercial mix addition. The oligo species, their input contacts, and subsequent modality-specific geometries remain open. No reads were sampled. [Archived Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11499997/) · [Publisher PDF p. 9](https://www.nature.com/articles/s41467-024-53227-z.pdf#page=9)

## Retinal aliquot 1 read files

The matched OAK RNA and ATAC libraries both list NovaSeq 6000. The RNA
deposit has 28- and 90-base files. The ATAC deposit has fixed 50-, 24- and
50-base files named FASTQ R1, R2 and R3. The 24-base stream matches the
reported i5 droplet-barcode read, and FASTQ R3 is the second genomic
mate. The Methods specify 49 cycles for that genomic mate. The archive
reports 50 bases. The reason for the difference and the full physical
primer sites remain open.
[RNA archive](https://www.ncbi.nlm.nih.gov/sra/SRR30903004) · [ATAC archive](https://www.ncbi.nlm.nih.gov/sra/SRR30902999)

The selected ATAC library comes from a mixed preamplified aliquot. The
ATAC PCR diagram keeps possible cDNA carryover separate from the indexed
ATAC duplex. Its recovery after size selection is unassigned.

## GEX fragment-end preparation

The published RNA-only Methods delegate sub-library construction
to the Chromium 3′ v3 kit and specify a local partial P5 and i7
primer substitution at library PCR. CG000183 Rev A steps 3.1–3.3
place fragmentation, repair and A-tailing before adaptor
ligation. The model now shows this preparative reaction with
a representative paired cDNA fragment bearing opposite 3′ dA
overhangs. The kit revision, actual fragment boundaries and
adaptor-ligated molecules remain open. No reads were sampled.

The same kit guide (steps 3.3–3.4 and Appendix p. 54) shows the
reference PN 2000094 adapter’s 3′ dT, its ligation to the cDNA
dA end, and post-ligation SPRIselect cleanup. The RNA-only
schematic now depicts this local reference junction and carries
the recovered preparation into the paper’s modified library PCR.
The guide prints the adapter strand ending in …TCA and its
ligation-product strand ending in …TCAC. Both drawings show
the same ligating end. The adapter view uses the printed stock
sequence, and the product view ends at the local junction region.
The native OAK distal end and first-cycle PCR geometry remain open.

The published Multiome RNA methods delegate cDNA amplification and library
construction to the OAK scRNA-seq route (PMC11499997 JATS line 200).
The RNA-only methods name Chromium 3′ Library Kit v3 (line 191).
Both GEX branches therefore show the conditional CG000183 Rev A
fragmentation and end preparation, ligation junction, and post-ligation
cleanup. The representative local junction leaves the complete historical
Multiome precursor and the adapter’s distal geometry unresolved.

The visible RNA-only aliquot PCR starts with the actual recovered input. Both calculated primer contacts remain together in the conditional detail view on a duplex derived by two modeled first copies.

The RNA-only fragment follows a barcode-retaining example from the
indexed cDNA through end preparation and the adapter junction. The
published RNA-only Methods (JATS lines 190–191) give the P5, aliquot i5 and
Read 1 arm. The named v3 reference (CG000183 Rev A Appendix p. 54)
constrains the 16-base droplet barcode, 12-base UMI and poly(dT)-derived
tract on that molecule. The final reference library retains the
poly(dT)-derived tract. The Multiome RNA fragment carries the installed P5,
aliquot i5, Read 1 arm and identifiers through the same conditioning and
ligation steps. Its GEM cDNA shows the compatible Rev A Multiome bead handle.
The precise historical bead revision and Multiome RNA identifier widths stay open.

## Multiome ATAC library and sequencing contacts

The published paired-retina method names the Single Index Kit N, PN 1000212.
The compatible 10x CG000338 Rev A workflow (steps 8–9 and Appendix p. 80)
supports a strand running from P5 through the 16-base droplet barcode, the
eight-base `CGCGTCTG` spacer and the Read 1 arm into the transposed insert.
The opposite flank carries the Read 2 arm complement, the eight-base Sample
Index N window and the P7 complement. The diagram marks this full candidate
as inferred from the named kit. The sample well and exact stock revision
remain open. [10x CG000338 Rev A](https://assets.ctfassets.net/an68im79xiti/5tnYerYC4FdDwYK0hlcfWj/cc46120ef02327249b5c42f24f44d699/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevA.pdf)

The route carries the inferred bead interval through GEM barcoding and mixed
preamplification, then shows the compatible endpoint after the study's ATAC
index PCR and double-sided selection. It keeps possible cDNA carryover separate.
Read 1 and Read 2 approach opposite insert ends. The 24-cycle i5 acquisition
in the reverse-complement workflow starts with `CAGACGCG`, then reads the 16-base
droplet barcode. i7 reads the eight-base sample index. The Methods report 49
cycles for Read 2 and the deposited `SRR30902999` mate has 50 bases. The route
retains both records. No archived reads were sampled.

## Round 2026-12-20 prose review (unresolved-primers queue)

- 🟡 Multiome RNA identifiers are now drawn as a 16-base droplet barcode and 12-base
  UMI, inferred from the CG000338 Rev A Multiome guide (p. 17: GEX gel-bead oligo with
  TruSeq Read 1, 16 nt 10x Barcode, 12 nt UMI, 30 nt poly(dT)) and consistent with the
  28-cycle RNA Read 1 that OAK uses for both RNA routes.
- 🟡 Both RNA library endpoints now carry the cDNA 3′ dA and the 5′ `GATCGGAAGAGC` of
  the CG000183 Rev A PN 2000094 Read 2 adapter strand (Appendix p. 54) between the cDNA
  and the region bound by the published i7 primer, instead of an "unresolved adapter
  interval".
- 🟡 cDNA and library PCR polymerase inputs are named as the 10x Amp Mix of the standard
  Chromium 3′ v3 protocol (CG000183 Rev A, cDNA amplification and Sample Index PCR),
  which the Methods delegate to; OAK does not report the cycle numbers.
- 🔴 10x does not print the sequences of the Multiome Pre-Amp Primers (Rev A lists
  PN 2000271; the OAK article copies print PN 20002714 and PN 2000207), so the
  preamplification contacts stay undrawn, with that reason stated on the page.
  The guide does not print complete Sample Index N oligos and the Methods do not name
  the well used.
- Visible labels that had been written without spaces or with conditions were rewritten;
  fixation, Tn5, RT and preamplification settings are now condition inputs.
