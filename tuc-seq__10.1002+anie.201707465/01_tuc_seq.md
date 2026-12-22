# TUC-seq — original source boundary

[The original Riml 2017 publication](https://doi.org/10.1002/anie.201707465) describes osmium-mediated transformation of 4-thiouridine into **native cytidine**. This is distinct from the substituted cytidine analogue C* produced by TimeLapse chemistry; the two reactions do not share a molecular-product declaration merely because both yield apparent U-to-C sequence changes.

## Sources read

- 🟢 **Supporting Information** of the defining article, `anie201707465-sup-0001-misc_information.pdf`
  (hand-downloaded from Wiley on the institutional network; internal name
  `anie_201707465_sm_miscellaneous_information.pdf`; printed title "Osmium-Mediated
  Transformation of 4-Thiouridine to Cytidine as Key To Study RNA Dynamics by Sequencing",
  Riml, Amort, Rieder, Gasser, Lusser, Micura — matches PubMed 28817234). Text twin lines:
  metabolic labelling 674–680, RNA isolation 681–684, "4sU-to-C conversion. See
  Experimental Section in the main text" 694, tRNA-Val RT/cloning 703–714, amplicon
  sequencing 716–724, data analysis 726–748, Supporting Fig. 1 legend 801–810, Supporting
  Table 4 27434–27490. Supporting Tables 1–3 are mutation-frequency data.
- 🟢 PubMed abstract (`pubmed_28817234_abstract.txt`).
- 🟢 The **main article** (Angew. Chem. Int. Ed. 2017, 56, 13479–13483), International
  Edition version of record, `anie.201707465_international_edition_vor.pdf` (recovered
  2026-12-20, request #177). Read in full; HEK293 amplicon paragraph at text lines 195–213,
  Experimental Section at lines 346–369. The Experimental Section covers only the 4sU-to-C
  conversion and its cleanup and ends "see the Supporting Information for all other
  methods". It prints no barcode, adapter, provider kit, index, read layout or read
  deposit accession.
- 🟢 [Patent application US20200048700A1](https://patents.google.com/patent/US20200048700A1/en),
  Example 1 ¶0126–0130 and Table 1, independently describes the same HEK293 amplicon
  experiment. The reporter and labelling, all seven target primer pairs, GATC HiSeq
  service, software versions and 146-base call window match the 2017 Supplement.
  The application was published in 2020 and corroborates the cellular conversion and
  cleanup used in the diagram.

## What the SI establishes

- 🟢 HEK293 cells (293-HA-StrepIII-eGFP, Dox-inducible eGFP), 5 × 10^5 per well, labelled
  with 0.05 or 0.1 mM 4sU for 1 h; doxycycline (1 µg/ml) added after 30 min.
- 🟢 Total RNA: TRIzol, DNase I (NEB), phenol–chloroform, 0.3 M NaAc precipitation.
- 🟢 Conversion of total RNA (main article, Experimental Section): 10 µg RNA in 20 µL water,
  4 µL 2 M NH4Cl (pH 8.88 with ammonium hydroxide) and 20 µL freshly diluted 1 mM OsO4,
  giving 0.45 mM OsO4 and 180 mM NH4Cl in 44 µL; 3 h at room temperature for HEK293 RNA.
  The mixture then goes through a Vivaspin 500 concentrator (MWCO 3000, PES) with four
  500 µL water washes, and the concentrate is lyophilized or used directly. This now
  sources the drawn cleanup directly; the patent example only corroborates it.
- 🟢 Conversion: synthetic 17-nt and 42-nt 4sU RNAs "treated with OsO4 (450 µM) in
  ammonium chloride buffer (180 mM)" (Supporting Fig. 1 legend); cellular RNA "treated with
  OsO4 as described above for 3 h at room temperature" (amplicon section).
  The matching example in US20200048700A1 specifies 450 µM OsO4 and 180 mM NH4Cl
  from buffer adjusted to pH 8.88, followed by centrifugal concentration through
  a 3 kDa Vivaspin 500 membrane and four water washes. The retained concentrate
  can go directly into the next step or be lyophilized. The 2017 SI confirms
  purification before first-strand synthesis. The selected RNA handling after
  concentration remains open. ¶0129 selects the 3-hour room-temperature treatment
  for the amplicon samples. [Matched patent example, paragraphs 0127 and 0129](https://patentimages.storage.googleapis.com/22/eb/e3/64798d6ec71540/US20200048700A1.pdf)
- 🟢 Amplicon route: purification, GoScript RT (Promega) with random hexamers,
  amplification of selected targets "with specific primers containing barcode overhangs
  using standard PCR conditions", 2% agarose gel, gel purification, equimolar pooling;
  "Library preparation from the amplicon pool and sequencing using the Illumina HighSeq
  platform was performed by GATC Biotech". Reads demultiplexed by sample-specific forward
  and reverse barcodes (flexbar); U-to-C positions called within 146 bases of amplicon ends.
- 🟢 Supporting Table 4 "Amplicon Sequencing" prints 5′→3′ gene-specific cores for CcnA2,
  CcnB1, CcnD1, CcnE1, p21/Cdkn1A, eGFP and PCNA (forward and reverse; shown on the page
  from the model). The barcode overhangs are not printed 🔴 (not confirmed absent).
- 🟢 **Published cross-reference discrepancy**: the amplicon section says the primers
  "are listed in Supporting Table S1", but Supporting Table 1 is "T-to-C mutation
  frequencies in amplicon sequences" and the primers are in Supporting Table 4. The model
  uses Table 4; shown on the page.
- 🟢 tRNA-Val branch: GoScript RT with a tRNA-Val primer, a stem-loop primer annealed to
  the cDNA 5′ end (65 °C 5 min, 25 °C 10 min), Taq second strand, PCR with stem-loop and
  3′-end primers (Table 4), pGEM-T cloning and sequencing of 40 clones. A non-NGS endpoint,
  not drawn.

Model changes (2026-10-17): the RNA-handling magic step became a sourced TRIzol/DNase
extraction; conversion now carries the SI conditions (partial, with the unassigned parts
named); GoScript random-hexamer RT, barcoded gene-specific PCR (Table 4 cores, overhangs as
role tokens, primer landing unavailable), gel purification/equimolar pooling with
gel-excluded waste were added; the GATC Biotech library preparation remains one warned
boundary. The earlier statement that the SI routes return HTTP 403 is superseded by the
hand download.

The local model distinguishes RNA carrying a pulse-incorporated label from RNA without a pulse-installed label. This classifies incorporation, not the age of every base or the entire molecule. A representative converted site is native C; a possible unconverted labelled class remains explicit, without claiming conversion yields or a physical separation.

## Final library ends (2026-12-20)

- 🟡 The drawn provider library carries the Illumina P5 sequence
  (`{{= illumina.P5 }}`) at its 5′ end and the P7 complement
  (`{{= illumina.P7_RC }}`) at its 3′ end, from `lib/illumina.py`. This is an inference
  from the SI statement that GATC Biotech prepared the library and sequenced it on the
  Illumina HiSeq platform: any library clustered on a HiSeq flow cell carries these ends,
  and TruSeq- and Nextera-type libraries share them. The GATC kit is not named.
- 🟡 2026-12-20: the adapter interior is now drawn as a standard TruSeq-type ligation
  adapter: the TruSeq Read 1 site after P5 and the TruSeq Read 2 site, i7 index position
  and P7 on the other end (`lib/illumina.py`), marked inferred. The SI reports that GATC
  prepared the library from the gel-purified amplicon pool and that reads were split by
  both the forward and the reverse amplicon barcode. Splitting by both barcodes needs intact
  amplicon ends, which fits adapter ligation and argues against tagmentation. The later
  Eurofins/GATC guide also offers an adaptor-ligation service for submitted amplicons. GATC
  does not name its kit.
- 🔴 Still open (not confirmed absent): the GATC kit, its i7 index bases (and whether a
  dual-index adapter added an i5), the amplicon orientation relative to
  P5, the 5′ barcode overhang bases and the HiSeq run lengths. The article and SI cite no
  read deposit, so no public reads could be checked.
- The Table S1 / Table 4 cross-reference error is declared as a `SourceDiscrepancy` in the
  graph and appears in `catalogue/published_discrepancies.md`.

## Earlier source-route history

The actual Micura institutional publication entry links the original Wiley abstract and a named 2018 commentary, without an author PDF. In round 21 the NCBI E-utilities abstract (PMID 28817234) was read. The earlier model took the "osmium tetroxide in ammonium chloride buffer" pairing from the same authors' TUC-seq DUAL main text (PMC7186826 line 140); the original SI now states it directly (Supporting Fig. 1), so DUAL is no longer the source for that reagent.

## Later positive comparisons

The same authors' [TUC-seq DUAL publication](https://doi.org/10.1002/anie.201916272) and its original supplement describe a later implementation. Supplement section 1.12 explicitly uses OsO4-hydrazine-treated RNA, GoScript with random hexamers, gene-specific PCR with barcode overhangs, gel purification and pooled amplicons sent to Eurofins for paired-end 150 sequencing. Supporting Table 2 prints target-specific primer cores without the barcodes. The fluorescent tRNA primer belongs to a different primer-extension experiment. These are positive later facts, not a reconstruction of the original 2017 library.

The [later detailed TUC-seq chapter](https://doi.org/10.1007/978-1-4939-9822-7_10)
§3.4 recommends six-base 5′ sample barcodes and paired 150-base sequencing for its
amplicon workflow. §3.5 describes separate Lexogen whole-transcriptome library
preparation. Actual 2017 barcode lengths and HiSeq cycle counts remain open.
The [2024 correction](https://doi.org/10.1007/978-1-4939-9822-7_27) corrects the
author name Jeffrey M. Bhasin.

## Remaining source gate

The International Edition original main article remains gated at its DOI, download
queue item #177. The exact 2017 barcode overhang sequences, provider library
adapters, end processing, indices, and sequencing-primer entry remain open.
The study's original procedural-source review must be completed before analyzing
any matching public reads. The review records no confirmed absence.


## Earlier eGFP illustration

The amplicon method and Supporting Table 4 place the published eGFP primer cores
at either end of the PCR product, just inside the barcode overhangs. Tables 1
and 2 give reference bases C, T and A at eGFP amplicon positions 26–28 and report
the T-to-C call at position 27. Combining the reference flanks with that call
gives an inferred sense-equivalent DNA window `5′-CCA-3′`. The earlier schematic traced
its middle base from pulse-incorporated 4sU to native RNA C, complementary
first-strand cDNA G (`5′-TGG-3′`) and sense-equivalent PCR DNA C.
The inference represents one converted site with reference flanks. Its underlying
read haplotype, remaining insert sequence and exact first-strand primer landing
sites remain open.

## Outsourced amplicon library handoff

The defining Supporting Information’s HEK293 amplicon sequencing section places the amplicon pool before outsourced preparation and Illumina sequencing at GATC Biotech. The checked section leaves the provider’s kit, adapters, and end processing unassigned. The diagram distinguishes the pool handed to the provider from the library entering acquisition.


## Selected endogenous CCNA2 amplicon

The original Supporting Table 4 prints CCNA2 forward and reverse primer
cores. They align uniquely and in opposite orientations to human CCNA2
RefSeq NM_001237.5 positions 1072–1529, inclusive. The reference-derived
amplicon is 458 bases before the forward and reverse sample barcodes.
All 160 distinct CCNA2 reference base-and-position pairs printed in the
original mutation tables agree with that interval at the stated positions.
The reference supplies a representative sequence for the modeled class.
The observed sample's complete haplotype and the original RT landing
position remain unassigned.

Supporting Table 1 reports a T-to-C call at CCNA2 amplicon position 93
in labelled and treated samples. The reference window at positions 92–94
is `CTT`. The current illustration follows one recoded RNA class with
`CCU`, its complementary first-strand DNA window `AGG`, and the
sense-equivalent PCR window `CCT`. The model places the forward core on
the actual modeled first-strand cDNA and verifies the reverse contact on
the complementary PCR daughter. The primer cores carry unknown 5′ sample
barcodes at both ends of the amplicon. The original analysis scores
positions within 146 bases of an amplicon end and uses base quality Q30
or higher. The filter concerns conversion calls on aligned reads. It
leaves the HiSeq cycle lengths and molecular read boundaries unassigned.
[2017 Supporting Information](https://onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1002%2Fanie.201707465&file=anie201707465-sup-0001-misc_information.pdf) · [RefSeq NM_001237.5](https://www.ncbi.nlm.nih.gov/nuccore/NM_001237.5)

The open route follows this amplicon through size selection, pooling,
and the documented GATC Biotech handoff. The provider preparation
connects the submitted pool to the HiSeq library. Its chemistry,
outer adapter orders and sequencing-primer entry remain open. The
readout displays the supported region with unresolved termini.
The Wiley International Edition PDF returned browser-verification HTML.
OpenAIRE and the Medical University author-group record supplied citation
links. The Internet Archive availability service reported no capture for
the DOI or Wiley's full, PDF, and ePDF routes in this search. The original
International Edition main Experimental Section remains in request #177.
No matching public reads were analyzed while that procedural source
remains inaccessible.
[Original International Edition PDF](https://onlinelibrary.wiley.com/doi/pdf/10.1002/anie.201707465)

The open diagram carries two 12-base reference windows immediately inside
the CCNA2 primer cores from first-strand synthesis into the HiSeq library.
These windows delimit the represented gene-specific insert beside its
primer cores. The sample barcode sequences, adapter joins and occupied
sequencing contacts remain open. The C at position 93 on the depicted
converted RNA is the result of recoding. The reference has U at that
position. [RefSeq NM_001237.5](https://www.ncbi.nlm.nih.gov/nuccore/NM_001237.5)

The open route shows converted RNA recovery before first-strand synthesis,
the recovery of the gel-selected amplicon before equimolar pooling, and
the prepared library entering HiSeq. After sequencing, the study used
Flexbar 2.5 to split multiplexed reads by the two sample-specific
barcodes already carried on the submitted amplicon. The sequencing
positions, acquisition cycles and any additional provider index remain
unassigned.

The [October 2017 GATC website capture](https://web.archive.org/web/20171017173701id_/https://www.gatc-biotech.com/en/index.html)
lists amplicon sequencing among the provider's services. The linked
amplicon and NGSelect pages have no archived capture in the checked
index. The [November 2020 successor guide](https://eurofinsgenomics.co.in/media/1610532/k-1103_samplepreparationandshippingguidelines.pdf)
distinguishes a ligation service for submitted amplicons (p. 4) and a
second-PCR service using customer amplicons with universal overhangs
(p. 12). The 2017 Supporting Information identifies the pooled input and
provider. The exact service order and its finish remain unassigned.

The [2019 Eurofins NGSelect ready-to-load form](https://eurofinsgenomics.eu/media/1610535/k-1248-ngselect-sequencing_ready-to-load-libraries.pdf)
(K-1248 v4.0, p. 1, §§4–5) supplies a separate comparison. That form asks how
to sequence and sort a customer-prepared library, with choices for primer
compatibility, inline tags and Illumina index reads. The 2017 study sent an
amplicon pool for library preparation. The later form cannot assign that
study’s adapters, barcode register or instrument run.
