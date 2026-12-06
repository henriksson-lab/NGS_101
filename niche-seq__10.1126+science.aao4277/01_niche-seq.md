# NICHE-seq — naive lymph-node niche selection

Medaglia et al., *Spatial reconstruction of immune niches by combining photoactivatable reporters and scRNA-seq*, [DOI10.1126/science.aao4277](https://doi.org/10.1126/science.aao4277).

## Inspected source and boundary

🟢 This capped pass inspected the associated author manuscript PMC7234837/EMS86422: identity, main47/49/51, references7/17 and supplement identities. Its header explicitly identifies a Funders Author Manuscript. It is not asserted fully equivalent to the final published Methods. The mandatory scraper ran after conversion of this original; no oligo hits supply any sequencing-adapter evidence. Zero hits are not an absence audit.

🟢 NICHE-seq combines protein-reporter photoactivation, two-photon microscopy, physical cell isolation and MARS-seq. The changed physical preparation boundary is recovery of cells from an optically selected tissue niche before library preparation. It is distinct from activating an oligo barcode or merely selecting cells computationally after sequencing.

The private partial graph selects naive inguinal lymph-node niches. It starts with prepared PA-GFP host tissue containing transferred TdTomato+ T-cell and CFP+ B-cell landmarks. Upstream animal preparation and transfer operations are outside this graph; it does not model unrelated infection, spleen or tumor application cohorts. The source's B-cell-follicle and T-cell-area selections remain alternative regions within this method, not separate protocol entries.

## Source-qualified physical route

🟢 Main49 identifies one wavelength for local photoactivation and a different subsequent imaging wavelength. The model declares and checks both literal source values. This is photochemical activation of a protein reporter, not incorporation of a spatial DNA index. Duration, dose, exact optical geometry and perfect confinement of activation are unassembled; the source's measured enrichment is not a guarantee for every cell.

🟢 Main47/51 establishes tissue dissociation followed by fluorescence-based FACS collection of photoactivated single cells. Dissociation is an opaque boundary: the exact enzymes, physical fractions, viability gates and recovery are not borrowed from another protocol. The graph preserves a physical unselected-cell remainder with an unassigned later fate. Sequencing filters are not represented as removal of cells or molecules.

🟢 MARS-seq follows physical cell collection. Main47 explicitly identifies the method and reference7 identifies Jaitin2014, DOI10.1126/science.1247651. The graph represents that delegated preparation as an opaque component with contributing molecular stocks. The original MARS paper and detailed local supplementary Methods were not read here; no constructor, current version, oligos, UMI pattern, index/read cycles or complete library molecule is inherited from similarity or citation alone.

## Open scope

🟢 Reference17 explicitly locates Materials and methods in the supplementary material. The actual linked Supplementary Materials incl Figures PDF is gated through the standard PMC route and unavailable as a Cloud TDM object; it remains needed for detailed preparation. The separate Supplementary Tables workbook is also gated, but its chemistry relevance is unreviewed: it is not assumed to be a primer table or requested as an invented missing disclosure. Full final-version applicability remains unverified.

One original was selected before opening and inspected; the source investigation is closed. This is a source-positive frontend description and private partial graph, not a finished schematic, complete library validation or accepted missing-information claim. The selected independent implementation recheck is recorded separately from the two-reader absence gate.

## Bounded publication follow-up (2026-10-30)

The required `pending` source item remains uncovered: detailed local supplementary Methods, the delegated MARS-seq preparation, whole-library assembly and final-version applicability are unresolved. Accepted-manuscript47/49/51 supports the selected naive-lymph-node optical activation, tissue dissociation and physical FACS frontend, not a complete source-specific DNA-library construction recipe. The opaque MARS library class is not a waiver of that obligation.

The limited code change adds a literal reviewed frontend input/step inventory for prepared tissue,820nm photoactivation,940nm imaging, dissociation and FACS. It deliberately does not mark the unread MARS stock/operation covered as complete library chemistry. PA-GFP remains a protein photolabel rather than an inline DNA spatial barcode; uncollected cells retain an unresolved fate. Upstream cell transfers, other cohorts and controls are not silently turned into additional library members.

One existing associated-manuscript original only, with no acquisition or reading expansion. Existing seven checks pass and the partial graph renders in a temporary private preview. No page builder, completion marker, historical MARS constructor or current kit was added. Notes status remains a source-scope hold; no missing-information claim.

## Full input-ledger review, 2 November 2026

Associated manuscript Results47/51 and reference7 (text99–101) were reread.
The named MARS-seq component is [Jaitin2014](../mars-seq__10.1126+science.1247651/mars-seq.html),
not MARS-seq2.0. `mars_stocks` supplies a delegated library operation after locally
sorted niche cells; it is not an already prepared cDNA library input. Exact local
MARS-seq conditions, detailed local supplementary Methods and final-publication
applicability remain unreviewed; no predecessor constructor is imported.

## Bounded sorted-cell library handoff — 2026-12-03

The final *Science* Results and Figure 1 corroborate that physically sorted, photoactivated cells from naive lymph nodes supplied the stated MARS-seq workflow. Jaitin et al. (2014) describes plate-based molecular and cell barcoding, and its original supplementary Table S7 identifies the barcoded oligo(dT) first-strand primer. NICHE-seq now tracks the first-strand cDNA precursor made from the sorted cells through that delegated reaction. Exact site-specific primer sequences, local plate and lysis details, actual pooling, and later library and read geometry remain open. No predecessor constructor or exact oligo is imported. [NICHE-seq final Results](https://weizmann.elsevierpure.com/files/111311168/zs_Science_SpatialReconstructionOfImmune_PV2017.pdf) · [Cited MARS-seq](https://doi.org/10.1126/science.1247651)

The institutional mirror supplied browser-readable final Results. Direct fetching of the same PDF returned HTTP 403. The original NICHE-seq supplement remains gated in the local manifest and is still required for the exact local library preparation.

The cited MARS-seq supplement’s Table S7 distinguishes the cell barcode
and random molecular tag in its first-strand primer. The NICHE-seq
precursor now carries both identifier roles with unspecified local
sequences and lengths. A separate reference drawing shows a subinterval
of the oligo(dT)–poly(A) contact. The Supplementary Materials PDF linked
from PMC7234837 returned a download interstitial on this pass. It
remains unread, so exact NICHE-seq implementation and downstream
assembly stay open. No reads were sampled.

## Transcription handle in the cited first-strand architecture

Jaitin et al. 2014 Supplementary Table S7 places a T7 promoter in
the first-strand primer upstream of the cell and molecular tags.
The private NICHE-seq view now shows that promoter as an inferred
region of the delegated precursor. The exact local primer order and
remaining fixed-arm sequence are unassigned, as are the subsequent
pooling, library construction and read geometry.
[Cited MARS-seq article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC4412462/)

### Matched lymph-node library archive record

GEO GSM2788364 identifies AB1655 as an uninfected mouse lymph-node
sample from a photoactivated T zone and explicitly cites Jaitin et al.
2014 for the library method. It links SRX3200876. NCBI RunInfo lists
SRR6053937 as NextSeq 500 single-end with a mean of 66 bases per
deposited spot. The mean leaves the original cycle mask and index
recipe unresolved. No reads were sampled.

[GEO GSM2788364](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2788364) · [NCBI RunInfo SRX3200876](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX3200876)
