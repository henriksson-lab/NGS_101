# AHARIBO

Minati et al.2021, DOI https://doi.org/10.7554/eLife.59303 . Private capped selected-source curation; no completed schematic or missing-information claim.

## Matched associated RNA sample

The publication's processed-data BioProject PRJNA692822 includes
AHARIBO_mESC_2, SRX9865045 and SRR13452134. The original experiment
record specifies 5 ng input for Takara SMART-Seq Stranded 634443.
The ENA record reports single-end HiSeq 2500 sequencing, with
1,797,231,141 deposited bases across 17,958,821 spots for this run,
or approximately 100 bases per spot. The submitted files are BAM and
BAI, consistent with the paper's description of this BioProject as
processed. The exact acquisition cycles, index read and upstream primer
footprints remain open. No reads were sampled. The separate footprint
series is GSE167865.
[Published data availability](https://elifesciences.org/articles/59303)
[ENA experiment SRX9865045](https://www.ebi.ac.uk/ena/browser/api/xml/SRX9865045)
[ENA run SRR13452134](https://www.ebi.ac.uk/ena/browser/view/SRR13452134)

The guide specifies Read 1 antisense to the original RNA and describes
the optional paired read separately. The inferred RNA-seq drawing
retains a representative captured RNA interval through input allocation,
then follows its copied DNA through PCR1. The guide's nontemplated 3′
extension precedes copying the SMART handle. The extension's bases and
length, exact library oligos and occupied primer sites remain open.
The study's anisomycin-containing sBlock is named at its documented
scope. The later bead-bound click route does not establish an RM8
identity for the stock used in the published soluble-ligand preparation.
[Takara manual 022819, Figures 2 and 3](https://device.report/m/dd156030f43a289de86f387200da7add354e1992a65db165383fe366f9a06a98.pdf#page=4)

🟢 Published eLife article v2 XML mainMethods335–365/405–407/453–465 inspected; DOI/title and version identity checked against publisher original. Its appended peer-review correspondence is not the operative recipe. Protein AHA labeling/click capture is distinct from direct labeling of RNA. RNA-seq and protected-footprint branches have source-specific preparations; the proteomics Mag-DBCO branch is not substituted for the soluble DBCO-biotin RNA capture route. Exact historical kit internals and primer geometry remain open.

## Chemistry and physical fractions

🟢 Common RNA-seq source preparation methionine-depletes cells, pulses250µM AHA30min and uses anisomycin-containing sBlock10min before ice/PBS wash and hypotonic lysis. AHA is a noncanonical amino-acid building block incorporated into nascent protein; it does not become an RNA base. Clarification removes nuclei/cellular debris. Soluble50µM DBCO-PEG4-biotin reacts with lysate1h4°C before30min eMagSi-cN capture, magnet removal of supernatant and two washes. The separate proteomic route uses Mag-DBCO beads and different washes; it is not substituted into the RNA library graph.

🟢 RNA-bound ribosome/nascent-peptide complexes remain physical associations, not a new covalent RNA-biotin bond. SDS/ProteinaseK37°C75min produces protein/peptide remnants that remain until acid phenol/chloroform/isoamyl-alcohol separation. Aqueous material is transferred and isopropanol/GlycoBlue precipitated, then recovered with ethanol washing and water resuspension. No perfect capture specificity or exclusive peptide targeting is predicted; the source discusses background. The no-AHA control omits metabolic AHA input but does not assert zero DBCO reactivity.

🟢 RNA-seq uses5ng in SMART-Seq Stranded634443 and HiSeq2500 acquisition, with analytical BioAnalyzer/Qubit fractions separate from production. Exact historical kit-internal adapters, RT/PCR and read geometry remain unreviewed. The source TUG1-BOAT expression/qPCR validation sequences found by the mandatory scraper are not adopted as library primers.

🟢 RPF preparation is a branch: mainMethods453 specifies cycloheximide pretreatment/sourceRiboLace lysis, RNaseI digestion45minRT/sBlock and SuperaseIn quench. Its exact relationship to the common metabolic-pulse/sBlock timing is not unified or silently filled in. Capture uses the same locally printed soluble DBCO-biotin sequence, then ProteinaseK/phenol recovery and25–35nt RNA gel selection. Historical RiboLace kitmodule2RL001_mod2 produces the source library for HiSeq2500single-end50bp. This does not establish complete2018RiboLace equivalence or disclose that inaccessible original's entire recipe. Proteomics-only endpoints are not counted as NGS branches.

## Local model and limits

`NascentComplex` keeps peptide and RNA identities independent. A caller-chosen AHA site can be consumed once by click coupling, leaving a peptide-associated biotin handle; proteolysis leaves peptide/biotin remnants rather than transferring biotin ontoRNA. Selected synthetic labels test only these declared physical relations. The default graph is RNA-seq; RPF and no-AHA conditions are branches, not separate catalogue methods. Actual modifications, complete kit polymers, sample indexes, protein-adduct structures and read geometry remain unassembled.

One published original was chemistry-read in this capped pass; its fullmainMethods provide positive preparation evidence. Available data/transparent-reporting supplements are not represented as detailed chemistry reading. The large proteomics data-table text was skipped by the scraper's size limit; no absent-sequence claim follows. Direct historical vendor originals, detailed linked methods and remaining figure/data scopes are deferred. No full source review, accepted absence or finished public schematic.

Independent selected-source implementation review corrected the RPF branch to fork through its own CYH/rapid-ice-harvest/RL001-1 lysis and clarification boundary. It bypasses common RNA-seq cell washing, hypotonic DNaseI/protease-inhibitor lysis and the duplicated clarification. This preserves the unresolved relationship between common AHA/sBlock timing and the RPF-specific schedule without imposing an extra physical preparation. A focused branch-provenance check covers the correction.

## Bounded unlinked-page adjudication (2026-10-30, batch25)

The bounded contributor pass now exposes the actual RNAseq hypotonic-buffer molecular/catalyst inventory, source 40 U Superase-In capture contribution, 20 µl 10% SDS and 5 µl Proteinase K. Phenol/chloroform/isoamyl alcohol, isopropanol/GlycoBlue and ethanol are physical inputs. Precipitation centrifugation removes supernatant before ethanol washing; phase transfer remains distinct from reagent addition. Medium/sBlock changes are noncovalent bookkeeping. The recovered 10 µl RNA stock is allocated to the actual 5 ng library input plus any untransferred stock with unresolved amount/fate, without inventing a concentration. Optional RNA QA is not asserted universal or fed into production. Final analytical QA remains separate from retained DNA library typing. RPF timing remains source-qualified and is not unified with the RNAseq preparation. Historical kit internals/full library remain unresolved: the original required `pending` SourceItem stays unchanged and uncovered. No public promotion follows from these corrections.


🟡 The manual for catalog 634443 supports the RNA-seq branch's order of
first-strand synthesis and template switching, index PCR, cleanup,
ribosomal cDNA cleavage, universal PCR, and final cleanup. The graph
tracks the actual 5 ng allocation into that route. Exact study lot,
primer bodies, and ribosomal cleavage occupancy remain open. The
footprint branch still uses its separately named RiboLace kit.
[Takara manual, Figure 1 and §V](https://device.report/m/dd156030f43a289de86f387200da7add354e1992a65db165383fe366f9a06a98.pdf)

🟡 Figure 3 and §V of the 022819 manual support a representative intact
PCR1 duplex with i5 on the P5 side and i7 on the P7 side. The graph
carries this regional view through purification and ribosomal cDNA
depletion into PCR2. The depleted preparation also contains cleavage
products. Study index members, primer bodies, and occupied sites remain
open. [Takara manual, Figure 3 and §V](https://device.report/m/dd156030f43a289de86f387200da7add354e1992a65db165383fe366f9a06a98.pdf)

## Private sequencing schematic

The private page follows the published eLife RNA-seq and AHARIBO RIBO-seq
routes independently. The 5 ng associated-RNA allocation continues through
the SMART-Seq Stranded kit-family steps and the final library retains its
regional representation through cleanup and the analytical split. The
25–35 nt footprint fraction continues through its own RiboLace module 2
library handoff. The published Methods report a 50-base single-end
HiSeq 2500 run for that branch. The RNA-seq Methods name HiSeq 2500 without
the full acquisition schedule.

The 022819 manual for 634443, Figure 3, gives the kit-family read orientation
and the three adapter-derived bases at the start of Read 2 when acquired.
Its pp. 6–7 distinguish proprietary primer sequences and candidate index
choices. The schematic does not identify a study index member or substitute
a different SMART kit's oligo sequences. Exact study library oligos,
historical RiboLace module 2 internals and unresolved RNA-seq acquisition
details continue to hold publication. No public reads were sampled.
[Takara manual, 022819](https://www.demlab.es/pub/media/wysiwyg/catalogos-pdf/NGSSC_SMART-Seq_Stranded_Kit_634442-634444.pdf)
[Published eLife v2](https://elifesciences.org/articles/59303)

### RNA-seq library quality checks

The [published RNA-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7932693/) place DNA 1000 Bioanalyzer sizing and Qubit dsDNA HS quantification before Illumina sequencing. The private RNA-seq graph now shows the two assay allocations separately from the retained DNA library. Assay volumes and exact kit primer bodies remain unresolved.

## Indexed cDNA during ribosomal depletion

The published RNA-seq Methods name Takara SMART-Seq Stranded Kit
634443. The manufacturer's manual 022819, Figures 2 and 3, places P5
and P7 on the PCR1 product and describes scZapR cleavage before PCR2.
The private schematic shows the canonical flow-cell intervals on a
representative cDNA duplex. The cleavage mixture shows cut ribosomal
cDNA as a separate class alongside intact indexed molecules, and feeds
both classes to the next PCR. The exact ordered primers, index members,
cut sites, recovery, and study sequencing layout remain open.
[Takara manual, Figures 2–3](https://www.demlab.es/pub/media/wysiwyg/catalogos-pdf/NGSSC_SMART-Seq_Stranded_Kit_634442-634444.pdf#page=4)

## SMART-Seq Stranded handoff to ribosomal cDNA depletion

The 022819 manual for Takara 634443 specifies two AMPure captures
after PCR1. The first yields a water eluate, and the second leaves
washed cDNA on the beads. After adding the scZapR and scR-Probe mix,
the cDNA is recovered from the beads into the transferred supernatant
before digestion. The selected RNA-seq graph now follows these
physical fractions. The kit guide identifies human-specific
mitochondrial probes, so the mouse route does not establish
depletion of mitochondrial cDNA.
[Published AHARIBO Methods](https://elifesciences.org/articles/59303),
[Takara 634443 manual 022819, §§V.C–D](https://www.demlab.es/pub/media/wysiwyg/catalogos-pdf/NGSSC_SMART-Seq_Stranded_Kit_634442-634444.pdf)

Takara 634443 manual 022819 Figure 2 and §V.B identify the regional PCR1
contacts. The 5′ PCR Primer HT binds the SMART adapter-derived region, and
the 3′ PCR Primer HT binds the scN6-associated region. The schematic shows
the latter on a reciprocal copy and leaves bases and lengths symbolic.
Section V.E specifies one supplied PCR2 primer pair for the retained
indexed cDNA after scZapR treatment. Both primer functions now come from
that stock. Exact PCR2 binding footprints remain open.
[Historical Takara 634443 manual](https://device.report/m/dd156030f43a289de86f387200da7add354e1992a65db165383fe366f9a06a98.pdf)

🟢 The published RNA-seq branch passes the library retained after Bioanalyzer and Qubit checks to the University of Trento sequencing facility for HiSeq 2500. The associated footprints workflow has its own library method and separate SE50 acquisition.

### Kit-reference Read 2 entry interval

Figure 3 of Takara's 022819 guide places three bases derived from the SMART adapter before the cDNA insert in the Read 2 orientation. The intact indexed reference duplex now preserves that interval through cleavage, enrichment and recovery. The bases and the actual AHARIBO RNA-seq mate layout remain open. [Takara SMART-Seq Stranded manual, Figure 3](https://www.demlab.es/pub/media/wysiwyg/catalogos-pdf/NGSSC_SMART-Seq_Stranded_Kit_634442-634444.pdf#page=5).

### Final PCR master mix

Section V.E, steps 2–3 of the 022819 guide makes one PCR2 mixture containing the two universal primer roles, SeqAmp DNA polymerase, SeqAmp CB buffer and water. The schematic now accounts for the complete mixture added to the retained post-depletion cDNA. Native primer sequences, occupancies and study cycle assignments remain open. [Takara SMART-Seq Stranded manual, section V.E](https://www.demlab.es/pub/media/wysiwyg/catalogos-pdf/NGSSC_SMART-Seq_Stranded_Kit_634442-634444.pdf#page=23).

## Scope of the two published sequence accessions

The published data table describes GSE167865 as ribosome profiling and PRJNA692822 as processed NGS BAMs. The available experiment cross-reference assigns SRX10184341/SRX10184342 to the AHARIBO footprint libraries. These runs cannot establish the intact RNA-seq layout or the SMART-Seq Stranded primer contacts. Check the processed BAM inventory for RNA-seq sample identity and trimming provenance before considering any analysis for that branch.
[Published data table](https://pmc.ncbi.nlm.nih.gov/articles/PMC7932693/pdf/#page=21) · [Footprint experiment cross-reference](https://sysbio.gzzoc.com/rpfdb/sample.html)

## Historical vendor source applicability

The period AHA003-R manual v260220 lists sBlock as RM8 and uses ligand-functionalized sBeads at the click step. The published experiment instead adds soluble dibenzocyclooctyne-PEG4-biotin before streptavidin capture. Sigma's product record independently identifies the cited soluble 760749 reagent. The vendor kit does not establish a substitution for the study's capture order and leaves the proprietary sBlock formulation open. Direct archive views for the article's PRJNA692822 processed BAM accession did not expose a matching intact RNA-seq sample manifest in this pass.
[Period AHARIBO manual](https://www.sambomed.co.kr/jboard/data/data/binary/Protocol_AHARIBO-RNA-v260220.pdf) · [Sigma 760749](https://www.sigmaaldrich.com/DE/en/product/aldrich/760749) · [Published Methods](https://elifesciences.org/articles/59303)

### RiboLace predecessor and commercial library module

The cited Clamer et al. (2018) original describes active ribosome selection
and then an Ingolia-derived ribosome footprint library. AHARIBO explicitly
uses commercial RiboLace module 2 for library preparation. The 2018
preparation establishes the predecessor's procedure, while the actual
module 2 instructions and AHARIBO library orders remain open.
[Clamer et al., STAR Methods](https://www.pure.ed.ac.uk/ws/portalfiles/portal/76585519/1_s2.0_S2211124718315444_main.pdf)

The compact associated-RNA diagram now follows the production graph from
the selected RNA aliquot to the final AMPure recovery. It preserves the
handoff from the first indexed cDNA to the transferred depletion reaction
and the subsequent second PCR. Two cleanup steps with identical drawn
states remain in the full preparation. The matched ENA experiment
SRX9865045 identifies the single-end SMART-Seq Stranded RNA library but
does not specify spot coordinates. The deposit includes processed BAM and
BAI files. Exact instrument cycles remain open. No reads were sampled.

The matched SRA experiment identifies AHARIBO_mESC_2 and the submitted
run SRR13452134. `Statistics/Read` describes 17,958,821 populated records
with a mean length of 100.08 bases and a length standard deviation of
6.53. The submission is a processed BAM. Its variable length leaves the
original cycle recipe, index acquisition and native primer contacts open.
The footprint readout remains scoped to the separate published 50-base
library. [Official SRA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX9865045&rettype=full&retmode=xml)

## Independent archived footprint readout

AHARIBO RIBO-seq from mESCs, replicate 2 (GSM5114107, SRR13800643)
is independently deposited from the associated RNA library. The published
Methods report one 50-base read for the footprints. The matched HiSeq
2500 record stores one fixed 51-base populated field and one empty
field. The empty field does not establish an acquired mate. The archive
does not identify the cause of the one-base difference.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5114107),
[Run metadata](https://www.ncbi.nlm.nih.gov/sra/SRR13800643)

The associated RNA preview preserves a representative local RNA–cDNA
hybrid from first-strand synthesis through template switching. The
contact depicts a copied interval and does not assign native ends or a
study primer footprint. [Published methods](https://elifesciences.org/articles/59303)

## sBlock and SMART-Seq Stranded contacts (2026-12-20 review)

🟢 The eLife v2 Results describe sBlock (IMMAGINA #SM8) as an anisomycin-based reagent that keeps
nascent peptides on ribosomes; the Methods add it at 1× to treatments, lysis and wash buffers. Its
formulation does not enter the RNA, the soluble DBCO-PEG4-biotin click, the library or the reads,
so the graph hold on its formulation is closed as not applicable.

🟡 The current Takara SMART-Seq Stranded Kit manual (634442–634444, rev. 082626, official Takara
host, fetched 2026-12-20) gives the same regional layout as the 022819 revision used before:
PCR1 adds full Illumina adapters with D5xx/D7xx indexes, the 5′ PCR Primer binds the SMART-Seq
Stranded Adapter region and the 3′ PCR Primer the scN6-associated region, Read 1 is antisense to the
RNA and Read 2 begins with three adapter-derived bases. 🔴 Neither revision prints the scN6, scTSO or
PCR1/PCR2 primer sequences, so the occupied library contacts stay open and the RNA-seq graph remains
held on `stranded_library_contacts`. Resolving it needs a Takara disclosure of those oligo bodies,
or matched raw reads (SRR13452134) that establish the Read 1 entry and Read 2 start.
