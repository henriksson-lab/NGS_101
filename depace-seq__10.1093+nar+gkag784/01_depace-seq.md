# DEPACE-seq

Defining DOI: https://doi.org/10.1093/nar/gkag784.

## Sources inspected

🟢 Published main Methods94–120; SI Adapter preparationp7, genomic control validationpp13–14, rendered TableS1pp17–18. Original cache: `/husky/henriksson/NGS101_papers/sources/depace-seq__10.1093+nar+gkag784/nar_gkag784_PMC13443447.xml.txt`. Mandatory whole-bundle oligo scraper run; source hits checked against original text/table, not treated as independent evidence.

## Molecular scope

Selected published main genomic route. PAB conjugates AP sites; cleavage does not remove fragments from the tube. SI control experiments use NEB/NextSeq conditions and do not replace main VAHTS/HiSeq-or-DNBSEQ recipe. Exact left/right release molecular identity and adduct-bearing end geometry require further assembly; no ideal molecular partition assumed.

1. 🟢 Sonicate genomicDNA200–500bp. Molecular representation: fragmented genomicDNA with AP sites at unassigned positions.

2. 🟢 PAB2mM4xPBS overnight room temperature. Molecular representation: PAB-AP covalent conjugates on DNA plus unlabelled/background DNA.

3. 🟢 Source Zymo-Spin cleanup after PAB. Molecular representation: recovered PAB-conjugated and background DNA.

4. 🟢 Main VAHTS ND607 end repair/dA-tail and customP5 ligation; bead cleanup. Molecular representation: a selected P5-linked junction on the prepared DNA, described below.

5. 🟢 EndoIV37C30min at source PAB-labelled sites. Molecular representation: source free3′OH cleavage class and corresponding PAB-associated end fragments, complementary DNA and possible uncleaved DNA; all retained.

6. 🟢 Source Zymo-Spin cleanup after EndoIV. Molecular representation: recovered cleaved/uncleaved DNA population; fragment recovery unquantified.

7. 🟢 Prewashed streptavidin beads, poly dI:dC, binding and six source washes. Molecular representation: captured biotin-associated DNA complexes and possible blocker/background carryover.

## Readout and remaining work

Main HiSeq2000 or DNBSEQ-T7 PE150. Left/right libraries are physically separate; their mapped coordinate intersection is computational. One-library putative AP calls are a separate analysis branch.

Exact modified P5/P7/rhP5 assembly, exact molecular partition through sequential L/R release and full read geometry remain model work; the exact study revision of the inspected ND607 kit manual is unassigned.

This capped pass is incomplete and makes no accepted missing-information claim. Local preview has no finished-publication marker.

## Published modified adapter inventory

🟢 SI TableS1 rendered pp17–18; plain-text layout was checked against the original PDF. All written5′→3′:

| Oligo | Sequence and source modifications |
|---|---|
| P5 adapter top | 5′NH2C6-GACTGGAGTTCAGACGTGTGCTCTTCCGATCT |
| P5 adapter bottom | 5′P-GATCGGAAGAGCACACGTCTGAACTCCAGTC-3′C3 Spacer |
| P7 adapter top | 5′P-AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCG-3′C3 Spacer |
| P7 adapter bottom | 5′C3 Spacer-CTACACGACGCTCTTCCGATCTNNNNN*N-3′NH2C6 |
| rhP5 | 5′NH2C6-GACTGGAGTTCAGACGTGTGCTCTTCC/rG/ATCT-3′C3 Spacer |

The six random P7-bottom bases are not labelled UMI by this model. Asterisk is retained as a source backbone modification; C3 spacers add no nucleotide. rhP5 includes the actual riboguanosine, not a DNA G substitution. These inventories are unassembled until exact end geometry is validated. P5-bot1 is separately printed in the table and is not silently assigned as the main genomic adapter bottom.

## Dual sequential elution and library boundary

🟢 Main Methods102–108: L-library uses100mMNaOH at room temperature5min; supernatant collected, neutralized withHCl, column purified;95°C5min denaturation, customP7/Instant Sticky-End ligase25°Covernight, bead cleanup and VAHTS/i5/i7 PCR15cycles. The **same residual bead pellet after L elution**, washed once, yields R-library using95%formamide/10mMEDTA90°C3min and column purification. R-template is extended using5′amine/3′C3 blocked rhP5, thermostableRNaseH2 and Q5 before P7ligation/PCR. RNaseH2 activation of the chimeric blocked primer must be modelled explicitly before asserting a sealed R-library; the graph includes the sequential releases, RNaseH2 activation/extension operation and both ligation/PCR/cleanup paths, while keeping the exact cut/end products unresolved.

Main analysis114–120 assigns complementary strand-specific AP coordinates from Read1 and computationally intersects L/R candidates; this intersection does not physically combine the libraries. Main also defines a separate single-L-library putative-calls path. No exact cleavage-side adduct geometry or perfect strand release is assumed by this capped implementation.

SI pp13–14 control validations use NEB kits, different capture volumes/time and NextSeq; those are named control experiments rather than replacement authority for the main genomic branch. The bounded pass inspected these distinctions, adapter preparationp7 and the modified TableS1; other SI figures/analyses remain unreviewed.

## Bounded publication follow-up (2026-10-30)

The required `pending_assembly` item remains uncovered. Its exact modified P5/P7/rhP5 assembly, cleavage-side adduct/strand identity, L/R molecular partition and full read geometry are available-source modeling work. The directly named VAHTSND607v3 manufacturer instructions remain a relevant unread dependency, with exact document revision/URL unassigned, not a fabricated unavailable disclosure. No endpoint is retyped to bypass these obligations.

The limited private fixes preserve source-known molecules and modifications: rhP5 now contains the actual G at the `/rG/` position, with one RNA-sugar block between the DNA regions and structured5′C6-amino/3′C3 annotations. Its sequence derives from the matching canonical read-primer body; a whole modified-ordering fixture checks the nucleotide string and ribo-G coordinate against published Main106. P7 bottom retains its phosphorothioate linkage between the final two degenerate N residues as structured chemistry, separately from its terminal C3/amino modifications. Exact occupied adapter/primer junctions remain unassembled; N6 is not assigned UMI meaning.

PAB is a molecular conjugation reagent distinct from its incubation conditions, poly dI:dC is an actual DNA blocker contribution, and R-extension dNTPs are a molecular substrate distinct from RNaseH2/Q5. Known adapters and PCR primer classes are typed as adapters/oligos rather than hidden as general molecular material. L-PCR functional polymerase/nucleotide components derive from its actual source25µl VAHTSHiFi stock. Main106 explicitly reuses the L cycling program for R; it does not independently specify the R formulation here, so that formulation/dose is left unassigned rather than assuming the full L mixture.

A literal reviewed subset records the selected genomic route and these verified inputs; it does not mark the broad full-library assembly item fulfilled. Main106's residual-pellet R release follows the L elution. Source-control NEB/NextSeq settings are not substituted for main VAHTS/HiSeq-or-DNBSEQ PE150. This pass uses the two already inspected published originals only, with no acquisition or source expansion. Ten focused checks and the existing private builder pass; notes status remains a model-scope hold.

The published P5 strands pair for 30 bases and leave one 3′ dT, compatible
with the source dA-tailed substrate. The diagram retains the end modifications
and shows this local ligation geometry. P7 product assembly and PCR sites remain unresolved. The selected P5
junction is described below.

The printed P5 bottom and blocked rhP5 support a conditional 30-base duplex
with an unpaired terminal dT on rhP5. The local view retains the ribo-G and
terminal block. The actual R-eluate strand and activation products remain
unassigned. The graph records the reported paired-end 150 bp acquisition for
the L and R libraries without assigning a platform to either library.

## Conditional rhP5 activation, 2026-12-04

The defining R-library Methods print the 5′ amino/3′ C3-blocked rhP5 order and combine the R eluate with thermostable RNase H2 and Q5. Applying the RNase H2 cleavage relation documented in the original rhPCR study to a compatible, annealed local primer puts the cut immediately 5′ of the embedded rG. The private page now shows the resulting 5′ C6-amino DNA prefix ending in 3′-OH and the separate 5′-phosphorylated rG–ATCT fragment carrying its 3′ C3 blocker. This is a conditional calculation for a compatible duplex. The actual R-eluate strand, occupied footprint, cleavage and complete Q5 extension product remain unresolved. The HaiGene C5051A manufacturer instructions, VAHTS kit revision and exact L/R indexing primers remain open. No reads were sampled. [Defining R-library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13443447/) · [Dobosy et al., Figure 1](https://doi.org/10.1186/1472-6750-11-80)

## ND607 end preparation and P5 junction

The published Methods specify ND607 v3 for end repair and dA tailing.
The Vazyme manual, Figure 2 and “End Preparation,” depicts the
product as a duplex bearing a 5′ phosphate and a single 3′ dA on each
strand. Combining this evidence with the two custom P5 orders in
published Table S1 gives a selected compatible dA:dT contact. The
diagram shows two inferred strand joins at that end and retains the
P5 C6 amino and C3 spacer at the distal termini. The second end's
adapter occupancy and the actual mix of complete and partial products
remain open. Use the study's P5 ligation conditions for this custom
adapter. The kit manual supplies the geometry of the preceding DNA
end preparation. The exact study kit revision, subsequent PAB-adduct
and P7 geometry, and indexing remain unresolved. No reads were
sampled.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC13443447/)
[Vazyme ND607 manual](https://cellagentech.com/content/product_files/Vazyme/ND607_VAHTS_Universal_Library_Prep-Kit_V3.pdf)

The published L-library Methods specify post-PCR bead selection and a
Qubit concentration measurement. The graph allocates material to that
measurement and retains the production library. The separate R-library
Methods carry the R preparation through its reported PCR program to the
sequencing handoff and leave any additional R post-PCR workup open.
Both endpoints are typed as libraries with the reported paired-end
150 bp acquisition.
[Published L-library, R-library and Sequencing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13443447/)

The R-library source combines RNase H2, Q5 and dNTPs in one reaction.
The preview shows modeled primer activation before extension at a
compatible site within that tube. Its intermediate retains the original
templates, unactivated primer classes and cleavage remnants. Which
native molecules support that activation remains unresolved.


### Read selection and strand-filter discrepancy

The published genomic caller uses filtered Read 1 alignments from each library. Its text defines forward alignments by the absence of the read-reverse flag (16). The [archived v2 analysis script](https://doi.org/10.5281/zenodo.21493391), `Upstreamanalysis-v2/step1-9_UpstreamAnalysis_v1120.sh` lines 185–187 and 498–500, uses the mate-reverse flag (32) to select its forward Read 1 groups. The resulting difference in selected alignments remains unquantified. The preview follows the Methods for the coordinate interpretation. No raw reads were sampled.

The readout shows the separately recovered Left and Right library
classes. The selected Right route begins with the pellet retained from
Left elution. The AP site is inferred at a reference base adjacent to
the cleavage-proximal Read 1 alignment. Complementary orientation
groups from the two libraries support the final candidate call. The defining
Data Availability statement links the analysis scripts and supporting
supplementary information. This pass did not identify a study
sequencing accession that distinguishes the published platform alternatives.
[Published analysis and data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC13443447/)

## Assembled Left and Right libraries (2026-12-20)

The three publication holds are covered by an assembly computed from the
printed Table S1 orders and the Methods (🟡 inferred where noted):

- 🟢 The custom “P5” adapter top (5′ C6 amino) is the TruSeq Read 2 adapter end with a 3′ dT; its bottom strand is 5′-phosphorylated and 3′ C3-blocked. Ligated to both dA-tailed ends, it leaves every original strand ending in a 3′ C3.
- 🟡 Endonuclease IV cuts 5′ of the PAB-labelled AP site. The upstream Left fragment ends in a 3′-OH; the downstream fragment carries the biotin-PAB deoxyribose at its 5′ end.
- 🟡 Alkali releases the Left fragment and the intact complementary strand; the downstream fragment stays on the streptavidin beads until the formamide release.
- 🟡 The custom “P7” adapter top (5′-phosphate) contains the reverse complement of the TruSeq Read 1 site; its bottom strand ends in six random bases that act as a splint. Only a free 3′-OH can be joined, so the C3-blocked complementary strand is not ligated.
- 🟡 rhP5 anneals across the P5 end of the downstream fragment (rhP5 equals the P5 top). RNase H2 cuts 5′ of the rG, removing the blocked tail, and Q5 copies the fragment up to the AP end, giving the Right strand.
- 🟡 The Vazyme i5/i7 primers are not identified by catalogue number; they are drawn as standard TruSeq-type dual-index primers (P5–i5–Read 1 and P7–i7–Read 2) under the 2026-12-20 standard-chemistry rule.
- 🟡 Both libraries read P5–i5–Read 1 site–genomic copy–Read 2 site–i7–P7. Read 1 begins at the base next to the AP site, which matches the Methods' coordinate rules for the Left and Right libraries.

The study's adapter names refer to their place in the protocol: the “P5” adapter supplies the Read 2/i7 side and the “P7” adapter the Read 1/i5 side.

Still open: the Vazyme index kit and members, any base placed opposite the PAB-AP end, how the Right strand reaches the P7 splint without a stated denaturation, carryover between the eluates, and the index reads and platform used for each library. The Methods/script flag difference is now declared as a source discrepancy.
