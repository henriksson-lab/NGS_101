# DPC-seq — endogenous protein crosslinks

[Transcription-coupled repair of DNA–protein cross-links depends on CSA and CSB](https://doi.org/10.1038/s41556-024-01391-1),2024.

The published OA article PMC11098753 main181–187/319 supplies the selected molecular preparation. Published SupplementaryTable6 (MOESM8 original workbook) was mapped from that article before reading; its named applications distinguish CRISPRi-screen PCR/genotyping/siRNA/RT-qPCR reagents from the DPC library kit. They are not silently assigned as DPC-seq library primers. The mandatory scraper was run. The directly cited step-by-step ProtocolExchange revisionv1 is a separate source target. The concurrent Oka method and previous discovery overviews are excluded as current chemistry authority. The selected graph follows one technical preparation and represents the companion contributions at the biological-replicate pool.

🟢 This method precipitates endogenous/formaldehyde-induced DNA–protein conjugates from denaturing lysate. It does not enzymatically create NTHL1 adducts, perform Ni-NTA capture or use the other DPC-Seq method's membrane procedure.

🟢 The source seeds160000cells/well in technical triplicate, synchronizes with1%FBS24h, treats1.75mMformaldehyde1h, washes twicePBS and either collects immediately or allows6h recovery. The selected route is immediate collection; recovery and perturbation conditions are separate branches. Scrape in150µl2%SDS/20mMTris7.5, freeze and store−80°C. Thaw55°C5min1200rpm; CovarisE220evo sonication uses130µl tubes, one120s cycle. The tube's nominal volume is not a declared130µl transfer; no20µl remainder is invented from vessel capacity.

🟢 Transfer lysate and add270µlSDS/Tris. Take10% for GeneJET genomic-DNA extraction as Input, leaving the actual production remainder. Add400µl200mMKCl/20mMTris7.5, ice5min/full-speed4°C5min. Transfer the soluble-DNA supernatant for quantification; retain the protein/DPC pellet. Three washes each add400µlKClbuffer,55°C5min1200rpm, ice5min and full-speed4°C5min. Physical re-precipitation is not assumed perfectly specific for crosslinks.

🟢 Resuspend the retained pellet in400µlKClbuffer+ProteinaseK0.2mg/ml,55°C45min800rpm. Add10µlUltraPureBSA, ice5min, centrifuge4°C5min, then collect the DNA-containing supernatant. Residual precipitated material is separated; proteolysis does not prove all crosslink chemistry reversed. Soluble and crosslinked fractions receive DNase-freeRNaseA0.2mg/ml37°C30min and QubitHS quantification. Qubit uses analytical aliquots; unmeasured remainder is not silently discarded. The DPC ratio is computed from crosslinked/(crosslinked+soluble) DNA, not a physical repartitioning operation.

🟢 Select50ngDNA. Precipitate with300mMsodium acetate,1µlglycogen and2.5×ethanol; resuspend20µlwater. Glycogen is an incoming carrier molecule. Run1%agarose, stainSYBR-Gold and excise the400–1000bp smear. Dye is a molecular contributor to the staining mixture; complete dye removal is not assumed. Rotate gel slices in500µl10mMTris8/1mMEDTA/0.02%SDS overnight4°C; Spin-X14000g10min4°C; ethanol precipitate eluate and resuspend50µlwater. Residual gel/column fractions remain separate physical workup material.

🟢 NEBNextUltraII E7645L preparation uses a1/10adapter dilution and seven PCR cycles. Historical full kit/adaptor/primer/end geometry remains unassembled rather than inherited from a current kit page. Qubit/TapeStation QC, equimolar pooling and NovaSeqPE50 follow. Source biological replicates each pool three technical replicates; exact replicate-pool allocation and indexes remain unassigned in the partial graph. Read filters and coverage normalization do not physically remove DNA.

The cited detailed protocol is DOI10.21203/rs.3.pex-2562/v1. The existing standard handler returned a Cloudflare barrier without an original; revision identity remains unchecked. A current export cannot stand for v1. Source-specific library oligos and linked historical components remain ordinary deferred curation, not confirmed missing disclosures.

## PCR substrate after library-adapter preparation

The Methods name the NEBNext E7645L workflow. The private model carries a representative adapter-bearing duplex region into the seven-cycle PCR, with symbolic arms and insert sequence. The exact study adapter choice, indexing primers and cited step-by-step protocol details remain open.

The [historical NEBNext E7645 manual](https://www.neb.com/-/media/nebus/files/manuals/manuale7645.pdf?rev=8b4c7f67ccca4b4a805ceed982ef49b6)
shows end repair, phosphorylation and dA-tailing before ligation. Its
Figure 1 shows the compatible dT adapter end, and Table 2.1 gives a
tenfold dilution for the range that includes the study's 50 ng input.
The model shows this kit reference at the ligation step. Native adapter
orders and the ligated junction remain open. USER opening applies to
the hairpin option in the guide. The study's adapter selection and
specific pre-PCR recovery path remain unassigned.

The published [DPC-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11098753/)
report paired-end 50-base NovaSeq sequencing after library QC and equimolar
pooling. The sequencing plan records 50 cycles for each read. Index cycles
and sequence positions remain open.

The [NEB E7645/E7103 manual, v7.0_9/22, section 5](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7103-e7645.pdf)
documents post-amplification bead cleanup and elution for this kit family.
The article gives the kit catalog number and study-specific adapter dilution and
cycle count, but gives no manual revision or post-PCR cleanup details. The
vendor section therefore remains a reference for the occupied cleanup
boundary. Study-specific bead selection, cleanup ratio and eluate remain
unverified.

## Immediate wild-type RPE-1 libraries and archived mate spans

The ArrayExpress SDRF identifies three paired genomic libraries
`wt_0h_1–3` from wild-type RPE-1 cells collected without recovery after
formaldehyde exposure. Their runs are ERR12706034–36. The original
run records name the DPC-seq design and identify NextSeq 500. Each
mate has a variable deposited span around 50 bases. The published
Methods and DPC-specific ArrayExpress protocol P-MTAB-139257 instead
describe NovaSeq paired 50-cycle acquisition. P-MTAB-139256 matches the
published library-preparation scope and names E7645L, the adapter
dilution and seven PCR cycles. The recorded sequence lengths leave
the programmed cycle mask and deposited-read processing open.
Native adapter stock, USER applicability and occupied primer sites
remain open. The publisher PDF route for Protocol Exchange v1 remains
inaccessible. The exact author-posted version supplies the library stages
checked below. No reads were sampled.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11098753/) ·
[ArrayExpress E-MTAB-12912](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-12912)


## Technical DNA pooling and kit cleanup

In the author-posted text of Protocol Exchange v1 (DOI
10.21203/rs.3.pex-2562/v1), library preparation starts by combining
quantified technical DPC DNA fractions at equal molar contribution.
This pool enters the first ethanol precipitation. The later sequencer
pool combines finished libraries. Step 34 specifies the E7645L
continuation without an additional kit size selection. The E7645 guide
supplies a compatible cleanup path. The earlier preparative gel selection
remains part of the retained route. The native adapter stock and USER
condition remain open.
[Author-posted Protocol Exchange v1](https://www.researchgate.net/publication/378280586_DPC-seq_enables_genome-wide_monitoring_of_DNA-protein_crosslink_induction_and_repair)

## Library assembly review (2026-12-21)

🟢 Published Methods (PMC11098753 line 319): library preparation with the NEBNext Ultra II DNA Library Prep Kit (E7645L) using a 1/10 adaptor dilution and seven PCR cycles; equimolar pooling and NovaSeq PE50. ArrayExpress E-MTAB-12912 records no adaptor or index fields.

🟡 The 1/10 dilution is the E7645 setting for the NEBNext hairpin adaptor, which is opened by USER before PCR. Under the 2026-12-20 rule for standard vendor chemistry the schematic draws the NEBNext hairpin adaptor, USER opening, the NEBNext Universal PCR Primer and an NEBNext Index Primer, and the standard Illumina Read 1, Read 2 and Index 1 primers from `lib/illumina.py`, all marked inferred. The final library is {{= len(chem.FINAL_LIBRARY) }} nt with a 24-nt insert placeholder.

🔴 The NEBNext oligo set (single or dual index) and the index members and cycles are not reported. The page draws the single-i7 pair and states that a dual-index set would add an i5 window between P5 and Read 1. The NovaSeq (Methods) versus NextSeq 500 (SRA records) instrument discrepancy is shown on the page.
