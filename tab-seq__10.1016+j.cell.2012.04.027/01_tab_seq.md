# TAB-seq — TET-assisted bisulfite sequencing

## Sources read

- 🟢 Yu *et al.*, “Base-resolution analysis of 5-hydroxymethylcytosine in the mammalian genome,” *Cell* (2012), DOI `10.1016/j.cell.2012.04.027` (defining paper).
- 🟢 Yu *et al.*, “Tet-assisted bisulfite sequencing of 5-hydroxymethylcytosine,” *Nature Protocols* (2012), DOI `10.1038/nprot.2012.137` (open author manuscript, PMCID: PMC3641661).

## Molecular interpretation

- 🟢 Sonicated genomic DNA receives C, 5mC and 5hmC conversion controls.
- 🟢 T4 β-glucosyltransferase protects 5hmC as 5gmC. Excess recombinant mTet1 then oxidizes 5mC to 5caC while 5gmC remains protected.
- 🟢 Bisulfite converts unmodified C and 5caC to U. After amplification, original C and 5mC read as T, whereas original 5hmC reads as C.
- 🟢 The published Extended Experimental Procedures ligate methylated (5mC) Illumina TruSeq Genomic DNA adapters before bisulfite conversion (see the 2026-12-21 section below). The companion protocol cites Illumina guide 15021861_A for the same standard chemistry and requires measuring protection and oxidation efficiencies from spike-ins.

## Final readout

TAB-seq directly reports 5hmC as retained C. It has the opposite biological target from oxBS-seq, which retains 5mC as C.

## Bounded curation round 3 (2026-10-16)

Inspected: Published PMC3589129 JATS70–74, TAB-Seq of model DNA and specific loci.

Historical model correction (superseded below): this pass labelled oxidized 5mC as 5caU. The current physical bisulfite state is U, U and protected 5gmC; C/T belongs to the later amplified sequencing readout. Replaced unsupported source-wide adapter/primer absence claims with unverified model geometry.

Deferred: Original Extended Experimental Procedures and WGBS precursor, full enzyme/adapter order, spike-in controls and read acquisition; later published protocol scraper hits not promoted as defining2012 oligos. This capped pass does not establish a complete source review or publication-wide absence.


## Bounded native migration (2026-10-18, batch07)

Inspected 2 originals: Defining PMC3589129 ExperimentalProcedures144–146; published Nature Protocols2012 PMC3641661 overview37–44, steps15–18/text484–520, whole-genome25B/text675–688 and publication metadata. Mandatory bundle scraper reviewed.

Replaced hybrid/default library recipes with local source-owned graph. Primary glucosylation60min and oxidation90min, PK/BioSpin30/QIAquick PCRPurification are explicit; companion80min and NucleotideRemoval are separately scoped ordinary protocol differences. Correct physical bisulfite substrate U/U/5gmC feeds PCR; normal daughter T/T/C and retained modified originals are distinct. No canonical TruSeq/index/primer shell or locus-specific PfuTurboCx enzyme is assigned to whole-genome libraries. Companion publication is2012;2013 is later PMC deposition.

Deferred: Historical Illumina WGBS guide15021861_A explicitly linked by25B, not inspected; native endprep/adapter order, exact amplification reagents and sequencing acquisition remain bounded; Defining original extended procedures, complete control repertoire and linked assay details beyond inspected sections. This capped pass does not establish complete review or source-wide absence.

## Sequence audit (2026-12-03)

The Cell paper’s genome-wide results reports sequenced, PCR-amplified lambda DNA domains as conversion controls (PMC3589129 JATS line 78). The later companion protocol’s Table 1 gives the primer pair for a 1.64-kb pUC19 5hmC spike-in, which it uses for genome-wide sequencing (PMC3641661 lines 71–89, 420–424 and 1130–1138). The companion also gives a 290-bp pUC19 control for a separate cloning assay. Neither companion primer pair has established applicability to the original study’s lambda controls.

The authors’ patent US9611510B2 describes H1 spike-in controls and a whole-genome library workflow using methylated TruSeq adapters before bisulfite conversion, PfuTurbo Cx amplification and paired-end HiSeq sequencing. The original Cell Extended Experimental Procedures remain inaccessible in this review, and the patent identifies an adapter family without assigning exact oligos. [US9611510B2, “Library Generation” and “TAB-Seq Library Sequencing”](https://patents.google.com/patent/US9611510B2/en).

Companion Step 25B(i) cites Illumina document 15021861 Rev A. The available Illumina download is Rev B. The exact original study lambda amplicon and library oligos and the cited Rev A procedure remain open. [Illumina download listing](https://emea.support.illumina.com/downloads/wgbs_for_methylation_analysis_guide_15021861.html).

## Physical base states in the workflow

The reaction panels now draw the source-described C, U and T bases at each
representative site, with explicit labels for modified cytosines and symbolic
flanks. UDP-glucose enters glucosylation as the molecular donor, separately from
the buffer. The PCR output shows the daughter DNA base states while the
physical modified templates remain a separate unresolved population.

The cited Rev A URL and publisher supplemental attachment routes were retried.
They did not return the needed originals. The entry remains disabled pending
the original preparation sources and whole-genome library oligo assignments.

## Human H1 library preparation before bisulfite

The source authors' patent describes the human H1 conversion controls and
gives the associated whole-genome library sequence of operations: end
repair, adenylation, attachment of methylated TruSeq genomic adapters and
gel recovery before bisulfite conversion. The private workflow now shows
those steps as an inferred H1 reference and carries the selected physical
gel fraction into conversion. The exact study adapter orders, paired ends
and methylated positions require the original Extended Experimental
Procedures and the cited Illumina Rev A guide. No public sequencing reads
were sampled.
[Source-author patent, H1 controls and Library Generation](https://patents.google.com/patent/US9611510B2/en)

Illumina WGBS guide 15021861 Rev B (pp. 10–12) specifies phosphorylated,
blunt repair products, opposed fragment 3′ dA tails and the methylated
adapter’s complementary 3′ dT. The private ligation view shows that
contact and the locally sealed product as a reference. Companion Step
25B(i) still points to the Rev A PDF on the Oregon State host. The
cited URL and the corresponding filename on Illumina's legacy host did
not return the PDF in this pass. The archive index was inaccessible
through the web reader. The download listing leads to Rev B, whose
printed revision was checked. The actual study adapter order, methylated
positions and sealed junctions remain unassigned.
[Illumina WGBS guide, Rev B](https://sapac.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_legacy/WGBS_for_Methylation_Analysis_Guide_15021861_B.pdf)

## Whole-genome PCR in the H1 reference

The same source-author *Library Generation* example used to model the
human H1 preparation specifies PfuTurbo Cx Hotstart DNA polymerase and
qPCR-guided cycle selection after bisulfite conversion. The inferred
whole-genome PCR panel now identifies this catalyst. Its input still
carries the physical converted bases and the unassigned adapter ends.
[Source-author patent, H1 controls and Library Generation](https://patents.google.com/patent/US9611510B2/en)

The accessible Illumina Rev B guide describes two primers annealing to
the adapter ends and supplied together in one TruSeq DNA Sample Prep
Kit v2 PCR Primer Cocktail. This describes the vendor reference. The
cited Rev A PDF still failed retrieval, and the original Cell
supplement and selected PCR footprints remain open.
[Illumina WGBS guide Rev B, pp. 17–18](https://sapac.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_legacy/WGBS_for_Methylation_Analysis_Guide_15021861_B.pdf#page=17)

The 2012 oxidation reaction supplies ferrous iron and α-ketoglutarate alongside recombinant mTet1. The schematic now shows the paired DNA windows during glucosylation, oxidation and recovery before adapter preparation. Only the informative cytosine position is assigned, and the original WGBS oligo orders remain unresolved. [Yu et al., Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC3589129/).

The H1 library example in the inventors' US9611510B2 “Library Generation”
section specifies Invitrogen MethylCode for conversion and KAPA Illumina
library qPCR on the converted adapter-ligated DNA to select the production
PCR cycle count. The inferred H1 route shows the analytical allocation
separately from the retained PCR template. No assay volume, primer
contact or fixed cycle count is assigned.
[Source-author patent, H1 Library Generation](https://patents.google.com/patent/US9611510B2/en)

Illumina WGBS guide 15021861 Rev B, “Enrich DNA Fragments,” specifies two
adapter-end primer functions in one TruSeq DNA Sample Prep v2 PCR Primer
Cocktail. The reference panel shows the two regional contacts on separate
denatured adapter-bearing strands with symbolic lengths and bases. The H1
example leaves the exact primer bodies and binding footprints unresolved.
The companion’s Oregon State link for Rev A and the associated PMC
supplement route still failed retrieval in this pass.
[Illumina WGBS guide Rev B, p. 17](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_legacy/WGBS_for_Methylation_Analysis_Guide_15021861_B.pdf#page=17)

### Paired-end H1 library finishing

The study's GSM882246 sample record confirms the H1 adapter ligation and
MethylCode preparation and specifies post-PCR agarose gel purification
followed by KAPA library qPCR. The graph follows the retained library
through both workups into paired-end HiSeq 2000 acquisition. The exact
library primer and adapter orders, run cycle lengths and index acquisition
remain unresolved.
[GSM882246, H1 human ES cells (paired-end)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM882246)

NCBI RunInfo links GSM882246 to SRX131673 and lists SRR449066 and
SRR449067 as paired HiSeq 2000 runs. Each averages 100 deposited
bases per spot. Both ENA run descriptors start the forward application
read at base 1 and the reverse read at base 51, giving the declared
forward span of 50 bases. The uniform reverse mate length, instrument cycles
and native index mask remain open.
[NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX131673)
[ENA SRR449066 XML](https://www.ebi.ac.uk/ena/browser/api/xml/SRR449066)
[ENA SRR449067 XML](https://www.ebi.ac.uk/ena/browser/api/xml/SRR449067)

## Source of the production amplification count

The source-author H1 whole-genome library example reports taking an
aliquot for KAPA Illumina library qPCR to choose the production PCR cycle
count. The graph now carries that measured decision into preparative PCR
while the analytical material stays separate. This applies to the H1
reference route. The historical Illumina guide revision and the Cell
supplement still govern exact oligo and run reconstruction.

### H1 post-PCR agarose fraction

GEO GSM882246 specifies 2% agarose gel purification followed by KAPA library quantification. The selected agarose fraction feeds DNA recovery and the recovered library then feeds quantification. The deposited statement does not identify a size window or extraction stock for this step. [GEO GSM882246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM882246)

## Two deposited files for each H1 run

The ENA file report lists both mate FASTQs for SRR449066 and SRR449067.
Both have a 100-base deposited total per reported spot, and the deposited
forward read span is 50 bases. This supports an inferred 50-base mean
for the reverse mate. The reverse mate’s uniform length, acquired cycle
mask and occupied primer remain open. This metadata pass did not sample
the sequence files.
[ENA run file report for SRX131673](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRX131673&result=read_run&fields=run_accession,library_layout,read_count,base_count,fastq_ftp&format=tsv)

## H1 reference window and archived read lengths

The recovered Cell Extended Experimental Procedures place the H1 control contribution before fragmentation and specify methylated adapters, MethylCode conversion and separate qPCR assessment. The study method reports 2 × 101 sequencing. Both exact H1 archive runs store 50 bases per mate. The reference cartoon uses hg18 chr6:31,244,091–31,244,097 in the Fig. 2A POU5F1 range and shows possible CpG states. No observed modification is assigned.
[published cell extended procedures](https://ars.els-cdn.com/content/image/1-s2.0-S009286741200534X-mmc1.pdf) · [pou5f1 h1 native reference window](https://api.genome.ucsc.edu/getData/sequence?genome=hg18;chrom=chr6;start=31244000;end=31244100)


## Methylated TruSeq library and publication review (2026-12-21)

Sources read: the published Cell PDF served as `1-s2.0-S009286741200534X-mmc1.pdf`. It contains the
article as published and its complete Supplemental Information (Extended Experimental Procedures
and Figures S1–S7), as its Supplemental Information statement says. The PMC author-manuscript
supplement copies (NIHMS375032 supplements 01 and 02) are therefore not used.

🟢 Library Generation (p. S3): 500 ng–1 µg treated DNA is end-repaired, adenylated and ligated to
methylated (5mC) adapters ("Illumina TruSeq Genomic DNA adapters") by standard Illumina protocols.
Fragments with 200–600 bp inserts are gel-purified, converted with MethylCode and amplified with
PfuTurbo Cx Hotstart. Library qPCR chooses the cycle number. TAB-Seq Library Sequencing: HiSeq 2000,
TruSeq PE cluster kit v3, 2 × 101 bp.

🟡 Under the 2026-12-20 standard-vendor-chemistry rule, the schematic draws the vendor-printed TruSeq
universal and single-index adapter strands (Illumina Adapter Sequences #1000000002694, via
`lib/illumina.py`) as inferred. Every adapter C is 5mC, so the adapter arms keep their sequence through
bisulfite while insert C and 5caC become U. Illumina does not print the PCR Primer Cocktail orders,
so the outer P5/P7 primer contacts are inferred. Read 1 and Read 2 use the TruSeq sequencing primers.
The guide revision cited by the companion protocol (15021861 Rev A) is not needed for this standard
chemistry.

🔴 Not reported: the H1 index member and whether the index was read. The deposited H1 runs store 50 +
50 bases against the published 2 × 101 setting; they may have been trimmed.

The scraper hits in mmc1 are locus-specific primers for the Ion Torrent, cerebellum and spike-in
assays. They are not genome-wide library oligos.
