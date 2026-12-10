# ChRO-seq — research notes

Chu *et al.*, *Nature Genetics* (2018),
[10.1038/s41588-018-0244-3](https://doi.org/10.1038/s41588-018-0244-3),
[original author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC6204104/).

## Sources and scope

- 🟢 Original article Methods: chromatin isolation, ChRO library preparation and mapping
  (`s41588-018-0244-3_PMC6204104.xml.txt`, lines 150–158), plus the actual external-link
  inventory and references 27–28.
- 🟢 Original Supplementary Table 1, first sheet of the MOESM3 workbook (text lines 1–40):
  sample/replicate-specific run-on method and “Unique molecular index barcode” column.
- 🟢 Mahat *et al.*, *Nature Protocols* (2016),
  [10.1038/nprot.2016.086](https://doi.org/10.1038/nprot.2016.086): original PRO-seq
  overview, Table 1 and the adapter/end-repair steps. This is the explicitly cited
  predecessor, not proof that every ChRO library used unchanged oligos.
- 🟢 Supplementary Notes 1–7 and the table legends were read for referring scope: assay
  comparisons, biological analysis and the dREG-HD computational method. This does not
  constitute a complete visual audit of the 30 supplementary figures or all result tables.

The oligo scraper was run on the complete bundles before source reading. Its output
is a reading aid, not proof that source information is absent.

## Source-owned ChRO route

1. 🟢 NUN isolation retains a chromatin pellet, followed by washes and sonication in
   chromatin storage buffer to suspend the pellet. The source retains engaged polymerases.
2. 🟢 Run-on supplies ATP and GTP with biotin-11-CTP and biotin-11-UTP in Sarkosyl-containing
   buffer (2× buffer with 300 mM KCl and 1% Sarkosyl, mixed 1:1 with chromatin; 37 °C,
   5 min). The nascent RNA acquires affinity labels during extension; those labels are
   not UMIs and have no assigned eight-base length.
3. 🟢 Trizol LS stops the reaction; GlycoBlue-assisted recovery yields RNA, heat-denatured
   at 65 °C for 40 s. ChRO then uses base hydrolysis (0.2 N NaOH, on ice, 8 min), intended
   to yield 40–100-base RNA fragments.
4. 🟢 First streptavidin capture and Trizol release recover biotin-containing RNA.
5. 🟢 The 3′ RNA adapter is ligated using the source M0204L reagent.
6. 🟢 Second streptavidin capture is followed by RppH decapping, PNK 5′ phosphorylation
   and Trizol purification. The cited predecessor makes the intervening bead release
   explicit; these steps prepare RNA for 5′-adapter ligation.
7. 🟢 Ligate the 5′ RNA adapter, then perform the third streptavidin capture/recovery.
8. 🟢 Reverse transcription (source 18080-044) and PCR (M0491L) generate an Illumina-compatible
   library. The defining article names NextSeq 500, but no universal cycle mask is selected
   by this model.

The local graph declares all three captures, both adapter ligations and their source
order. Extraction and binding/wash removed fractions have physical discard fates; these
are not computational deduplication or a guarantee that every unbound molecule lacks label.
The graph does not infer an exact adapter-ligation or PCR geometry from a finished endpoint.

## ChRO and leChRO differ

🟢 **leChRO is length-extension ChRO.** RNase cocktail replaces the RNase inhibitor during
initial isolation; post-run-on hydrolysis is omitted. It is not an extra linear-amplification
branch. The previous note's description was a repository error and has been corrected.
This page's reaction graph shows the ChRO branch and annotates the leChRO differences.

🟢 Source mapping interprets the nascent RNA **3′ end from the read 5′ end** in ChRO, and
RNA **5′ end from the read 3′ end** in leChRO. These are read-orientation statements, not
an assignment of an arbitrary modern sequencing-primer family.

## Oligos and identifiers

🟢 Mahat 2016 Table 1 prints these **predecessor** oligos:

- VRA3: `5′-pGAUCGUCGGACUGUAGAACUCUGAAC-/Inverted dT/-3′`.
- VRA5: `5′-CCUUGGCACCCGAGAAUUCCA-3′`, unphosphorylated at its 5′ end.
- RP1, for RT and PCR: `5′-AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA-3′`.
- RPI-n: `5′-CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA-3′`.
  Its six Ns are a **sample index**, not the optional ChRO molecule identifier.

🟢 The ChRO article says some libraries have a molecule identifier in the first six
sequenced bases. Original Table 1 actually marks samples, including `UMU94-13_leChr`,
`GBM-88-04_Chr` and `PDX-88-04_P57`, among others. Marks vary between replicate/subsample
rows. Blank cells and combined rows do not define an immutable ordered adapter identity.
The previous statement that sample membership was undocumented was incorrect.

The public page lists predecessor sequences without assigning them unchanged to every
ChRO sample. The endpoint retains molecular roles while exact study-specific adapter arms,
UMI-bearing variants, primer sites and run masks remain open model questions. This does
not assert that those details were never published.

## Bounded pass 2026-10-17 (round 08)

Re-read article Methods lines 148–158 and Supplementary Table 1 (MOESM3 sheet 1 header and
UMI column), and Mahat 2016 procedure steps 55–82 (second/third enrichments repeat steps
23–48, including the Trizol release from beads; the 5′ ligation reuses the step-52 ligation
mix). The graph order agreed with these passages. The run-on and hydrolysis condition labels
were completed from Methods line 154. The ChRO article does not name the 5′-adapter ligase,
the adapter/primer variants, PCR cycles or read lengths; these remain open model
questions. This is not a claim that they were never published.

## Remaining source obligations

The published references 26 and 27 are Wuarin and Schibler's 1994 chromatin-isolation
method and the 2016 PRO-seq protocol, respectively. The article also directly links GSE117832 and the Danko-Lab PRO-seq
processing pipeline. The review ledger records actual original-source retrieval and reading
scope. An unspecified manufacturer protocol is an unresolved source identity, not an
invented unavailable document. Full supplementary visual/result-table scope and relevant
linked material still require bounded dispositions and independent original readings.
No missing-information claim is accepted at this checkpoint.


🟡 Both ligation views show the regional donor and acceptor ends. The
first pairs the RNA 3′ hydroxyl role with the inferred adapter phosphate
role. The second uses the RNA 5′ phosphate installed by PNK and the
inferred adapter hydroxyl role. PCR references the resulting incoming
cDNA. Exact study adapter and primer identities remain open.

## Jurkat source linkage and representative 3′ adapter

🟢 The original study GEO family export records Jurkat chromatin run-on replicates
GSM3309956 and GSM3309957 as ChRO-seq. Their extraction-protocol fields delegate
PRO-seq library preparation to Kwak et al. (2013). That paper’s original Supporting
Online Material, pp. 2–3, gives the reverse 3′ adapter for the first PRO-seq
ligation as 5′-phosphorylated VRA3 with an inverted dT at 3′. It gives two
choices for the later 5′ adapter, both downstream of that common first ligation.
Mahat et al. (2016), Table 1, prints the same VRA3 sequence and modifications.
[GEO Jurkat record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3309956)
[Kwak et al. original supplement](https://www.cecerelab.com/_files/ugd/594009_926d2d49ebf94caa8e6cf707c2f4846a.pdf)

🟡 The schematic selects the Jurkat ChRO branch and displays the inherited
VRA3 adapter as an inferred regional product. The later read screen below
resolves the selected 5′ adapter interval. Exact stocks, complete primer
orders and application to clinical or UMI-bearing libraries remain open.
The defining ChRO RNA end-repair steps govern the Jurkat route.


The individual GEO sample records connect Jurkat ChRO-seq replicates to
raw SRA experiments SRX4480700 and SRX4480701. The accompanying bigWigs are
processed alignments. The bounded read check below uses the original
FASTQs linked to those experiments.
[GSM3309956](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3309956) ·
[GSM3309957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3309957)

## Manufacturer PCR method in the version of record

The published Methods (publisher PDF extracted lines 2109–2113)
specify Q5 High-Fidelity DNA Polymerase M0491L and refer to NEB for the
amplification protocol. Illumina names the NextSeq sequencing platform.
An earlier source-review entry followed the accepted JATS manuscript's
reference to an unspecified Illumina library protocol. The final
published wording governs the model.

The current NEB M0491 PCR document lists dNTPs and reaction buffer and
describes the amplified products as blunt-ended duplexes. The schematic
shows that geometry for a representative complete Q5 product. Actual
primer orders and contacts, cycle count, and historical vendor revision
remain open. The [Wuarin and Schibler Methods, p. 7219](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/8ea7/359256/0221a9fc3322/molcellb00011-0193.png)
and [p. 7220](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/8ea7/359256/39b085bab8ab/molcellb00011-0194.png)
confirm that sedimented chromatin is retained separately from released
material. The published ChRO Methods govern its Jurkat workup.
The Mahat 2016 supplement and the FASTQ evidence were reviewed in the
later Jurkat 5′ adapter check below.
[Published article](https://doi.org/10.1038/s41588-018-0244-3)
[NEB M0491 PCR protocol](https://www.neb.com/protocols/pcr-using-q5-high-fidelity-dna-polymerase-m0491?device=pdf)

## Primer contact in the cited TruSeq option

The two original Jurkat sample records delegate library preparation to
Kwak et al. (2013). Its PRO-seq supplement describes two alternatives.
The TruSeq option uses RP1 for reverse transcription and combines excess
RP1 with an indexed RPI primer for PCR. The other option uses GX2/GX1.
The companion panel checks the shared 21-base RPI 3′ contact on the
single-stranded cDNA derived under the TruSeq option. The ChRO-seq
Methods specify Q5 for PCR. The sample records leave the historical
primer option and indexed oligo unassigned, so the checked contact
remains conditional. No reads were sampled.
[Cited PRO-seq method](https://doi.org/10.1126/science.1229386)
[Original Jurkat sample GSM3309956](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3309956)

## Reverse transcription in the cited GX option

Kwak et al. Supporting Online Material, p. 3, prints the alternative GX
5′ adapter and GX2 reverse-transcription primer. The new conditional panel
pairs GX2 to the shared VRA3 end and follows the selected cDNA copy toward
the GX 5′ adapter. The supplement uses carried-over GX2 with GX1 in PCR.
Exact GX1 ordering, contacts on the actual Jurkat cDNA and the option used
for either replicate remain open. No reads were sampled.
[Cited PRO-seq Supporting Online Material](https://www.cecerelab.com/_files/ugd/594009_926d2d49ebf94caa8e6cf707c2f4846a.pdf)

### Paired Q5 product

The [ChRO-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6204104/) name Q5 M0491L for cDNA amplification. The [NEB Q5 PCR guidance](https://www.neb.com/protocols/pcr-using-q5-high-fidelity-dna-polymerase-m0491?device=pdf) describes blunt products. The representative PCR output therefore draws both paired strands with blunt termini, using placeholder widths for the unassigned sequence. This view does not assign a study primer or adapter order.

## Wash before first streptavidin release

The defining Methods (PMC JATS line 154) explicitly refer the first
streptavidin wash to Mahat et al. 2016. Steps 25–30 of that protocol
separate removal of unbound liquid from the high-salt, binding-buffer,
and low-salt washes. The graph now tracks capture and bead washing
separately before Trizol release. The defining ChRO hydrolysis
conditions continue to govern the upstream step.
[Defining paper](https://doi.org/10.1038/s41588-018-0244-3) · [Cited method](https://pmc.ncbi.nlm.nih.gov/articles/PMC5502525/)

## Jurkat acquisition records

SRA RunInfo maps the two Jurkat experiments SRX4480700 and SRX4480701
to SRR7616133 and SRR7616134, respectively. Both records identify
single-end NextSeq 500 sequencing with a mean read length of 76 bases.
The original ENA descriptors each identify one forward application read
starting at deposited base 1 and give no terminal boundary.
The schematic records one acquired genomic read and keeps the physical
cycle and index settings open. The deposit statistics provide no adapter
assignment. No reads were sampled.
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX4480700%2CSRX4480701) ·
[SRR7616133 ENA descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR7616133?format=xml) ·
[SRR7616134 ENA descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR7616134?format=xml)

## Source follow-up

Mahat et al., published PRO-seq procedure steps 144–146, reserve a separate aliquot of the recovered library for Qubit or Bioanalyzer quantification. The ChRO-seq Methods delegate closely related library preparation to this route. The figure now gives the reference allocation with the remaining library proceeding to sequencing. The exact aliquot and instrument used for the selected Jurkat libraries remain open.

## Source follow-up

The defining chromatin run-on Methods (PMC6204104 JATS line 154) distinguish Trizol LS stopping and extraction from GlycoBlue-assisted visualization of the recovered RNA pellet. The graph records GlycoBlue as a physical component of the extraction/recovery, separate from the Trizol condition. Residual carrier amount and exact RNA recovery remain open.

The ChRO-seq diagram carries the quantification aliquot through a separate measurement using the Qubit or Bioanalyzer option in the cited procedure. The library continuing to the run bypasses that branch. The Jurkat sample record leaves the actual aliquot, instrument and measurement unassigned. [Mahat et al., steps 144–146](https://pmc.ncbi.nlm.nih.gov/articles/PMC5502525/)

The 5′ adapter ligation now presents the recovered phosphorylated
RNA with its existing VRA3 junction and 3′ block. The drawing marks
the 5′ contact without dropping the previously ligated 3′ adapter.
The VRA5 sequence assignment below supplies the depicted 5′ adapter body.

The two conditional primer panels carry forward the nascent RNA and
3′ VRA3 regions from the depicted third capture. Each substitutes its
own candidate 5′ adapter and retains the 3′ blocking group. The VRA5
branch has the read support described below. Exact primer orders remain open.

## Jurkat 5′ adapter assignment from deposited reads

The two Jurkat GEO records cite Kwak et al. for PRO-seq library
preparation without naming a 5′ adapter. That supplement gives the
TruSeq VRA5 and GX alternatives. The published Mahat PRO-seq supplement
gives reagent mixes, while its main Table 1 specifies VRA5. The Danko
2015 citation in GEO supplies nuclei extraction. Chu et al. supply the
selected ChRO workup and Q5 amplification. The scope of these sources
was checked before inspecting the reads.

ENA identifies SRR7616133 and SRR7616134 as single-end FASTQs from the
two selected Jurkat samples. GEO describes the processed bigWigs.
Its processing field does not say that the deposited FASTQs were
adapter-trimmed. An exact motif screen of the first 50,000 76-base reads
from each FASTQ found the full VRA5 reverse complement
`TGGAATTCTCGGGTGCCAAGG` in 36,628 reads from SRR7616133 and 29,966 from
SRR7616134. The complete GX 5′ adapter motif had zero matches in either
orientation in both subsets. Partial hits were not used for assignment.

Both deposits support the VRA5-derived interval now shown in the
schematic. The original RNA adapter body comes from the cited order,
and its complement is derived in the cDNA. Full primer orders, stock
lots, molecular occupancy and index acquisition remain open.
[SRR7616133](https://www.ebi.ac.uk/ena/browser/view/SRR7616133) ·
[SRR7616134](https://www.ebi.ac.uk/ena/browser/view/SRR7616134) ·
[Kwak supplement](https://www.hoewonkwak.com/_files/ugd/594009_926d2d49ebf94caa8e6cf707c2f4846a.pdf)

## Jurkat final library and first reading

The version-of-record Methods distinguish the nascent RNA 3′ end
reported by ChRO from the 5′ end reported by leChRO. The assembled
Jurkat page leads with the ChRO run and the retained representative
duplex. Both original ENA descriptors record a 76-base spot and a
single forward application read starting at base 1. Those are archive
fields. Instrument cycle settings and separate index acquisition
remain unassigned.

The adapter ligation views now follow both regions of the recovered
run-on RNA through the VRA3 and VRA5 junctions. The drawn sequencing
endpoint comes from the same representative Q5 product as the
submission step, with symbolic outer arms and read-supported VRA5.
The checked RP1 contact remains a reference for the VRA5-bearing
template. The separate GX comparator uses its own 5′ adapter.

## From the nascent RNA end to Read 1

The compact route starts at the first streptavidin-recovered Jurkat fragment.
It follows VRA3 ligation, phosphorylation, VRA5 ligation, RT copying and PCR
as one sequence-bearing route. The order of the library transformations follows
the published ChRO Methods and the positions of both adapter-derived regions
remain visible on the final duplex. The inferred VRA3 uses the PRO-seq
predecessor order. Earlier, separately documented Jurkat read evidence supports
the VRA5-derived interval, while the actual RT and PCR primer orders and
landing sites remain open. The matched ENA archives identify one forward
application read in a 76-base spot. The mapped 5′ end of that read identifies
the nascent RNA 3′ end.

The compatible TruSeq reference in the supporting diagrams now carries
the full RP1 and RPI-n orders. The Kwak et al. supplement pp. 2–3 describes
the RP1 RT/PCR and RPI option, and Mahat et al. Table 1 gives the RPI-n
order. The complete reference duplex is calculated by copying the
VRA5-bearing RT product with RPI-n, then copying that product with
carried RP1. Its six-base i7 window follows the predecessor order.
The Jurkat reads support the VRA5-derived interval, while the actual
outer primer sequences and index acquisition remain open.
[Published Methods](https://doi.org/10.1038/s41588-018-0244-3) · [Cited PRO-seq Table 1](https://doi.org/10.1038/nprot.2016.086)
