# ProteinSeq: High-Performance Proteomic Analyses by Proximity Ligation and Next Generation Sequencing

Defining DOI: 10.1371/journal.pone.0025583. Status: capped source pass; incomplete private model, no finished public schematic.

Sources actually inspected:

- https://pmc-oa-opendata.s3.amazonaws.com/PMC3183061.1/PMC3183061.1.xml: `journal.pone.0025583_PMC3183061.xml.txt` — Published main Methods194–274 and overview112–150; source qPCR versus NGS branches distinguished.
- https://pmc-oa-opendata.s3.amazonaws.com/PMC3183061.1/pone.0025583.s012.docx: `journal.pone.0025583_supp_pone.0025583.s012.docx.txt` — Published TableS8, complete table including Index1–12/reverse/enrichment primers.

🟢 Published main identifies three affinity recognition events: bead capture, followed by two antibody–DNA probes and ligation. DNA attachment is via source 5′ or 3′ thiol-bearing oligos; full conjugation sites and probe polymers are unassembled. Sliding-splint design intends cognate ligation; this graph does not predict affinity specificity, occupancy or ligation yield.

🟢 Source operational route: 1.5h sample capture → two magnetic washes → 1.5h probe binding → two washes → AmpLigase/NAD/splint50°C10min → one bead wash → NGS universal PCR35cycles →24µL aliquot/index program →10µL aliquot/3-cycle enrichment →GFX column →199bp2%E-gel selection →qPCR quantification →groups of12indexed samples →GAIIx single-end95bases with6bp sample index. Source literal thermal programs retained; extra indexing cycles are not inferred.

🟢 The earlier qPCR validation recipe uses dUTP and15universal cycles. The NGS paragraph specifies dNTPmix and35cycles; its dNTP composition is left unassembled rather than copying the qPCR dUTP assumption. Original bead/protein/conjugate species are not automatically discarded by PCR. PCR DNA copies are conceptually distinct from protein-linked input. Only source magnetic/column/gel separations assign removal.

🟢 TableS8 primers, verbatim:

- Index1 forward: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCCGTGATGCGAAACCTGGTCCGGTATC`
- Index reverse: `CAAGCAGAAGACGGCATACGAGATCGATTCGAGAACGTGACTGC`
- Enrich forward: `CAAGCAGAAGACGGCATACGAGAT`
- Enrich reverse: `AATGATACGGCGACCACCGAGATCT`

🟡 Canonical P5/P7 prefixes are imported and checked against the whole printed primers. The Index1 six-base window is a structured sample index; analyte identity derives from source paired PLA arms, not a new UMI. Exact whole reporter/ligation/read-primer geometry is unassembled.

Component lineage: main Methods explicitly cites earlier solid-support preparation and probe conjugation methods; those originals remain deferred, so no recipe inheritance/import is established here. ProteinSeq is PLA ligation, not Olink PEA extension.

Deferred targets (not claims of absence):

- Published TablesS5/S6 and FigS1 original probe/splint geometry remain unreviewed; TableS3 source NGS probe concentrations. Actual TableS7 is the qPCR primer table, not a sliding-splint sequence table
- Source-cited bead/antibody conjugation predecessors (main refs19/29), full manufacturing and workup
- Full universal primer sites, complete reporter copy/ligation and read geometry; actual sample/index assignment

Verification: mandatory standard oligo scraper was run over each fetched source bundle; source pointers and relevant modifications were checked against the originals stated above. Local tests check transcription and consequential fraction/order distinctions; graph validation is separate from molecular/source completeness. No absence audit or absence acceptance.

Physical QC branch: analytical aliquots remain separate from the production preparation. MALDI matrix-exposed, qPCR-amplified, gel-analysed or Qubit-assayed material is not automatically pooled for sequencing. Selected source quantities are retained; unreviewed analytical allocation amounts stay unspecified.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Original TableS7 (`s011.docx`) is headed “PCR primer sequences” and its caption specifies multiplex SP-PLA with qPCR readout. It lists the named universal forward/reverse primer pair and the specific qPCR primers. It is not the sliding-splint sequence table previously assigned by the repository note/model; that attribution is corrected here. No conclusion about the disclosure of a splint follows from this correction. TablesS5/S6 and original FigS1 remain unreviewed in the closed pass. The main article205 refers jointly to TablesS5–S8; full probe/splint assembly is still unassembled.

🟢 Main252 requires independently prepared indexed products combined into seven groups of twelve indexes. The current representative preparation followed by a generic pooling label does not establish those independent producers or physical pooling arrays. Reconstructing the array is outside this bounded correction; the actual broad required full-reporter/linked-original item remains uncovered, and the gate remains blocked. No one-product relabeling is accepted as a completed source array, and no opaque endpoint or inventory is counted as full-assembly evidence.

The current pass inspected only published main197–262/FigS1caption270–272 and original TableS7/TableS8 DOCX XML. TableS8 whole NGS primer orders were checked; the qPCR dUTP/15cycle recipe is not substituted for NGS246 dNTPmix/35cycles. Existing physical aliquot/QC distinctions are retained. No public completion marker or new recipe is introduced.

### Indexing precursor

The 24 µl preamplification aliquot now carries a representative reporter duplex into indexing. Figure S3 places the sample index and bridge-PCR handles outside the preamplified region. The model uses the 3′ arms of the Table S8 Index 1 and reverse primers to derive inward sites on that reference. The source describes one indexing extension. The model shows two duplex classes, each with a new strand paired to its parental complement. The forward daughter carries the sample index and P5 tail, and the reverse daughter carries the P7 tail. The subsequent enrichment view gives the contacts on a reference with complementary copies of both tails. Index 1 is an example, and the reporter interior and precise strand population entering enrichment remain open. [Published library preparation](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0025583) · [Figure S3](https://doi.org/10.1371/journal.pone.0025583.s003) · [Table S8](https://doi.org/10.1371/journal.pone.0025583.s012)

### Enrichment after indexing

The selected indexing strands initially have unpaired tails. The
private companion view now shows that complementary copies of those
tails provide the two Table S8 enrichment-primer contacts. The
three-cycle Platinum Taq reaction consumes the actual 10 µL indexing
aliquot, with exact contact assignment limited to the conditional
duplex. The complete native reporter assembly, occupied precursor
and run geometry remain open. No reads were sampled.
[Published library preparation](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0025583) · [Table S8](https://doi.org/10.1371/journal.pone.0025583.s012)

### Sliding-splint ligation for probe pair 1

The rendered Figure S1 shows two adjacent 10-base contacts on its
RNA splint for pair 1. Tables S5 and S6 print the matching full DNA
probe strands. The private page now computes both contacts and
marks the sealed phosphodiester junction in a selected reporter
that continues into the bead wash. This local reaction leaves native
occupancy, antibody linkage chemistry, other pool members, and the
connection from the full reporter to its preamplified form open.
[Figure S1](https://doi.org/10.1371/journal.pone.0025583.s001) · [Table S5](https://doi.org/10.1371/journal.pone.0025583.s009) · [Table S6](https://doi.org/10.1371/journal.pone.0025583.s010)

### From the joined probe to preamplification

The Table S7 universal reverse primer pairs to the selected joined probe
1 reporter. Its first copy creates the opposite primer site. The private
view derives the selected preamplified duplex from these sites and
retains the probe 1 interior into the indexing aliquot. Table S7 labels
these orders for the qPCR assay. The NGS Methods identify the same
primer roles, but do not print their orders in that paragraph. The private
view therefore treats the contacts as a comparison and leaves the
native NGS primer assignments open.
[Published Methods](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0025583) · [Table S7](https://doi.org/10.1371/journal.pone.0025583.s011)

### NGS preamplification inputs and delegated sources

The published *Library preparation for sequencing* section specifies
uracil-N-glycosylase, Platinum Taq, a Fermentas dNTP mix and the acetate
buffer together in the 35-cycle reaction. The graph now includes all
four inputs. The dNTP composition and any uracil-containing substrate remain open. The 15-cycle
qPCR validation recipe is separate. [Published Methods](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0025583)

The defining *Solid support preparation* section delegates capture-bead
preparation to Darmanis et al. 2010. The cited article’s *Antibody
Immobilization on Microparticles* subsection describes attaching the
biotinylated capture antibody to washed streptavidin beads. Probe
conjugation is delegated separately to Söderberg et al. 2006, with the
ProteinSeq-specific PBS/EDTA reduction buffer and Sephadex workup stated
locally. The publisher indexes a Supplementary Protocol for that article,
but its conjugation procedure remains to be verified. Neither delegated
scope supplies the ProteinSeq NGS primer assignments, independent pooling
arrays or read geometry. [Darmanis et al. 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2830843/)
· [Söderberg et al. 2006](https://doi.org/10.1038/nmeth947)

The published ProteinSeq Methods describe bead capture of sample proteins and subsequent binding of antibody–oligo probes. The graph treats both as physical associations and keeps unbound material in each preparation until its separate magnetic wash. Conjugation details delegated by the source remain open.

The library quantification qPCR uses a separate analytical aliquot after the final gel selection. The indexed combinations are retained as sequencing library pools. Exact quantification primer orders remain open.

The published Sequencing Methods specify a distinct nucleotide contribution and special PCR buffer for both the indexing and enrichment mixes. Those source components now enter each reaction alongside its existing primer and polymerase inputs. Native contact and composition details remain open.

The defining sequencing paragraph identifies a 95-base single-end GAIIx acquisition. The computational section uses a six-base sample index for demultiplexing. The graph records the acquired Read 1 and leaves the index position and sequencing-primer landing open. [Published Methods, Sequencing and Sequencing data analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC3183061/)
