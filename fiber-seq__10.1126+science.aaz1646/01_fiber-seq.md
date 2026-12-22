# Fiber-seq — research notes

## Active native migration, 2026-10-18

The graph selects original2020 Hia5 marking of isolated nuclei:200U,10min at37°C, source0.8mMSAM in BufferA. It preserves both original genomic DNA strands with independent, unassigned methylation patterns. There is no invented poly(A)-like accessibility tract or fixed methylation mask. Protein/RNA populations and their digestion products are distinct from the marked DNA.

The source order is explicit: SDS stop; RNaseA/ProteinaseK50°C1h; first phenol/chloroform extraction and upper aqueous transfer; first sodium-acetate/ethanol precipitation overnight, pellet/70%ethanol wash/resuspension; second RNaseA37°C1h; second phenol/chloroform extraction; separate chloroform/isoamyl extraction; second ethanol precipitation1h, pellet/70%wash/resuspension; AMPure repurification; Megaruptor10–15kb target. These are successive physical recoveries, not one catch-all extraction node. Digestion does not itself physically discard RNA/protein products, and individual species-specific recovery remains unassigned.

Original2020 library preparation identity remains unassigned in the inspected passages. The SequelII system/version designation is not a preparation-kit identity. A bounded native PacBio preparation stage retains original modified DNA without importing the living bench protocol's SMRTbellkit3.0 repair/tailing/hairpin/nuclease recipe. The later25°C/commercial-Hia5 implementation is a distinct version, not a source discrepancy or proof of2020 execution. No arbitrary18base adapter, A/T ligation geometry, exact circular circuit, methylation copying or polymerase-entry polarity is supplied.

PacBio kinetics interrogate original modified template; a sequencer's normal DNA synthesis/read reporting is not inherited methylation on a copied preparative library. System1.0/Sequel,20U and untreated/deproteinized controls are separate source experiments, outside the selected graph. The original unassigned kit/geometry is a model boundary, not an accepted publication-absence claim.

This capped pass read 2 originals within the selected round and reran the mandatory bundle primer scraper. All historical review statuses and the independent two-reader missing-information gate are unchanged.

## Historical observations

The earlier material below retains its original scope; current source-owned declarations above replace family-selected geometry and later-version execution defaults.


## Sources read

- 🟢 Stergachis et al. 2020, *Science* 368:1449–1454, DOI [10.1126/science.aaz1646](https://doi.org/10.1126/science.aaz1646),
  defining paper (author-hosted PDF of the published article; main text pp1–6).
- 🟢 The article's Supplementary Materials (aaz1646_stergachis_sm.pdf, 22 pages; printed
  title, authors and DOI 10.1126/science.aaz1646 checked), hand-downloaded 2026-10-17.
  Materials and Methods read: MTase cloning/production, in vitro assay, 'AdMTase-seq'
  (nuclei and MTase reaction, text lines 76–150) and 'Fiber-seq' (lines 185–231).
- 🟢 GEO SuperSeries GSE146942 sample records (all 32 GSM, SOFT text), the data accession named in the article's data-availability statement; author-deposited sample treatment and extract protocols.
- 🟢 Fiber-seq bench protocol, linked by the authors' Fiber-seq documentation; current Hia5 and PacBio workflow.
- 🟢 PacBio SMRTbell prep kit 3.0 procedure, for the current PCR-free dumbbell endpoint.

## Molecular order

🟢 Hia5 methylates solvent-accessible adenines in intact nuclei using SAM. Protein-bound
DNA is protected, so the resulting m6dA pattern records accessibility and footprints on
individual native molecules. High-molecular-weight DNA is extracted without PCR. The
current workflow shears to long inserts, repairs and dA-tails the ends, ligates PacBio
hairpins, removes open molecules enzymatically, then anneals sequencing primer and binds
polymerase for circular-consensus sequencing.

## What the 2020 article itself states

🟢 Five nonspecific m6A-MTases were titrated on *Drosophila* S2 nuclei and compared with
DNase I–seq (AdMTase-seq, an m6A-immunoprecipitation readout of ~110-bp fragments, is a
separate validation assay, not the Fiber-seq library); Hia5 showed the highest
efficiency. Fiber-seq then treated S2 nuclei, built libraries by "polymerase chain
reaction–free library construction on high–molecular-weight DNA", and sequenced them by
PacBio CCS (fibers up to ~30 kb, mean 10.9 kb); K562 nuclei were profiled the same way.
The main text names neither the reaction conditions nor the SMRTbell kit.

## 2020 sample protocols in GEO GSE146942

🟢 Every Fiber-seq sample record (e.g. GSM4411218 "S2-DSRC Fiber-seq (500 U Hia5)",
GSM4411222–GSM4411225 K562) states: nuclei extracted with 0.05% IGEPAL in Buffer A
(50 mM Tris-HCl pH 8, 100 mM NaCl, 1 mM DTT) for 10 min at 4 °C; m6A-MTase
conditions "500 U Hia5 for 10min at 37C" (or 20 U for the low-dose samples); genomic
DNA "extracted then subjected to shearing and then PacBio library construction";
"PCR-free PacBio libraries were constructed using standard protocol"; "Long-read
PacBio HiFi/CCS sequencing" on Sequel or Sequel II. The AdMTase-seq validation samples
use 0.6–200 U of each MTase for 20 min at 37 °C followed by m6A immunoprecipitation
(antibody Millipore Sigma ABE572) and Illumina libraries. The article acknowledgements
say Hia5 was FPLC-purified in house from a donated plasmid (author PDF lines 670–675).

🟡 Version difference: 2020 marking at 37 °C versus 25 °C in the current bench protocol
(commercial Hia5). The page caveat states both; neither is called a source error.

## 2020 Supplementary Materials: the original Fiber-seq reaction

🟢 Nuclei: S2 cells in Buffer A plus an equal volume of cold 2× lysis buffer (0.1% IGEPAL
CA-630 in Buffer A), 10 min on ice, pelleted 350 × g; K562 nuclei "as previously
described". Fiber-seq used nuclei from 2.5 million S2 or 300,000 K562 cells, resuspended
in 57.5 µl Buffer A at 37 °C, with 1 µl MTase and 1.5 µl SAM (0.8 mM final), "with the
exception of using 200 units (2.5 μl) of Hia5", for 10 min. Stop: 3 µl 20% SDS (1%
final), then 130 µl Buffer A and 7 µl 20% SDS. RNase A and proteinase K for 1 h at 50 °C;
phenol:chloroform:isoamyl alcohol extraction and ethanol precipitation; a second RNase A,
phenol-chloroform and chloroform extraction and precipitation; AMPure re-purification;
Fragment Analyzer; Megaruptor shearing to 10–15 kb; PacBio library "using the Sequel II
System 2.0" (half of one K562 sample on System 1.0; 20 U replicates on Sequel I). No
SMRTbell prep kit is named. The deproteinized S2 control was marked as purified DNA with
500 U Hia5. The untreated S2 control was Covaris-sheared to ~1 kb, prepared with "Sequel
Sequencing Kit 3.0" and BluePippin size-selected.

🟡 Published discrepancy, shown on the page: the SM gives 200 U Hia5 for the main
Fiber-seq samples, whereas the GEO sample titles and characteristics give 500 U
(GSM4411218, GSM4411222–GSM4411224). The model lists both and does not choose.

The original supplement supplies the stop, extraction, QC and shearing steps.
The selected native-library handoff starts with this purified, sheared duplex.
Its exact preparation stock and junction chemistry remain open.
The workflow begins with isolated K562 nuclei. The supplement cites Thurman
et al. for their upstream isolation.
[Thurman et al., Nature (2012)](https://doi.org/10.1038/nature11232)

## Current bench protocol (later implementation)

🟢 The authors' bench protocol (fiberseq.github.io, Parts 2–5, read 2026-10-17)
isolates nuclei with IGEPAL, marks them with Hia5 and SAM (NEB B9003S) at 25 °C for
10 min, quenches with SDS to ~1%, extracts HMW DNA (Qiagen MagAttract or Promega Wizard
HMW), shears on a Megaruptor 3 (or g-TUBE), and follows PacBio SMRTbell prep kit 3.0
("Repair, Ligate, Nuclease"), then anneals sequencing primer and binds polymerase for
Revio. 🟡 These are current values, not the 2020 conditions.

## Interpretation boundary

The schematic follows endogenous K562 DNA in the 2020 Sequel II System 2.0
preparation. The visible DNA sequence is a short internal portion of the
published K562 CTCF inset in Fig. 5A, drawn with open genomic flanks. Individual adenine positions and protection patterns remain
unassigned. The historical adapter geometry and primer entry also remain open.

## Review trail

- 2026-10-17 bounded pass (round 2026-10-17-breadth-first-10): re-read the published
  article main text (author-hosted PDF text lines 90–146, 214–232, 425–445, 665–749);
  Supplementary Materials re-attempted and still HTTP 403; read the current bench
  protocol Parts 2–5. Added the SDS quench step and current-protocol extraction and
  shearing labels to the graph, and made the page caveat say which steps come from the
  later protocol.
- 2026-10-17 bounded pass (round 2026-10-17-deferred-followup-02): Science
  Supplementary Materials still unobtainable (science.org SM URL HTTP 403; Stergachis
  lab Science referrer link science.sciencemag.org/cgi/rapidpdf/368/6498/1449?ijkey=…
  HTTP 403; not in PMC or Europe PMC; OpenAlex closed with no repository copy; Harvard
  DASH no record; Churchman lab hosts only the article; no bioRxiv preprint found; the
  article's Zenodo citation 10.5281/zenodo.3743228 is analysis code). Read the GEO
  GSE146942 sample records instead; nuclei buffer, Hia5 units/time/37 °C, shearing and
  Sequel/Sequel II now labelled from them in the graph and caveat.
- 2026-10-17 bounded pass (round deferred-followup-03): Science Supplementary Materials
  now on disk (hand download, identity checked) and read (Materials and Methods,
  AdMTase-seq and Fiber-seq paragraphs). Graph inputs now carry the 2020 nuclei, Hia5,
  SAM, SDS stop, extraction and Megaruptor values; page caveat rewritten; added the
  200 U vs 500 U Hia5 discrepancy. SMRTbell kit and Sequel binding/sequencing kit for the
  2020 libraries remain unnamed.

## 2020 sequencing adapter interval

The published supplement sends sheared DNA into a PCR-free library for
Sequel II System 2.0. PacBio identifies System 2.0 as its October 2019
Sequel II acquisition release. The April 2020 checklist, 101-791-800 v02
p. 13, illustrates primer v4 for a contemporary amplicon sequencing setup.
That comparator leaves the genomic preparation kit and the study's
sequencing primer unassigned. The source also describes a Sequel II System
1.0 alternate and names Sequel Sequencing Kit 3.0 separately for the short,
untreated S2 control.

The inferred regional SMRTbell primer target is supported by PacBio's
101-742-600 Version 04, November 2021, p. 14. The comparison shows the same
15-base primer-target window in the 8A/8B and 96A hairpins. An earlier PacBio
patent shows the same target in the C1 hairpin (SEQ ID NO:8, with complementary
primer in SEQ ID NO:9). This local interval leaves the study's full hairpin,
native junctions and sequencing-primer entry unresolved.
[PacBio Sequel II releases](https://www.pacb.com/technology/hifi-sequencing/sequel-system/previous-system-releases/) ·
[PacBio 2020 sequencing setup checklist](https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Preparing-SMRTbell-Libraries-using-PacBio-Barcoded-Universal-Primers-for-Multiplexing-Amplicons.pdf) ·
[PacBio adapter comparison, p. 14](https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=14) ·
[PacBio patent US9290800B2](https://patents.google.com/patent/US9290800B2/en)

### Native acquisition and archive records

The instrument records sequence and polymerase timing across repeated passes
over the original duplex. Base consensus combines passes over one molecule.
For methylation, the authors map K562 reads to hg38, group subreads by
sequencing well and use `ipdSummary -identify m6A`. Their score threshold
depends on subread coverage, with an analysis minimum of ten subreads per
reported molecule. This filter supplies no instrument read length.

GSE146941 is the human arm of GSE146942. Official ENA metadata for K562 rep1
lists 36 subread FASTQ objects in GSM4411222/SRX7909608 and 32 in
GSM4411223/SRX7909609. The original NCBI experiment packages also list
36 and 32 original PacBio `subreads.bam` objects, respectively, named
`DS76915_run1` or `DS76915_run2` and partitioned by ZMW ranges.
The independent rep2 experiment GSM4411224/SRX7909610 lists 26 original
`DS76916` insert-subread BAMs. The inventories contain no polymerase
movies or adapter-scraps files for the three checked groups. One original
BAM header per group identifies the movies below. All three report
Sequel II Binding Kit 1.0
101-717-300 and report the 1.0 sequencing plate 101-644-500 under
`SEQUENCINGKIT`. These headers establish the 1.0 chemistry for the
checked movies. They leave the illustrated 2.0 branch and the
exact SMRTbell preparation stock unassigned.
[GEO human Fiber-seq series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146941) ·
[ENA K562 run 1](https://www.ebi.ac.uk/ena/browser/view/SRX7909608) ·
[ENA K562 run 2](https://www.ebi.ac.uk/ena/browser/view/SRX7909609) ·
[NCBI experiment packages](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=10344498,10344497,10344499&retmode=xml&rettype=full)

| Original BAM | Movie | BAM base caller |
|---|---|---|
| SRR11304357, `DS76915_run1.ZMW0_4588045.subreads.bam` | `m64049_190803_180659` | 5.0.0 |
| SRR11304393, `DS76915_run2.ZMW100009546_105513461.subreads.bam` | `m64049_190909_192340` | 5.0.0 |
| SRR11304425, `DS76916.ZMW103942438_111019436.subreads.bam` | `m64018_190624_145310` | 5.0.0 |

For each anonymous original object, the metadata check requested only
bytes 0–65,535 and decoded only the 864-byte BAM text header. No sequence
record was examined. The read-group kit fields do not encode the
preparative caps or the occupied sequencing-primer register. The listed
insert subreads omit those cap intervals.
[PacBio BAM format 5.1.0, read-group description](https://www.umassmed.edu/globalassets/deep-sequencing-core/pbce/bam-format-specification-for-pacbio--pacbiofileformats-5.1.0-documentation.pdf#page=3)
· [Binding Kit 1.0 stock table](https://www.pacb.com/wp-content/uploads/SDS-Sequel-II-Binding-Kit-1.0.pdf)
· [Sequencing Plate 1.0 stock table](https://www.pacb.com/wp-content/uploads/SDS-Sequel-II-Sequencing-Kit-1.0-4-reactions.pdf)

### Retained native duplex and source discrepancy

The sheared preparation carries two complementary native DNA strands into
the library step. Adenine modification patterns are left unassigned on
both strands. The compatible SMRTbell primer-target interval is a separate
regional reference with unresolved flanks and native junctions. The
supplement's K562 method gives 200 U Hia5, whereas the study's K562 archive
records GSM4411222–GSM4411224 report 500 U. The schematic follows the
supplement. Read sequences cannot distinguish these amounts.
[Published Fiber-seq supplement](https://www.science.org/doi/suppl/10.1126/science.aaz1646/suppl_file/aaz1646_stergachis_sm.pdf) ·
[GEO series GSE146942](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146942)

## Closed K562 template and polymerase setup

The published method shears the marked K562 DNA and uses PCR-free native
library construction for repeated PacBio circular-consensus passes. The
closed SMRTbell diagram follows that topology and carries both original
complementary strands into sequencing. The two hairpin caps close the
molecule, which has no free DNA termini. Their drawn shapes provide no
adapter length, sequence, or native insert–adapter junction assignment.
The reference 15-base target window stays separate from the K562 molecule.
[Published Fiber-seq Supplementary Materials, library preparation pp. 5–6](https://www.science.org/doi/suppl/10.1126/science.aaz1646/suppl_file/aaz1646_stergachis_sm.pdf)

The graph carries the closed complex onto a Sequel II SMRT Cell. The
reported study groups subreads by sequencing well and applies
ipdSummary to the interpulse durations. Its methylation score cutoff
depends on the number of supporting subreads. The acquisition retains
both native genomic strands.

The original analysis release starts from insert-subread BAM and uses
the detailed ipdSummary scores to call each base. The code counts mapped
subreads per well and excludes wells below ten. For score lookup it
clips coverage to the 12–37 range of the calibration tables. The K562
tables are specific to DS76915-run1, DS76915-run2 and DS76916. At a
coverage of 20, their thresholds are 18, 18 and 15, respectively. These
are computational criteria after adapter separation. The release
supplies no original polymerase movie or adapter-bearing file, and it
leaves the native library caps and primer contact unassigned.
[Stergachis and Haugen, original Fiber-seq analysis archive](https://doi.org/10.5281/zenodo.3743228)

PacBio’s April 2020 checklist depicts primer annealing and subsequent
polymerase binding for a compatible Sequel II library. The official
Sequel II Binding Kit 2.0 insert (product 101-789-500, document
101-811-600 Rev. 03, 2022) lists polymerase 2.0 and associated reagents.
Its inventory specifies no primer. The graph shows the two setup operations
as platform-based inferences. The K562 preparation stock, binding stock,
priming site and primer sequence remain open. The later insert establishes
its own product contents, while the actual 2020 kit revision remains open.
[PacBio 2020 checklist, p. 13](https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Preparing-SMRTbell-Libraries-using-PacBio-Barcoded-Universal-Primers-for-Multiplexing-Amplicons.pdf) ·
[PacBio Binding Kit 2.0 insert](https://www.pacb.com/wp-content/uploads/Insert-Sequel-II-Binding-Kit-2.0.pdf)

PacBio’s April 2020 multiplexed genomic-DNA training guide for the
same Sequel II chemistry specifies sequencing primer v2 (101-847-900)
and Binding Kit 2.0. The separately published long-amplicon protocol
specifies primer v4 with Binding Kit 2.0. These period comparisons
leave the K562 primer and prep stock unassigned.
[PacBio 101-884-000 v02, pp. 13 and 28](https://www.pacb.com/wp-content/uploads/Multiplexed-Library-Preparation-For-SV-Detection-Using-SMRTbell-Express-TPK-2.0-Customer-Training.pdf#page=28)

🟡 Since 2026-12-20 (standard-chemistry rule) the graph draws the
sequencing primer as the standard 15-base primer v4 3′ contact
`AACGGAGGAGGAGGA` (lib/pacbio.py), annealed once within the loop of the
standard SMRTbell hairpin already drawn on both caps. The study names no
primer; v2 and v4 are both period options for Sequel II 2.0, and the
diagram does not claim which was loaded. The polymerase binding kit is
likewise not named.

A separate endogenous bovine genomic benchmark used v4 for its CLR library
and v2 for its HiFi library while reporting Sequel II Binding Kit 2.0 and
Sequencing Kit 2.0 for both. This provides a concrete example of primer
choice varying within the acquisition release. It establishes no K562
reagent identity. The public K562 archive’s listed insert-subread FASTQs
leave the cap seams, primer landing and formulation unresolved. No reads
were sampled in this review.
[Eché et al., *Scientific Data*, Methods, PacBio Sequel II, p. 4](https://link.springer.com/content/pdf/10.1038/s41597-023-02249-1.pdf)

## Standard SMRTbell hairpin (2026-12-20)

Under the 2026-12-20 standard-chemistry rule, both caps of the closed library are drawn as the
standard SMRTbell hairpin (`{{= pacbio.SMRTBELL_HAIRPIN }}`, 9-base stem, 27-base loop carrying
the C2/v4 primer footprint), now in `lib/pacbio.py`. 🟡 The study does not print its cap, so the
hairpin is inferred. Blunt (Template Prep Kit 1.0) and A/T (Express) caps give the same closed
sequence in this orientation, so the open kit revision does not change the drawing. The occupied
sequencing-primer register remains open.
