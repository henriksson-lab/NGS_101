# PAIso-seq — research notes

## Current native graph scope — 2026-10-18 batch11

Two originals were inspected: published PMC6876564 Methods144–160 (bulk/single
oocyte branches, extension/USER/RT/PCR/size selection/Sequel/read processing) and
original MOESM1 PDF SupplementaryTableS1, all native primer/15guide rows and
modification definitions. Mandatory scraper:64hits in6files. No new reading of
the later2022 protocol, vendor comparators or author repository was performed.
Those existing records remain historical evidence rather than current kit identity.

🟢 The selected bulkBC3 guide is protocol-owned. Klenow with dNTP extends the
originalRNA3′end with DNA, copying the barcode and RT-guide region beyond the
nativeRNA polyA tail. The product is covalent RNA–DNA, not newly transcribedRNA.
USER cleaves guideDNA at its two physicaldU sites; column recovery>200nt does not
by itself establish complete removal of every guidefragment. RT with the printed
primer and original2019 rGrG+G TSO produces actual switchedssDNA, which feeds
single-species KAPA PCR. The originalRNA/guide/RT/TSO lineages and their chemical
modifications are distinct from PCR daughters.

🟡 Two actual portions independently undergo1×PurePB>200bp and0.4×PurePB>2kb
selection, then equimolar contributions are physically pooled. Those overlapping
size classes are not falsely represented as disjoint bins; remaining unallocated
fractions have unresolved fates. The2019 SMRTbell kit version/end-preparation/
hairpin chemistry remains a scoped vendor boundary. A closed circuit retains the
source cDNA/complement and two unknown native hairpin roles; there is no invented
18ntN hairpin or A/T junction. Known sequencing-primer annealing, polymerase binding
and Magbead loading follow the native boundary. CCS≥10pass selection and ambiguous
barcode removal are computational operations, not physical purification.

Existing public Results-vs-TableS1 notices for dU/T7-vs-T8 spacing and nonidentical
TSO/RT/PCR handle descriptions remain. The exact sourceTableS1 ordering strings
win for depicted native reagents, without borrowing Smart-seq2 defaults.

Deferred: cited Smart-seq2 detailed RT conditions/native junctions, unversioned2019
SMRTbell vendor identity and internal operation/ends, hairpin/loaded-primer bases,
class-specific residual recoveries. Single-oocyte15-member pooling and later2022
workflow remain distinct alternatives. This pass accepts no absent information or
historical status upgrade.


## Sources read

- 🟢 Liu et al. 2019, DOI `10.1038/s41467-019-13228-9`, PMC full text and Supplementary Table 1.
- 🟢 Liu et al. 2022, DOI `10.1038/s41596-022-00704-8`,
  [author-uploaded detailed protocol](https://www.researchgate.net/publication/361976122_Transcriptome-wide_measurement_of_polyA_tail_length_and_composition_at_subnanogram_total_RNA_sensitivity_by_PAIso-seq),
  Table 2, Materials and steps 29–30.
- 🟢 [PacBio SMRTbell Template Prep Kit 1.0 insert](https://www.pacb.com/wp-content/uploads/2015/09/Insert-SMRTbell-Template-Prep-Kit-1.0.pdf), p. 1, component list: `Blunt Adapter` PN 100-348-100 and End Repair Mix.
- 🟢 [PacBio SMRTbell Express Template Prep Kit 2.0 overview](https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf), pp. 6 and 8: Overhang Adapter v3 has a T overhang and the kit uses A/T ligation instead of blunt ligation. These are kit-version comparators; neither is identified as the kit used in the PAIso-seq experiment.

## 2026-10-17 bounded pass

Re-read the published PMC6876564 JATS Results line 54 (Fig. 1a design paragraph) and
Online Methods lines 142–148 (bulk and single-oocyte library construction), Supplementary
Information PDF Supplementary Table 1 (text lines 688–745), and the article PDF text line
158 for the guide-oligo 3′ end. Reaction details now in the graph, all 🟢 from Methods
line 144: end extension with dNTP and Klenow fragment (exo−, NEB) on the BC3-2dU template
at 37 °C for 1 h; USER (NEB) at 37 °C for 30 min; RNA Clean & Concentrator-5 cleanup of
end-extended RNA (>200 nt), which is the represented separation of the short cleaved
guide fragments; KAPA HiFi HotStart ReadyMix PCR; Pure PB size selection at 1× (>200 bp)
and 0.4× (>2 kb) on separate aliquots, with equal molar contributions combined
before SMRTbell preparation. The selected size ranges overlap.

Published discrepancies (shown on the page):

- 🟢 Results (JATS line 54; PDF text line 158) prints the guide 3′ end as
  `5′-dUTTTTTTTdUTTTTTTT-3′` (seven T after each dU); every 2dU-BC row of
  Supplementary Table 1 prints `dUTTTTTTTTdUTTTTTTTT` (eight T). The model uses the table.
- 🟢 Results describes the guide, RT and PCR primers as "TSO minus triple G", but the
  table RT primer ends `…GAGTAC` and PCR primer `…GAGT`, not the `…GAGTACAT` left by
  removing `rGrG+G`. The exact table primers are drawn.

## Construct path

🟢 A barcoded oligo containing strategically placed deoxyuridines supports end extension over the RNA poly(A) tail. USER cleavage removes that oligo before reverse transcription. Template switching adds the opposite PCR handle, and full-length cDNA is converted to a PacBio SMRTbell. This preserves tail length and internal non-A residues in the same CCS read as the transcript isoform.

🟢 The TSO, RT primer, PCR primer, and all fifteen 2dU-BC extension oligos on the schematic are transcribed from Supplementary Table 1. BC3 is the member explicitly named for the bulk library in the defining paper's Methods; BC1–BC15 barcode individual oocytes.

🟢 **The TSO linker is `ACAT`, published by PAIso-seq itself.** Supplementary Table 1 row
`TSO` reads `AAGCAGTGGTATCAACGCAGAGTACATrGrG+G` verbatim, i.e. the 23-nt SMART handle, the
four-base linker `ACAT` and the `rGrG+G` tail. This matters because SMART-seq2 has two
published linkers — `AC` in Picelli et al. 2013 Supplementary Table 2 for the chosen
`rGrG+G` oligo, `ACAT` in the *Nature Protocols* form — and a protocol that only cites
SMART-seq2 cannot tell them apart. PAIso-seq prints its own, so no base is inherited by
assumption. `tools/chem.py` now owns those source-qualified ordering strings locally,
and `tools/selftest.py` compares the native TSO, RT primer, PCR primer and all15
modified guide members directly with the optional original TableS1. The historical
Smart-seq2 constructor imports no longer supply this protocol's chemistry.

🟡 The authors' 2022 detailed protocol is a later version: its Table 2 TSO adds
5′ `iCiGiC` and a 3′ `/NH2-C3/` block around the same core sequence. The
2019 defining Supplementary Table 1 does not print those modifications. This
page models the 2019 oligo; the later ordered oligo must not be substituted
for the original experiment.

🟢 Amplification uses the single published PCR primer. Template switching and reverse transcription place its common handle at opposite ends of the cDNA, so the same physical primer species binds both inward-facing sites. The sample barcode is carried by the extension oligo; it is not a second PCR primer.

Figure 1a places PCR cleanup before the size-selection stage. The Methods
specify the two Pure PB size selections and the equal-molar mixture used in
the bulk library. The separate PCR cleanup medium and the fate of the
excluded material are unassigned. [Original Fig. 1a](https://www.nature.com/articles/s41467-019-13228-9/figures/1)

## SMRTbell junction evidence

🟢 The 2019 PAIso-seq Online Methods, “PAIso-seq library construction,” identify size-selected amplified cDNA and an unversioned `SMRTbell Template Prep Kit`, followed by sequencing-primer annealing and Sequel sequencing. They do not specify dA tailing or the adapter's ligating end. The 2022 detailed protocol explicitly names `SMRTbell template prep kit 1.0-SPv3` (PacBio 100-991-900) in Materials and step 29; it also uses a modified TSO, so its kit choice cannot automatically be assigned to the 2019 experiment. The official PacBio 1.0 insert lists a Blunt Adapter, whereas the contemporaneous Express 2.0 overview describes T-overhang adapters and A/T ligation. 🟡 The model therefore retains only the source-supported closed SMRTbell topology and records the 2019 end-preparation and ligation geometry as unresolved; it does not draw an A/T or blunt junction for that experiment. PacBio does not print the 2019 Sequel primer (v3) or adapter orders; since the 2026-12-20 unresolved-primer round the page draws the standard SMRTbell hairpin and the standard sequencing primer (the C2 primer printed in the PacBio template-preparation guide, Figure 6: 5′ A18TT tail and the 15-base loop contact `AACGGAGGAGGAGGA`) as inferred standard chemistry (🟡). The Results name SuperScript II as the RT enzyme and the Methods say RT followed Smart-seq2; the PCR cycle number is not printed.

The open diagram shows the retained cDNA duplex joined by two hairpins.
Each circuit copies the cDNA and its opposite strand. Figure 1a illustrates
the primed complex on the TSO-side hairpin. The illustration establishes
the traversal model. The preferred native loading side, exact primer
footprint and both hairpin junction sequences remain open. The original
SRA deposit contains CCS inserts. The later GSA deposit supplies native
insert subreads. The archive comparison below describes what sequence each
record retains. [Liu et al., Figure 1a](https://www.nature.com/articles/s41467-019-13228-9/figures/1)

The inventors’ contemporaneous application CN110499356A confirms the
single-primer amplification and equimolar pooling of the two cDNA size
fractions. Its Figure 1 separately shows both closed hairpins, the
illustrative TSO-side primer, the polymerase read across both strands,
and the later extraction of insert subreads for consensus. Example 1
still names an unversioned SMRTbell Template Prep Kit. The diagram
provides no cap sequence or ligating-end geometry. The application’s
prose places the terminal C at the cDNA 5′ end, while its Figure 1 and
the defining paper illustrate addition at the growing cDNA end. The
workflow follows the defining paper.
[Original patent CN110499356A, paragraphs 0108 and 0114–0124 and Figure 1](https://patentimages.storage.googleapis.com/35/89/ca/f0b45a30d05bc1/CN110499356A.pdf)

PacBio’s 2019 Sequel Iso-Seq poster uses SMRTbell Express Template
Prep Kit v2 and shows A-tailing in its own transcript library.
The shared instrument and period leave the PAIso kit choice open.
[PacBio 2019 Sequel Iso-Seq poster, Figure 1](https://www.pacb.com/wp-content/uploads/Vierra-PAG-2019-Library-prep-and-bioinformatics-improvements-for-full-length-transcript-sequencing-on-the-PacBio-Sequel-System.pdf)

## Additional source scope

🟢 Supplementary Figure 2 and Table 3 contain poly(A)-length calibration
spike-ins; Table 2 contains independent PAT validation primers. They are
separate from the library oligos in Table 1. The remaining supplementary
figures and Table 4 concern coverage, correlations and measured tail results.

🟢 The article's linked [author analysis repository](https://github.com/niehu2018/GV_oocyte_PAIsoSeqAnalysis/tree/ed419f406c35eb6812df10531348631892f85361)
prints the TSO/cDNA/poly(A)/barcode/RT-adapter read orientation in its README.
Its trimming code matches the supplied barcode-plus-adapter in either CCS
orientation; these read-side adapters are not SMRTbell hairpins.

The inspected repository revision has two execution inconsistencies: `run.pl`
requires `scripts/basic.pm20190608` while its tree contains `scripts/basic.pm`,
and the README trimming example includes an extra `sample` argument that the
script's argument check does not accept. These are author-code packaging/CLI
issues in the inspected revision, not demonstrated errors in the original
2019 chemical protocol or biological data. The schematic does not depend on
executing that command or guessing the missing module name.


## PAIso-seq library PCR handoff

The 2019 Supplementary Table 1 orders place the PCR-primer sequence within both the RT-primer and TSO DNA tracts. The first PCR copy starts on the copied TSO site of the switched strand. The resulting duplex supports both inward-facing sites for the same PCR primer. The original Table 1 linker bases remain inside the amplified region. Figure 1a illustrates terminal C addition before template switching, and the linked analysis code uses `ATGGG` at the TSO-side trimming target. The diagram shows that representative C tract with the exact native switch register open. The two modeled primer uses belong to one physical addition. [Liu et al., Figure 1a](https://www.nature.com/articles/s41467-019-13228-9/figures/1) [Author analysis code](https://github.com/niehu2018/GV_oocyte_PAIsoSeqAnalysis/blob/ed419f406c35eb6812df10531348631892f85361/scripts/trim.py)

The extension diagram takes the matching all-A region illustrated in
Figure 1a as a representative guide contact, using the 18 bases of the
two-dU Table 1 tract. Its RNA-to-DNA tail junction and barcode are carried
into the retained cDNA. Native tail composition and the actual annealing
register vary. USER cleavage separates the handle/barcode head and the
two T tracts. The model follows the recovered long RNA into RT, leaving
individual short-fragment recovery unassigned. [Liu et al., Figure 1a](https://www.nature.com/articles/s41467-019-13228-9/figures/1)


The published library-construction Methods (PMC6876564 JATS line 144)
describe loading and washing the Zymo column before adding nuclease-free
water for elution. The graph preserves a washed, column-bound intermediate
and carries the resulting eluate into reverse transcription. The later
historical SMRTbell kit geometry stays unresolved.

The symmetric PCR geometry uses the paired product represented by
the founding copy. The initial reaction still shows the single-stranded
switched cDNA and confirms its first contact separately.

## What Sequel acquires and what circular consensus reports

The original Sequencing data processing section (PMC6876564 JATS line 160)
distinguishes polymerase acquisition, CCS generation and downstream filtering.
CCS 3.4.1 admitted inserts with one pass. Poly(A) analysis generally required at
least ten passes. The two bulk deposits SRR8798075 and SRR9130368 are described
as CCS. The read layout shows the original RNA tail copied into cDNA and the
inline sample barcode.

The authors’ example first identifies the insert orientation and matches BC3
`GAGTGCTACTCTAGTA` with six bases from the adjoining copied RT landing site
(`GTACTC`). The compound 22-nt target is `GAGTGCTACTCTAGTAGTACTC`.
The Methods call the neighboring six bases the beginning of the TSO sequence.
In the pinned README and `trim.py`, the target occupies the 3′ RT-side handle
beside BC3, while the TSO-derived handle is on the other side of the insert.
This comparison identifies the trimming target for the displayed orientation.
[Author analysis README, steps 1 and 3](https://github.com/niehu2018/GV_oocyte_PAIsoSeqAnalysis/blob/ed419f406c35eb6812df10531348631892f85361/README.md)


Reference 9 is Picelli et al., *Nature Protocols* 2014,
[Full-length RNA-seq from single cells using Smart-seq2](https://doi.org/10.1038/nprot.2014.006).
Its Reagent Setup and Steps 7–11 establish the predecessor's anchored
oligo-dT and template switch. PAIso-seq uses the RT primer printed in its
own Supplementary Table 1 at the site added by RNA end extension.
The model checks that contact on the recovered RNA–DNA template.
The PAIso-seq reaction conditions and the historical SMRTbell hairpin
junction remain unassigned.


### Historical primer compatibility

The 2019 bulk Methods report Sequel sequencing after the primed
polymerase–SMRTbell complex was bound to MagBeads. PacBio kit insert
100-997-400 Rev02 identifies Primer v3 stock 101-374-000 for MagBead
loading on the Sequel and lists the separately orderable kit 100-970-100.
The January 2019 Express 2.0 checklist 101-693-800 v01 p. 19 instead
assigns its packaged Primer v4 to diffusion loading only. These original
documents establish reagent compatibility and support v3 as a candidate
for the reported acquisition. The exact study primer stock remains open,
independently of the preparation-kit revision. The later author protocol
specifies 1.0-SPv3 and remains a separate preparation.
PacBio’s April 2019 safety data sheet also identifies the v3 stock and kit
numbers. It dates the stock to the study period and gives no oligo order.
[PacBio Sequencing Primer v3 kit insert](https://www.pacb.com/wp-content/uploads/Insert-Sequencing-Primer-v3-new.pdf) ·
[PacBio Sequencing Primer v3 safety data sheet, Rev. 02](https://www.pacb.com/wp-content/uploads/SDS-Sequencing-Primer-v3.pdf) ·
[PacBio January 2019 Express checklist, p. 19](https://public-pages-files-2025.frontiersin.org/articles/705973/file/data_sheet_1.pdf/705973_supplementary-materials_datasheets_1_pdf/1#page=19)

The open workflow carries one closed duplex through the illustrated primer
entry, polymerase binding and MagBead loading. The Sequel MagBead station
uses a magnet to deliver the bound template to a zero-mode waveguide.
The 2017 instrument guide documents this transport. It leaves the 2019
run's immobilization and pre-extension settings, adapter stocks and occupied
primer footprint open.
[Archived PacBio SMRT Link v4.0.0, pp. 5–6](https://web.archive.org/web/20240513151434id_/http://www.pacb.com/wp-content/uploads/SMRT-Link-Getting-Started-Guide-v4.0.0.pdf#page=6)

PacBio’s 2017 Sequel Iso-Seq checklist (101-070-200-02) describes blunt
adapter ligation and then recommends MagBead loading. The September 2018
checklist (101-070-200 v06) still describes blunt ligation and changes the
loading recommendation to diffusion. These are period comparators. The
PAIso-seq Methods independently identifies MagBead loading for its own bulk
library and leaves the exact cap stock and primer register open.
[2017 checklist, p. 13](https://web.archive.org/web/20171030235150id_/http://www.pacb.com:80/wp-content/uploads/Procedure-Checklist-Iso-Seq-Template-Preparation-Sequel-Systems.pdf#page=13) ·
[September 2018 checklist, p. 31](https://web.archive.org/web/20200211124114id_/https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Iso-Seq-Template-Preparation-for-Sequel-Systems.pdf#page=31)

The selected RNA template
first acquires its RT primer at the copied DNA landing site beyond the
native tail. The terminal region of the cDNA and the sequencing complex
therefore trace to separate reagents.
[2019 article, Fig. 1a](https://www.nature.com/articles/s41467-019-13228-9/figures/1)

The earlier PacBio C2 reference prints a 45-base blunt hairpin and the
C2 sequencing primer. The last 15 primer bases pair to the loop. Figure 6
marks bases 2–10 of that interval as 2′-methoxy modified. Its 5′ poly(A)
tail supports MagBead loading. The folded comparator shows this independently
verified contact from the 2014 system; the 2019 Sequel assay leaves the
primer and cap orders unassigned.
[PacBio guide 000-710-821-13, Figures 5–6 and p. 31](https://www.pacb.com/wp-content/uploads/2015/09/Guide-Pacific-Biosciences-Template-Preparation-and-Sequencing.pdf#page=6)

### Native GV oocyte subreads and the hairpin junctions

The 2022 protocol identifies both CRA005547 BAMs as newly deposited subreads
from the previously published 2019 experiment. CRR352157 is the bulk GV_rep2
library. CRR352158 is the SCGV experiment of individually barcoded oocytes.
Each GSA run page lists one PacBio Sequel BAM. The run pages list no associated
adapter-scraps BAM or unsegmented polymerase-read file.
[2022 protocol, pp. 1991–1992 and 2005](https://doi.org/10.1038/s41596-022-00704-8) ·
[GV_rep2 record](https://ngdc.cncb.ac.cn/gsa/browse/CRA005547/CRR352157) ·
[SCGV record](https://ngdc.cncb.ac.cn/gsa/browse/CRA005547/CRR352158)

PacBio calls the insert segments subreads and puts excised adapters in a
separate scraps BAM. A subread flag can report a flanking adapter hit. The
flag does not contain its bases or span either native hairpin seam. Downloading
these insert BAMs would therefore leave the seams open. Both HTTPS attempts to
retrieve BAM headers failed to connect. The archive file types are based on the
published protocol and run metadata. No reads were obtained or analyzed.
[PacBio file format specification](https://pacbiofileformats.readthedocs.io/en/13.1/SubreadsBAM.html)

The 2019 Methods name the SMRTbell Template Prep Kit without a revision.
The 2022 Materials name kit 1.0-SPv3, PN 100-991-900, for the later procedure.
PacBio’s 22 May 2018 acknowledgement of a separate Charles University order
confirms that 100-991-900 already bundled Primer v2 for RS II and Primer v3
for Sequel. The order supplies manufacturer stock evidence without identifying
what Liu et al. used.
[PacBio acknowledgement, p. 1](https://smlouvy.gov.cz/smlouva/soubor/7692687/RS_Potvrzeni%20objednavky%20c.%201800000254.pdf#page=1)

Using the older datasets as processing examples does not assign that kit to
either historical run. The two closed hairpins and illustrative TSO-side
sequencing-primer entry remain supported by Figure 1a. The 2019 kit revision,
physical junctions and exact occupied primer footprint remain unresolved.
[2019 article and Figure 1a](https://www.nature.com/articles/s41467-019-13228-9/figures/1) ·
[2022 protocol](https://doi.org/10.1038/s41596-022-00704-8)

The original SRA experiment SRX5904192 assigns bulk GV replicate 2
(SRR9130368, 227,902 stored records) to Sequel. Its design records 28 PCR
cycles and lists Pure PB beads and BluePippin before SMRTbell preparation.
The published Methods specify the two bead selections and the equimolar
pool. The archive leaves the BluePippin cutoff and its position relative to
the bead steps open.
[NCBI original experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=7930170&retmode=xml)

The NCBI submitter run alias is `GV rep.2.CCS.fasta.gz`. The paper also
describes the SRA deposit as CCS. NCBI's file inventory lists
`GV.rep2.fastq.gz` under the generic `pacbio_native` archive class. ENA
links an archive-generated `SRR9130368_subreads.fastq.gz`. These file
labels give no evidence of an adapter-scraps file or a complete polymerase
trace. The later GSA record expressly identifies an insert-subread deposit.
No reads were loaded.
[NCBI file inventory](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=7930170&retmode=xml) ·
[ENA run record](https://www.ebi.ac.uk/ena/browser/view/SRR9130368)

The original SRX5586921 record for GV replicate 1 labels its library
`GV-100ng` and lists 63,732 Sequel spots. It names
`GV-100ng.CCS.fastq.gz` both as the run alias and as the original file.
Its design field gives only the method name. The 28 cycles and BluePippin
sizing reported in the replicate 2 record remain scoped to that replicate.
[NCBI bulk replicate 1 experiment and file inventory](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=7537878&retmode=xml)

A period PacBio BAM specification distinguishes complete ZMW reads, insert
subreads, clipped adapters in scraps files and CCS reads. Its read-group
header can identify the movie, read type, binding kit, sequencing kit and
basecaller. Those fields could constrain the instrument chemistry if the
original header became available. The native library-prep stock, adapter
sequence and occupied primer register require separate evidence. The matched
SRA files are CCS FASTQs. The paper says other data are available on request
and gives no public locator for an adapter-containing native movie file.
[PacBio BAM specification, March 2020, pp. 2–3](https://www.umassmed.edu/globalassets/deep-sequencing-core/pbce/bam-format-specification-for-pacbio--pacbiofileformats-5.1.0-documentation.pdf#page=2) · [Liu et al., Data availability](https://www.nature.com/articles/s41467-019-13228-9#data-availability)

## Standard SMRTbell hairpin (2026-12-20)

Under the 2026-12-20 standard-chemistry rule, both caps of the closed library are drawn as the
standard SMRTbell hairpin (`{{= pacbio.SMRTBELL_HAIRPIN }}`, 9-base stem, 27-base loop carrying
the C2/v4 primer footprint), now in `lib/pacbio.py`. 🟡 The study does not print its cap, so the
hairpin is inferred. Blunt (Template Prep Kit 1.0) and A/T (Express) caps give the same closed
sequence in this orientation, so the open kit revision does not change the drawing. The occupied
sequencing-primer register remains open.
