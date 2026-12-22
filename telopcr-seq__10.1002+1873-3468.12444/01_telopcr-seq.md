# TeloPCR-seq

## Published source discrepancy

🟢 Within the published FEBS Letters article (PMC5561429 author manuscript), the Methods (`1873-3468.12444_PMC5561429.xml.txt` line 48) remove free primers with an **Amicon Ultra 0.5 mL centrifugal filter (Millipore)** followed by the Qiagen PCR purification kit, whereas the Figure 1A legend (line 374) says the products were purified "using a **Microcon concentrator**". The model and page follow the Methods; the filter cut-off is not stated, so which device (or both) was used remains unresolved.

Version note: the superseded author bioRxiv v1 Methods (`047837_v1.full.pdf.txt` lines 205–209) wrote "0.25 pM" anchor where the published Methods say 0.25 picomoles per 20 µL. That is an ordinary preprint-to-publication revision, not a published discrepancy; the published value governs (round 2026-10-17-breadth-first-20 correction of earlier framing).

## 1. What it is

TeloPCR-seq attaches an anchor to native *S. pombe* chromosome termini, amplifies each end with a subtelomeric primer, and reads the resulting telomere amplicons as PacBio circular libraries.

## 2. Sources read

- 🟢 Bennett et al. (2016), [doi:10.1002/1873-3468.12444](https://doi.org/10.1002/1873-3468.12444), PMC5561429 full text, `/husky/henriksson/NGS101_papers/sources/telopcr-seq__10.1002+1873-3468.12444/1873-3468.12444_PMC5561429.xml.txt` lines 48 (Telo-PCR) and 56 (sequencing pipeline), Materials and Methods; Figure 1 legend line 374; Table 1 lines 392–415. The article itself prints the anchor, its terminal modifications, both subtelomeric primers and the anchor PCR primer.
- Superseded (not used for values): the same four oligos in the authors' bioRxiv preprint, [doi:10.1101/047837](https://doi.org/10.1101/047837), `/husky/henriksson/NGS101_papers/sources/telopcr-seq__10.1002+1873-3468.12444/047837_v1.full.pdf.txt` lines 205 and 213–214 — an independently extracted second copy of the Methods paragraph.
- 🟡 Makarova et al. (2025), [doi:10.3389/fmolb.2025.1725112](https://doi.org/10.3389/fmolb.2025.1725112), method overview.

- 🟢 The final [FEBS Letters supplemental material](https://web.archive.org/web/20250205203712id_/https://pmc.ncbi.nlm.nih.gov/articles/instance/5561429/bin/NIHMS869265-supplement-Supplemental_Materials.pdf#page=3), p. 3, prints the cloned subtelomere with both primer sites highlighted. The primer 1 site ends at the repeat boundary and the primer 2 site ends 140 bases upstream. The selected Taq/primer 1 example uses its exact complementary reference footprint. The authors report variation among sampled ends.

## 3. Construct and reaction order

1. 🟢 CircLigase II ssDNA ligase (Epicentre) attaches the anchor to telomere ends: 20 µL with 10 µg phenol/chloroform genomic DNA, 0.25 picomoles anchor, kit buffers plus betaine; 60 °C 2 h, 80 °C 10 min (Methods line 48).
2. 🟢 PCR from 2 µL ligation per 50 µL with subtelomeric primer 1 or 2 and the anchor reverse-complement primer: Taq (Roche, 5% DMSO; 95 °C 3 min, 45 × [95 °C 30 s, 52 °C 30 s, 65 °C 40 s], 65 °C 5 min) for primer 1, iProof GC buffer (98 °C 3 min, 45 × [98 °C 10 s, 60.5 °C 15 s, 72 °C 45 s], 72 °C 5 min) for primer 2; LongAmp Taq 2X is also named. Table 1 libraries used Taq/1 or iProof/2.
3. 🟢 Six 50 µL PCRs are pooled, concentrated and buffer-exchanged on an Amicon Ultra 0.5 mL filter to remove free primers, diluted with 100 µL water and purified with the Qiagen PCR purification kit.
4. 🟢 Libraries were generated and sequenced per the manufacturer's ~250 bp protocol (PacBio RS) at the Yale Center for Genome Analysis (line 56). The exact Yale kit revision and hairpin stock remain unassigned.
5. 🟢 Circular consensus reads are filtered computationally: both amplifying primers present (≤2 mismatches) and at least one GGTTAC; the subtelomeric primer is trimmed before length measurement.

The defining article gives these ordered oligos 🟢 (5′→3′):

| Role | Oligo as printed |
|---|---|
| Ligated anchor | `5′-[Phos]AGGGTTAATAAGCGGCCGCGTCG[AmC3]-3′` |
| Subtelomeric primer 1 | `5′-CGAGGCTGCGGGTTACAAGGTTACG-3′` |
| Subtelomeric primer 2 | `5′-GGGAATTTAGGAAGTGCGGTAAGTTG-3′` |
| Anchor PCR primer | `5′-CGACGCGGCCGCTTATTAACCCT-3′` |

The Methods call the anchor PCR primer "the reverse complement of the anchor sequence" and print it; the model therefore derives it as `revcomp(ANCHOR)` rather than retyping it, and the printed string is what that computation yields 🟢. `[Phos]` is the ligating 5′ phosphate; `[AmC3]` blocks the anchor 3′ end. The model shows both local PCR contacts for the selected Taq/primer 1 branch. The native Yale PacBio hairpin order and sequencing-primer site remain open.

## 4. Final library and sequencing

The selected telomere amplicon lies between two hairpin adapters. A PacBio sequencing primer binds a hairpin primer site and the polymerase makes repeated passes around the closed template.

The PacBio 250 bp Amplicon Library checklist (001-214-501-06, pp. 6–8)
describes end repair, A-tailing and ligation with the kit’s overhang
adapter. The reference panel shows the dA-tailed duplex and a
complementary 3′ dT inferred for this contact. A second view shows the
two local sealed junctions, retaining both dA/dT pairs with schematic
hairpin stems. The separate [PacBio SampleNet 250 bp guide](https://web.archive.org/web/20250104015521id_/https://www.pacb.com/wp-content/uploads/2015/09/Shared-Protocol-250-bp-Amplicon-Library-Preparation-and-Sequencing.pdf)
also identifies the A/T route and names overhang adapter part 001-560-522
for its own workflow. The defining paper does
not identify a revision or hairpin order, so the actual Yale end
processing and sealed junctions remain unassigned.
[Historical PacBio 250 bp amplicon checklist](https://www.pacb.com/wp-content/uploads/2015/09/Procedure-Checklist-250bp-Amplicon-Library-Preparation-and-Sequencing.pdf)

### Amplicon preparation in the historical PacBio checklist

The paper delegates SMRTbell preparation to PacBio's approximately
250 bp protocol. Checklist 001-214-501-06 separates end repair, AMPure
recovery, Klenow exo-minus A-tailing, and a second AMPure recovery. Both
early bead steps carry their DNA forward in 20 µL of eluate. The
post-exonuclease step carries the circular DNA forward in 10 µL. The
checklist saves each initial supernatant separately and removes the ethanol
washes. These are guide-derived handoffs with the exact Yale recipe open.
The schematic follows that inferred preparation and carries the
recovered dA-tailed duplex into ligation. Each cleanup keeps the
initial supernatant separate, as the checklist directs. The exact
Yale kit revision and native hairpin stock remain unassigned.
[Historical PacBio checklist, pp. 4–7](https://www.pacb.com/wp-content/uploads/2015/09/Procedure-Checklist-250bp-Amplicon-Library-Preparation-and-Sequencing.pdf)

The period PacBio reference adds the overhang adapter to the amplicon before
introducing ligase. After ligation, it separates ligase inactivation, digestion
of failed ligation products with ExoIII and ExoVII, and AMPure PB recovery.
The graph follows the retained circular class through those inferred stages
into PacBio RS acquisition.
The study-era Yale kit revision and exact product recovery remain open.
[PacBio checklist 001-214-501-06, pp. 8–9](https://www.pacb.com/wp-content/uploads/2015/09/Procedure-Checklist-250bp-Amplicon-Library-Preparation-and-Sequencing.pdf#page=8)

The official checklist p. 9 verifies concentration by NanoDrop or Qubit (Qubit below 12 ng/µL) and checks library sizing by Bioanalyzer. The conditional graph sets aside quality-control material while the remaining circles go to annealing. Page 10 separates primer annealing and sequencing-polymerase binding under RS Remote before acquisition. SampleNet names separate annealing and binding explicitly on its final page; its settings apply to its own route. The exact Yale primer, polymerase and chemistry remain unassigned. [Historical PacBio checklist, pp. 9–10](https://www.pacb.com/wp-content/uploads/2015/09/Procedure-Checklist-250bp-Amplicon-Library-Preparation-and-Sequencing.pdf#page=9)

The named A/T preparation supports a conditional class with one dA/dT
pair at each seam. Those bases now remain in the depicted product from
ligation through exonuclease treatment, bead recovery, annealing and
polymerase binding. The physical hairpin bodies and the occupied
primer site remain unassigned for the Yale library.

PacBio’s 2014 *Template Preparation and Sequencing Guide*,
P/N 000-710-821-13, describes its blunt route for amplicons greater than
250 bp. Figure 5 on printed p. 4 gives the 5′-phosphorylated 45-base
blunt hairpin `ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT`.
Figure 6 gives C2 `AAAAAAAAAAAAAAAAAATTAACGGAGGAGGAGGA` and underlines
its 15-base `AACGGAGGAGGAGGA` contact. The red nine-base
`ACGGAGGAG` stretch marks the 2′-methoxy positions. This comparator
has a checked local match within the printed blunt hairpin. The
separate approximately 250 bp A/T protocol names the appropriate
overhang class and leaves the exact Yale order open.
[PacBio 2014 blunt preparation guide, Figs. 5–6](https://www.pacb.com/wp-content/uploads/2015/09/Guide-Pacific-Biosciences-Template-Preparation-and-Sequencing.pdf#page=6)

The indexed June 2013 PacBio guide, P/N 000-710-821-07, links the 250 bp
workflow to its single-T-overhang adapter. Figure 5 identifies the 44-base
adapter order with a 5′ phosphate. Pham et al. print the same complete
order on p. 1495 for a separate short control-library preparation with
DNA Template Prep Kit 2.0 and C2 chemistry. The order folds into an
eight-base-pair stem with a 3′ dT, and the published C2 contact
complements one interval in its loop. This is a period comparator for
the overhang class. The authors did not identify this kit or any C2
settings for WT01_Taq. The direct original-guide download from the
mirror returned HTTP 403, so the 2013 figure typography remains to be
checked against the readable indexed text.
[PacBio 2013 guide, pp. 3–4](https://manualzilla.com/doc/5725986/guide---pacific-biosciences-template-preparation-and-sequ...) · [Pham et al., p. 1495](https://link.springer.com/article/10.1007/s00438-016-1167-2)

The 250 bp checklist delegates annealing and binding setup to the Binding
Calculator. The linked guide uses the library concentration and insert size
to set conditions for the selected binding kit and loading method. This
measurement guides the retained circles after the separate QC assay. The
guide describes the internal control complex as an optional control that is
already polymerase-bound before addition. Yale's use of the control and
its calculator settings remain open.
[250 bp checklist, p. 10](https://www.pacb.com/wp-content/uploads/2015/09/Procedure-Checklist-250bp-Amplicon-Library-Preparation-and-Sequencing.pdf#page=10)
· [PacBio Template Preparation and Sequencing Guide, pp. 28–35](https://www.pacb.com/wp-content/uploads/2015/09/Guide-Pacific-Biosciences-Template-Preparation-and-Sequencing.pdf#page=30)

The later PacBio amplicon checklist 100-801-600 Version 03 directs users
with short inserts to a separate A-tailing and overhang-adapter protocol
and to inquire about its reagents. This is a separate February 2018
guide, with no sequence or specific Yale stock assignment.
[PacBio amplicon checklist, p. 6](https://dnatech.genomecenter.ucdavis.edu/wp-content/uploads/2018/07/PacBio-Amplicon-Template-Preparation-and-Sequencing-02-2018.pdf#page=6)

The official NCBI experiment record SRX611331 identifies day-1 wild-type
yeast with Taq and primer 1, with the run alias `WT01_Taq.fastq` on
PacBio RS. It records a single variable-length sequence field over
58,688 spots, with mean length 184.80 bases and standard deviation
56.32. The file inventory contains the normalized SRA and Lite objects.
ENA lists a subreads FASTQ and no submitted original file. End-preserving
movies, template-prep and binding-kit identifiers remain unassigned, so
the available metadata cannot establish the physical hairpins.
[Official SRA experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=859616&retmode=xml) · [ENA run record](https://www.ebi.ac.uk/ena/browser/view/SRR1425916)

The SRA package calls the submission `SRA171748`, names the Megan King lab
at Yale, and dates the normalized SRR1425916 file to 19 June 2014. That is
an archive file date. Checklist 001-214-501-06 has a February 2014 PDF
modification date, which places this revision before the normalized archive
file. Neither record links the checklist revision or a stock part number
to the sequenced aliquot.
[SRA submission and file metadata](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=859616&retmode=xml) · [PacBio checklist 001-214-501-06](https://www.pacb.com/wp-content/uploads/2015/09/Procedure-Checklist-250bp-Amplicon-Library-Preparation-and-Sequencing.pdf)

Table 1 reports 31,799 telomeres for the day-1 wild-type Taq/primer 1
library. This is the study's count after analysis, distinct from the 58,688
stored records. The authors search each consensus for both PCR-primer
regions with up to two mismatches and require at least one `GGTTAC` repeat
core. Numbering starts immediately after the subtelomeric primer, at the
repeat boundary in the selected cloned primer 1 reference.
[Bennett et al., Initial pipeline and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5561429/) · [Final supplemental material, p. 3](https://web.archive.org/web/20250205203712id_/https://pmc.ncbi.nlm.nih.gov/articles/instance/5561429/bin/NIHMS869265-supplement-Supplemental_Materials.pdf#page=3)

## Standard SMRTbell hairpin (2026-12-20)

Under the 2026-12-20 standard-chemistry rule, the closed library is drawn with the widely
published PacBio SMRTbell overhang hairpin (`{{= telopcr.STANDARD_SMRTBELL_HAIRPIN }}` plus a
3′ dT; 8-base stem, 27-base loop that carries the C2/v4 primer contact). 🟡 The study does not
print its Yale hairpin stock, so the hairpin and the A/T seams are inferred from the period
250 bp checklist and the standard adapter. Request #229 (exact 2013 guide PDF) was withdrawn.
