# PacBio telobait HiFi sequencing

## 1. What it is

PacBio telobait sequencing ligates phased, barcoded and biotinylated duplex baits to native human telomere G-rich overhangs, affinity-purifies intact chromosome ends, releases them with EcoRI, then makes SMRTbell HiFi libraries.

## 2. Sources read

- 🟢 Tham et al. (2023), Nat Commun 14:281, [doi:10.1038/s41467-023-35823-7](https://doi.org/10.1038/s41467-023-35823-7), PMC9845338 JATS (`s41467-023-35823-7_PMC9845338.xml.txt`): Results "Telomere enrichment using telobaits" (line 128); Methods "Synthesis of barcoded Telobaits" (lines 218–220), "Telomere enrichment using telobaits" (line 224), "Analysis of Telobait-enriched PacBio HiFi sequencing data" (lines 230–232).
- 🟢 Supplementary Information (MOESM3), Figure S2a drawing and legend (lines 155–330).
- 🟢 Supplementary Data 2 (MOESM5; same md5 as the earlier hand-added `supp_data_2.xlsx`), Set 1–12 F01 and R01-1…R01-6 (lines 1–9).
- Supplementary Data 1 (MOESM4) is per-run ZMW/demultiplexing data, not chemistry.
- 🟡 Makarova et al. (2025), [doi:10.3389/fmolb.2025.1725112](https://doi.org/10.3389/fmolb.2025.1725112), a review; comparison context only, not used for any base or reaction.
- 🟢 PacBio, [SMRTbell Express Template Prep Kit 2.0 HiFi checklist](https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Preparing-HiFi-SMRTbell-Libraries-using-SMRTbell-Express-Template-Prep-Kit-2.0.pdf), PN 101-853-100 v05 (August 2021), Figure 1 and pp. 8–10. Tham et al. names the kit and leaves the checklist revision unspecified.

- 🟢 PacBio, [low DNA input SMRTbell Express Template Prep Kit 2.0 checklist](https://web.archive.org/web/20211026171805id_/https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Preparing-HiFi-Libraries-from-Low-DNA-Input-Using-SMRTbell-Express-Template-Prep-Kit-2.0.pdf), PN 101-730-400 Version 06 (June 2020). Fig. 1 p. 3, Table 6 pp. 9–10, ss-overhang removal p. 11, end repair and ligation p. 12, and non-multiplexed Sequel setup p. 17. This contemporaneous guide supplies a same-kit comparison for the archived instrument.
- 🟢 PacBio, [SMRTbell Express TPK 2.0 customer training](https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf), PN 101-742-600 Version 04 (November 2021), slide 14 visually checked for the printed Sequencing Primer V4 order. The illustrated hairpins belong to separate barcoded stocks.
- 🟢 PacBio, [February 2019 large-insert and original Sequel training](https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf#page=7), PN 101-742-500 Version 01, slides 7 and 9. Tube 9 of kit 100-938-900 contains Overhang Adapter v3 with a single T at its ligation end. The diagram shows an A/T pair at each seam for barcoded and unbarcoded caps. This supports the inferred ligation contacts in the figure-matched route. The hairpin body and the study’s actual vial remain open.

## 3. Telobait oligos

🟢 Each telobait is a duplex. The forward oligo (one of 48 barcoded sets) is `/5Phos/ATCGACGGTTCAAGATGCCAGATGCACGGAGCAGAATTCTTTTAC/3Bio/` (F01). Its six reverse partners are the reverse complement of F01 followed by a 3′ six-base C-rich phase arm, e.g. R01-1 `5'-GTAAAAGAATTCTGCTCCGTGCATCTGGCATCTTGAACCGTCGATCCCTAA-3'`; the six arms are `CCCTAA`, `ACCCTA`, `AACCCT`, `TAACCC`, `CTAACC` and `CCTAAC`. Forward and reverse oligos are annealed 1:6 (95 °C 10 min, slow cool; Methods line 220). F carries an 8-nt barcode after `ATCGA`, the EcoRI site `GAATTC` and the 3′ biotin (Fig. S2a).

🟡 Derived geometry (Fig. S2a, computed in `telobait.py`): the R phase arm pairs with the terminal six bases of the G-rich overhang, so ligase joins the native G-rich 3′ end to the F 5′ phosphate. The tagged G-rich strand therefore reads telomere repeats followed by the F oligo, which matches the read analysis (capture oligo at the 3′ end after the telomeric region, line 232).

Model correction (2026-10-17): the earlier model drew F01 and the phase arm as one strand ligated to a "C-rich 3′ end". That strand is not printed in the source and failed the source guard; it was replaced by the F01/R01-1 duplex.

## 4. Reaction order

1. 🟢 Qubit dsDNA BR measures the genomic DNA concentration. About 20 µg of retained gDNA incubates with 5 µl 10 µM telobaits, ATP, T4 DNA ligase and FastDigest RsaI/HinfI overnight at 37 °C (Methods line 224).
2. 🟢 MyOne Streptavidin T1 beads bind the ligation mix for 2 h at room temperature.
3. 🟢 The Methods wash the captured beads three times in binding and wash buffer and equilibrate them in FastDigest buffer. T4 DNA polymerase with dNTP fills the gap on the beads (37 °C, 30 min). The model extends the R 3′ end to the C-rich 5′ end and leaves the nick open. A second set of washes and FastDigest equilibration precedes EcoRI release, when the stagger is generated.
4. 🟢 EcoRI releases the fragments; 🟡 the cut (G^AATTC) leaves the biotinylated stub on the beads and a 5′-AATT overhang on the released fragment.
5. 🟢 0.45× AMPure PB purification.
6. 🟢 The study names SMRTbell Express Template Prep Kit 2.0. In Fig. 1a the
   blunt AC/TG sketch at the subtelomeric side is consistent with the RsaI
   example. At the opposite end the EcoRI-cut tag has a 5′ AATT extension on
   the R strand. The closed template in the same figure shows this interval
   paired as AATT/TTAA. The main route represents this as a fill-in to the
   existing F strand. The paired output explicitly shows that added F-strand
   interval annealed to the retained R-strand AATT. The enzyme, timing and
   fate of the earlier gap-fill nick remain open.
7. 🟡 Both PacBio references remove single-stranded overhangs before DNA
   damage repair and dA tailing. Applying that operation to the released EcoRI
   duplex would remove AATT. The route uses the paper's depicted paired AATT
   boundary and takes the dA/dT hairpin contacts as compatible inferred
   geometry from the kit. The June 2020 guide names unbarcoded Overhang Adapter
   v3. Its use for the study's cap remains a candidate.
8. 🟡 Two hairpins close the insert. The Methods name SMRTbell Express Template
   Prep Kit 2.0 "as per manufacturer's recommendation" and print no cap, and
   the study does not modify the kit chemistry. Under the 2026-12-20
   standard-chemistry rule (AGENTS.md) both caps are drawn as the standard
   SMRTbell overhang hairpin from `lib/pacbio.py`: 5′
   `{{= pacbio.SMRTBELL_OVERHANG_BODY }}` then the 3′ dT, an 8-base stem around
   the 27-base loop (inferred). Each cap's dT pairs with an insert dA; both
   dA/dT pairs are drawn in the sealed duplex. The kit's own training (PN
   101-742-500 v01 slides 7 and 9) supplies the T overhang and A/T seam; the
   November 2021 training slide 14 prints the same 27-base loop for the
   barcoded stocks.

Published discrepancy (overhang removal): Fig. 1a and the Supplementary Fig. S3
consensus show the EcoRI AATT retained and paired at the tag end. The Methods
make the library with Express 2.0 "as per manufacturer's recommendation", and
the June 2020 guide (PN 101-730-400 v06 p. 2) removes single-strand overhangs
before damage repair and end repair/A-tailing, which would clip AATT. The model
follows the figure and the consensus read through an unassigned inferred end
step. Whether the study skipped or altered the clipping step is not stated. The
page shows this notice and the graph declares it.

Published discrepancy: Results line 128 says T4 polymerase gap filling follows ligation and fragments are "subsequently purified" on streptavidin beads; Methods line 224 adds beads to the ligation mix and gap-fills on the beads. The model follows the Methods order because it gives the volumes, buffers and washes for each on-bead step. The page shows this notice.

## 5. Final library and sequencing

Figure 1a shows sequencing-primer entry at the hairpins. Polymerase repeatedly
traverses the selected telomere insert and its reverse complement. A HiFi read
is the resulting insert consensus. Telomap searches the last 150 bases in
each orientation for the capture oligo, then queries the inline 8-base barcode
for demultiplexing. It measures the telomeric interval from the first tandem
telomeric repeat up to the capture oligo, and assigns the chromosome end from
mapped subtelomeric consensus. The analytical interval is distinct from the
instrument’s physical entry and the closed hairpin boundaries. The schematic's
F01 window illustrates this orientation from the paper's example.

The June 2020 guide specifies Sequencing Primer V4 for the non-multiplexed
Sequel library. Slide 14 of the November 2021 training prints its order as
5′ `AACGGAGGAGGAGGA` 3′. The calculated local complement is
5′ `TCCTCCTCCTCCGTT` 3′. Those paired bases are a candidate V4 footprint.
On the inferred standard hairpin this window lies in the loop. The selected
TeloBait run does not name the loaded primer. 🟡 Under the 2026-12-20
standard-vendor-chemistry rule the graph now draws Sequencing Primer V4 (inferred) as
the primer input: both WI38 runs are archived as Sequel, and the June 2020 Express 2.0
guide specifies V4 for the original Sequel (the later Sequel II HiFi checklist uses v5,
whose order PacBio does not print). Its occupied hairpin and first copied base stay open.
The February 2019 large-insert training scopes V4 to diffusion loading.
The original TeloBait run leaves the loading mode open.

Supplementary Fig. S3 prints a typical TeloBait HiFi consensus ending in
`ATCGACGGTTCAAGATGCCAGATGCACGGAGCAGAATT`. The final `AATT` confirms
the EcoRI flank survived into this consensus and corroborates the paired
AATT/TTAA insert drawn in Fig. 1a. Fig. S3 identifies no sample or run. Its
F01-compatible barcode was reused across samples. The modeled fill of the
stagger, the actual EcoRI flank for WI38, and the primer register remain
separate open questions. [Supplementary Fig. S3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-023-35823-7/MediaObjects/41467_2023_35823_MOESM3_ESM.pdf#page=4)

The matched public archive scope is cultured WI38 cells in PRJEB49668.
ENA reports Sequel for WI38 run 1 replicate 1 (ERR9118765/ERX8661858)
and replicate 2 (ERR9118766/ERX8661859). Both sample-labelled submitted
BAM filenames contain the movie identifier `m54164Ue_210707_030925`.
The original NCBI experiment packages identify one original BAM and one
variable-length read per spot for each replicate. There are 2,057 and 3,229
deposited spots, respectively. Duke-NUS Medical School is the archive submitter.
Supplementary Fig. S17 identifies the cultured-cell run by date and
states that the reported products are CCS. Supplementary Data 1, sheet
ZMW, gives 8,008,939 sequencing ZMWs for `cell_lines_1_210707`.
PacBio’s release history distinguishes the original Sequel’s SMRT Cell
1M from Sequel II’s SMRT Cell 8M. The workbook count describes the run
summary. The sources leave the number of SMRT Cells contributing to
that summary and the precise instrument configuration open.
[NCBI WI38 replicate 1](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=25752688&rettype=full&retmode=xml) · [NCBI WI38 replicate 2](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=25752689&rettype=full&retmode=xml) · [Published Supplementary Data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9845338.1/41467_2023_35823_MOESM4_ESM.xlsx)
· [PacBio release history](https://www.pacb.com/technology/hifi-sequencing/sequel-system/previous-system-releases/)

The June 2020 low-input guide covers the original Sequel and V4. The
August 2021 HiFi checklist covers Sequel II and postdates the WI38
movie. Its revision history (p. 18) dates the preceding v04 to April
2021 and reports that v04 changed to Sequencing Primer v5 and SMRTbell
Enzyme Clean Up Kit 2.0. The February 2021 PacBio v5 safety data sheet
identifies primer stock 102-023-300 in product 102-067-400 for Express 2.0
HiFi templates. The kit name and run date alone leave the
study-used instructions, reagents and loading mode unassigned. The verified
PacBio China archive capture contains the later August 2021 v05 edition.
[PacBio HiFi checklist revision history](https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Preparing-HiFi-SMRTbell-Libraries-using-SMRTbell-Express-Template-Prep-Kit-2.0.pdf#page=18)
· [PacBio China archive capture](https://web.archive.org/web/20240703104107id_/https://pacbio.cn/wp-content/uploads/Procedure-Checklist-Preparing-HiFi-SMRTbell-Libraries-using-SMRTbell-Express-Template-Prep-Kit-2.0.pdf)
· [PacBio v5 safety data sheet 102-082-300 Rev. 01](https://pacbio.cn/wp-content/uploads/SDS-Sequencing-Primer-v5.pdf)

This review used archive metadata and the printed Fig. S3 example. It sampled
no sequencing deposits. A bounded CCS check might distinguish
the paired EcoRI interval from a clipped insert once the applicable library
procedure has been resolved. The deposited insert consensus alone cannot
establish the hairpin sequence (drawn as the inferred standard hairpin) or the
occupied primer contact.
[ENA cultured-cell project](https://www.ebi.ac.uk/ena/browser/view/PRJEB49668) ·
[ENA WI38 replicate 1](https://www.ebi.ac.uk/ena/browser/view/ERR9118765)

## 6. Open questions

- Manufacturer procedure revision used for the selected preparation,
  exact treatment leading to the drawn EcoRI end, and treatment of the
  earlier gap-fill nick.
- The study's actual cap stock (drawn as the inferred standard overhang
  hairpin), the precise sequencing-primer footprint, and the first copied base.
