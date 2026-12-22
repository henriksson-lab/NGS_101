# NEBNext Enzymatic Methyl-seq v2

The page follows **E8015 manual v2.0_7/26**, verified from the original's printed title. The manifest preserves its revision-specific vendor URL. The LV UDI companion original is **v2.0_6/26**. No earlier manual is treated as equivalent.

## Selected route and molecular interpretation

🟢 The selected 0.1–10 ng route combines sample DNA with independent unmethylated lambda and CpG-methylated pUC19 controls, fragments them, repairs/dA-tails ends and ligates the native EM adaptor. After the first 1X recovery, §1.4.9B adds separate carrier DNA. The carrier does not acquire fictitious adapters from its position in a combined drawing.

🟡 E8015 Figure 1 and §§1.2–1.3 place ligation of E7165AVIAL immediately after dA-tailing. The modeled adaptor end is inferred from the manual's statement that NEBNext libraries resemble TruSeq libraries and from its two printed trim sequences (2026-12-20 standard-chemistry rule): the strand ligated to the sample 3′ dA is `GATCGGAAGAGCACACGTCTGAACTCCAGTCA` (Adaptor Read 1 trim minus its leading dA-tail base) and the opposite strand ends `ACACTCTTTCCCTACACGACGCTCTTCCGATCT`, whose 3′ dT pairs with the dA (reverse complement of the Adaptor Read 2 trim). The two strands pair through the standard 12-base stem; the Read 1/Read 2 arms are drawn unpaired. The ligated product shows both strand junctions at one representative sample fragment end. The control fragment ends use the same end preparation and ligation. NEB does not print the E7165AVIAL oligos themselves, the loop or fork that joins the arms beyond the trim intervals, or the oligos' cytosine modification state; these are not drawn.

🟢 TET2 oxidation and T4-BGT glucosylation protect modified cytosines as 5caC/5gmC. Stop reagent and a second 1X recovery precede the selected formamide denaturation route. Both original strands of each sample/control population remain explicit. APOBEC converts unmodified C to physical U. Q5U copying reports converted sites as T/A and protected sites as C/G; it does not erase the original modified templates.

🟢 The actual converted single-strand mixture enters PCR, followed by 0.8X recovery. Carrier chemistry, original-template survival and class-specific carryover remain unassigned.

E8015 §1.9 adds 5 µL of a premixed LV UDI primer pair. The LV UDI companion manual’s Overview and Table 3.1 identify the index pair for E3390 well A1 as expected i7 `TCTTGTTT` and expected i5 `CCTTTCAC` in the forward-strand workflow or `GTGAAAGG` in the reverse-complement workflow. The two local duplex windows appear together in a labelled example. Complete synthesis strands, relative placement within the native library and acquired cycles remain unassigned. The two E8015 trim motifs constrain partial read-through sequence.

## Published discrepancy

E8015 required materials/Overview name **E3390/E3392**; Figure 1's caption prints **E3900/E3902**. The dedicated LV UDI original identifies E3390/E3392, which the model uses with no selected well. This discrepancy remains visible on the schematic; no vendor correction is assumed.

## Bounded migration pass

Read E8015 v2.0_7/26 and LV UDI v2.0_6/26 only; mandatory bundle scraper hits checked. Above-10-ng handling, NaOH alternative, exact native adapter/PCR geometry, carrier chemistry and run selection remain deferred. Historical missing-information source obligations are preserved; this pass accepts no absence claim.

### Recovered library and analytical aliquot

E8015 v2.0_7/26 §1.11.1 specifies library sizing and concentration
measurement by TapeStation or Bioanalyzer. The workflow now allocates
an analytical aliquot from the purified PCR eluate and keeps the remaining
indexed stock for sequencing. The instrument choice, aliquot volume and
selected sequencing run remain open. This describes the commercial
E8015 workflow.

### Checkpoint 4060 source follow-up

The selected E8015 v2.0_7/26 manual, §1.9, supplies one 5 µL premixed low-volume dual-index primer pair. The two primer components now derive from the same well contribution, with no separate primer doses or native occupancy assigned. [NEB E8015 protocol](https://www.neb.com/en-us/products/e8015-nebnext-enzymatic-methyl-seq-v2-kit)

## Independent DNA populations in the workflow

Section 1.1 combines sample DNA, unmethylated lambda DNA and
CpG-methylated pUC19 DNA in one tube for fragmentation. The workflow
draws three separate duplexes with symbolic insert bases. Base pairing
is confined to the two strands of each duplex. End preparation keeps
these classes separate, and the low-input carrier appears only after
ligation and its cleanup.

The open view follows one converted sample duplex into the final library.
The source-specific fragment spans remain paired through end preparation and
carry one 3′ dA on each strand at opposite ends. The manual's TruSeq trimming
intervals and the named LV UDI primers support an inferred standard P5/P7
finish introduced during PCR after cytosine conversion. That same product
continues through bead recovery and the analytical aliquot split. The eight-base
index windows represent the named LV UDI family. The manufacturer’s example
values appear together in a supporting diagram.

The standard Read 1 footprint is present in reverse-complement orientation
in the vendor's Read 2 trim interval. The other trim interval establishes
32 bases of the standard Read 2 contact. Both enter the converted insert.
The index windows abut P5/P7 and the TruSeq-type arms as in a standard
dual-index TruSeq library (inferred). NEB does not print the full LV UDI
primer orders; the indexing well is the user's choice and no run is selected.
[Illumina dual-index workflow](https://support-docs.illumina.com/SHARE/IndexedSeq/Content/SHARE/IndexedSequencing/DualIndexWorkflowPE.htm)
