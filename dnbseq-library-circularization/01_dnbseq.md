# DNBSEQ library circularization and DNA-nanoball preparation

## 1. What it is

DNBSEQ converts an adapter-bearing linear library into single-stranded circles and then into compact rolling-circle products containing many tandem copies of each original library molecule.

## 2. Sources and evidence

- 🟢 MGI, *MGIEasy Fast FS Library Prep Set User Manual 2.0*, including the circularization and DNB-preparation chapter.
- 🟢 The vendor's [manual 3.0](https://mgi-tech.com/uploads/files/20250818/f9e41c9729cb0df7ff07f9ddade2324b.pdf), section 4.1, likewise identifies the separate Dual Barcode Circularization Kit and names Dual Barcode Splint Buffer plus DNA Rapid Ligase for ssDNA closure. It gives reagent amounts and conditions, but no splint bases or index oligo ordering sequences; these cannot be recovered from the workflow description alone.
- 🟢 Manual 7.0 (part SOP-013-B02-185, kit version V1.0, Sep. 2024) gives the whole kit procedure numerically: input 1 pmol of dual-barcode PCR product (minimum 0.5 pmol) in 48 µL TE (section 2.1, Table 7, Formula 1); denaturation at 95 °C for 3 min then 2 min on ice (section 3.1.2, Table 9); 11.6 µL Dual Barcode Splint Buffer plus 0.5 µL DNA Rapid Ligase at 37 °C for 30 min (section 3.1.3, Tables 10–11); 1.4 µL Digestion Buffer plus 2.6 µL Digestion Enzyme at 37 °C for 30 min, stopped with 7.5 µL Digestion Stop Buffer (section 3.2, Tables 12–14); 170 µL DNA Clean Beads, two 80% ethanol washes, elution in 22 µL TE with 20 µL recovered (section 3.3); and Qubit ssDNA quantification with a yield of at least 80 fmol (section 3.4, Formula 3, Table 16).
- 🟢 Sections 1.1–1.2 restrict the input to MGI Duplex UMI / UDB adapter PCR products or an "MGI Dual-barcode standard product" and state the kit is **not** suitable for single-barcode libraries; section 1.3 says libraries made with it run on any MGI sequencer.
- 🔴 Manual 7.0 contains no DNB, rolling-circle, polymerase or sequencing-primer text at all: its endpoint is the purified, QC'd ssCir library. The nanoball steps on the page therefore describe the DNBSEQ platform rather than this kit, and are marked as such. Likewise the manual names only "Digestion Enzyme" — its identity and activity (and hence the explicit claim that it is an exonuclease acting on non-circular DNA) are not disclosed.
- 🟢 DNB generation uses rolling-circle replication; the product contains repeated copies of one circular template and loads onto the patterned DNBSEQ array.
- 🟢 MGI's [DNBSEQ Dual Barcode Adapter & Barcode Sequences 3.0](https://en.mgi-tech.com/Uploads/Temp/file/20240530/66583952cae5b.pdf), p. 4, prints UDB/UMI library-prep adapter trimming arms: forward `5′-AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA-3′` and reverse `5′-AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG-3′`. Its following tables print kit-specific index choices. These are not a universal circularization input or a complete adapter-junction description.
- 🟢 The [Dual Barcode Circularization Kit Manual 7.0](https://global-mgitech.com/wp-content/uploads/Documents/SOP-013-B02-185-7.0-MGIEasy-Dual-Barcode-Circularization-Kit-User-Manual-2.pdf), pp. 1–2, names Dual Barcode Splint Buffer and DNA Rapid Ligase but does not print the splint bases.
- 🔴 The manual does not say which of the two denatured strands is circularized, or what becomes of the complementary strand; the model keeps that fate unresolved.
- 🔴 The representative phosphorylated strand gives the inferred circle junction. The 2021 primer sheet gives candidate insert-entry bases. The adapter guide names a separate DNBSEQ Platform Sequencing Primer Reference Guide, which remains unlocated.

## 3. Molecular path

Circularization changes the topology before sequencing. Rolling-circle replication then changes copy number without making independent PCR molecules: all repeated units in one nanoball derive from one closed library strand.

## Full input-ledger review, 2 November 2026

Manual7.0 sections1.1–1.2 (text199–212) were reread after mandatory source
scraping. The graph input now explicitly requires an MGI DuplexUMI/UDB or
MGI dual-barcode standard PCR product. This is a caller-selected compatible
preparation, not arbitrary Illumina dsDNA and not a uniquely identified upstream
protocol. Whole adapter/end compatibility remains kit-specific and unassembled;
no automatic input-state import or guessed producer link is added.

## Region-level closure

The MGIEasy Dual Barcode Circularization Kit User Manual 7.0, sections
1.1–1.2 and 3.1, establishes the library class, denaturation, single-strand
circularization, and the named splint and ligase reagents. The model
preserves the selected representative strand's adapter–insert–adapter
order through ring closure. The sequence of the splint, its paired
register, and which denatured strand enters the circle remain unassigned.

## Visible UDB-family sequence example

Re-read the Dual Barcode Circularization Kit User Manual 7.0,
sections 1.1–1.2 and 3.1–3.4, and the MGI
[UDB Universal Library Prep Set manual 4.0](https://en.mgi-tech.com/Download/download_file_new/id/513),
including its circularization module and workflow. That manual confirms
UDB PCR products as one concrete input family. The MGI
[Dual Barcode Adapter & Barcode Sequences guide, v3.0](https://web.archive.org/web/20250908051456id_/https://en.mgi-tech.com/Uploads/Temp/file/20240530/66583952cae5b.pdf),
printed pp. 3–4, supplies the forward and reverse trimming motifs and
the two barcode regions, with 10-base barcode members listed in Table 1.

The selected example follows the explicitly phosphorylated strand in the
PCR-product figure. Its fixed arms bracket two ten-base barcode windows
and a symbolic insert. Those fixed arms are retained through circle closure
and represented in complementary tandem repeats. The native splint register
and the orientation of the barcode-file strings remain open.

The graph carries digestion products with the circle until bead cleanup.
The manufacturer names a digestion enzyme and the recovery procedure;
the displayed enzyme class remains unassigned. MGI's separate
[BGISEQ/DNBSEQ/MGISEQ oligos and primers sheet](https://en.mgi-tech.com/Uploads/Temp/file/20210122/600a95a858ddd.pdf)
lists an Ad153 splint and primers for that design. That listing does
not identify the Dual Barcode Splint Buffer's contents. The adapter
guide's specifically linked DNBSEQ Platform Sequencing Primer Reference
Guide remains open. No public sequencing reads were sampled.

MGIEasy Dual Barcode Circularization Kit manual 7.0 §3.2.2 distinguishes
the prepared digestion mix from the Stop Buffer added once digestion has
finished. The graph now follows the whole quenched mixture into the bead
cleanup and leaves the chemical identity of the kit enzyme open.
[MGI user manual 7.0](https://global-mgitech.com/wp-content/uploads/Documents/SOP-013-B02-185-7.0-MGIEasy-Dual-Barcode-Circularization-Kit-User-Manual-2.pdf)

## Native UDB PCR input, bounded review 2026-12-19

MGIEasy UDB Universal Library Prep Set 4.0 names the 16-reaction set
`1000022803` and its UDB Primers Adapter Kit module `1000022800`.
The native Adapter Kit 5.0 manual, §2.1 and Figure 2, shows a double-stranded
UDB adapter ligated to the insert before amplification with two distinct
barcode-bearing primers. The finished PCR product has one barcode on
each side of the insert. This kit directly names the companion Dual
Barcode Circularization Kit, so the upstream relationship is known for
this example. The drawings do not establish native primer orders,
ligation-tip sequences or occupied footprints. [UDB Universal Library Prep Set 4.0](https://en.mgi-tech.com/Download/download_file_new/id/513) · [UDB Primers Adapter Kit 5.0](https://global-mgitech.com/wp-content/uploads/Documents/SOP-013-B02-210-5.0-MGIEasy-UDB-Primers-Adapter-Kit-User-Manual-2.pdf)

The 16-reaction kit includes UDB-57. Table 1 of the adapter and barcode
guide v3.0 gives Barcode 1 `GACAATGCTC` and Barcode 2 `ATACTCACGC` as
`barcode.csv` entries. On the manufacturer's phosphorylated reference
strand, Barcode 2 is nearer the end and Barcode 1 farther away. The model
uses those positional names and ten-base windows. The example file
sequences are shown alongside the diagram because the orientation of
both values in the physical circle and nanoball remains open.
[MGI adapter and barcode guide v3.0](https://web.archive.org/web/20250908051456id_/https://en.mgi-tech.com/Uploads/Temp/file/20240530/66583952cae5b.pdf)

The product depicts both outer fixed intervals at their source lengths.
The display abbreviates the insert and begins each complementary repeat
at the inferred circle seam. The exact RCA primer site and occupied sequencing-read entries remain open. The guide names the
DNBSEQ Platform Sequencing Primer Reference Guide. Its exact source
locator and applicability remain to be established. The Ad153 and NEB
E9725 references remain comparisons to other preparations.

## Compatible G400RS dual-barcode PE100 example

MGI lists the 16-reaction UDB Universal Library Prep Set 1000022803 for
G400 PE100 or PE150. The G400RS quick-start guide H-020-000860-00 v1.0
(March 2024) supplies one compatible configuration using the PE100
sequencing set 1000016950 and the cPAS Barcode Primer 3 reagent kit
1000020834 for paired-end dual-barcode sequencing. The guide specifies
100 cycles per insert read and 10 cycles per barcode read. The instrument
also runs one correction cycle per insert read, for 222 cycles total.
These programmed lengths leave the physical template registers open.
The separate January 2021 sheet supplies candidate insert-entry orders.
Its older SE/PE barcode-primer names do not identify the AD153 Barcode
Primer 3 stock.
[UDB Universal Set compatibility](https://global-mgitech.com/library-preparation-kits/mgieasy-udb-universal-library-prep-set/) ·
[G400RS Quick Start Guide, pp. 1, 14 and 19](https://global-mgitech.com/wp-content/uploads/2025/04/DNBSEQ-G400RS-System-Quick-Start-Guide-1.pdf#page=19)

The historical G400RS sequencing set manual SOP-013-B01-082 v7.0 (March
2022) gives the FCL PE100 set 1000016950 V3.1, with flow cell 1000016985 and
sequencing kit 1000016949. The dual-barcode paired-end configuration adds
AD153 Barcode Primer 3 from kit 1000020834 V2.0 to cartridge well 4. The
MDA enzyme and reagent are combined separately in well 15. The prepared
cartridge and loaded array enter the same PE100 run. The single-end
configuration uses AD153 Barcode Primer 4. The 2022 manual's
100+100 and 10+10 settings agree with the separate 2024 quick-start example.
The historical reagent list identifies the stocks and their roles. Their
ordered bases and physical registers remain open.
[2022 G400RS sequencing set manual, p. 7](https://web.archive.org/web/20240716094751id_/https://en.mgi-tech.com//Uploads/Temp/file/20220616/62aacd2432d7b.pdf#page=16) ·
[2022 cartridge preparation, §7.3](https://web.archive.org/web/20240716094751id_/https://en.mgi-tech.com//Uploads/Temp/file/20220616/62aacd2432d7b.pdf#page=54) ·
[2022 dual-barcode cartridge, §7.4](https://web.archive.org/web/20240716094751id_/https://en.mgi-tech.com//Uploads/Temp/file/20220616/62aacd2432d7b.pdf#page=58)

The separate CoolMPS G400RS PE100 manual A0 lists the 1 µM AD153 Barcode
Primer 3 component 1000020833 in reagent kit 1000020834 V2.0. This
inventory entry identifies the component in the CoolMPS configuration.
The selected standard FCL PE100 setup follows the 2022 manual above.
[CoolMPS manual, Table 2-5](https://hpst.cz/sites/default/files/download/2020/11/dnbseq-g400rs-coolmps-high-throughput-sequencing-set-user-manual-a0.pdf#page=11)

The purified ssCir stock enters a separate primer-hybridization reaction
with Make DNB Buffer. The kit adds Make DNB Enzyme Mix I and Enzyme Mix II
(LC) for rolling-circle amplification in this configuration. Stop DNB
Reaction Buffer ends copying. The March 2024 guide withdraws 2 µL of
stopped DNBs for a separate Qubit ssDNA concentration measurement. It
specifies 8 ng/µL for qualification and calls for repreparation when it
fails. It describes optional dilution above 40 ng/µL to 20 ng/µL with
DNB Load Buffer I for FCL PE100. The retained DNB stock then enters the
loading mixture with DNB Load Buffer II and Enzyme Mix II (LC). These
handoffs carry the same repeat. The Qubit result now controls qualification
of the retained stock in the diagram. The May 2024 G400RS sequencing-set
instructions confirm the same FCL PE100 set, flow-cell and sequencing-kit
identifiers, AD153 Barcode Primer 3 kit and separate concentration
qualification and loading mixture. The exact RCA primer order and
annealing register remain open.
[G400RS Quick Start Guide, pp. 3–8](https://global-mgitech.com/wp-content/uploads/2025/04/DNBSEQ-G400RS-System-Quick-Start-Guide-1.pdf#page=3)
[G400RS sequencing-set instructions v10.0, §§4.4 and 6.2](https://mgi-tech.com/uploads/files/20250512/11f3ee17a1c898c6b66a4c0921ca1958.pdf#page=41)

The July 2025 G400 software guide revision 6.0 shows the combined dual-barcode
CSV format in Fig. 12. Its example entries concatenate Barcode 1 and
Barcode 2 from the manufacturer sequence table in that order. Applying
the same format to UDB-57 gives `GACAATGCTCATACTCACGC`. These values are
for demultiplexing. The physical orientation of the two words, the AD153
primer contact and the internal DNB read boundaries remain open.
[G400 software guide revision 6.0, pp. 14–15](https://global-mgitech.com/wp-content/uploads/Documents/H-020-000148-00-DNBSEQ-G400-Series-Genetic-Sequencer-Software-Guide_English_RUOIVD_WHSZ-1.pdf#page=21)

## DNBSEQ readout

The kit hands off a purified single-stranded circle. DNB preparation copies that
circle into one strand with tandem complementary repeats. The schematic shows one
representative repeat with both 10-base UDB barcode windows and the insert. The
drawing starts at a symbolic origin within the tandem copies. The exact RCA initiation site
and polymerase for the downstream instrument kit remain open.

On the DNBSEQ platform, Read 1 measures the insert on the nanoball template. For
paired-end sequencing, copying the complementary template allows Read 2 to measure
the other end. The two adapter barcode regions identify the sample. The MGI adapter
guide names Barcode 1 and Barcode 2 by distance from the 5′ phosphate on its PCR
product reference. The diagram tracks Barcode 2 and Barcode 1 relative to the
representative phosphorylated circle precursor. The occupied sequencing primer sites remain open. The compatible G400RS PE100 program below gives the read and barcode cycle counts for one explicit configuration.
[MGI DNBSEQ technology guide](https://us.global-mgitech.com/technologies/dnbseq-technology/) ·
[MGI Dual Barcode Adapter & Barcode Sequences v3.0, pp. 3–4](https://device.report/m/0bf4e14e4bd592ecce9e4104d29a9f43cb0d3603c3396fe7f998417332f90fea.pdf)

## Closed UDB strand from the original PCR-product figure

The exact manufacturer guide 3.0 was recovered from a public archive.
The image on printed p. 3 shows both PCR-product strands and marks the
right-hand 5′ phosphate on the lower strand. Reading that strand
5′→3′ gives 20 fixed bases before Barcode 2 and 18 fixed bases after
Barcode 1. Its internal fixed arms lie directly beside the insert.
The inferred circle joins those known ends and the downstream RCA
repeat carries their complement into the patterned array. The kit’s
native splint register and the physical orientation of the two UDB-57
barcode-file strings remain open.
[Archived original MGI guide, printed p. 3](https://web.archive.org/web/20250908051456id_/https://en.mgi-tech.com/Uploads/Temp/file/20240530/66583952cae5b.pdf#page=4)

IDT’s original G400 demonstration names the same Dual Barcode
Circularization Kit for a separate upstream UDB plate preparation.
It corroborates the ssCir handoff. Its benchmark reports an aggregate
cycle count and leaves the exact primer-defined intervals and
acquisition recipe of the selected UDB-57 preparation open.
[IDT demonstration protocol](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/protocol/preparing-ngs-libraries-using-the-xgen-dna-library-prep-kit-ez-and-mgieasy-udb-primers-adapter-kit-for-sequencing-with-the-dnbseq-g400-system.pdf)


## Candidate insert entries from the MGI primer sheet

The archived January 2021 MGI oligo sheet, PDF p. 5, prints the
32-base Read 1 and Read 2 primers. Read 1 has one full complementary
contact on the representative UDB nanoball repeat. Its 3′ end faces
the insert. Read 2 has one full complementary contact at the opposite
insert entrance on the inferred second-strand template. This assignment
uses the full manufacturer orders and the insert-flanking regions of
the original UDB structure.
[Archived MGI oligo sheet, p. 5](https://web.archive.org/web/20251111140944id_/https://en.mgi-tech.com/Uploads/Temp/file/20210122/600a95a858ddd.pdf#page=5)

The same sheet labels two older barcode primers for SE and PE workflows.
The older Barcode SE oligo pairs to the local complementary UDB repeat
immediately beside Barcode 1. Barcode PE pairs to the original UDB strand
immediately beside Barcode 2. The diagram shows both candidate contacts
in a disclosure with their template orientations. The UDB-57 barcode-file orientations are still
unassigned. The T7 instrument guide lists a separately named AD153
Barcode Primer 3 for dual-barcode paired-end acquisition and Primer 4
for single-end acquisition. The older oligo labels do not establish the
orders of those catalogued stocks. The guide also gives separate App-A
and App-D primer supplies.
[DNBSEQ-T7 instrument guide](https://global-mgitech.com/wp-content/uploads/2025/02/DNBSEQ-T7-user-manual.pdf#page=29)

The candidate entries leave the actual occupied primer sites, RCA
initiation and the far boundaries of sequenced intervals open.
The Fast FS Exome guide H-940-001195-00-03 v1.0 corroborates dual-primer
barcode supply for its own bundled reagent sets. Its appendix gives
layout IDs. The native 16-reaction UDB Universal Library Prep Set is the
selected input.
[MGI Fast FS Exome guide, Table 11](https://en.mgi-tech.com/Uploads/detail/2024-09-04/66d8068be4931.pdf#page=15)
