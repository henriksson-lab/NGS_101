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
- 🔴 The exact circle junction for a selected upstream library kit and the sequencing-primer bases remain unresolved. The adapter guide refers to a separate DNBSEQ Platform Sequencing Primer Reference Guide, which has not yet been reviewed.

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
[Dual Barcode Adapter & Barcode Sequences guide, v3.0](https://en.mgi-tech.com/Download/download_file_new/id/515),
printed pp. 3–4, supplies the forward and reverse trimming motifs and
the two barcode regions, with 10-base barcode members listed in Table 1.

The example follows an inferred forward-read reference orientation,
showing the forward filter in its reported orientation and the reverse
filter as its reverse complement around a symbolic insert. The flanks
and barcode windows are schematic. This is a representative regional
view, with the exact distance between motifs, terminal bases, selected
circle strand, and splint pairing still open. The same regional sequence
is carried into the circle and its downstream complementary repeats.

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

## DNBSEQ readout

The kit hands off a purified single-stranded circle. DNB preparation copies that
circle into one strand with tandem complementary repeats. The schematic shows one
representative repeat with both 10-base UDB barcode windows and the insert. The
registered ends in the drawing use a symbolic origin. The exact RCA initiation site
and polymerase for the downstream instrument kit remain open.

On the DNBSEQ platform, Read 1 measures the insert on the nanoball template. For
paired-end sequencing, copying the complementary template allows Read 2 to measure
the other end. The two adapter barcode regions identify the sample. The MGI adapter
guide names Barcode 1 and Barcode 2 by distance from the 5′ phosphate on its PCR
product reference. The diagram tracks the two regions relative to the representative
circle precursor. Assignment to the physical strand retained by this kit, the
sequencing primer contacts and the run's cycle recipe remain open.
[MGI DNBSEQ technology guide](https://us.global-mgitech.com/technologies/dnbseq-technology/) ·
[MGI Dual Barcode Adapter & Barcode Sequences v3.0, pp. 3–4](https://device.report/m/0bf4e14e4bd592ecce9e4104d29a9f43cb0d3603c3396fe7f998417332f90fea.pdf)
