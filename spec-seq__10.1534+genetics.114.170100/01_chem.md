# High-Resolution Specificity from DNA Sequencing Highlights Alternative Modes of Lac Repressor Binding

DefiningDOI: 10.1534/genetics.114.170100

Zuo and Stormo (2014), Genetics 198, 1329–1343. The working schematic traces the published LacOR2 substrate from synthetic strand through separate recovery and indexing of shifted and unshifted bands.

## Sources reviewed

- The [published journal article](https://academic.oup.com/genetics/article/198/3/1329/6065695), Methods, “Library design and preparation” and “Bound and unbound DNA separation for sequencing”. The indexed publisher PDF supplied the Methods text for this pass.
- File S1, p. 4 SI, “Primer sequences” and “Randomized libraries sequences”, and Figure S1 on p. 5 SI, inspected in the publisher PDF containing the Supporting Information.
- [GSM1499819](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1499819), the Lac repressor + LacO deposit record for R2, R3.1, R3.2 and R4, through the extraction and data-processing fields. No raw reads were sampled.

## Duplex preparation and fluorescence

🟢 File S1 lists the LacOR2 template as `GATAGTCTCATTTTCACC AATTGTNANCGNTNACAATT AGATCGGAAGAGCGGTT` and PE2-reversed-FAM as `/56-FAM/TGCTGAACCGCTCTTCCGATCT`. Methods use the FAM-labeled reverse primer and Taq polymerase to copy the degenerate synthetic strand. Exonuclease I removes residual single-stranded DNA before column purification.

🟡 The primer’s 3′ end pairs to the complete right-hand LacOR2 handle. Copying produces the complementary strand across the operator and left handle, with the FAM-bearing 5′ primer tail unpaired. The model derives the copied strand and checks pairing. This derivation is specific to LacOR2.

## Fraction recovery and indexing

🟢 Lac repressor binding is followed by native electrophoresis and fluorescence imaging. The shifted and unshifted bands are excised, extracted and column-purified separately. Each recovered fraction is indexed and amplified independently with the named PE1-Genetics1/2 and PE2.0 primer classes.

🟢 File S1 gives PE1-Genetics1 as `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT NN GATAGTCTCATTTTCACC` and PE1-Genetics2 as the same sequence with `NNN` at that barcode position. Both designs have the same 3′ contact on the copied strand. The dinucleotide primer illustrates that contact, with design and barcode assignment to particular fractions left open.

## Sequencing boundary

🟢 The paper recommends a typical MiSeq single-end 75-base run. GSM1499819 describes an inline fraction barcode followed by the `GATAGTCTCATTTTCACC` flank, the binding site and downstream PE2 sequence. The manufacturer’s legacy PE DNA list supplies the reference PE PCR Primer 2.0 order. It matches the primer class explicitly named in the Methods. The actual run cycle count and barcode-to-fraction mapping remain open. No absence claim is made.

## Legacy PE2.0 compatibility

The historical Illumina PE DNA oligo table prints PE PCR Primer
2.0. Its 17-base 3′ end matches the original LacOR2 right-hand
handle. A conditional product derived from the two listed primer
classes also places the legacy Read 1 primer immediately before
the inline fraction barcode. This agrees with the order reported
for GSM1499819. The illustrative two-base barcode design still
leaves the actual barcode length and assignments open for each
recovered band. Its exact acquisition remains unresolved.
No reads were sampled.
[Illumina legacy PE DNA oligos](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)
[LacOR2 study deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1499819)

Both indexed fractions now use the same checked reference geometry
in the workflow. The legacy PE2.0 contact spans the LacOR2 right-hand
handle, and the PE1 design contacts the opposite strand at the left
handle. The resulting product retains both primer contributions and
the operator. The two-base barcode is a representative published
design. The three-base PE1 design has the same 3′ contact. The study's
assignment of these designs and individual barcodes to shifted or
unshifted fractions remains open.
