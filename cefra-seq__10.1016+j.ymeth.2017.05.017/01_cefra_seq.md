# CeFra-seq — identity/source-blocked

Lefebvre et al.(2017), *CeFra-seq: Systematic mapping of RNA subcellular distribution properties through cell fractionation coupled to deep-sequencing*. DOI https://doi.org/10.1016/j.ymeth.2017.05.017 .

🟢 Primary publisher-index/PubMed title, abstract and limited procedure overview identify the named fractionation-plus-RNAseq method. This is discovery-level identity/overview evidence, not a full chemical-source review. The source manifest marks the defining DOI for manual retrieval because the open full text was unavailable. Normal web access to the actual publisher article URL returned HTTP403. The source bundle and its scraper results cannot establish whether the defining paper reports oligos.

The defining abstract lists nuclear, cytosolic, endomembrane, cytoplasmic-insoluble and extracellular extracts, but the actual complete preparative original was not obtained in this pass. The private preview follows the later linked ENCODE sample-preparation document from K562 homogenate through cytosolic RNA recovery. The defining 2017 library construction, exact kit option and read geometry remain open.

## Bounded library follow-up

🟢 The publisher preview for Lefebvre et al. names Illumina RiboZero depletion
and HiSeq 2000 for the K562 fractions. The [full defining article](https://www.sciencedirect.com/science/article/pii/S1046202316304066)
still could not be opened. The preview does not identify the downstream library
prep kit or its oligos.

🟢 The [later study](https://doi.org/10.1261/rna.063172.117), Benoit Bouvrette et al.
(2018), “Library generation and RNA sequencing,” names TruSeq Stranded mRNA for
libraries made from Epicentre Ribo-Zero Magnetic Gold-depleted RNA or from
separately poly(A)-enriched RNA. It used paired-end 50-cycle HiSeq 2000
sequencing. Its named human and fly samples are HepG2 and D17. The gene-specific
qPCR primers in the preceding validation section are unrelated to library
construction.

🟡 [Illumina's October 2017 TruSeq Stranded mRNA reference guide](https://emea.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseq-stranded-mrna-workflow/truseq-stranded-mrna-workflow-reference-1000000040498-00.pdf)
(1000000040498 v00, pp. 2–3, Figs. 3–6) identifies the conditional kit precursor
for that later experiment: a dUTP-marked second cDNA strand, a 3′ dA overhang at
each end of the blunt cDNA duplex, and complementary 3′ dT adapter ends. The
workflow figure shows the single-index option and explicitly mentions a
dual-index alternative. This establishes possible geometry for the later kit
workflow. The source does not establish which kit chemistry or index option
the earlier K562 preparation used.

A molecular schematic for the defining 2017 protocol still requires the
full-text library construction section and the relevant kit or procedural
sources it identifies. No read analysis or missing-information confirmation
was performed.
## ENCODE preparation document

The 2017 preview points to ENCODE experiment ENCSR885DVH. Its
Lécuyer-lab experiment record links the “Cell Fractionation followed
by RNA-seq (CeFra-Seq)” sample-preparation document. ENCODE records
the document object as created on 9 January 2019, and the linked
PDF filename identifies a 2018 official protocol. The released attachment has since been retrieved and checked against
its source metadata. Page 2 describes its four-fraction workflow and
names an Illumina TruSeq Stranded kit with either poly(A) enrichment
or rRNA depletion. Its references cite the 2017 Methods paper.
The document establishes the kit family for the 2018 ENCODE procedure.
The exact kit option and molecular geometry for the defining 2017 K562
preparation remain open.
[ENCODE experiment](https://www.encodeproject.org/experiments/ENCSR885DVH/)
[Linked ENCODE document](https://www.encodeproject.org/documents/542c53d0-819d-4197-a2c4-07dd68e3e542/)

The Lécuyer lab’s ENCODE3 protocol is dated 1 December 2018. Its cover and
overview describe K562 fractionation, independent RNA and protein checks,
and library routes after poly(A) selection or ribosomal RNA depletion. It is
a later laboratory protocol. Its wording does not resolve which library
preparation applied to the 2017 K562 experiments. The 2017 publisher full
text was still inaccessible through the checked route.
[Lécuyer lab ENCODE3 protocol](https://www.encodeproject.org/documents/542c53d0-819d-4197-a2c4-07dd68e3e542/@@download/attachment/Cell%20Fractionation%20and%20RNA%20Seq%20Protocol%20ENCODE%20Lecuyer%20Lab%202018%20Official.pdf)

## Deposited read layout for the separate cytosolic comparison

The ENCODE ENCSR384ZXD experiment metadata identify the Lécuyer lab K562
cytosolic poly(A)+ comparison. Its two biological replicates have released
HiSeq 2000 pairs, ENCFF376BGG/ENCFF661MQT and
ENCFF966SGR/ENCFF876TLM. The second pair maps to SRR4421722 (GSM2343644),
whose run XML reports two fixed 50-base reads. The dataset was released in
2016, while the currently linked lab
document bears a 2018 date. The file records establish the deposited layout
for this experiment. Which molecular library pathway belongs to the defining
2017 methods, and whether the illustrated extraction matches these replicates,
remain open. No reads were sampled.
[ENCODE experiment](https://www.encodeproject.org/experiments/ENCSR384ZXD/)
[ENCODE replicate 2 Read 1 metadata](https://www.encodeproject.org/files/ENCFF966SGR/)
[NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR4421722)

## Cytosolic RNA recovery

The K562 ENCODE document names TRIzol LS Cat. 10296-010 and delegates
RNA recovery in step 29 to the standard manufacturer procedure. The
printed Invitrogen manual MAN0000806 Rev. A.0 for that catalogue number
describes separating the RNA-bearing aqueous phase, recovering precipitated
RNA and washing and resuspending the pellet. The private graph shows those
physical states and retains the other phases separately. The ENCODE source
leaves the manual revision and exact run conditions unassigned.

The separate cytosolic poly(A)+ archive SRR4421722 has two fixed 50-base
mates. The preview keeps that comparison distinct from the RNA extraction
shown. The exact link from this extraction to library construction and the
defining 2017 native reagent and read geometry remain open.
[ENCODE preparation](https://www.encodeproject.org/documents/542c53d0-819d-4197-a2c4-07dd68e3e542/) · [TRIzol LS manual](https://tools.thermofisher.com/content/sfs/manuals/trizol_ls_reagent.pdf) · [SRR4421722](https://www.ncbi.nlm.nih.gov/sra/SRR4421722)
