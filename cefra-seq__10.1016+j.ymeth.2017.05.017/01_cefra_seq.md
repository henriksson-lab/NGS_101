# CeFra-seq — identity/source-blocked

Lefebvre et al.(2017), *CeFra-seq: Systematic mapping of RNA subcellular distribution properties through cell fractionation coupled to deep-sequencing*. DOI https://doi.org/10.1016/j.ymeth.2017.05.017 .

🟢 Primary publisher-index/PubMed title, abstract and limited procedure overview identify the named fractionation-plus-RNAseq method. This is discovery-level identity/overview evidence, not a full chemical-source review. The standard source tool acquired no original files; its MANIFEST marks the defining DOI manual/no open full text. Normal web access to the actual publisher article URL returned HTTP403. Mandatory scraper on the actual empty acquired bundle returned no sequences; that is not evidence of absent oligos.

The defining abstract lists nuclear, cytosolic, endomembrane, cytoplasmic-insoluble and extracellular extracts, but the actual complete preparative original was not obtained in this pass. No protocol graph, reaction conditions, molecular partition/cleanup recipe, full library construction or read geometry is invented from general fractionation knowledge or abstracts. This entry remains uncollected for chemistry coverage.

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
PDF filename identifies a 2018 official protocol. The standard
attachment retrieval returned HTTP 405, and the document could
not be opened in the available browser route. The document's
contents and applicability to the original 2017 K562 preparation
remain open. The metadata establish the document identity.
[ENCODE experiment](https://www.encodeproject.org/experiments/ENCSR885DVH/)
[Linked ENCODE document](https://www.encodeproject.org/documents/542c53d0-819d-4197-a2c4-07dd68e3e542/)
