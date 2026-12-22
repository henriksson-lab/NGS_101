# ARTR-seq — selected standard PTBP1 preparation

[Profiling of RNA-binding protein binding sites by in situ reverse transcription-based sequencing](https://doi.org/10.1038/s41592-023-02146-w), NatureMethods2024. Inspected published PMC10864177 mainStrategy/Methods186–246/ExtendedData1biotin/RTasecontext; actual mainPDFp2; SI1MOESM1 SupplementaryFigure1/Tables1–3, actualPDFp3. Two selected originals; no whole-source or missing-information audit.

## Distinct physical preparation

🟢 ARTR uses antibodies to localize a proteinA/G–reverse-transcriptase fusion to an RBP, then copies nearby RNA in situ with biotin-bearing dNTPs. It does not substitute UVcrosslink/IP, RT&Tag oligo-dT/tagmentation or a CLIP library constructor. Select standard40kHepG2/PTBP1 cells and the pAG-engineeredMMLV(25–497),30aa-linker fusion chosen in the Results. Its upstream protein-expression/purification recipe remains a prepared-stock boundary. Formaldehyde can retain indirect neighboring RNA/protein interactions; proximity labeling is not proof that every read represents a direct protein–RNA contact.

🟢 Fix1.5%PFA10minRT, quench125mMglycine5min, DPBSwash2×, permeabilize0.5%Tritonice10min, DPBSwash2×. Block1mg/mlBSA/.2U/µlRNaseOUT30min. Primaryantibody inblockingbuffer1h (manufacturerIF dilution or1:200 absentguidance), wash3×DPBS3min; fluorescentsecondary1:50030min/wash3×; pAG-RTase10nMinblockingbuffer30min/wash3×. The fusion protein is already bound when RT starts: no second fresh RT-enzyme addition is invented.

🟢 The source prepares the RT mixture in50µlbuffer (final-volume convention/individual stock volumes unassigned), supplying2µMadapter-N10primer, .05mMbiotin16-dUTP/.05mMbiotin16-dCTP/.05mMdTTP/.05mMdCTP/.1mMdATP/.1mMdGTP/1UµlRNaseOUT inDPBS+3mMMg. React37°C30min, stop20mMEDTA/10mMEGTA3minRT. Modified DNA residues contain biotinylateddU/dC; dU is not an RNA ribonucleotide or a claim about the base reported after PCR. Stainanti-biotinAlexa4881:2001h, Hoechst33342 at1µg/ml15min and image. Physical antibody/dye contributions and carryover remain explicit.

🟢 PK1mg/ml37°C2h precedes phenol/chloroformpH8 extraction/ethanol concentration. DigestRNA withRNaseH and1:20RNaseA/T1 in50µlbuffer37°C1h. Enrich biotin-cDNA on10µlC1streptavidinbeads20minRT; sourcebeads were preblocked30minRT with1µg/µl eachBSA, salmon-spermDNA andyeasttRNA. Those are real molecular blockers, not free fresh capture probes. Complete RNA digestion, capture specificity and yields are unassembled.

🟢 Suspendcapturedbeads inligationmixture50mMTris7.5/10mMMg/25%PEG8000/1mMATP/1UµlT4RNAligase1/5µM5P-N8DNAadapter,25°C16h. Releasebiotin-cDNA in95%formamide/10mMEDTA8 by95°C10min, EtOHprecipitate and dissolve10µlwater. Amplify40µlreaction with1×NEBNextUltraIIQ5MasterMix, all10µlcDNA and.5µMIlluminasequencingprimers; E7335S is the source's example, not proof of the exact chosen whole primer/index sequence. PCR98°C30s,13cycles98°C10s/60°C30s/65°C45s,65°C5min. Select180–400bpusing6%NovexTBEgel. SourceNextSeq550/2000 orNovaSeq6000 platforms; exactstandardrunlength/readprimerlanding remain unassembled.

## Oligo and identifier scopes

🟢 Standard adapter-RTprimer: `AGACGTGTGCTCTTCCGATCTNNNNNNNNNN`. Its N10 is random priming sequence, not assigned a UMI or cell-barcode role. The optional low-input/tissue RTprimer inserts a distinct8ntbarcode beforeN10; that branch is not merged into the standard selected construct or used to invent a baseline cell barcode.

🟢 3primecDNAadapter: `5′Phos-NNNNNNNNAGATCGGAAGAGCGTCGTGT-3′SpC3`. The source8ntUMI is in this adapter, supported by primarydata-processing Methods. SpC3 is a nonnucleotide3endblock, not extra S/C DNA bases. Known5Pdonor and full sourceadapter are retained; completeoccupiedcDNA/ligationproduct geometry remains unassembled.

SI1Table1 consists of analyticalqPCR primers, andTable2 of knockdownsiRNAs. The actualPDFp3 header/rows were inspected; neither is substituted for the source's library amplification primers. SI1Table3 describes samples and comparisonreadcounts. No historical NEB primer/kit recipe, barcode whitelist, complete end geometry or primer landing is supplied by brand-name similarity.

The input control omits the primaryantibody; low-input uses4%PFA and pools two barcoded biologicalreplicates afterPK. Tissue/imaging/stress/strongRNase variants have their own source scope. They are not fake splits of the selected sample or counted as separate protocols. FulltargetRNA, modifiedDNApositions, fusion/antibodyoccupiedcomplexes, all offproducts and exact library/read layouts remain unassembled, not confirmed absent. The schematic presents the published standard preparation with those molecular limits explicit; it does not establish complete reaction or source validation.

The PCR primer supply inventory exposes forward- and reverse-role primer classes with whole bodies unassembled. Their actual molecular species count, stock count and packaging remain unassigned; this does not invent an exact two-tube premix or E7335S sequence construction.

## Public preparation scope

The public schematic uses the published standard antibody-directed preparation through gel-purified amplified DNA and its physical sequencing allocation. Its source inventory is a literal curator-reviewed list covering fixation/localization, copying/capture and library finishing; adding an input does not automatically extend that evidence coverage. The existing proximity and identifier source findings remain required and mapped to the operations that implement their scope. No required source item was removed or excluded.

Known source RT and adapter sequences are displayed. Standard PCR primer bodies, occupied substrates, complete amplicons and run-cycle spans remain unassembled. This does not substitute analytical SI qPCR primers or current vendor kit sequences for the source library primer supplies. Full preparation and chemistry warnings remain available in the collapsed workflow.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read the published standard ARTR Methods from fixation/antibody localization through cDNA ligation and amplification. Ten visible states now distinguish the retained pAG-RTase, six nucleotide classes, imaging before extraction, RNaseH/A-T1 digestion and preblocked streptavidin capture. Prepared pAG fusion-protein manufacture remains upstream of this selected library workflow.

🟡 The known N10 RT primer is random priming, while N8 on the separately ligated5P/3SpC3 adapter is the molecular UMI. The intended 3′cDNA-to-5′adapter join is inferred in an unassembled occupied context; SpC3 is nonnucleotide. Formamide/heat release is not asserted to remove biotin chemically. Whole PCR orders/index/run lengths and complete UMI read-cycle mapping remain unassembled; E7335S remains a source example, not an inherited kit recipe. This bounded presentation review does not complete source or reaction validation.

🟡 The graph follows the adapter-bearing cDNA class into the heated
formamide eluate and through precipitation to PCR. The representative
precursor retains the adapter UMI and SpC3 block. The bead residue has
its own unresolved fate, and the historical PCR primer sites remain open.

## Conditional E7335S primer contacts

The published library amplification Methods name E7335S as an
example. The NEB E7335-family manual v8.0, pp. 5–6, gives the
universal primer and index-primer family. The reference model
checks 20 paired bases on the published UMI adapter for the
universal primer, and a 21-base contact on a complementary
copy of the RT-primer arm for the reverse primer. The ordered
index member, exact study reagent revision and occupied
reaction geometry remain open. No reads were sampled.
[NEB E7335-family manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7710)

### Final DNA selection

The standard ARTR-seq Methods specify purification on a 6% Novex TBE gel with a 180–400 bp collection window. The graph shows the selected DNA band and excluded gel regions, then follows recovered DNA into loading. The extraction kit and conditions remain unassigned. The NEB E7335S example in the same paragraph does not identify the exact primer pair used in a specific run.

## Conditional duplex through gel recovery

The standard Methods name E7335S as a PCR primer example. The graph
shows the compatible family as an inferred production route from the
study's adapter-ligated cDNA. The universal primer copies across the
ligation junction and supplies P5. The indexed primer anneals to the
copied RT-primer arm and supplies P7 and the kit's six-base index
window. The study's own cDNA adapter is retained in the model. The same
duplex is carried through the 180–400 bp gel band and recovery. The
study's actual primer stock and numbered index remain open.

The computed TruSeq Read 1 contact enters the adapter's eight-base UMI
before the RNA-derived sequence. Primary data processing moves the UMI
to the read name and trims an extra four bases from the adapter-free
3′ end to reduce mismatches from random priming. The standard sample's
archived single read supports the read assignment. The loaded primer
and original acquisition mask remain open.
[Manufacturer primer table, printed p. 5](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf)

## Matched standard-library sequencing endpoint

The defining paper’s Data availability links GSE226161. Its sample
[GSM7065962](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7065962)
is the standard HepG2 40k PTBP1 replicate 1. NCBI RunInfo and the
[SRR23628465](https://www.ncbi.nlm.nih.gov/sra/SRR23628465)
run XML Statistics identify a NextSeq 550 and one 86-base archived read
per spot with zero length standard deviation. This is the standard
library endpoint for the matched sample. Original cycle mask and
sequencing-primer occupancy remain open. No reads were sampled.
