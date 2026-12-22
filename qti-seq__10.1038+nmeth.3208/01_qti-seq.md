# QTI-seq

[Defining publication](https://doi.org/10.1038/nmeth.3208).

## Selected library and sequencing readout

The final Online Methods describe protected footprint RNA, a barcoded
RT primer with two DNA blocks separated by Ø, cDNA circularization,
APE1 reopening and amplification with qNTI201 and qNTI200. In the
inferred reopened strand, incision lies 5′ of Ø and leaves a phosphate
on the terminal abasic residue and an opposing 3′ hydroxyl. Gao et al.
print Ø without naming its synthetic form (for example a natural AP site or a
tetrahydrofuran dSpacer); the page draws the whole printed MCA02 primer with Ø as
a labelled non-nucleotide residue (2026-12-20 unresolved-primer round, which also
replaced the space-stripped reagent labels and moved their conditions into
condition inputs). The first PCR primer pairs to
the recovered opened strand. The second pairs to its computed daughter.
The model carries that duplex through gel recovery and pooling, then
checks the complete custom HiSeq primer site on the loaded representative.
The study's PCR program and stocks come from Gao et al. The NEB protocol
corroborates the named Phusion family and its HF buffer. The historical
SuperScript III instructions support the named RT family and leave the
study's exact RT program open.
[Gao et al., Online Methods](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/Gao_et_al-2014-Nature_Methods.pdf)
[NEB APE1 incision and termini](https://www.neb.com/en/tools-and-resources/selection-charts/properties-of-dna-repair-enzymes-and-structure-specific-endonucleases)
[NEB Phusion instructions](https://www.neb.com/protocols/pcr-protocol-m0530?country=en-us&device=pdf)

The selected control HEK293 deposit, SRR1630828, lists one forward
application read and a nominal spot length of 28. The first 2,048
records in the ENA FASTQ ranged from 25 to 33 bases. On the inferred
registers, MCA02, LGT03, YAG04 and HTC05 would leave two barcode bases
at the read start. Of these prefixes, TG appeared in 66 sampled reads,
AC in 64, CT in 280 and GA in 3. No candidate was invariant. The
deposited length range is consistent with the paper's processed-read
interval. The record leaves the actual processing applied before deposit,
the original acquisition cycles, index read and physical primer occupancy
unassigned. The sample was limited to records SRR1630828.1 through
SRR1630828.2048 within the first 2 MiB of the ENA gzip file.
[ENA selected run](https://www.ebi.ac.uk/ena/browser/view/SRR1630828)
[ENA experiment XML](https://www.ebi.ac.uk/ena/browser/api/xml/SRX740745)

## Earlier source audits

🟢 Source scope: associated author manuscriptNIHMS642756/PMC4344187 Methods110–142 with originalPDFp10 wholemodifiedoligos visually verified; publishedNatureSI MOESM592 Figure1/2captions; The publisher landing page was previously limited to a subscription preview. The final Online Methods are now verified for the downstream library in the institutional copy linked below.

## Selected cultured-cell initiation footprint branch

🟢 Two10cmcell dishes into400µlice-coldpolysomebuffer (10mMHEPES7.4/100mMKCl/5mMMgCl2) containing5µMLTM; MatrixD6×20s with40siceintervals, clarify12000×g4°C10min and retainactualsupernatant. CHX100µgml is a separate comparator choice, not added together to selectedLTMlysate. Incubate lysate15min with25µMpuromycin,16mMHEPES7.4,10mMcreatinephosphate,0.1mMspermidine,40µgmlcreatinephosphokinase,0.8mMATP. The physical LTM/PMY treatment is intended to retain initiatingribosome populations while releasing elongating populations; exactselectivity/occupancy are not assumed. It is not a computational peak filter.

🟢15–45%sucrosegradient in10mMHEPES7.4/100mMKCl/5mMMgCl2/CHX100µgml/5mMDTT/20UmlSUPERaseIn,SW41,38000rpm100min4°C; fractionate0.375mlmin,1minfractions. The source names pooledpolysomes; exactselectedfractionnumbers/relativeweights are unassembled, not silently replaced by an isolatedmonosomefraction. E.coliRNaseI750Uper100A260,4°C1h;SUPERaseIn50Uper100URNaseI stopsdigestion,TRIzolRNAextract. LiverRiboTagantiHAcapture is a separate branch, not inherited into culturedcells.

🟢 Source15µlPNKdephosphorylation:20UT4PNK/10USUPERaseIn/1×PNKbuffer37°C1h/65°C20min. Do not silentlyaddATP or invent5Pformation here; source3OHsubstrateclassforPAP remainsqualified.15%denaturingRNA PAGE, actualSYBRGoldvisualization, excise~28ntband, crush/overnight300mMNaOAc5.5/1mMEDTA/inhibitor,SpinX/ethanol.65°C30sdenature,8µlPAPreaction1mMATP/3UE.coliPAP/.75UµlSUPERaseIn37°C45min.

🟢 Four whole5′Pbarcoded RTorderings from originalp10 are preserved literally, including source `Ø` between DNAblocks. `Ø` is not converted into an ordinarybase, assigned a particular commercialspacer, or silently dropped. Commonpre-Ø DNAarm derivesfromreversecomplementRA5 and sourceprefixes. WholeMCA02: `pCAGATCGTCGGACTGTAGAACTCTØCAAGCAGAAGACGGCATACGATTTTTTTTTTTTTTTTTTTTVN`. LGT03/YAG04/HTC05 replaceleadingthreebases byGTG/AGG/TCG. The source says barcodes; exactbarcodewindow boundary/studyassignment is unassembled (sourcevariableprefixes are not molecularUMIs). DownstreamDNAblock iscanonicalP7minusitslast3bases +T20+VN. SourceprintedRTprimerconcentration **2.5mM** retained without µMrepair;0.5mMdNTP,65°C5min/ice5min thenSSIII200U/RNaseOUT40U/TrisKClMgDTT, RTprogramme delegatesvendor.

🟢10%denaturingPAGE~100ntextendedcDNA selection/300mMNaCl1mMEDTA.20µlCircLigaseII100U/1×buffer/2.5mMMnCl2/1Mbetaine60°C1h/80°C10min. APE1 7.5U37°C1h re-linearizes sourcecircularssDNA in20mMTrisacetate/50mMKacetate/10mMMgacetate/1mMDTT; the exact synthetic abasic chemistry and all end-product populations remain unassembled.10%denaturingPAGE~100ntlinearDNA selection. WholeqNTI200=`CAAGCAGAAGACGGCATA`; wholeqNTI201=`AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGACG`; wholecustomsequencingprimer=`CGACAGGTTCAGAGTTCTACAGTCCGACGATC`.

🟢 Phusion0.5U/0.2mMdNTP/0.5µMeachprimer/1×HFbuffer,12cycles98°C10s/60°C20s/72°C10s after98°C30s.8%nativePAGE~120bpband, BioanalyzerQC, actualequal-amountbarcodedlibrarypool withsourceotherlibrarycontributions/selectedaliquots anduntransferredstocks.3–5pMHiSeqloading. Processing25–35ntreads/12ntPsiteoffset is computational; it does not establish a complete physicalrunmask or exact initiationselectivity.

🟡 Deferred: remaining directly linked vendor/predecessor recipes, exactgradientfractions, Øchemistry/cleavageends and fulloccupiedcDNA/circle/PCR/readgeometry. No sourceabsence or completechemistryaudit.

## Regional cDNA circle

The associated manuscript (PMC4344187, Methods line 132) reports
CircLigase II treatment of the recovered first-strand cDNA followed by
APE1 reopening. The closed-state diagram preserves the printed 5′
phosphate-bearing primer order, including its non-nucleotide Ø linker,
and shows the inferred terminal bond to the representative extension.
The reopened strand enters PCR, with exact APE1 cleavage chemistry and
primer landings still open.

### Conditional contact on the reopened strand

The associated manuscript's “cDNA library construction of ribosome-protected mRNA fragments” and “Deep sequencing”
methods describe APE1 reopening, gel recovery of single-stranded cDNA and
PCR with qNTI201 and qNTI200. All four printed RT-primer orders contain
`CGTCGGACTGTAGAACTCT` in the DNA arm before Ø. If reopening leaves this
interval intact, qNTI201's 3′ end is complementary across that interval.
qNTI200 matches the sequence orientation of the opposite RT-primer arm.
It needs the complementary strand produced by extension through that arm.
The PCR takes the recovered linear band as its input. The match is a
conditional reference because the exact APE1 cleavage bond, termini and
full amplification products remain unresolved.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4344187/)

### Conditional custom sequencing-primer site

The associated manuscript’s “Deep sequencing” Methods (PMC4344187,
line 136) print the 32-base custom HiSeq primer. Extending qNTI201 through
the retained RT-primer arm yields a candidate strand whose complement
pairs across that full primer. The inferred reference follows one
printed RT-primer member and depends on preservation of the binding
interval after APE1 treatment. It leaves the complete amplified
library, actual occupied site and run cycle configuration open.

```
{{scene: chem.conditional_read_primer_view()}}
```

### Final Online Methods and the reopening junction

The final *Nature Methods* Online Methods, “cDNA library construction
of ribosome-protected mRNA fragments,” explicitly identifies Ø as an
abasic residue and reports reopening the circle with APE1. Its “Deep
sequencing” section confirms the two PCR primers, 12-cycle program
and custom HiSeq primer. The APE1 reagent reference places the
incision immediately 5′ of an AP site. The model now carries an
inferred opened single strand from that junction into the recovered
PCR input. The opened order leaves the abasic residue at the 5′ end
and the barcode-bearing arm at the opposite end. The synthetic
residue chemistry, complete mixture of products, and run layout
remain open. No reads were sampled.
[Final article, Online Methods](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/Gao_et_al-2014-Nature_Methods.pdf)
[APE1 reagent reference](https://www.neb.com/en-ca/products/m0282-ape-1)

## Second PCR contact on the reopened DNA copy

The final Online Methods list qNTI201 and qNTI200 for amplification
of the reopened single-stranded cDNA. On the modeled reference,
qNTI201 pairs to the left arm of the RT primer and copies across the
cDNA and into the right arm. The resulting complement supports a
full-length qNTI200 contact. Neither checked contact requires copying
through the terminal abasic residue. The private page also shows the
custom HiSeq primer on the same qNTI201 daughter.

The model leaves the synthetic abasic chemistry, native product
distribution and exact run layout open.
[Final Online Methods, PDF pp. 8–9](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/Gao_et_al-2014-Nature_Methods.pdf)


The final Online Methods document the DNA 1000 Bioanalyzer measurement
before pooling. The graph carries the amount estimate into the pooling
decision and the reserved DNA stock into the physical pool. The study does
not assign the aliquot volumes or disclose the measured amounts.

## Selected duplex through gel recovery

The 2015 Online Methods give the qNTI201 and qNTI200 orders and a native-gel recovery before pool preparation. The graph carries the daughter duplex derived from both checked primer contacts into the selected gel band and through its recovery. The synthetic abasic chemistry, native product distributions and run-cycle mask remain open.
[Final Online Methods, pp. 8–9](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/Gao_et_al-2014-Nature_Methods.pdf)

The published Online Methods first remove 10 bases from the 3′ end and then removes a 3′ adenosine stretch. It applies the 25–35-base length filter afterward and measures the 12-base P-site offset from the uniquely mapped read’s 5′ end. These are processing coordinates.

## Circle recovery and APE1 reopening

The recovered cDNA strand supplies the CircLigase II circle. After
reported heat inactivation, the same circular strand is the source of
the APE1-opened reference and the DNA interval used for PCR contact
checks. The abasic residue remains explicit. Exact synthetic residue
chemistry and native complete product distribution remain open.

## Selected HEK293 footprint sequencing record

The final paper lists SRA160745. In its ENA run table, the record titled
QTI-Seq of HEK293 Cell (Control), SRX740745/SRR1630828, has single-end
HiSeq 2000 layout. It reports 25,397,982 reads and 704,968,765 bases.
The aggregate describes the deposit without fixing the acquisition cycle
count. The published read processing removes 10 nucleotides from the
3′ end and then removes the terminal adenosine stretch. The 25–35-base
filter and 12-base P-site offset refer to processed reads and mapping.
Exact occupied primer and index contacts remain open. No reads were
sampled.
[Final article, Accession Codes and Online Methods](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/Gao_et_al-2014-Nature_Methods.pdf)
[Selected ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR1630828)

## Historical SuperScript III instructions and checked read start

The final Online Methods specifies local buffer and primer preparation and
delegates reverse transcription to the manufacturer. The standalone
Invitrogen insert 18080.pps, dated 7 December 2004, describes oligo(dT)-primed
first-strand synthesis at 50 °C for 30–60 minutes, followed by heat
inactivation at 70 °C for 15 minutes. It supplies a historical comparison.
The study’s catalogue number and exact programme remain open. The graph
keeps the paper’s printed primer, buffer, and inhibitor assignments.
[Final article, Online Methods](https://rnajc.ucsf.edu/sites/rnajc.ucsf.edu/files/Gao_et_al-2014-Nature_Methods.pdf)
[Manufacturer insert, page 2](https://www.thermofisher.com/TFS-Assets/LSG/manuals/superscriptIII_man.pdf#page=2)

The reported sequencing primer lands across the qNTI201 and RT-primer-arm
boundary on the inferred amplicon. The modeled MCA02 example leaves two
primer-derived bases before the footprint. The published preprocessing
describes 3′ trimming and does not resolve the handling of this potential
5′ prefix. The selected archive run’s barcode, native register, and index
acquisition remain open. No reads were sampled.
