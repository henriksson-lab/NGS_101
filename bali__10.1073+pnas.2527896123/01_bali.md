# BALI

Battistoni et al. (2026), **Spatially tunable multiomic sequencing using light-driven combinatorial barcoding of molecules in tissues**, [PNAS](https://doi.org/10.1073/pnas.2527896123), published18May2026. The2024preprint is superseded and not used as chemistry authority.

🟢 Read: published mainPMC13214022 root/index mechanism129–141 and published SI Appendix extendedMethods321–389, selected joint450–555, TableS2originalp32. Two originals, source investigation closed. Mandatory scraper46candidates inoneSI text; selected literal oligos and modifications checked in original table layout. DatasetS1 and other original components remain outside this pass, not absent.

🟢 BALI writes spatial codes through light-activated ligation of staggered double-stranded DNA indices. A root has a photocaged5′phosphate and6ntsingle-stranded overhang; subsequent index modules regenerate orthogonal6/7ntcaged overhangs for serial writing. Final modules carry a UMI and PCR handle. Published examples include RNA, chromatin accessibility and joint RNA/ATAC; these are one method with different branches. The selected graph selects the two-region, single-digit **RNA demonstration**. It does not claim to model the full multiomic branch or generalize the exact RNA recipe to all barcode lengths.

🟢 Selected RNA route: fresh-frozen E16.5coronal brain sections equilibrate5minRT/5min37°C, hydrophobic boundary dries5min;500µlPBS removesOCT. Fix500µl.5%PFA **exactly5minRT**, quench1.25Mglycine quick+5min wash, PBS twice5min. .5%Triton15minRT; PBS3×5min; .1NHCl5min; PBS2quick+5min; prewarmedPBS65°C5min thenicePBS10min. Subsequent preparation is light protected.

🟢 RTfirst14µlmix includes2.5µldNTP10mMeach/1.5µl100µMBL621/water,65°C5min→ice>2min **before enzyme addition**. Add36µlmix with10µl5×SSIVbuffer/2.5µlSSIV/1µlRNAsin/3µl100µMBL617/5µl5Mbetaine/.5µlETSSB/2.5µl100mMDTT/water; total50µl under22×22mmcoverslip,42°C~16h. This combined RT/template-switch transition is deliberately opaque until complete RNA/cDNA and switched-junction geometry is assembled. Whole source orderings5′→3′:

```
BL621: TAA/iSpPC/AATAACC CTAG NNNNNNNN ACTG TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTVN
BL617: tacactctttccctacacgacgctcttccgatct rGrGrG
BL599: GGTTATT CG ATCTAGGT GC
BL623: /5deSBioTEG/AGACGTGTGCTCTTCCGATCT NNNNNN GC ACCTAGAT CG
BL601: GGTTATT CG GGACTCGT GC
BL624: /5deSBioTEG/AGACGTGTGCTCTTCCGATCT NNNNNN GC ACGAGTCC CG
```

BL621 has30T and terminalVN; its 8N window is printed without a stated role (the read processing extracts only the terminal-index 6N UMI with `umi_tools --bc-pattern=NNNNNN`, SI p. 16), so it is drawn as a variable window distinct from that UMI. `/iSpPC/` occurs aftertheinitialTAA; no PC modification is replaced with an ordinary base. `/5deSBioTEG/` is desthiobiotinTEG, not an ordinary biotin annotation. The TSO includes the literal leadingT before the canonical TruSeqRead1body and three terminal RNA guanosines; no SMART-seq2 TSO is substituted.

🟢 PBSwash/2×SSCtwice5min; Draq5 1:1000in2×SSC10min thenwash twice5min. Index pairsBL599/BL623(SVZ) andBL601/BL624(cortex) are annealed45µMin2×SSC at95°C5min→65°C5min→4°C, ramps.1°C/sec. Each region receives405nmSP5confocal30mWmaximum-power5min illumination in200µl2×SSC. Washquick+5min2×SSC, equilibrate1×ligasebuffer5min. Ligate50µl with3µMannealedindex/T4ligase **printed100U/µl** in50mMTris7.4/10mMMgCl2/10mMDTT/1mMATP,25°C30min. Each ligation is followed by2×SSC+Draq510min,2×SSC+10%EC5min,2×SSC5min. These are sequential region exposures in the same section, not physical removal of all other regions. The full paired index strands are assembled as a checkedScene: the8ntcode and two flankingGC/CG segments form a12bpstem, with a source7nt5′GGTTATT cohesive overhang. The bottom5′desthiobiotin/PCRarm/6NUMItail remains on its source strand. Actual preannealed index stocks contribute selected ligation aliquots; untransferred stocks remain unresolved. Adapter-end geometry is declared known; full RNA/cDNA substrate and sealed product remain unassembled. The generic6ntroot description does not override these source RNA7ntinterfaces, which fall within the published6/7ntdesigns.

🟢 Collect200µlRIPA-basedlysate60°C~16h; RNA paragraph prints.8U/mlwithout assigning enzyme identity there. The joint branch later explicitly discusses proteinaseK inactivation, but no unreviewed enzyme specification is silently filled into the RNA paragraph. The RNA lysis boundary is therefore opaque with unassigned active-stock type; it is not typed as proteolysis. The known SSIV RT reaction retains its explicit catalyst role. The RNA SI specifies the QIAGEN MinElute Reaction Cleanup column and a 25 µL Buffer EB eluate. The MinElute Handbook (HB-2069-002, January 2020, “Protocol: MinElute Reaction Cleanup Kit using a Microcentrifuge”) supports DNA capture on silica, washing and recovery by elution. The study’s elution volume takes precedence. Binding and wash volumes and the exact recovery of the study lysate remain open. [QIAGEN MinElute Handbook](https://www.qiagen.com/en-us/resources/download/kithandbook/hb-2069-002-hb-minelute-0120-ww#page=26) A2µl analytical qPCR allocation withQ5/universal/A012/EvaGreen determines the cycle count atone-thirdplateau; it is not returned to production. Use10µl for productionPCR, retaining13µl outside that reaction. Production uses sourceA0XX, not an invented chosen sample code. Both primer patterns preserve the exact published body:

```
universal: AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT
A012: CAAGCAGAAGACGGCATACGAGATTACAAGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC
A0XX: CAAGCAGAAGACGGCATACGAGAT[6nt index]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC
```

The right primer body is one base shorter than full TruSeqRead2. SourcePCR98°C3min then98°C15s/68°C20s/72°C20s; actualcycles fromqPCR. .8×AMPure/elute20µlEB; separateTapestationD5000/KAPAlibraryQC; pool andNovaSeq. Main141 specifies100bpR1/200bpR2 in300cyclereagents; the index-read length is not printed.

🟢 Alternative joint preparation, **not graphed**: adult brain .5%PFA/permeabilization→Tn5transposition35min37°C→EDTAwashes→phosphorylatedBL730RT/TSovernight. Three bulk index ligations followed by final region-specific modules use365nmbulkuncaging and405nmROIuncaging; firstligation45min, others30min. From200µllysate only150µl is PMSF-treated before streptavidin capture. Beads contain biotin-Tn5-enrichedDNA, supernatant cDNA-enrichedRNA; each has separate library finishing. RNA additionally undergoesRNaseH, preamplification andsingle-adapterTn5; DNA useson-beadgap-fill/PCR. No whole joint-library constructor is inherited from SHARE-seq or DBiT merely by conceptual similarity.

Open: complete switched/ligated products and read geometry; actual production sample code/cycle count; precise RNA-lysis catalyst assignment; whole joint route and all relevant linked component originals. No absence conclusion or complete chemistry is claimed.

## Public preparation scope

The public schematic covers the selected published preparation through its physical sequencing contribution. Its source inventory is a literal curator-written set of reviewed inputs and operations; adding graph targets cannot automatically extend review. Existing scoped source findings remain required and mapped locally, without exclusions or deletion. Full preparation, stock/analytical fractions and chemistry warnings remain visible in a collapsed workflow.

RNAparagraph0.8Uml/RIPAdoesnotnameactivecomponent; nojointproteaseinheritance. Generic6ntrootversusactualRNA7ntindexscopeexplained,notpublicationerrororrepair. Full occupied molecular products, primer landing and unspecified read masks remain unassembled rather than silently supplied from another method or current kit.

BALI source RT and Q5 supplies now expose their co-present enzyme, nucleotide, inhibitor/companion, dye and buffer functions. The actual 25 µl 2× Q5 master mix is distinct from existing primer inputs. These are views of the same actual source additions, not fresh doses or a proven aggregate premix. Both used and remaining annealed index portions retain the known source duplex geometry.

## Light-directed root/index and PCR references — 17 November 2026

Re-read final published main129–141, in-situ RNA SI321–378, and the original
TableS2 PDFpp32–33 (selected root/index/TSO/PCR rows). Mandatory bundle oligo
scraping was rerun; multi-row concatenation hits were not accepted as single
oligos. Two originals, no2024preprint or unrelated joint/ATAC recipe adopted.

The visible connected preparation now keeps **SVZ and cortex as separate molecular
populations** on the same section. Illuminating/ligating the second ROI does not
append a second spatial digit to the already labelled first ROI in this selected
single-digit experiment. Unilluminated material is not physically removed.

New source-local **conditional** references expose the prefix of an uncaged
root-bearing cDNA, compute its7-nt pairing with each source index duplex, and
join the index bottom strand’s3′end to the root5′phosphate. The first3basesTAA and
internal/iSpPC/ cap are excluded from the retained illuminated prefix; the
remaining printed RT-primer sequence and N8 feature are retained. The index bottom
strand contributes desthiobiotin-TEG, the PCR arm, terminal6NUMI and the source
spatial-code strand. These positive source-defined parts do not establish complete
RNA/cDNA occupancy, switching junctions, source ligation yield or atom-level
photocleavage chemistry. All constructed molecular classes are inferred by default.

A separate conditional PCR reference uses the ligated prefix, an unassigned
RNA-derived/template-switch interval and the copied sourceTSO DNA handle. Both
actual source primer footprints are checked on that **reference**, not on a
fabricated tissue RNA. A0XX’s printed Read2 body lacks the finalT of the canonical
handle; its3′foot matches the first20bases of the terminal index’s21-base PCR arm.
The remaining templateT is retained during extension. The reference conserves all
spatial/UMI/N8 features and adds the distinct unassigned sample-index feature.
A012 is the analytical qPCR member; it is not silently assigned to production
libraries. Whole modified oligo orders and their binding/contributed regions are
now visible. The physical graph retains its unresolved complete RT/ligation/PCR
products and remains a source-qualified partial preparation, rather than acquiring
a false whole-source biochemical validation.

## PCR inputs and founding contacts

The two inferred region-tagged cDNA classes survive lysis and cleanup into the separate analytical and production aliquots. The universal primer pairs with the copied BL617 handle. The A012 analytical primer and the A0XX production family pair with the spatial-index arm on the complementary copy. Both references retain the spatial tag and UMI. The complete transcript and switch junction remain open.

## Spatial read roles

The defining paper assigns 100 bases of Read 1 to mapping and 200 bases
of Read 2 to decoding the spatial barcode. Both roles now appear in the
structured RNA sequencing plan. 🟡 2026-12-20: standard TruSeq Read 1,
Index 1 and Read 2 primers are declared as inferred standard-primer
contacts (NovaSeq; the source names no sequencing primers). They land on
the library assembled from the printed universal primer and A0XX primer
(computed by `seqprimers.verify`): Read 2 starts in the six-base UMI.
The index-read length is not printed.
[Published article and SI Fig. S1A](https://doi.org/10.1073/pnas.2527896123)
