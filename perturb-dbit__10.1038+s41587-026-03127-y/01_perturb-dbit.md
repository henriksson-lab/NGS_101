# Perturb-DBiT: selected published PAC preparation

*Large-scale, spatially resolved panoramic CRISPR screening in native tissue environments using Perturb-DBiT*, DOI10.1038/s41587-026-03127-y(2026). Three selected originals: published Nature mainMethods1091–1107; publishedSI1computationalcontext; publishedMOESM4Tables1–8XLSX, actualTableS3wholeprimers/representativeA1/B1 andTableS6headers verified against ZIP/XML. This is one method entry with separate PAC and DC branches; the selected graph uses PAC and does not inherit DC CRISPR-scaffold primers or a whole original DBiT constructor.

🟢 PAC adds in-situ RNA polyadenylation before RT, capturing sgRNA and endogenousRNA, followed by orthogonal A/B microfluidic barcode ligations. Sourcepoly(A)wash100ul5minRT is removed before60ulPAPmix(6ul5U/ulPAP/6ul10mMATP),37°C25min. Afterwashing,60.2ulRTmix contains10ul25uMTranscriptomeRTprimer/6ul200UulMaxima/3ul10mMdNTP and sourcebuffers/inhibitors; RTincubation follows DC30minRT+90min42°C, not DC’s separate dual-primer mixture.

🟢 ActualTableS3RT ordering is `/5Phos/CATCGGCGTACGACTNNNNNNNNNN/iBiodT/TTTTTTTTTTTTTTTVN`. `/iBiodT/` contributes one additional thymidine nucleotide, not a non-nucleotide spacer. N10 is sourceUMI; spatialA/Bbarcode windows are8nt each. TableS3TSO is `AAGCAGTGGTATCAACGCAGAGTGAATrGrG+G`; both terminalrG and final+G residues remain physical nucleotides. Whole linkers1/2, representativeA1/B1, PCR1/PCR2 and N501/N701 orderings are locally declared and source-checked. Representative sequencer-index inventories do not establish which study sample used those specific values.

🟢 Sourceannealing mixes barcode/linker100uMstocks equimolarly beforemicrofluidics. Each50or100channel gets5ul(4ulligationmix+1ulbarcode); A35min37°C precedes perpendicularB andwashing. LocalScenes compute both known splinted interfaces; complete channel allocation, wholecDNA and sealedproducts remain unassembled. Lysate110ul is collected afterPK55°C2h, ofwhich100ul entersC1capture;10ul is retained asuntransferredstock. OnbeadTSOreaction200ul30minRT+90min42°C is not a fresh RT-primer addition; fullRNA/cDNAcontext remains unassembled.

🟢 PACPCR200ul uses PCR1/PCR2 and is distributed into fourtubes for13cycles. The source0.7xSPRI fractionation physically separates WTApellet fromsgRNAsupernatant; per-tube cleanup/pooling timing is unassigned. WTAelute20ul andsgRNA1.2xcleanup/elute20ul precedeTapeStation. Each selected20ng preparation receives two vendorSEQuoiaribodepletion rounds. Seven-cycle finalPCR adds sourceP5/P7primerfamilies in100ulusing~42ulprocessedsolution. WTAfinal0.7x;sgRNAfinal0.6xthen1.2x cleanuporder retainedwithoutassuming intermediatefraction. Separate libraries undergoQC andNovaSeq6000PE150; unreported librarypool ratios are not invented.

🟡 Full tissue preprocessing, complete100×100barcode distribution, vendor ribodepletion chemistry, polymerase/TSO products, specificexperimental index values and whole read landing remain unassembled. Sourcewording 'directlyligate sequencingprimers' occurs duringPCR, not an extra inventedligasestep. ComputationalUMIwhitelisting/rRNAfiltering are not perfect physicalpurification. Capped source-positive/privatepartialgraph only, not a fullsource/chemistry/absenceaudit.

## Host transcriptome acquisition

The published polyadenylated-capture Methods describes separate final
libraries and specifies NovaSeq 6000 paired-end 150-base sequencing after
TapeStation QC. The host transcriptome graph records both read lengths and
defines loading as a physical handoff of the finished library after the
analytical aliquot. Loading allocation, index acquisition and primer landing
remain unresolved.
[Published PAC Methods](https://www.nature.com/articles/s41587-026-03127-y)

The private finishing schematic follows only the host transcriptome
fraction. The final PCR product and recovered library show the
shared P5-derived region inferred from Table S3. The selected index,
native primer sites and complete read placement remain open.


## Archived host RNA readout

The NTC.SP.1 control is tracked under GSM9514745 in GSE319277. The
published Methods report 150-base paired reads on NovaSeq 6000, matching the fixed 150/150 stored
for NTC.SP.1 (SRR37205380).
Supplementary Computational Methods assign RNA-derived cDNA to Read 1
and the UMI and spatial barcode to Read 2. Those identifiers support
molecule counting and spot assignment. The companion guide-derived
library and separately deposited Xenium Spatial dataset GSE319123
provide distinct measurements. The exact native primer contacts and
index acquisition remain open.
[Published paper](https://doi.org/10.1038/s41587-026-03127-y),
[GEO sample GSM9514745](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9514745)
