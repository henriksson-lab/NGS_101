"""GAGE-seq molecular model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from dataclasses import replace
from protocol_model import molecule,role
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct,MolecularState,Row,Scene,Segment,Workflow,feature,oligo,revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import InputRole,MaterialKind,ProtocolGraph,StepKind,SequencingPlan,Terminal,Disposition,DetailView,Highlight
seg=Segment
CELL1=feature("gage_cell_round1","cell_barcode","combinatorial",group="gage_cell",part="ligation round 1",whitelist="96-well adapter set")
CELL2=feature("gage_cell_round2","cell_barcode","combinatorial",group="gage_cell",part="ligation round 2",whitelist="96-well adapter set")
UMI_F=feature("gage_rna_umi","umi","random")
RT_HANDLE="AGACAGGACACTGAC"
RNA_LINKER1="GTCAGTGTCCTGTCTCGACTGACTGACCAG"
RNA_R1_LEFT="CAACGAGGTACGACA"; RNA_R1_BC="CTGATCGT"; RNA_R1_RIGHT="CTGGTCAGTCAGTCG"
RNA_LINKER2_RNA="TGUCGUACCUCGTUGCUCAAGCACGUGGAT"
RNA_LINKER2=RNA_LINKER2_RNA.replace("U","T")
RNA_R2_LEFT="ACGACTCACTATAGGGACGACGCTCTTCCGATCT"
RNA_R2_BC="AACGTGAT"; RNA_R2_RIGHT="ATCCACGTGCTTGAG"

# Table 1a prints /iBiodT/ as a base between the 15-nt handle and TC G: a biotin-dT residue.
RT_BIOTIN_DT="T"
RT_DT=RT_HANDLE+RT_BIOTIN_DT+"TCG"+"T"*20+"VN"
RT_RANDOM=RT_HANDLE+RT_BIOTIN_DT+"TCG"+"N"*6
POST_TDT_POLYC="AGAGTGAA"+"C"*12
POST_TDT_P5_T7="AATTTAATACGACTCACTATAGGGA"
# Supplementary Tables 1e/1f/1g, well A1 (AD-1_F_1 / AD-1_R_1).
DNA_AD1_BC="AGTACACG"
DNA_AD1_LINK="TGACTTGTAGTGCAG"
DNA_AD1_F_TNA="TNAA"+DNA_AD1_BC+nx.ME_RC+"GA"
DNA_AD1_F_TA="TAA"+DNA_AD1_BC+nx.ME_RC+"GA"
DNA_AD1_R=DNA_AD1_LINK+revcomp(DNA_AD1_BC)+"T"
NEXTERA_P5_AD_F_TNA="TNA"+nx.ME_RC+"GA"; NEXTERA_P5_AD_F_TA="TA"+nx.ME_RC+"GA"; NEXTERA_P5_AD_R="GTATAAGAGACAG"
DNA_AD2_LO="CAAGTCA"+"TATCAGCG"+"AGATCGG"
DNA_AD2_HI="GGAGTTCAGACGTGTGCTCTTCCGATCT"+"CGCTGATA"
DNA_PRE_F=nx.ADAPTOR_S5
DNA_PRE_R=il.TRUSEQ_READ2[:24]

DNA_I5="TCAATATCGA"; DNA_I7="CAAGGTCA"
RNA_I5="CATGCGAGAA"; RNA_I7="CTCTTAGCGG"
DNA_FINAL_F=il.P5+DNA_I5+nx.S5
DNA_FINAL_R=il.P7+DNA_I7+il.TRUSEQ_READ2[:24]
RNA_FINAL_F=il.P5+RNA_I5+il.TRUSEQ_READ1
RNA_FINAL_R=il.P7+RNA_I7+nx.S7

DNA=Construct([seg("P5",il.P5,"p5"),seg("i5",DNA_I5,"cbc",feature=feature("gage_dna_i5","sample_index","whitelist",whitelist="Supplementary Table 1b Nextera-P5 series")),seg("S5",nx.S5,"s5"),seg("left ME",nx.ME,"me"),seg("genomic contact insert ending in the TNA/TA restriction end","X"*42,placeholder=True),seg("AD-1 spacer","A"),seg("cell barcode round 1","B"*8,"cbc",placeholder=True,feature=CELL1),seg("AD-1/AD-2 joint (reverse complement)",revcomp(DNA_AD1_LINK)),seg("cell barcode round 2","C"*8,"cbc",placeholder=True,feature=CELL2),seg("TruSeq Read 2 arm reverse complement",revcomp(il.TRUSEQ_READ2),"r2"),seg("i7 reverse complement",revcomp(DNA_I7),"cbc",feature=feature("gage_dna_i7","sample_index","whitelist",whitelist="Supplementary Table 1b TruSeq-8bp series")),seg("P7 reverse complement",il.P7_RC,"p7")],name="GAGE-seq chromatin-contact library")
DNA=Construct([replace(part,inferred=True) for part in DNA],name=DNA.name+" — conditional endpoint")
DNA_P=(sp.NEXTERA["R1"],sp.TRUSEQ["R2"])
RNA=Construct([seg("P5",il.P5,"p5"),seg("i5",RNA_I5,"cbc",feature=feature("gage_rna_i5","sample_index","whitelist",whitelist="Supplementary Table 1b TruSeq-F-L series")),seg("TruSeq Read 1 arm",il.TRUSEQ_READ1,"r1"),seg("Round-2 N10 UMI","U"*10,"umi",placeholder=True,feature=UMI_F),seg("cell barcode round 2","C"*8,"cbc",placeholder=True,feature=CELL2),seg("round-2/round-1 linker arms",RNA_R2_RIGHT+RNA_R1_LEFT),seg("cell barcode round 1","B"*8,"cbc",placeholder=True,feature=CELL1),seg("round-1 arm and RT handle",RNA_R1_RIGHT+RT_HANDLE),seg("biotin-dT",RT_BIOTIN_DT),seg("RT primer spacer","TCG"),seg("cDNA from dT20VN or N6 priming","X"*42,placeholder=True),seg("right ME reverse complement",nx.ME_RC,"me"),seg("S7 reverse complement",nx.S7_RC,"s7"),seg("i7 reverse complement",revcomp(RNA_I7),"cbc",feature=feature("gage_rna_i7","sample_index","whitelist",whitelist="Supplementary Table 1b Nextera-P7 series")),seg("P7 reverse complement",il.P7_RC,"p7")],name="GAGE-seq RNA library")
RNA_P=(sp.TRUSEQ["R1"],sp.NEXTERA["R2"])
for _lib,_primers in ((DNA,DNA_P),(RNA,RNA_P)):
 problems=sp.verify(_lib,_primers,required_roles=tuple(p.role for p in _primers))
 if problems: raise ValueError(_lib.name+": "+"; ".join(problems))

TITLE="GAGE-seq — gene expression and genome architecture"
NOTES="01_gage-seq.html"
SOURCE='<a href="https://doi.org/10.1038/s41588-024-01745-3">Zhou et al., <i>Nature Genetics</i> (2024)</a> (protocol first posted as bioRxiv 10.1101/2023.07.20.549578).'
SUMMARY="In fixed cells, RNA is reverse-transcribed and genomic contacts are proximity-ligated. Two rounds of well-specific adapter ligation barcode both analytes before cDNA/DNA separation and library-specific tagmentation."
CAVEAT=("The published Supplementary Table 1 gives every 96-well RNA and Hi-C adapter sequence plus the non-barcoded and terminal PCR primers. Index-primer sequences specify physical index lengths; the paper does not print index-read cycle counts. The index PCR is drawn on an inferred gap-filled fragment carrying one Tn5 end (S5 for contact DNA, S7 for RNA), as the printed index primers require. The page shows A1 representatives while retaining the two 96-member barcode whitelists; B/C/U/N/X denote varying barcode, UMI, random or biological sequence. "
 "Model corrections in this pass (2026-10-17): the published Methods order is RT before MseI/CviQI digestion, proximity ligation without fill-in, and DdeI re-digestion; the TdT tail is poly(G) (dGTP/ddGTP), annealed by the printed poly(C)12 primer; the Hi-C AD-1 A1 barcode and 3-prime GA, the /iBiodT/ residue of the RT primers and the Hi-C read-2 barcode order were mis-transcribed earlier. "
 "Open: the Methods trim 12 nt from DNA read 1, which matches an AD-1 BC1+A+TNA end rather than a Tn5 end; the model draws the Tn5 end and does not resolve which P5 end read 1 starts from.")
FINAL_LIBRARIES=(("Chromatin-contact library",DNA,DNA_P,"INFERRED endpoint — proximity-ligated DNA is capped with Nextera-P5-AD, preamplified, tagmented and indexed.","Read 2 reads BC2, the 15-nt AD-1/AD-2 joint, BC1 and the restriction end (Methods trim 35 nt); the drawn read-1 start is conditional because the source 12-nt trim remains unresolved."),("RNA library",RNA,RNA_P,"Biotinylated cDNA is recovered on streptavidin beads, poly(G)-tailed, amplified and tagmented.","Read 1 reads the Round-2 N10 UMI, BC2, the 30-nt linker, BC1 and the 15-nt round-1 arm (Methods positions 1-71)."))
READ_LENGTHS={"Chromatin-contact library":{"Read 1":150,"Read 2":150},"RNA library":{"Read 1":150,"Read 2":150}}


# Published PE150 is positive; omitting index primer geometry is not a claim
# that index reads were not acquired. Keep this distinction in rendered tables.
SHOW_READ_CONTENT=False
READ_SPECS={
 "Chromatin-contact library":(
  sp.read_spec("Read 1",150,"Genomic contact insert; drawn Tn5 start conditional against published12nt trim","include"),
  sp.read_spec("Read 2",150,"BC2, AD-1/AD-2 joint, BC1 and restriction end; source trims35nt before genomic alignment","extract_then_include"),
  sp.read_spec("Index 1 (i7)","not printed","8-nt i7 sample index of the printed TruSeq-8bp primer; Fig. S1 legend assigns index 1 to the TruSeq end. The paper does not print index-read cycle counts.","undetermined"),
  sp.read_spec("Index 2 (i5)","not printed","10-nt i5 sample index of the printed Nextera-P5 primer; Fig. S1 legend assigns index 2 to the Nextera end. The paper does not print index-read cycle counts.","undetermined")),
 "RNA library":(
  sp.read_spec("Read 1",150,"Round2 N10 UMI, BC2, linker and BC1; source identifier extraction precedes cDNA alignment","extract_then_include"),
  sp.read_spec("Read 2",150,"RNA-derived cDNA insert","include"),
  sp.read_spec("Index 1 (i7)","not printed","10-nt i7 sample index of the printed Nextera-P7 primer. The paper does not print index-read cycle counts.","undetermined"),
  sp.read_spec("Index 2 (i5)","not printed","10-nt i5 sample index of the printed TruSeq-F-L primer; Fig. S1 legend assigns index 2 to the TruSeq i5 end. The paper does not print index-read cycle counts.","undetermined"))}
READ_SPECS_NOTE="Published paired-end 150 acquisition is retained. The printed indexed primers fix the physical sample indexes and the Fig. S1 legend names index 1 and index 2 sequencing; neither the Methods nor the supplements print index-read cycle counts. R1/R2 primer geometry is drawn separately; the DNA Read1 start remains conditional."

def hic_ad1_scene():
 sc=Scene()
 sc.strand("AD-1_F_1",[Segment("AD-1 F TNA overhang","TNA"),Segment("AD-1 F duplex","A"+DNA_AD1_BC+"CTG"),Segment("AD-1 F Nextera arm",nx.ME_RC[3:]+"GA","me")],label="AD-1_F_1 (Table 1e A1)",mod5="/5Phos/")
 sc.anneal("AD-1_R_1",[Segment("AD-1 R AD-2 joint arm",DNA_AD1_LINK[:12]),Segment("AD-1 R duplex",DNA_AD1_LINK[12:]+revcomp(DNA_AD1_BC)+"T")],to="AD-1_F_1",pair=("AD-1 R duplex","AD-1 F duplex"),unpaired=("AD-1 R AD-2 joint arm",),label="AD-1_R_1 (Table 1g A1)",mod5="/5Phos/")
 return sc
def hic_ad2_scene():
 sc=Scene()
 sc.strand("SeqShort_BC1_LO",[Segment("AD-2 LO joint overhang","CAAGTCA"),Segment("AD-2 LO duplex",DNA_AD2_LO[7:])],label="SeqShort_BC1_LO (Table 1h A1)")
 sc.anneal("SeqShort_BC1_HI",[Segment("AD-2 HI TruSeq arm",DNA_AD2_HI[:21],"r2"),Segment("AD-2 HI duplex",DNA_AD2_HI[21:])],to="SeqShort_BC1_LO",pair=("AD-2 HI duplex","AD-2 LO duplex"),label="SeqShort_BC1_HI (Table 1i A1)")
 return sc
def barcode_geometry(number=None, *, substrate=None, prepared=None):
 rounds={1:(rna_round_scene(1),hic_ad1_scene()),2:(rna_round_scene(2),hic_ad2_scene())}
 scenes = prepared if prepared is not None else (rounds[number] if number else (*rounds[1], *rounds[2]))
 if substrate is not None:
  scenes = (substrate, *scenes)
 return AdapterLigationGeometry.known("splinted",*scenes,statement="Published Supplementary Tables 1c-1i print both strands of the A1 RNA splinted adapters and Hi-C AD-1 (5-prime TNA/TA cohesive end, Y-shaped) and AD-2 (CAAGTCA overhang matching the AD-1_R TGACTTG arm) duplexes; local source-owned declarations verify the RNA splint arms and the Scene verifies duplex pairing. The Round2 panel includes the N10 UMI between its TruSeq arm and BC2.")

def p5_cap_parts(forward, tip):
    paired = revcomp(NEXTERA_P5_AD_R)
    arm_start = len(tip)
    arm_end = arm_start + len(paired)
    if forward[:arm_end] != tip + paired:
        raise ValueError("The published P5 cap strands do not make the declared duplex")
    return (Segment("P5 cap ligating tip", tip),
            Segment("P5 cap duplex core", forward[arm_start:arm_end]),
            Segment("P5 cap distal arm", forward[arm_end:], "me"))


def p5_cap_geometry():
    contacts, joined = {}, Scene()
    for forward, tip, enzyme in (
        (NEXTERA_P5_AD_F_TNA, "TNA", "DdeI"),
        (NEXTERA_P5_AD_F_TA, "TA", "CviQI/MseI"),
    ):
        parts = p5_cap_parts(forward, tip)
        ligating_tip, core, _ = parts
        genomic = role("contact DNA flank")
        recipient_tip = Segment(f"{enzyme} 5′ end", revcomp(tip), inferred=True)
        scene = Scene()
        scene.strand("F", parts, label=f"P5-AD-F-{tip}", mod5="/5Phos/")
        scene.anneal("R", [Segment("P5 cap reverse oligo", NEXTERA_P5_AD_R)],
                     to="F", pair=("P5 cap reverse oligo", core.name), label="P5-AD-R")
        scene.anneal("recipient", [recipient_tip, genomic], to="F",
                     pair=(recipient_tip.name, ligating_tip.name),
                     label=f"{enzyme} compatible recipient")
        scene.ligation_end("F", ligating_tip.name, polarity="5-prime", kind="cohesive")
        scene.ligation_end("recipient", recipient_tip.name, polarity="5-prime",
                           kind="cohesive", owner="substrate")
        contacts[tip] = scene
        joined.strand(tip, [genomic, *parts], label=f"INFERRED — {tip} cap joined to contact strand")
        joined.junction(tip, genomic.name, ligating_tip.name, "contact DNA 3′ OH–cap 5′ P bond")
    exact = contacts["TA"]
    donor, recipient = exact.overhangs
    geometry = AdapterLigationGeometry.known(
        "cohesive", exact, contact_pairs=((donor, recipient),),
        statement="INFERRED — the exact TA adapter and compatible CviQI/MseI recipient "
                  "form the marked contact. The separately named Hi-C-AD1-Block, "
                  "reciprocal sealing and site occupancy are unassigned.")
    return geometry, contacts["TNA"], joined


def oligos():
 for name,seq,mods in (("BiodT-dT(20)VN RT primer",RT_DT,"/5Phos/; base 16 is /iBiodT/"),("BiodT random-hexamer RT primer",RT_RANDOM,"/5Phos/; base 16 is /iBiodT/"),("RNA-ligation linker-1",RNA_LINKER1,""),("RNA-ligation linker-2",RNA_LINKER2_RNA,"RNA"),("RNA Ligation-1-blocker","CGAAGTCAGTGTCCTGTC",""),("Round1_01",RNA_R1_LEFT+RNA_R1_BC+RNA_R1_RIGHT,"/5Phos/"),("Round2_01",RNA_R2_LEFT+"N"*10+RNA_R2_BC+RNA_R2_RIGHT,""),("Post-TdT-PolyC12-S",POST_TDT_POLYC,""),("Post-TdT-P5(T7)-primer",POST_TDT_P5_T7,""),("Hi-C AD-1_F_1 (TNA)",DNA_AD1_F_TNA,"/5Phos/"),("Hi-C AD-1_R_1",DNA_AD1_R,"/5Phos/"),("Hi-C AD2 low A1",DNA_AD2_LO,""),("Hi-C AD2 high A1",DNA_AD2_HI,""),("Nextera-P5-AD-F-TNA",NEXTERA_P5_AD_F_TNA,"/5Phos/"),("Nextera-P5-AD-F-TA",NEXTERA_P5_AD_F_TA,"/5Phos/"),("Nextera-P5-AD-R",NEXTERA_P5_AD_R,""),("Nextera-P5-pre-primer",DNA_PRE_F,""),("TruSeq-P7-pre-P-S",DNA_PRE_R,""),("Nextera-P5-2A",DNA_FINAL_F,""),("TruSeq-8bp-R1",DNA_FINAL_R,""),("TruSeq-F-L-1",RNA_FINAL_F,""),("Nextera-P7-6A",RNA_FINAL_R,"")):
  yield oligo(name,[Segment(name,seq,placeholder=any(x in seq for x in "N"))],mods=mods)

def rna_round_scene(number):
    previous=RT_HANDLE if number==1 else RNA_R1_LEFT
    left=RNA_R1_LEFT if number==1 else RNA_R2_LEFT
    right=RNA_R1_RIGHT if number==1 else RNA_R2_RIGHT
    bc=RNA_R1_BC if number==1 else RNA_R2_BC
    linker=RNA_LINKER1 if number==1 else RNA_LINKER2
    if linker != revcomp(previous)+revcomp(right):
        raise ValueError("Published RNA splint does not match the two supplied arms")
    sc=Scene()
    sc.strand("previous",[Segment("previous 5′ handle",previous),role("preceding cDNA molecule")],label="preceding cDNA",mod5="/5Phos/")
    sc.anneal("splint",[Segment("previous arm",revcomp(previous)),Segment("new arm",revcomp(right))],to="previous",pair=("previous arm","previous 5′ handle"),label="linker-1 DNA" if number==1 else "linker-2 RNA (U shown as T)")
    parts=[Segment("new 5′ arm",left)]
    if number==2:parts.append(Segment("Round2 N10 UMI","N"*10,"umi",placeholder=True,feature=UMI_F))
    parts += [Segment("barcode",bc,"cbc",feature=CELL1 if number==1 else CELL2),Segment("new 3′ arm",right)]
    sc.anneal("new oligo",parts,to="splint",pair=("new 3′ arm","new arm"),above=True,label="Round1_01" if number==1 else "Round2_01",mod5="/5Phos/" if number==1 else "")
    sc.ligation_end("new oligo","new 3′ arm",kind="splinted",polarity="3-prime",owner="adapter",text="3′OH aligned by published linker")
    sc.ligation_end("previous","previous 5′ handle",kind="splinted",polarity="5-prime",owner="substrate",text="5′phosphate on preceding cDNA/round1 oligo")
    return sc


def rna_parts(rounds=0,tailed=False):
    parts=[]
    if rounds==2:parts += [Segment("Round2 5′ arm",RNA_R2_LEFT),Segment("Round2 N10 UMI","N"*10,"umi",placeholder=True,feature=UMI_F),Segment("Round2 barcode",RNA_R2_BC,"cbc",feature=CELL2),Segment("Round2 3′ arm",RNA_R2_RIGHT)]
    if rounds:parts += [Segment("Round1 5′ arm",RNA_R1_LEFT),Segment("Round1 barcode",RNA_R1_BC,"cbc",feature=CELL1),Segment("Round1 3′ arm",RNA_R1_RIGHT)]
    parts += [Segment("RT handle",RT_HANDLE),Segment("biotin-dT",RT_BIOTIN_DT,note="/iBiodT/"),Segment("RT spacer","TCG"),role("dT20VN or N6 priming residues"),role("single-strand reverse-transcribed RNA")]
    if tailed:parts += [role("poly(G) tail; variable extent"),Segment("terminal ddG","G",note="ddGTP terminator")]
    return parts


def mixed_scene(label,rounds=0,copied=True):
    sc=Scene()
    sc.strand("DNA population",[role(label+" chromatin DNA; restriction/contact/adapter extent source-scoped")],label="independent chromatin-DNA population")
    sc.strand("RNA population",rna_parts(rounds) if copied else [role("cellular RNA")],label="independent cDNA population" if copied else "independent RNA population")
    return sc


def protocol_graph():
    scope="Published2024 Methods and Supplementary Methods/Table1; not superseded bioRxiv chemistry"
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells=g.input("cells","formaldehyde-crosslinked cells, lysed and SDS-treated",MaterialKind.BIOLOGICAL,state=mixed_scene("starting",copied=False),primary=True)
    primers=Scene()
    primers.strand("dT primer",[Segment("RT dT",RT_DT,placeholder=True)],label="/5Phos/; base16 /iBiodT/")
    primers.strand("random primer",[Segment("RT random",RT_RANDOM,placeholder=True)],label="independent /5Phos/ random-hexamer primer; base16 /iBiodT/")
    rp=g.input("rt_primer","Table1a biotinylated dT20VN and random-hexamer primer species",MaterialKind.OLIGO,state=primers)
    rt=g.input("rt","Maxima H Minus reverse transcriptase",MaterialKind.CATALYST)
    copied=g.product("copied","first-strand cDNA alongside chromatin DNA",MaterialKind.MOLECULAR,state=mixed_scene("RT"))
    g.react("reverse_transcribe","Reverse-transcribe RNA before chromatin digestion",StepKind.REVERSE_TRANSCRIPTION,((cells,InputRole.TEMPLATE),(rp,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(copied,))
    restriction=g.input("restriction","MseI and CviQI;25°C2h;5′TA ends",MaterialKind.CATALYST)
    cut=g.product("cut","restriction-cut chromatin plus independent cDNA",MaterialKind.MOLECULAR,state=mixed_scene("MseI/CviQI-cut"))
    g.react("digest","Digest chromatin with MseI/CviQI",StepKind.DIGESTION,((copied,InputRole.TEMPLATE),(restriction,InputRole.CATALYST)),(cut,))
    ligase=g.input("ligase","T4 DNA ligase",MaterialKind.CATALYST)
    proximity_conditions = g.input("proximity_ligation_conditions", "16 °C overnight",
                                   MaterialKind.CONDITION)
    g.declare_reviewed_scope((proximity_conditions.id,), scope)
    contact_state=mixed_scene("TA-end proximity-ligated")
    # Contact loci on one genomic molecule; cDNA remains a separate molecular row.
    contact_state=Scene()
    contact_state.strand("contact DNA",[role("genomic locus A"),role("TA-overhang ligation junction; no fill-in"),role("genomic locus B")],label="one proximity-ligated genomic molecule")
    contact_state.strand("cDNA",rna_parts(),label="independent single-strand cDNA")
    contact=g.product("contact","proximity-ligated chromatin plus cDNA",MaterialKind.MOLECULAR,state=contact_state)
    g.react("proximity_ligate", "Join contacting TA ends without fill-in", StepKind.PROXIMITY_LIGATION,
            ((cut, InputRole.TEMPLATE), (ligase, InputRole.CATALYST),
             (proximity_conditions, InputRole.CONDITION)), (contact,))
    dde=g.input("dde","DdeI;37°C1h;TNA/TA5′ ends",MaterialKind.CATALYST)
    current=g.product("redigested","DdeI-redigested DNA plus independent cDNA",MaterialKind.MOLECULAR,state=mixed_scene("DdeI-cut"))
    g.react("redigest","Re-digest proximity products with DdeI",StepKind.DIGESTION,((contact,InputRole.TEMPLATE),(dde,InputRole.CATALYST)),(current,))
    for number in (1,2):
        adapter=g.input(f"barcode_{number}","published RNA and Hi-C A1 adapter species; full96-well families source-scoped",MaterialKind.ADAPTER,state=tuple((rna_round_scene(number),hic_ad1_scene() if number==1 else hic_ad2_scene())))
        if number==2:
            lysis=g.input("well_lysis_condition","60°C24h in-well SDS lysis before round2; source blocker/NexteraP5AD additions retained as recipe boundary",MaterialKind.CONDITION)
            lysed=g.product("well_lysed","lysed mixed DNA/cDNA populations",MaterialKind.MOLECULAR,state=current.state)
            g.react("well_lysis","Lyse cells in wells before second ligation",StepKind.THERMAL_TREATMENT,((current,InputRole.TEMPLATE),(lysis,InputRole.CONDITION)),(lysed,));current=lysed
        product=g.product(f"indexed_{number}",f"DNA/cDNA populations after round{number}",MaterialKind.MOLECULAR,state=mixed_scene("barcoded",number))
        g.react(f"ligate_{number}",f"Attach the round {number} barcode by ligation",StepKind.LIGATION,((current,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(product,),geometry=barcode_geometry(number, substrate=current.state, prepared=adapter.state));current=product
    pool_source = "Published GAGE-seq, PMC11323187 Methods lines 163–167"
    pk = g.input("proteinase_k", "Proteinase K digestion and reverse crosslinking in each well",
                 MaterialKind.CATALYST, source=pool_source)
    released_well = g.product("released_well", "DNA and cDNA recovered in the selected well",
                              MaterialKind.MOLECULAR, state=current.state)
    g.react("release", "Reverse crosslinks before the plate pooling step",
            StepKind.DEPROTEINIZATION, ((current, InputRole.TEMPLATE), (pk, InputRole.CATALYST)),
            (released_well,), source=pool_source)
    other_wells = g.input("other_released_wells", "Other deproteinized wells contributing to the selected tube",
                          MaterialKind.MOLECULAR, source=pool_source)
    tube = g.product("selected_pool_tube", "Representative one of the 12 plate pools",
                     MaterialKind.MOLECULAR, state=released_well.state)
    g.react("pool_plate_wells", "Collect released wells into separate plate-pool tubes",
            StepKind.POOL, ((released_well, InputRole.TEMPLATE), (other_wells, InputRole.TEMPLATE)),
            (tube,), changes_molecule=False, source=pool_source)
    def precipitate_pool(key, template, label):
        conditions = g.input(key + "_conditions", "Isopropanol precipitation and centrifugation",
                             MaterialKind.CONDITION, source=pool_source)
        pellet = g.product(key + "_recovered", label, MaterialKind.MOLECULAR, state=template.state)
        supernatant = g.product(key + "_supernatant", "Removed precipitation supernatant",
                                MaterialKind.WASTE)
        g.react(key, label, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (conditions, InputRole.CONDITION)),
                (pellet, supernatant), changes_molecule=False, source=pool_source)
        g.discard(supernatant, "The selected DNA and cDNA remain in the recovered pellet fraction.")
        g.declare_reviewed_scope((conditions.id, key), pool_source)
        return pellet

    recovered = precipitate_pool("first_pool_precipitation", tube,
                                 "Recover each initial pool and resuspend in NEBuffer 2 with SDS")
    peers = g.input("other_recovered_plate_pools", "Other eleven precipitated and resuspended plate pools",
                    MaterialKind.MOLECULAR, source=pool_source)
    combined = g.product("combined_plate_pool", "One RNA/DNA preparation from all 12 pools",
                         MaterialKind.MOLECULAR, state=recovered.state)
    g.react("combine_resuspended_plate_pools", "Combine resuspended pellets in one tube",
            StepKind.POOL, ((recovered, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
            (combined,), changes_molecule=False, source=pool_source)
    released = precipitate_pool("second_pool_precipitation", combined,
                                "Recover the combined pool and resuspend in EB for streptavidin capture")
    g.declare_reviewed_scope((other_wells.id, "pool_plate_wells", peers.id,
                              "combine_resuspended_plate_pools"), pool_source)
    beads=g.input("streptavidin","MyOne C1 streptavidin beads",MaterialKind.SELECTION)
    rna=g.product("rna_branch","biotinylated single-strand cDNA on beads",MaterialKind.MOLECULAR,state=molecule("barcoded ss cDNA",tuple(rna_parts(2))))
    contact_arm = (
        Segment("AD-2 HI retained barcode-bearing arm", DNA_AD2_HI, inferred=True),
        role("Earlier AD-1 junction and chromatin-contact DNA"),
    )
    dna=g.product("dna_branch","chromatin-contact DNA supernatant",MaterialKind.MOLECULAR,
                  state=molecule("Selected AD-2-bearing contact DNA interval", contact_arm))
    g.react("separate","Capture biotinylated cDNA; retain genomic supernatant",StepKind.AFFINITY_CAPTURE,((released,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(rna,dna),changes_molecule=False)
    tdt=g.input("tdt","TdT/CoCl2;0.95µMdGTP+0.05µMddGTP;37°C20min",MaterialKind.CATALYST)
    tailed=g.product("rna_tailed","single-strand poly(G)-tailed/ddG-terminated cDNA",MaterialKind.MOLECULAR,state=molecule("actual tailed ss cDNA",tuple(rna_parts(2,True))))
    g.react("tail_rna","Tail cDNA with G/ddG",StepKind.TAILING,((rna,InputRole.TEMPLATE),(tdt,InputRole.CATALYST)),(tailed,))
    tailwash=g.input("tail_wash","remove TdT supernatant; wash beads with EB",MaterialKind.SELECTION)
    washed=g.product("rna_tail_clean","washed tailed cDNA on beads",MaterialKind.MOLECULAR,state=tailed.state)
    waste=g.product("tail_waste","TdT supernatant and bead washes",MaterialKind.WASTE)
    g.react("wash_tail","Remove TdT solution and wash beads",StepKind.CLEANUP,((tailed,InputRole.TEMPLATE),(tailwash,InputRole.SELECTION)),(washed,waste),changes_molecule=False);g.discard(waste,"source physically removes TdT supernatant and washes")
    af=g.input("rna_pre_f","Post-TdT-P5(T7) primer",MaterialKind.OLIGO,state=Construct([Segment("P5T7",POST_TDT_P5_T7)]))
    ar=g.input("rna_pre_r","Post-TdT-PolyC12-S primer",MaterialKind.OLIGO,state=Construct([Segment("polyC12",POST_TDT_POLYC)]))
    q5=g.input("q5","NEBNext UltraII Q5 master mix",MaterialKind.CATALYST)
    g_tail = Segment("12-base G-tail window", "G"*12, inferred=True)
    tail_reference = Scene()
    tail_reference.strand("tailed cDNA", [role("cDNA carrying the published barcode regions"), g_tail],
                          label="Selected candidate cDNA with at least 12 tail bases")
    tail_reference.anneal("PolyC12-S", [Segment("unpaired 5′ primer arm", POST_TDT_POLYC[:-12]),
                                     Segment("3′ C12 annealing arm", POST_TDT_POLYC[-12:])],
                           to="tailed cDNA", pair=("3′ C12 annealing arm", g_tail.name),
                           unpaired=("unpaired 5′ primer arm",))
    g.annotate(DetailView(washed.id, "Conditional PolyC12-S first contact",
                          "INFERRED — the stated poly(C) primer fits a cDNA tail with at least "
                          "12 available G bases. Tail length and register vary. The view does not "
                          "assign occupancy or establish the opposite first-cycle contact.",
                          state=tail_reference))
    tdt_pcr_source = "Published GAGE-seq Supplementary Methods, scRNA-seq sequencing library construction"
    tdt_pcr_programme = g.input("rna_pre_programme", "Published 13–18-cycle post-TdT PCR programme",
                                MaterialKind.CONDITION, source=tdt_pcr_source)
    g.declare_reviewed_scope((tdt_pcr_programme.id,), tdt_pcr_source)
    rna_retained_parts = tuple(replace(part, inferred=True) for part in rna_parts(2)[:-1])
    rna_pre=g.product("rna_preamp","post-TdT amplified cDNA; full native assembly unassigned",
                      MaterialKind.MOLECULAR,
                      state=molecule("Representative retained cDNA strand interval",
                                     (*rna_retained_parts, role("Amplified cDNA insert"))))
    g.react("amplify_rna_pre","Amplify the tailed cDNA",StepKind.PCR,((washed,InputRole.TEMPLATE),(af,InputRole.STRUCTURAL),(ar,InputRole.STRUCTURAL),(q5,InputRole.CATALYST),(tdt_pcr_programme,InputRole.CONDITION)),(rna_pre,),source=tdt_pcr_source,geometry=PCRGeometry.unavailable(washed.state,reason="Actual precursor is single-strand cDNA with variable G tail. The final sequencing library is not this PCR template."))
    p5=g.input("p5_adapter","Nextera-P5-AD F-TNA/TA+R and HiC-AD1-Block",MaterialKind.ADAPTER)
    cap_geometry, conditional_tna, cap_products = p5_cap_geometry()
    capped=g.product("dna_capped","P5AD-capped contact DNA; selected local junctions",
                     MaterialKind.MOLECULAR, state=cap_products, inferred=True)
    cap_conditions = g.input("p5_ligation_conditions", "22 °C for at least 20 hours",
                             MaterialKind.CONDITION)
    g.declare_reviewed_scope((cap_conditions.id,), scope)
    g.react("p5_ligate","Precipitate contact DNA and ligate the P5 adapter",StepKind.LIGATION,
            ((dna,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),
             (cap_conditions,InputRole.CONDITION)),
            (capped,),geometry=AdapterLigationGeometry.known(
                cap_geometry.kind, dna.state, *cap_geometry.scenes,
                statement=cap_geometry.statement, contact_pairs=cap_geometry.contact_pairs))
    g.annotate(DetailView(
        "p5_ligate", "INFERRED — degenerate DdeI recipient class",
        "Published oligo table P5-AD-F-TNA and Fig. S1a define the DdeI class. "
        "The N positions in the two facing tips must be complementary for an occupied junction. "
        "The exact member is unresolved; this conditional view is separate from the exact TA check.",
        state=conditional_tna))
    capped=cleanup(g,"dna_ligation",capped,"80µlAMPure")
    dna_pre_forward = Construct([Segment("DNApreF", DNA_PRE_F)],
                                 name="Nextera-P5-pre-primer")
    df=g.input("dna_pre_f","Nextera-P5-pre-primer",MaterialKind.OLIGO,state=dna_pre_forward)
    _, cap_core, cap_distal = capped.state.strands["TA"].segs[1:]
    cap_contact = PCRStrandContact("TA", df.id, dna_pre_forward,
                                   len(cap_core) + len(cap_distal) - 1)
    dna_pre_geometry = StrandPCRGeometry(
        capped.state, (cap_contact,),
        "INFERRED — the printed pre-primer pairs to the retained representative TA-cap "
        "strand. The opposite site and its same-molecule linkage remain unresolved.",
    )
    dr=g.input("dna_pre_r","TruSeq-P7-pre-P-S",MaterialKind.OLIGO,state=Construct([Segment("DNApreR",DNA_PRE_R)]))
    dna_pre=g.product("dna_preamp","preamplified contact DNA",MaterialKind.MOLECULAR,
                      state=molecule("Representative inherited contact-DNA strand interval", contact_arm))
    dna_pre_programme = g.input("dna_pre_programme", "Nine PCR cycles at 98/60/65 °C",
                                MaterialKind.CONDITION)
    g.declare_reviewed_scope((dna_pre_programme.id,), scope)
    g.react("amplify_dna_pre", "INFERRED local contact — pre-amplify contact DNA", StepKind.PCR,
            ((capped, InputRole.TEMPLATE), (df, InputRole.STRUCTURAL), (dr, InputRole.STRUCTURAL),
             (q5, InputRole.CATALYST), (dna_pre_programme, InputRole.CONDITION)),
            (dna_pre,), geometry=dna_pre_geometry)
    dna_pre=cleanup(g,"dna_pre",dna_pre,"0.75×AMPure;42µl elution")
    rna_pre=cleanup(g,"rna_pre",rna_pre,"0.8×AMPure;32µl elution")
    for prefix,stock,final,primers,fs,rs,mass,tagment_stock,cycles,tagged_interval in (
        ("dna",dna_pre,DNA,DNA_P,DNA_FINAL_F,DNA_FINAL_R,"about 40 ng","TDE1",7,
         (*contact_arm[:-1], role("Retained genomic contact ending within the tagmented interval"))),
        ("rna",rna_pre,RNA,RNA_P,RNA_FINAL_F,RNA_FINAL_R,"about 1.5 ng","Nextera XT Amplicon Tagment Mix",12,
         (*rna_retained_parts, role("Retained cDNA ending within the tagmented interval"))),
    ):
        analyte = "chromatin-contact DNA" if prefix == "dna" else "RNA-derived cDNA"
        assay_source = ("Published GAGE-seq Supplementary Note MOESM1 pp. 3–4, "
                        "Hi-C and scRNA-seq sequencing library construction. Qubit guides "
                        "the mass allocation for tagmentation. Final PCR cycles are prescribed "
                        "separately by the corresponding library procedure.")
        sample = g.product(prefix+"_preamp_qc_sample", "Purified preamplification sample for Qubit",
                           MaterialKind.QC)
        retained = g.product(prefix+"_preamp_prep_stock", "Purified stock retained for library preparation",
                             MaterialKind.MOLECULAR,state=stock.state)
        g.react(prefix+"_allocate_preamp_qc", "Withdraw a Qubit aliquot from the purified preamplification",
                StepKind.SPLIT,((stock,InputRole.TEMPLATE),),(sample,retained),
                changes_molecule=False,source=assay_source)
        assay = g.input(prefix+"_preamp_qubit", "Qubit assay for purified amplified DNA",
                        MaterialKind.CONDITION)
        measured = g.product(prefix+"_preamp_measured", "Assayed aliquot", MaterialKind.QC)
        quantity = g.product(prefix+"_preamp_concentration", "Measured DNA concentration",
                             MaterialKind.CONDITION)
        g.react(prefix+"_quantify_preamp", "Quantify the purified preamplification",
                StepKind.GENERIC,((sample,InputRole.TEMPLATE),(assay,InputRole.CONDITION)),
                (measured,quantity),changes_molecule=False,source=assay_source)
        g.mark_terminal(Terminal(measured.id,Disposition.QC,"Independent analytical sample."))
        template = g.product(prefix+"_fragmentation_input", mass+" of purified amplified DNA",
                             MaterialKind.MOLECULAR,state=stock.state)
        unused = g.product(prefix+"_preamp_remainder", "Untransferred amplified DNA",
                           MaterialKind.MOLECULAR,state=stock.state)
        g.react(prefix+"_allocate_fragmentation", "Retain a measured aliquot for tagmentation",
                StepKind.SAMPLING,((retained,InputRole.TEMPLATE),(quantity,InputRole.CONDITION)),
                (template,unused),changes_molecule=False,source=assay_source)
        g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,"Residual stock fate is unassigned."))
        g.declare_reviewed_scope((assay.id,prefix+"_allocate_preamp_qc",
                                  prefix+"_quantify_preamp",prefix+"_allocate_fragmentation"),assay_source)
        tag_source = "Published GAGE-seq Supplementary Methods, Hi-C and scRNA-seq library construction"
        tube_count = 2 if prefix == "dna" else 4
        selected_tube = g.product(prefix + "_fragmentation_tube", "Selected tagmentation aliquot",
                                  MaterialKind.MOLECULAR, state=template.state)
        sibling_tubes = g.product(
            prefix + "_peer_fragmentation_tubes", f"Other {tube_count - 1} tagmentation aliquot(s)",
            MaterialKind.MOLECULAR, state=template.state,
        )
        allocation_id = prefix + "_allocate_fragmentation_tubes"
        g.react(allocation_id, f"Allocate preamplified stock to {tube_count} tagmentation tubes",
                StepKind.SPLIT, ((template, InputRole.TEMPLATE),), (selected_tube, sibling_tubes),
                changes_molecule=False, source=tag_source)
        g.mark_terminal(Terminal(sibling_tubes.id, Disposition.UNRESOLVED,
                                 "Parallel aliquots undergo the source tagmentation and indexing. "
                                 "The graph follows one tube through PCR."))
        g.declare_reviewed_scope((allocation_id,), tag_source)

        stock = g.input(prefix+"_tn5_stock", tagment_stock, MaterialKind.MOLECULAR)
        enzyme = g.product(prefix+"_tn5", "Catalytic contribution of the loaded stock", MaterialKind.CATALYST)
        adapter = g.product(prefix+"_tn5_adapter", "Adapter contribution of the same stock", MaterialKind.ADAPTER)
        g.react(prefix+"_tn5_roles", "Identify contributions of the loaded tagmentation reagent",
                StepKind.GENERIC, ((stock,InputRole.TEMPLATE),), (enzyme,adapter), changes_molecule=False)
        td = g.input(prefix+"_td", "Tagment DNA Buffer. 55 °C for 5 min.", MaterialKind.CONDITION)
        tagged_state, filled_state = tagmented_states(prefix)
        tagged=g.product(prefix+"_tagged", "Tagmented fragment carrying the barcode end and one Tn5 end",
                         MaterialKind.MOLECULAR, state=tagged_state, inferred=True)
        other=g.product(prefix+"_other","other tagmentation end classes",MaterialKind.MOLECULAR,inferred=True)
        g.react("tagment_"+prefix,"Tagment the "+analyte,StepKind.TAGMENTATION,
                ((selected_tube,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(enzyme,InputRole.CATALYST),
                 (td,InputRole.CONDITION)),(tagged,other), source=tag_source,
                reason="INFERRED — the drawn fragment keeps the barcode end and gains one Tn5 end "
                       "(S5 adapter for the contact library, S7 adapter for the RNA library, as the printed "
                       "index primers require). The opposite Tn5 end is cut away from the barcode side.")
        nt = g.input(prefix+"_nt", "Nextera XT Neutralize Tagment Buffer", MaterialKind.CONDITION)
        neutral = g.product(prefix+"_neutralized", "Neutralized tagmentation mixture", MaterialKind.MOLECULAR,
                            state=tagged.state)
        g.react(prefix+"_neutralize", "Stop the whole tagmentation reaction with NT", StepKind.QUENCHING,
                ((tagged,InputRole.TEMPLATE),(other,InputRole.TEMPLATE),(nt,InputRole.CONDITION)), (neutral,),
                changes_molecule=False,source=tag_source)
        g.declare_reviewed_scope((stock.id,prefix+"_tn5_roles",td.id,nt.id,prefix+"_neutralize"),tag_source)
        f=g.input(prefix+"_final_f","source indexed forward primer",MaterialKind.OLIGO,state=Construct([Segment("F",fs)]))
        r=g.input(prefix+"_final_r","source indexed reverse primer",MaterialKind.OLIGO,state=Construct([Segment("R",rs)]))
        npm = g.input(prefix+"_npm", "Nextera PCR Master Mix", MaterialKind.CATALYST, source=tag_source)
        water = g.input(prefix+"_index_water", "51 µL water per Hi-C mixture" if prefix == "dna"
                        else "4 µL water per RNA tube", MaterialKind.CONDITION, source=tag_source)
        hold = g.input(prefix+"_gap_fill_hold", "Published initial 72 °C hold of the index-PCR programme",
                       MaterialKind.CONDITION, source=tag_source)
        programme = g.input(prefix+"_index_programme", f"Published {cycles}-cycle index PCR",
                            MaterialKind.CONDITION, source=tag_source)
        g.declare_reviewed_scope((water.id, hold.id, programme.id), tag_source)
        filled = g.product(prefix+"_gap_filled", "INFERRED — gap-filled fragment with the full Tn5 adapter duplex",
                           MaterialKind.MOLECULAR, state=filled_state, inferred=True, source=tag_source)
        displaced = g.product(prefix+"_displaced_me", "Displaced non-transferred ME strand",
                              MaterialKind.MOLECULAR, inferred=True)
        reagents = ((f, InputRole.STRUCTURAL), (r, InputRole.STRUCTURAL), (npm, InputRole.CATALYST))
        carried = tuple((g.product(m.id+"_after_fill", m.label, m.kind, state=m.state, source=tag_source), role_)
                        for m, role_ in reagents)
        g.react(prefix+"_gap_fill", "INFERRED — fill the 9-nt gap and copy the Tn5 adapter",
                StepKind.EXTENSION, ((neutral, InputRole.TEMPLATE), *reagents,
                                     (water, InputRole.CONDITION), (hold, InputRole.CONDITION)),
                (filled, displaced, *(m for m, _ in carried)), source=tag_source)
        g.declare_reviewed_scope((prefix+"_gap_fill",), tag_source)
        g.mark_terminal(Terminal(displaced.id, Disposition.UNRESOLVED,
                                 "Strand-displaced 19-nt oligo; it cannot prime the index PCR and is "
                                 "removed with the final bead cleanup's short material."))
        amplified=g.product(prefix+"_amplified","conditional source-primer-derived "+prefix+" endpoint",MaterialKind.MOLECULAR,state=final)
        fwd_anneal, rev_anneal = (len(nx.S5), 18) if prefix == "dna" else (18, len(nx.S7))
        g.react(prefix+"_index_pcr","INFERRED — index the "+analyte+" library",StepKind.PCR,
                ((filled,InputRole.TEMPLATE),*carried,(programme,InputRole.CONDITION)),(amplified,),source=tag_source,
                geometry=PCRGeometry.exact(
                    filled.state,
                    PCRPrimer("Nextera-P5-2A" if prefix == "dna" else "TruSeq-F-L-1", fs, fwd_anneal, inferred=True),
                    PCRPrimer("TruSeq-8bp-R1" if prefix == "dna" else "Nextera-P7-6A", rs, rev_anneal, inferred=True),
                    statement="INFERRED — the printed Supplementary Table 1 index primers pair to the copied "
                              + ("Tn5 S5 end and the AD-2 TruSeq Read 2 arm" if prefix == "dna" else
                                 "Round2 TruSeq Read 1 arm and the copied Tn5 S7 end")
                              + " of the A1 representative fragment."))
        cleaned = cleanup(g, prefix+"_final", amplified, "0.7×AMPure;40µl elution")
        other_libraries = g.input(prefix+"_other_libraries",
                                  "Other indexed libraries of the same modality",
                                  MaterialKind.MOLECULAR)
        pool = g.product(prefix+"_sequencing_pool", "Pooled "+prefix+" sequencing libraries",
                         MaterialKind.LIBRARY, state=cleaned.state)
        g.react(prefix+"_pool", "Pool indexed "+analyte+" libraries for sequencing",
                StepKind.POOL, ((cleaned, InputRole.TEMPLATE),
                                (other_libraries, InputRole.TEMPLATE)),
                (pool,), changes_molecule=False)
        g.sequence(pool, SequencingPlan(
            library=final, primers=primers, acquired_roles=("Read 1", "Read 2"),
            unassigned_roles=tuple(p.role for p in primers if p.role.startswith("Index")),
            read_lengths={"Read 1": 150, "Read 2": 150},
            limitation="Published PE150 on Illumina HiSeq, NextSeq, or NovaSeq. The paper does not "
                       "say which platform ran which library or print index-read cycle counts. DNA Read 1 "
                       "Tn5-start representation remains conditional against the source 12 nt trim."))
    g.annotate(Highlight("reverse_transcribe","RNA-template fate unassigned","cDNA is tracked separately from chromatin; RNA-template persistence/degradation is not declared a physical discard."))
    g.declare_reviewed_scope(REVIEWED_TARGETS,scope)
    return g.require_publishable()


def tagmented_states(prefix):
    """INFERRED retained tagmented fragment (one Tn5 end) and its gap-filled duplex.

    Nextera tagmentation joins the adapter 3′ end to one strand; the complementary strand
    stays recessed by nine bases and the non-transferred ME strand remains annealed.  The
    printed index primers (Supplementary Table 1) select an S5 end on the contact library and
    an S7 end on the RNA library.  A1 barcodes stand for the 96-member whitelists.
    """
    gap = nx.TAGMENTATION_GAP
    flank = lambda: Segment("genomic flank exposed by the Tn5 gap", "X"*gap, placeholder=True, inferred=True)
    body = lambda name, n: Segment(name, "X"*n, placeholder=True, inferred=True)
    sc = Scene()
    if prefix == "dna":
        s5 = Segment("Tn5 S5 adapter arm", nx.S5, "s5", inferred=True)
        me = Segment("Tn5 mosaic end", nx.ME, "me", inferred=True)
        arm_rc = Segment("AD-2 HI arm (reverse complement)", revcomp(DNA_AD2_HI), "r2", inferred=True)
        top = [s5, me, flank(), body("contact DNA and earlier AD-1 junction", 24), arm_rc]
        sc.strand("transferred", top, label="INFERRED — Tn5-transferred strand")
        sc.anneal("barcode strand", [Segment("AD-2 HI retained barcode-bearing arm", DNA_AD2_HI, "r2", inferred=True),
                                     body("contact DNA complement; 3′ end recessed", 24)],
                  to="transferred", pair=("AD-2 HI retained barcode-bearing arm", arm_rc.name),
                  label="INFERRED — barcode-bearing strand, 3′ end recessed 9 nt")
        sc.anneal("non-transferred ME", [Segment("non-transferred ME", nx.ME_RC, "me", inferred=True)],
                  to="transferred", pair=("non-transferred ME", me.name), label="Tn5 non-transferred ME")
        filled = Construct([s5, me, flank(), body("contact DNA and earlier AD-1 junction", 24), arm_rc],
                           name="INFERRED — gap-filled contact fragment")
        return sc, filled
    arms = [Segment("Round2 5′ arm (TruSeq Read 1 3′ part)", RNA_R2_LEFT, "r1", inferred=True),
            Segment("Round2 N10 UMI", "N"*10, "umi", placeholder=True, feature=UMI_F, inferred=True),
            Segment("Round2 barcode", RNA_R2_BC, "cbc", feature=CELL2, inferred=True),
            Segment("round-2/round-1 linker arms", RNA_R2_RIGHT+RNA_R1_LEFT, inferred=True),
            Segment("Round1 barcode", RNA_R1_BC, "cbc", feature=CELL1, inferred=True),
            Segment("round-1 arm, RT handle, biotin-dT and spacer", RNA_R1_RIGHT+RT_HANDLE+RT_BIOTIN_DT+"TCG", inferred=True)]
    me_rc = Segment("Tn5 mosaic end (reverse complement)", nx.ME_RC, "me", inferred=True)
    s7_rc = Segment("Tn5 S7 adapter arm (reverse complement)", nx.S7_RC, "s7", inferred=True)
    sc.strand("barcode strand", [*arms, body("cDNA; 3′ end recessed", 24)],
              label="INFERRED — barcode-bearing cDNA strand, 3′ end recessed 9 nt")
    s7 = Segment("Tn5 S7 adapter arm", nx.S7, "s7", inferred=True)
    me = Segment("Tn5 mosaic end", nx.ME, "me", inferred=True)
    complement = [Segment(a.name+" complement", revcomp(a.top), a.tag, placeholder=a.placeholder, inferred=True)
                  for a in reversed(arms)]
    sc.anneal("transferred", [s7, me, flank(), body("cDNA complement", 24), *complement],
              to="barcode strand", pair=(complement[-1].name, arms[0].name),
              label="INFERRED — Tn5-transferred strand")
    sc.anneal("non-transferred ME", [Segment("non-transferred ME", nx.ME_RC, "me", inferred=True)],
              to="transferred", pair=("non-transferred ME", me.name), label="Tn5 non-transferred ME")
    filled = Construct([*arms, body("cDNA", 24), flank(), me_rc, s7_rc], name="INFERRED — gap-filled cDNA fragment")
    return sc, filled


def cleanup(g,prefix,template,recipe,library=False):
    selection=g.input(prefix+"_beads",recipe,MaterialKind.SELECTION)
    product=g.product(prefix+"_clean","purified "+template.label,MaterialKind.LIBRARY if library else MaterialKind.MOLECULAR,state=template.state)
    waste=g.product(prefix+"_waste","source bead-cleanup supernatant/washes",MaterialKind.WASTE)
    g.react(prefix+"_cleanup","Purify with "+recipe,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(product,waste),changes_molecule=False)
    g.discard(waste,"Source physical bead cleanup; exact recovery of other end classes is not inferred.")
    return product


REVIEWED_TARGETS=(
 "cells","rt_primer","rt","reverse_transcribe","restriction","digest","ligase","proximity_ligate","dde","redigest",
 "barcode_1","ligate_1","barcode_2","well_lysis_condition","well_lysis","ligate_2","proteinase_k","release","streptavidin","separate",
 "tdt","tail_rna","tail_wash","wash_tail","rna_pre_f","rna_pre_r","q5","amplify_rna_pre","p5_adapter","p5_ligate",
 "dna_ligation_beads","dna_ligation_cleanup","dna_pre_f","dna_pre_r","amplify_dna_pre","dna_pre_beads","dna_pre_cleanup","rna_pre_beads","rna_pre_cleanup",
 "dna_tn5","dna_tn5_adapter","tagment_dna","dna_final_f","dna_final_r","dna_npm","dna_index_pcr","dna_final_beads","dna_final_cleanup","dna_final_clean", "dna_other_libraries", "dna_pool", "dna_sequencing_pool",
 "rna_tn5","rna_tn5_adapter","tagment_rna","rna_final_f","rna_final_r","rna_npm","rna_index_pcr","rna_final_beads","rna_final_cleanup","rna_final_clean", "rna_other_libraries", "rna_pool", "rna_sequencing_pool")
