"""scSNV-seq transcript, barcode and genotype branches."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
import seqprimers as sp
import illumina as il
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind

TITLE = "scSNV-seq — genotype-linked single-cell transcriptomes"
NOTES = "01_scsnv-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1186/s13059-024-03169-y">Cooper et al., <i>Genome Biology</i> (2024)</a>.'
GEX_SOURCE = ('10x Genomics CG000513 Rev C, <a href="https://cdn.10xgenomics.com/image/upload/v1673041249/support-documents/CG000513_ChromiumNextGEMSingleCell5__HT_v2_CSP_CRISPR_UserGuide_RevC.pdf#page=26">Step 5, 5′ Gene Expression Library Construction</a>.')
SUMMARY = "A guide-associated 6-nt iBAR and an independent 12-nt PuroR barcode connect targeted DNA genotypes to 10x 5′ transcriptomes."
CAVEAT = ("Supplementary Table S2 prints the vector-construction primers, both custom "
          "10x spike-in RT primers, the shared 10-base-indexed nested forward primer, the JAK1 "
          "amplicon panel and the integrated pKLV2 region (guide 19N, scaffold, iBAR 6N, "
          "PuroR 5′ UTR barcode 12N). Those sequences are exact below. INFERRED from the named "
          "kit's guide (10x CG000513 Rev C): the Gel Bead primer (Partial Read 1, 16-nt cell "
          "barcode, 10-nt UMI, TSO), the cDNA primers, Adaptor PN-220026 and the TT Set A index "
          "primer families. INFERRED from public reads (ENA ERP133355): the gene-specific 3′ parts "
          "of the two unprinted nested reverse primers. Their P7 tails and any i7 index are not "
          "printed. Genotyping uses separately sampled expanded cells (Mission Bio Tapestri), whose "
          "native assembly is not drawn; clone linkage is computational through vector barcodes. "
          "Sequencing was on a NovaSeq 6000.")

ULTRAMER_5UTR = "CTTGTCTCGCTCCGGGGAACGCTCGGAAACTCCCGGCCGCCGCCACCCGCGTCTGTTCTGTTACACAAGGGAAGAAAAGCCGCTGCCGCACTCCGAGTGT"
UTR_BC_F1 = "CCGGGCCTTTCGACCTGCATCCATCTTGTCTCGCTCCGGGGAACG"
UTR_BC_R1 = "CTCGGTCATGGTAAGCTTCAGCTGCNNNNNNNNNNNNACACTCGGAGTGCGGCAG"
IBAR_PCR1_F = "TGTGGAAAGGACGAAACACC"
IBAR_PCR1_R = "CAAGTTGATAACGGACTAGCCTTATTTAAACTTGCTATGCTGTTNNNNNNTCCAGCATAGCTCTTAAAC"
IBAR_GIBSON_F = "GGCTTTATATATCTTGTGGAAAGGACGAAACACC"
IBAR_GIBSON_R = "GAAAAGCGCCTCCCCTACCCGGTAGAATTGGATCCAAAAAAAGCACCGACTCGGTGCCACTTTTTCAAGTTGATAACGGACTAGCC"
GUIDE_RT = "AAGCAGTGGTATCAACGCAGAGTACCAAGTTGATAACGGACTAGCC"
PURO_RT = "AAGCAGTGGTATCAACGCAGAGTACGGCTTGTACTCGGTCATGGT"
I5_LONG = "AATGATACGGCGACCACCGAGATCTACACNNNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT"
# Supplementary Table S2 publishes the integrated pKLV2 region (guide 19N, scaffold,
# iBAR 6N, PuroR 5'UTR barcode 12N); these are verbatim stretches of it.
SCAFFOLD_LOOP1 = "GTTTAAGAGCTATGCTGGA"
SCAFFOLD_AFTER_IBAR = "AACAGCATAGCAAGTTTAAATAAGGCTAGTCCGTTATCAACTTG"
PURO_UTR_TAIL = "CTTGTCTCGCTCCGGGGAACGCTCGGAAACTCCCGGCCGCCGCCACCCGCGTCTGTTCTGTTACACAAGGGAAGAAAAGCCGCTGCCGCACTCCGAGTGT"
PURO_CDS_START = "GCAGCTGAAGCTTACCATGACCGAGTACAAGCC"
# Each spike-in RT primer is a SMART handle plus a gene-specific 3' arm; the arm must be
# the reverse complement of the transcribed vector sequence it primes on.
SMART_HANDLE = "AAGCAGTGGTATCAACGCAGAGTAC"
GUIDE_RT_ARM = GUIDE_RT[len(SMART_HANDLE):]
PURO_RT_ARM = PURO_RT[len(SMART_HANDLE):].upper()
if revcomp(GUIDE_RT_ARM) not in SCAFFOLD_AFTER_IBAR:
    raise AssertionError("oJR160 does not prime on the published scaffold")
if revcomp(PURO_RT_ARM) not in PURO_CDS_START:
    raise AssertionError("RT_Puro_Singlecell does not prime on the published PuroR start")
# Both nested forward primers are P5 + a 10-base library index + the TruSeq Read 1 arm.
if I5_LONG != il.P5 + "N" * 10 + il.TRUSEQ_READ1:
    raise AssertionError("printed i5long primer is not P5 + 10N index + TruSeq Read 1")
I5_INDEX_NT = 10
NESTED_FWD = PCRPrimer("Kosuke_Guide_i5longFwd / Puro_i5longFwd", I5_LONG,
                       anneal_nt=len(il.TRUSEQ_READ1))

# INFERRED 10x Chromium 5' HT v2 oligos (standard vendor chemistry for the named kit):
# CG000513 Rev C Appendix pp. 130-134 prints the Gel Bead primer, the cDNA Primers
# (PN-2000089), Adaptor PN-220026 and the Dual Index TT Set A primer families.
TENX_SOURCE = "10x CG000513 Rev C, Appendix Oligonucleotide Sequences, pp. 130–134"
TENX_R1 = "CTACACGACGCTCTTCCGATCT"          # Gel Bead primer 5' handle; cDNA forward primer
TENX_TSO = "TTTCTTATATGGG"                   # Gel Bead primer 3' end (TTTCTTATA rGrGrG)
TENX_CDNA_REVERSE = "AAGCAGTGGTATCAACGCAGAG" # cDNA reverse primer (non-poly(dT) handle)
TENX_GEX_ADAPTOR = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
TENX_I5 = "AATGATACGGCGACCACCGAGATCTACAC" + "N" * 10 + "ACACTCTTTCCCTACACGACGCTC"
TENX_I7 = "CAAGCAGAAGACGGCATACGAGAT" + "N" * 10 + "GTGACTGGAGTTCAGACGTGT"
if not (SMART_HANDLE.startswith(TENX_CDNA_REVERSE) and il.TRUSEQ_READ1.endswith(TENX_R1)
        and TENX_GEX_ADAPTOR == il.INDEX1_PRIMER):
    raise AssertionError("10x 5' HT v2 oligos are inconsistent with the shared handles")
# INFERRED reverse nested primers (not printed in Table S2). ENA ERP133355 Read 2 of the
# Guide_Dox_1 (ERR11449257) and Puro_P05_A_CF (ERR11449264) libraries starts with these
# vector bases in >97% of signal-bearing reads; off-target reads diverge after them.
# Same-lane 10x GEX libraries use the TruSeq Read 2 primer, so the primer is drawn as
# P7-[unreported i7?]-TruSeq Read 2-gene-specific part.
GUIDE_NESTED_REV = "CGGACTAGCCTTATTTAAACTTGCTATGC"
PURO_NESTED_REV = "GGTCATGGTAAGCTTCAGCTG"
if revcomp(GUIDE_NESTED_REV) != SCAFFOLD_AFTER_IBAR[4:33]:
    raise AssertionError("guide nested reverse part does not prime on the published scaffold")
if revcomp(PURO_NESTED_REV) != PURO_CDS_START[1:22]:
    raise AssertionError("PuroR nested reverse part does not prime on the published PuroR start")

CELL=feature("chromium_cell_barcode","cell_barcode","unknown",note="10x 5′ HT v2 Gel Bead barcode; 16 nt per CG000513 (inferred)")
UMI_FEATURE=feature("chromium_umi","umi","random",note="10 nt per CG000513 (inferred)")
# CG000513 Rev C prints the Gel Bead primer as Partial Read 1-N16-N10-TSO (inferred for this study).
CB=lambda:Segment("10x cell barcode (N16)","N"*16,"cbc",placeholder=True,inferred=True,feature=CELL)
UMI=lambda:Segment("10x UMI (N10)","N"*10,"umi",placeholder=True,inferred=True,feature=UMI_FEATURE)
def tenx_head():
    """Gel-bead-derived 5' end of every template-switched cDNA (inferred, CG000513)."""
    return [Segment("10x Partial Read 1", TENX_R1, "r1", inferred=True), CB(), UMI(),
            Segment("10x TSO", TENX_TSO, inferred=True)]
GUIDE_PAYLOAD = [
    Segment("vector transcription-start G", "G"),
    Segment("guide spacer", "N" * 19, "cbc", placeholder=True,
            feature=feature("guide_barcode", "guide_barcode", "unknown")),
    Segment("scaffold loop 1", SCAFFOLD_LOOP1),
    Segment("iBAR", "I" * 6, "cbc", placeholder=True,
            feature=feature("ibar", "guide_barcode", "random")),
    Segment("scaffold to the oJR160 priming site", SCAFFOLD_AFTER_IBAR)]
PURO_PAYLOAD = [
    Segment("PuroR 5' UTR (NeoUTR3 ultramer)", PURO_UTR_TAIL),
    Segment("PuroR barcode", "B" * 12, "cbc", placeholder=True,
            feature=feature("puror_barcode", "feature_barcode", "random")),
    Segment("PuroR start to the RT-primer site", PURO_CDS_START)]
TAPESTRI_CELL=feature("tapestri_cell_barcode","cell_barcode","unknown",note="MissionBio DNA-cell identity; distinct from Chromium cell barcode")
SAMPLE=feature("scsnv_nested_i5","sample_index","random",note="TableS2 prints N10 indexing barcode; selected member unassigned")
GENO_INSERT=[role("MissionBio DNA-cell barcode; native length/position unassigned",molecular_feature=TAPESTRI_CELL),role("target-dependent JAK1 or vector-barcode amplicon; separate target populations")]
GEX_I5=feature("scsnv.gex.i5","sample_index","unknown")
GEX_I7=feature("scsnv.gex.i7","sample_index","unknown")
RNA=Construct([Segment("P5",il.P5,"p5",inferred=True),
               Segment("TT Set A i5 member","N"*10,"cbc",placeholder=True,inferred=True,feature=GEX_I5),
               Segment("Read 1 primer extension",il.TRUSEQ_READ1[:-len(TENX_R1)],"r1",inferred=True),
               *tenx_head(),Segment("endogenous cDNA fragment","X"*24,placeholder=True),
               Segment("dA tail","A",inferred=True),
               Segment("Adaptor PN-220026 Read 2 strand",TENX_GEX_ADAPTOR,"r2",inferred=True),
               Segment("TT Set A i7 member (copy)","N"*10,"cbc",placeholder=True,inferred=True,feature=GEX_I7),
               Segment("P7 (copy)",revcomp(il.P7),"p7",inferred=True)],
              name="INFERRED scSNV 10x 5' HT v2 transcriptome library")
def nested_reverse_primer(label,gene_specific):
 return Construct([role("P7 tail and any i7 index; not printed in Table S2"),
                   Segment("TruSeq Read 2 site (inferred)",il.TRUSEQ_READ2,"r2",inferred=True),
                   Segment(label+" gene-specific 3′ part (read-inferred)",gene_specific,inferred=True)],
                  name=label+" nested reverse primer (inferred)")
def _nested_endpoint(payload,name):
 return Construct([Segment("source nested P5",il.P5),Segment("source N10 library index","N"*10,"cbc",placeholder=True,feature=SAMPLE),Segment("source nested forward arm",il.TRUSEQ_READ1[:-len(TENX_R1)]),*tenx_head(),*payload,
                   Segment("TruSeq Read 2 site (copy, inferred)",revcomp(il.TRUSEQ_READ2),"r2",inferred=True),
                   role("any i7 index; reverse primer tail not printed"),
                   Segment("P7 (copy, inferred)",revcomp(il.P7),"p7",inferred=True)],name=name)
GUIDE_TARGET=[*GUIDE_PAYLOAD[:-1],Segment("scaffold after iBAR",SCAFFOLD_AFTER_IBAR[:4]),
              Segment("guide nested reverse site",SCAFFOLD_AFTER_IBAR[4:33])]
PURO_TARGET=[*PURO_PAYLOAD[:-1],Segment("vector G after PuroR barcode",PURO_CDS_START[0]),
             Segment("PuroR nested reverse site",PURO_CDS_START[1:22])]
GUIDE=_nested_endpoint(GUIDE_TARGET,"INFERRED scSNV guide/iBAR library")
PURO=_nested_endpoint(PURO_TARGET,"INFERRED scSNV PuroR-barcode library")
GENO=Construct([role("nativeTapestri end A"),*GENO_INSERT,role("nativeTapestri end B")],name="scSNV DNA-genotype native endpoint")
TENX_PRIMERS=GUIDE_PRIMERS=PURO_PRIMERS=GENO_PRIMERS=()
FINAL_LIBRARIES=(("Transcriptome library",RNA,(),"INFERRED 10x 5′ HT v2 gene-expression library (CG000513 Rev C); index wells and run allocation not reported.","Chromium identity links RNA-derived modalities."),("Guide and iBAR library",GUIDE,(),"Printed nested forward primer on the 10x bead end; read-inferred reverse primer contact 11 nt inside the oJR160 site.","Guide19N and iBAR6N retain vector lineage."),("PuroR-barcode library",PURO,(),"Printed nested forward primer on the 10x bead end; read-inferred reverse primer contact 11 nt inside the RT_Puro_Singlecell site.","PuroR12N links clonal descendants."),("Targeted genotype library",GENO,(),"Distinct Tapestri cells sampled from the expanded population; no Chromium barcode length or endpoint is inherited.","Clone linkage through vector identifiers is computational."))
SHOW_READ_CONTENT=False
READ_SPECS = {
    "Transcriptome library": (sp.read_spec(
        "Sequencing output", "unassigned",
        "Transcript-derived sequence for gene assignment, a Chromium cell barcode and a UMI for molecule counting",
        "include"),),
    "Guide and iBAR library": (sp.read_spec(
        "Sequencing output", "unassigned",
        "Guide and internal barcode assigned to a Chromium cell",
        "include"),),
    "PuroR-barcode library": (sp.read_spec(
        "Sequencing output", "unassigned",
        "Transcribed clone barcode assigned to a Chromium cell",
        "include"),),
    "Targeted genotype library": (sp.read_spec(
        "Sequencing output", "unassigned",
        "Targeted JAK1 and vector-barcode amplicons assigned to Tapestri cells. Vector barcodes link their clones to the Chromium data.",
        "include"),),
}
READ_SPECS_NOTE = "The study establishes these library payloads. Mate and index cycle assignments remain open."


def oligos():
    return (
        f"<b>Ultramer_5UTR</b> — 5′-{ULTRAMER_5UTR}-3′",
        f"<b>5UTR_BC_F1_Ext</b> — 5′-{UTR_BC_F1}-3′",
        f"<b>5UTR_BC_R1_Ext</b> — 5′-{UTR_BC_R1}-3′",
        f"<b>iBAR_PCR1_F</b> — 5′-{IBAR_PCR1_F}-3′",
        f"<b>iBAR_PCR1_R</b> — 5′-{IBAR_PCR1_R}-3′",
        f"<b>iBar_Gibson_Nested_F</b> — 5′-{IBAR_GIBSON_F}-3′",
        f"<b>iBar_Gibson_Nested_R</b> — 5′-{IBAR_GIBSON_R}-3′",
        f"<b>oJR160 guide RT spike-in</b> — 5′-{GUIDE_RT}-3′",
        f"<b>RT_Puro_Singlecell spike-in</b> — 5′-{PURO_RT}-3′",
        f"<b>Kosuke_Guide_i5longFwd / Puro_i5longFwd</b> — 5′-{I5_LONG}-3′",
    )

def nested_forward_oligo(label):
    return Construct([
        Segment("P5 tail", il.P5),
        Segment("N10 index", "N" * I5_INDEX_NT, "cbc", placeholder=True, feature=SAMPLE),
        Segment("nested primer 3′ arm", NESTED_FWD.sequence[-NESTED_FWD.anneal_nt:]),
    ], name=label)


def population(*,copied=False,amplified=False,bead=False):
 sc=Scene()
 sc.strand("gDNA",[role("genomic DNA; separate polymer")],label="retained DNA; no Tapestri routing from Chromium droplets")
 for kind,payload,primer,arm in (("guide",GUIDE_PAYLOAD,GUIDE_RT,GUIDE_RT_ARM),("puro",PURO_PAYLOAD,PURO_RT,PURO_RT_ARM)):
  sc.strand(kind+"RNA",payload,label=kind+" transcribed source vector population")
  if copied:
   # RT-primer arm already supplies the priming-site sequence; copy only the upstream target.
   last=payload[-1]
   if not last.top.endswith(revcomp(arm)):raise ValueError("source RT arm is not terminal target complement")
   before=[*payload[:-1],Segment(last.name+" upstream of RT site",last.top[:-len(arm)])]
   sc.strand(kind+"cDNA",[Segment("source "+kind+" RT primer",primer),*complement_segments(before),*complement_segments(tenx_head())],label="INFERRED — template-switched "+kind+" cDNA" if not amplified else "INFERRED — amplified "+kind+" cDNA strand")
   if amplified:sc.strand(kind+" complementary copies",[*tenx_head(),*payload,Segment(kind+" RT handle complement",revcomp(SMART_HANDLE),inferred=True)],label="INFERRED — amplified opposite "+kind+" strand")
 sc.strand("mRNA",[role("other poly(A) transcripts")],label="other RNA population")
 if copied:sc.strand("mRNAcDNA",[*tenx_head(),role("endogenous transcript cDNA; poly(dT)-primer end not drawn")],label="separate template-switched mRNA cDNA class")
 if bead or copied:sc.strand("bead",[Segment("Gel Bead Partial Read 1",TENX_R1,"r1",inferred=True),CB(),UMI(),Segment("Gel Bead TSO (3′ rGrGrG)",TENX_TSO,inferred=True)],label="INFERRED — CG000513 Gel Bead primer")
 return sc


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 expanded=g.input("expanded","expanded edited population carrying source iBAR6N/PuroR12N guide cassette; source lentiviral integration and doxycycline-induced base editing precede these library branches",MaterialKind.BIOLOGICAL,state=population(),primary=True)
 chromium=g.product("chromium_cells","cells sampled for Chromium5′HT transcriptomics",MaterialKind.BIOLOGICAL,state=population())
 tapestri=g.product("tapestri_cells","separately sampled/expanded cells for Tapestri genotyping",MaterialKind.BIOLOGICAL,state=population())
 g.react("sample_populations","Sample expanded population for separate Chromium and Tapestri experiments",StepKind.SPLIT,((expanded,InputRole.TEMPLATE),),(chromium,tapestri),changes_molecule=False)
 partition=g.input("partition_condition","ChromiumX5′HT droplet partitioning",MaterialKind.CONDITION)
 gem=g.product("gem","Chromium reaction containing independent cellular DNA/RNAs and bead oligos",MaterialKind.MOLECULAR,state=population(bead=True))
 other_gems=g.product("other_gems","other native droplets/material outside representative cellular reaction",MaterialKind.MOLECULAR)
 g.react("partition","Partition transcriptomic cells with native5′HT beads",StepKind.PARTITION,((chromium,InputRole.TEMPLATE),(partition,InputRole.CONDITION)),(gem,other_gems),changes_molecule=False)
 g.mark_terminal(Terminal(other_gems.id,Disposition.UNRESOLVED,"Other partition contents/recovery not assigned; computational cell calling is not physical discard."))
 gp=g.input("guide_rt_primer","oJR160 guide RT spike-in",MaterialKind.OLIGO,state=Construct([Segment("oJR160",GUIDE_RT)],name="oJR160"))
 pp=g.input("puro_rt_primer","RT_Puro_Singlecell spike-in",MaterialKind.OLIGO,state=Construct([Segment("RT_Puro_Singlecell",PURO_RT)],name="RT_Puro_Singlecell"))
 rt=g.input("rt","native10x5′HT RT reagents; component identity unassigned",MaterialKind.CATALYST)
 bead=g.input("bead","10x 5′ HT v2 Gel Bead primer (template-switch oligo)",MaterialKind.OLIGO,inferred=True,source=TENX_SOURCE,
              state=Construct([Segment("Gel Bead Partial Read 1",TENX_R1,"r1",inferred=True),CB(),UMI(),Segment("Gel Bead TSO (3′ rGrGrG)",TENX_TSO,inferred=True)],name="Gel Bead primer"))
 copied=g.product("copied","native RT/barcoding mixture; ss target copies distinct from final libraries",MaterialKind.MOLECULAR,state=population(copied=True))
 g.react("rt_capture","Reverse-transcribe native10x and custom guide/PuroR templates",StepKind.REVERSE_TRANSCRIPTION,((gem,InputRole.TEMPLATE),(gp,InputRole.STRUCTURAL),(pp,InputRole.STRUCTURAL),(bead,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(copied,))
 f=g.input("cdna_forward","10x cDNA Primers (PN-2000089) forward",MaterialKind.OLIGO,inferred=True,source=TENX_SOURCE,
           state=Construct([Segment("cDNA forward primer",TENX_R1,"r1",inferred=True)],name="cDNA forward primer"))
 r=g.input("cdna_reverse","10x cDNA Primers (PN-2000089) reverse; also primes the spike-in handle",MaterialKind.OLIGO,inferred=True,source=TENX_SOURCE,
           state=Construct([Segment("cDNA reverse primer",TENX_CDNA_REVERSE,inferred=True)],name="cDNA reverse primer"))
 pol=g.input("cdna_polymerase","native10x cDNA amplification polymerase",MaterialKind.CATALYST)
 amplified=g.product("amplified","native amplified cDNA population",MaterialKind.MOLECULAR,state=population(copied=True,amplified=True))
 g.react("cdna_pcr","Amplify cDNA according to named5′HT workflow",StepKind.PCR,((copied,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amplified,),geometry=PCRGeometry.exact(Construct([*tenx_head(),*GUIDE_PAYLOAD,Segment("guide RT handle complement",revcomp(SMART_HANDLE),inferred=True)],name="INFERRED guide cDNA amplicon"),
                    PCRPrimer("cDNA forward primer (PN-2000089)",TENX_R1,anneal_nt=len(TENX_R1),inferred=True),
                    PCRPrimer("cDNA reverse primer (PN-2000089)",TENX_CDNA_REVERSE,anneal_nt=len(TENX_CDNA_REVERSE),inferred=True),
                    statement="INFERRED CG000513 Rev C cDNA Primers: the forward primer is the Gel Bead Partial Read 1 and the reverse primer is the non-poly(dT) handle, which both Table S2 spike-in RT primers carry. The guide amplicon is shown; the PuroR and mRNA cDNAs share both sites."))
 selection=g.input("spri","source SPRI fractionation after cDNA amplification; exact ratio unassigned",MaterialKind.SELECTION)
 large=g.product("large","long cDNA fraction for transcriptome construction",MaterialKind.MOLECULAR,state=amplified.state)
 small=g.product("small","small SPRI fraction for guide/iBAR and PuroR nested enrichment",MaterialKind.MOLECULAR,state=amplified.state)
 g.react("fractionate","Retain transcriptome and small SPRI fractions",StepKind.SELECTION,((amplified,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(large,small),changes_molecule=False)
 prep=g.input("rna_prep","5′ HT v2 fragmentation and end preparation reagents",MaterialKind.CONDITION)
 fragment=Segment("endogenous cDNA fragment", "X" * 24, placeholder=True)
 head = large.state.strands["mRNAcDNA"].segs[:4]
 prepared=g.product("rna_prepared","end-prepared endogenous transcriptome cDNA fragments",MaterialKind.MOLECULAR,
                    state=dA_tailed_scene(EndPreparedDuplex((*head, fragment), five_prime_phosphate=None,
                                                          overhang_inferred=True)),inferred=True)
 g.react("rna_fragment","INFERRED — fragment, end-repair and dA-tail transcriptome cDNA",
         StepKind.FRAGMENTATION,((large,InputRole.TEMPLATE),(prep,InputRole.CONDITION)),(prepared,))
 beads=g.input("gex_spri","SPRIselect for the 5′ HT v2 guide workups",MaterialKind.SELECTION)
 def gex_cleanup(key, label, material, kind=MaterialKind.MOLECULAR):
  retained=g.product(key+"_retained",label,kind,state=material.state,inferred=True)
  waste=g.product(key+"_excluded","Excluded SPRIselect fraction",MaterialKind.WASTE)
  g.react(key,label,StepKind.CLEANUP,
          ((material,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(retained,waste),
          changes_molecule=False,source=GEX_SOURCE)
  g.discard(waste,"Excluded during the guide's physical cleanup.")
  return retained

 selected=gex_cleanup("rna_size_select","Size-select end-prepared cDNA",prepared)
 # CG000513 Rev C, p. 133, Step 5.3 GEX appendix diagram (not the V(D)J panel).
 adapter_source = GEX_SOURCE + " Appendix p. 133, Step 5.3 GEX Adaptor Ligation."
 adapter_long = Segment("PN-220026 Read 2 strand", il.INDEX1_PRIMER, "r2")
 adapter_stem = Segment("PN-220026 short stem", il.STEM_COMPLEMENT, "r2")
 adapter_tail = Segment("PN-220026 terminal dT", "T", "r2")
 native_adapter = Scene()
 native_adapter.strand("long", (adapter_long,), label="Printed Read 2 adapter strand")
 native_adapter.anneal("short", (adapter_stem, adapter_tail), to="long",
                       pair=(adapter_stem.name, adapter_long.name))
 native_adapter.overhang("short", adapter_tail.name, polarity="3-prime", owner="adapter")
 adapter=g.input("rna_adapter","Guide Adaptor Oligos with printed GEX Read 2 adapter PN-220026",
                 MaterialKind.ADAPTER, state=native_adapter, inferred=True, source=adapter_source)
 ligase=g.input("rna_ligase","Guide DNA Ligase (PN-220110)",MaterialKind.CATALYST,
                inferred=True,source=GEX_SOURCE)
 liga_buffer=g.input("rna_ligation_buffer","Guide Ligation Buffer (PN-2000092)",
                    MaterialKind.CONDITION,inferred=True,source=GEX_SOURCE)
 g.declare_reviewed_scope((liga_buffer.id,), GEX_SOURCE)
 ligated_view = Scene()
 recipient = selected.state.strands
 ligated_view.strand("retained GEX strand", [*recipient["top"].segs, adapter_long],
                     label="INFERRED — guide-reference Read 2-bearing cDNA strand")
 complement, = complement_segments((fragment,))
 opposing = recipient["bottom"].segs
 ligated_view.anneal("retained GEX complement", (adapter_stem, adapter_tail, *opposing),
                      to="retained GEX strand", pair=(complement.name, fragment.name),
                      unpaired=tuple(part.name for part in opposing if part.is_role_token()),
                      label="Guide-reference opposing strand")
 ligated_view.junction("retained GEX strand", "top 3-prime dA", adapter_long.name,
                       "GEX Read 2 junction")
 ligated_view.junction("retained GEX complement", adapter_tail.name, complement.name,
                       "GEX Read 2 junction")
 ligated_view.note("retained GEX strand", "The guide shows this Read 2-side junction. "
                   "Attachment at the opposite end and study-specific occupancy remain unassigned.")
 ligated=g.product("rna_ligated","Reference Read 2-adapted cDNA; study occupancy unassigned",
                   MaterialKind.MOLECULAR,state=ligated_view,inferred=True)
 g.react("rna_ligate","INFERRED — attach the GEX library adapter",StepKind.LIGATION,
         ((selected,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
          (ligase,InputRole.CATALYST),(liga_buffer,InputRole.CONDITION)),(ligated,),
         geometry=AdapterLigationGeometry.known(
             "cohesive", selected.state, adapter.state,
             statement="The Step 5.3 endogenous GEX diagram prints the short-strand 3′ dT "
                       "facing the recipient dA. This guide reference leaves study occupancy open."),
         source=adapter_source)
 ligated_clean=gex_cleanup("rna_post_ligation","Recover adapter-ligated cDNA",ligated)
 # CG000513 Rev C, p. 134 (rendered diagram), Step 5.5 GEX panels.
 i5_index=Segment("TT Set A i5 member", "N"*10, placeholder=True, feature=GEX_I5)
 i7_index=Segment("TT Set A i7 member", "N"*10, placeholder=True, feature=GEX_I7)
 i5_order=Construct((Segment("P5",il.P5), i5_index,
                     Segment("Partial Read 1 arm",il.TRUSEQ_READ1[:24])))
 i7_order=Construct((Segment("P7",il.P7), i7_index,
                     Segment("Partial Read 2 arm",il.TRUSEQ_READ2[:21])))
 index_pair=g.input("rna_index_pair","Guide-reference Dual Index Plate TT Set A well (PN-3000431)",
                    MaterialKind.MOLECULAR,inferred=True,source=GEX_SOURCE)
 i5=g.product("rna_i5","Forward GEX sample-index primer; well unassigned",
              MaterialKind.OLIGO,state=i5_order,inferred=True)
 i7=g.product("rna_i7","Reverse GEX sample-index primer; well unassigned",
              MaterialKind.OLIGO,state=i7_order,inferred=True)
 g.react("rna_index_pair_components","Expose the two primers from the same reference index well",
         StepKind.GENERIC,((index_pair,InputRole.STRUCTURAL),),(i5,i7),
         changes_molecule=False,source=GEX_SOURCE)
 index_mix=g.input("rna_index_mix","Guide-reference Amp Mix (PN-2000047)",
                   MaterialKind.CATALYST,inferred=True,source=GEX_SOURCE)
 indexed_view = Scene()
 parent = ligated_clean.state.strands["retained GEX strand"]
 retained = parent.segs[:5]
 retained_fragment = retained[-1]
 indexed_view.strand("indexed GEX strand", (*RNA.segments[:3], *retained, *RNA.segments[-4:]),
                     label="INFERRED — guide index arms on the representative endogenous cDNA")
 paired_core, = complement_segments((retained_fragment,))
 indexed_view.anneal("GEX duplex core", (paired_core,), to="indexed GEX strand",
                     pair=(paired_core.name, retained_fragment.name))
 indexed_view.note("indexed GEX strand",
                   "The paired endogenous cDNA interval follows the selected ligated template. "
                   "INFERRED: CG000513 Rev C Step 5.5 index primers anneal 13 nt into Partial Read 1 and 21 nt into the "
                   "Adaptor PN-220026 strand. The wells used are not reported.")
 indexed=g.product("rna_indexed","Indexed transcriptome library",MaterialKind.MOLECULAR,state=indexed_view,inferred=True)
 g.react("rna_index_pcr","INFERRED — amplify and index the transcriptome library",StepKind.PCR,
         ((ligated_clean,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),(i7,InputRole.STRUCTURAL),
          (index_mix,InputRole.CATALYST)),(indexed,),source=GEX_SOURCE,
         geometry=PCRGeometry.exact(RNA,PCRPrimer("TT Set A i5 primer",TENX_I5,anneal_nt=13,inferred=True),
                                    PCRPrimer("TT Set A i7 primer",TENX_I7,anneal_nt=21,inferred=True),
                                    statement="INFERRED CG000513 Rev C Step 5.5 Dual Index TT Set A primer families; wells not reported."))
 rna=gex_cleanup("rna_final_cleanup","Purify the indexed transcriptome library",indexed,MaterialKind.LIBRARY)
 guides=g.product("guide_aliquot","mixed small-fraction aliquot for guide/iBAR",MaterialKind.MOLECULAR,state=small.state)
 puros=g.product("puro_aliquot","mixed small-fraction aliquot for PuroR",MaterialKind.MOLECULAR,state=small.state)
 g.react("split_small","Aliquot small fraction for analogous nested enrichments",StepKind.SPLIT,((small,InputRole.TEMPLATE),),(guides,puros),changes_molecule=False)
 for key,template,endpoint,gene_specific in (("guide",guides,GUIDE,GUIDE_NESTED_REV),("puro",puros,PURO,PURO_NESTED_REV)):
  # The Methods describe one nested PCR from the small SPRI fraction after cDNA
  # amplification, and Table S2 prints one forward primer per library; the cDNA
  # amplification is the outer reaction.
  enzyme=g.input(key+"_polymerase","nested PCR polymerase; identity not reported",MaterialKind.CATALYST)
  nested=g.input(key+"_nested_forward","TableS2 shared N10 i5long nested forward",MaterialKind.OLIGO,state=nested_forward_oligo(key+" nested forward"))
  reverse=g.input(key+"_nested_reverse",key+" nested reverse primer; gene-specific part inferred from reads",MaterialKind.OLIGO,
                  inferred=True,state=nested_reverse_primer(key,gene_specific))
  lib=g.product(key+"_library","INFERRED "+key+" nested PCR library",MaterialKind.LIBRARY,state=endpoint,inferred=True)
  other=g.product(key+"_residual","co-carried other transcripts/DNA and non-target PCR products",MaterialKind.MOLECULAR,state=template.state)
  g.react(key+"_nested_pcr","Nested "+key+" PCR using printed i5long forward primer",StepKind.PCR,((template,InputRole.TEMPLATE),(nested,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),(enzyme,InputRole.CATALYST)),(lib,other),
          geometry=PCRGeometry.exact(endpoint,NESTED_FWD,
                                     PCRPrimer(key+" nested reverse (Read 2 + gene-specific part)",il.TRUSEQ_READ2+gene_specific,anneal_nt=len(gene_specific),inferred=True),
                                     statement="The printed i5long primer extends the 10x Partial Read 1. INFERRED reverse contact: Read 2 of ENA ERP133355 "+key+" libraries begins with this vector sequence, 11 nt inside the spike-in RT primer site; the primer's P7/i7 tail is not printed."))
  g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,"Nested primer selectivity is not physical modality purification; native off-target/RNA/DNA recovery remains unassigned."))
  g.sequence(lib,SequencingPlan(library=endpoint,limitation="NovaSeq 6000. Public reads show a 28-cycle Read 1 and a 90-cycle Read 2; index cycles and any i7 are not reported."))
 dna_kit=g.input("tapestri_kit","Tapestri native custom amplicon workflow; TableS2 JAK1 and vector target panel",MaterialKind.CONDITION)
 dna=g.product("genotype_library","native Tapestri genotype endpoint from separate cells",MaterialKind.LIBRARY,state=GENO)
 g.react("tapestri_construct","Native Tapestri targeted genotyping boundary",StepKind.MAGIC,((tapestri,InputRole.TEMPLATE),(dna_kit,InputRole.CONDITION)),(dna,),reason="Source names manufacturer custom-amplicon workflow; native cell barcode/primer assembly and internal reaction order remain deferred.")
 g.sequence(dna,SequencingPlan(library=GENO,limitation="Distinct MissionBio DNA-cell identities, computationally linked to Chromium clonal descendants via vector identifiers; read/index geometry unassigned."))
 g.sequence(rna,SequencingPlan(library=RNA,limitation="Published NovaSeq 6000 acquisition for the Chromium 5′ HT transcriptome library. Native read and index cycle allocation remains unassigned."))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 g.declare_reviewed_scope(("rna_prep","rna_fragment","rna_prepared","gex_spri","rna_size_select","rna_adapter","rna_ligase","rna_ligate","rna_post_ligation","rna_index_pair","rna_index_pair_components","rna_i5","rna_i7","rna_index_mix","rna_index_pcr","rna_final_cleanup",rna.id),GEX_SOURCE)
 return g.require_publishable()

REVIEWED=("expanded","sample_populations","partition_condition","partition","guide_rt_primer","puro_rt_primer","rt","bead","rt_capture","cdna_forward","cdna_reverse","cdna_polymerase","cdna_pcr","spri","fractionate","split_small","guide_polymerase","guide_nested_forward","guide_nested_reverse","guide_nested_pcr","guide_library","puro_polymerase","puro_nested_forward","puro_nested_reverse","puro_nested_pcr","puro_library","tapestri_kit","tapestri_construct","genotype_library")
