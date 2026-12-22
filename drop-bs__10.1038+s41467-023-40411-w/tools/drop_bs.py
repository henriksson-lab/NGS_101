"""Drop-BS molecular model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from adapter_ligation import AdapterLigationGeometry
import illumina as il
import seqprimers as sp
from protocol_model import role
from protocol_graph import Disposition,Terminal
from chemdraw import Construct,Scene,Segment,feature,oligo,revcomp,complement_segments
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)

def seg(name,top,tag=None,**kwargs):
 return Segment(name,top,tag,**kwargs)

CELL_LEN=15
RANDOM_PRIMER="TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"+"N"*9
P5_TRANSPOSON_PRIMER="TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
P7_TRANSPOSON_BS_PRIMER="GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGTAAGTAGAAGATGGTATATGAGAT"
# Supplementary Fig. 1 (MOESM1 text lines 29-38): bead oligo
# 5'-[photocleavable linker]-PCR priming site-D15-ligation site-3'.
BEAD_PCR_SITE="CAAGCAGAAGACGGCATACGAGAT"
BEAD_LIGATION_END="GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
BLOCKED_SPLINT="CTGTCTCTTATACACATCT"  # 5′→3′; source figure prints this strand 3′→5′
CELL_BARCODE=feature("dropbs_cell","cell_barcode","whitelist",whitelist="Drop-BS bead barcode set")

def bisulfite_unmethylated(seq):
 """Synthetic bead oligo: every C is unmethylated and reads as T after conversion."""
 return seq.replace("C","T")

# The barcode alphabet is A/G/T (Methods; Fig. S1), so conversion leaves it unchanged.
CONVERTED_ARM_RC=revcomp(bisulfite_unmethylated(BEAD_LIGATION_END))
CONVERTED_PCR_SITE_RC=revcomp(bisulfite_unmethylated(BEAD_PCR_SITE))
# The P7 transposon BS primer = Nextera Read 2 arm + the converted bead-site complement.
if P7_TRANSPOSON_BS_PRIMER!=BEAD_LIGATION_END+revcomp(CONVERTED_PCR_SITE_RC):
 raise AssertionError("P7 transposon BS primer does not prime the converted bead PCR site")

def bead_oligo():
 return Construct([seg("bead PCR priming site",BEAD_PCR_SITE,"p7"),
                   seg("15-nt cell barcode (A/G/T)","D"*CELL_LEN,"cbc",placeholder=True,feature=CELL_BARCODE),
                   seg("ligation site",BEAD_LIGATION_END,"me")],name="ChemGenes barcode-bead oligo (lot L142464-1)")

def blocked_complement():
 return Construct([seg("3′-end blocked complement oligo",BLOCKED_SPLINT,"me")],name="3′-SpC3 / 5′-Phos complement oligo")

def p5_transposon_primer():
 return Construct([seg("P5 transposon primer",P5_TRANSPOSON_PRIMER,"me")],name="P5 transposon primer")

def p7_transposon_bs_primer():
 return Construct([seg("Nextera Read 2 arm",BEAD_LIGATION_END,"me"),
                   seg("converted bead-site complement",revcomp(CONVERTED_PCR_SITE_RC),"p7")],name="P7 transposon BS primer")

def random_primer():
 return Construct([seg("S5+ME",P5_TRANSPOSON_PRIMER,"me"),seg("N9","N"*9,length_bp=9)],name="S5–ME–N9 random primer")

def random_copy_scene():
 sc=Scene();sc.strand("copy",[
  seg("source S5–ME primer handle",P5_TRANSPOSON_PRIMER,"me"),
  seg("N9 random-primer coordinate; not an identifier","N"*9,length_bp=9),
  role("copied bisulfite-converted genomic sequence beyond the random primer"),
  seg("converted bead ligation-site complement",CONVERTED_ARM_RC,"me"),
  seg("15-nt cell barcode complement (C/A/T)","H"*CELL_LEN,"cbc",placeholder=True,feature=CELL_BARCODE),
  seg("converted bead PCR-site complement",CONVERTED_PCR_SITE_RC,"p7")],label="actual single-strand random-primed copy")
 return sc


def pre_pcr_scene():
 sc=Scene();sc.strand("prePCR",[*random_copy_scene().strands["copy"].segs,
  seg("P7 transposon-primer copied Read2 arm",revcomp(BEAD_LIGATION_END),"r2")],label="five-cycle pre-PCR product; representative strand")
 sc.note("prePCR","This strand is verified against the first P7 BS extension followed by a compatible P5 copy.")
 return sc


# Source FigS1 explicitly prints N5XX=P5+[i5]+S5 and Ad2.XX=P7+[i7]+S7-AGATGT.
# The names and 3' ends match the Illumina Nextera N5xx i5 primers and the
# Buenrostro et al. (2013) Ad2.x i7 primers, both with 8-base indexes; the
# 8-base windows are inferred from those standard sets.  The article does not
# report which member each library used.
INDEX_LEN = 8
INDEX_NOTE = ("INFERRED 8-base width from the standard Nextera N5xx / Buenrostro et al. (2013) "
              "Ad2.x primer sets named in Supplementary Fig. 1; the member used is not reported")
I5_FEATURE = feature("dropbs_i5","sample_index","unknown")
I7_FEATURE = feature("dropbs_i7","sample_index","unknown")
def index_window(name, feat):
 return seg(name,"N"*INDEX_LEN,"cbc",placeholder=True,inferred=True,feature=feat,note=INDEX_NOTE)
FINAL_LIBRARY=Construct([
 seg("source N5XX P5",il.P5,"p5"),
 index_window("N5XX i5 index",I5_FEATURE),
 *pre_pcr_scene().strands["prePCR"].segs,
 index_window("Ad2.XX i7 index (reverse complement)",I7_FEATURE),
 seg("source Ad2.XX P7 reverse complement",il.P7_RC,"p7")],name="Drop-BS source-primer-derived library")
SEQ_PRIMERS=tuple(sp.NEXTERA[k] for k in ("R1","R2"))
if sp.verify(FINAL_LIBRARY,SEQ_PRIMERS,required_roles=("Read 1","Read 2")):
 raise ValueError("Source Drop-BS primer-derived ends do not support the declared compatible references")
READ_LENGTHS = {"Read 1": 150, "Read 2": 150}
READ_USES = {"Read 1": "include", "Read 2": "extract_then_include"}
CAVEAT="The source-primer-derived endpoint has variable genomic extent. INFERRED: the 8-base i5 and i7 windows follow the standard Nextera N5xx and Buenrostro et al. (2013) Ad2.x primer sets named in Supplementary Fig. 1; the article does not report which index members were used. The first P7 BS extension is checked on the actual random-primed single strand; the Figure S1 indexing footprints are checked on the representative recovered duplex. Failed fusion is not a physical discard. FigS1 supplies a blunt duplex ligation tail, not a bridging splint."
TITLE="Drop-BS — droplet barcoding before bisulfite conversion"
NOTES="01_drop-bs.html"
SOURCE='<a href="https://doi.org/10.1038/s41467-023-40411-w">Zhang et al., <i>Nature Communications</i> (2023)</a>.'
SUMMARY="MNase-fragmented DNA and a photocleavable barcode bead meet in one droplet. Ligation attaches cell identity before a second droplet conversion, and random priming plus indexed PCR completes the library."
FINAL_CAPTION="Nextera-ended Drop-BS library carrying the bead-derived 15-nt cell barcode on the converted genomic molecule."
SEQUENCING_INTRO = (
    "NovaSeq 6000 S4 acquires 150 bases in each mate. Read 2 carries the cell barcode at raw "
    "cycles 25–39. After barcode extraction, the article reports 15-base R1 and 40-base R2 "
    "clipping settings. It aligns the processed R1 reads separately in PBAT mode and uses "
    "default Bismark orientation for R2. The article does not report index-read cycles; the "
    "8-base index windows are inferred from the standard N5xx/Ad2.x primer sets."
)

def bead_ligation_geometry(substrate):
 sc=Scene();sc.strand("released bead oligo",[seg("bead PCR arm",BEAD_PCR_SITE,"p7"),seg("bead cell barcode","D"*CELL_LEN,"cbc",placeholder=True,feature=CELL_BARCODE),seg("ligation-end arm",BEAD_LIGATION_END[:-len(BLOCKED_SPLINT)],"me"),seg("splint-paired terminus",BEAD_LIGATION_END[-len(BLOCKED_SPLINT):],"me")],label="photocleaved bead oligo")
 sc.anneal("blocked complement",[seg("3′-blocked ligation splint",BLOCKED_SPLINT,"me")],to="released bead oligo",pair=("3′-blocked ligation splint","splint-paired terminus"),label="3′-SpC3; 5′-phosphorylated",mod5="P",mod3="SpC3")
 sc.ligation_end("released bead oligo","splint-paired terminus",kind="blunt",owner="adapter",text="source blunt duplex bead tail")
 return AdapterLigationGeometry.known("blunt",substrate,sc,statement="Source FigS1 gives a 19nt complement paired flush with the bead oligo3′end. It forms a blunt duplex tail; it does not span bead and genomic molecules as a ligation splint.")

def repaired_insert_end():
 sc=Scene()
 insert=[seg("prepared insert end","X"*20,placeholder=True)]
 sc.strand("insert DNA",insert,label="MNase fragment after end repair; representative extent")
 sc.anneal("insert DNA complement",complement_segments(insert),to="insert DNA",pair=("prepared insert end'","prepared insert end"),label="computed opposite strand; flush repaired end")
 sc.ligation_end("insert DNA","prepared insert end",kind="blunt",owner="substrate",text="end-repaired genomic fragment")
 return sc

def oligos():
 yield oligo("Barcode-bead oligo (5′ photocleavable linker)",list(bead_oligo()))
 yield oligo("3′-end blocked complement oligo",list(blocked_complement()),mods="/5Phos/",three="/3SpC3/-3′")
 yield oligo("S5–ME–N9 random primer",list(random_primer()))
 yield oligo("P5 transposon pre-PCR primer",list(p5_transposon_primer()))
 yield oligo("P7 transposon BS pre-PCR primer",list(p7_transposon_bs_primer()))
def protocol_graph():
 source="Defining source: https://doi.org/10.1038/s41467-023-40411-w"
 graph=ProtocolGraph("Drop-BS",authority=source)
 nucleus=graph.input("nucleus","single nucleus",MaterialKind.BIOLOGICAL,primary=True)
 mnase=graph.input("mnase","lysis buffer with MNase (Thermo 88216) and Ca2+. Ice, room temperature for 15 min, then 65 °C for 30 min.",MaterialKind.CATALYST)
 fragments=graph.product("mnase_fragments","MNase-fragmented genomic DNA",MaterialKind.MOLECULAR)
 graph.react("mnase_fragmentation","Lyse the nucleus and fragment its DNA in the droplet",
             StepKind.FRAGMENTATION,
             ((nucleus,InputRole.TEMPLATE),(mnase,InputRole.CATALYST)),(fragments,))
 bead=graph.input("barcode_bead","photocleavable barcode-bead oligo",MaterialKind.ADAPTER,state=bead_oligo())
 complement=graph.input("blocked_complement","3′-SpC3-blocked, 5′-phosphorylated 19-nt complement oligo. Anneal at 85 °C for 5 min, then cool slowly.",MaterialKind.OLIGO,state=blocked_complement())
 ready_bead=graph.product("ligation_ready_bead","bead oligo with double-stranded ligation tail",MaterialKind.MOLECULAR)
 graph.react("anneal_complement","Anneal the blocked complement to the bead oligos",
             StepKind.HYBRIDIZATION,((bead,InputRole.TEMPLATE),(complement,InputRole.STRUCTURAL)),(ready_bead,))
 fusion=graph.input("fusion_condition","AC-field droplet fusion (300 Vp-p, 200 kHz)",MaterialKind.CONDITION)
 paired=graph.product("paired_droplet","fragment-and-barcode-bead droplet",MaterialKind.MOLECULAR)
 excluded=graph.product("fusion_loss","unpaired droplet material",MaterialKind.MOLECULAR)
 graph.react("droplet_fusion","Fuse the fragment droplet with a bead/enzyme/ligation-mix droplet",
             StepKind.SAMPLING,
             ((fragments,InputRole.TEMPLATE),(fusion,InputRole.CONDITION)),(paired,excluded),changes_molecule=False)
 graph.mark_terminal(Terminal(excluded.id,Disposition.UNRESOLVED,"Fusion does not establish physical removal of unpaired droplets; exact recovery is unassigned."))
 repair=graph.input("repair_enzymes","End-It enzyme mix (Lucigen) with dNTPs and ATP",MaterialKind.CATALYST)
 repaired=graph.product("repaired_fragments","end-repaired genomic fragments in droplets",
                        MaterialKind.MOLECULAR, state=repaired_insert_end())
 graph.react("end_repair","End-repair the MNase fragments",StepKind.END_REPAIR,
             ((paired,InputRole.TEMPLATE),(repair,InputRole.CATALYST)),(repaired,))
 uv=graph.input("uv_release","365 nm UV, 160 mJ/cm2, 8 min (photocleaves the bead linker)",MaterialKind.CONDITION)
 ligase=graph.input("ligase","Fast-Link DNA ligase (Lucigen), 16 °C overnight",MaterialKind.CATALYST)
 barcoded=graph.product("barcoded_dna","bead-barcode-ligated genomic DNA",MaterialKind.MOLECULAR)
 graph.react("barcode_ligation","Photorelease and ligate the bead barcode",
             StepKind.LIGATION,
             ((repaired,InputRole.TEMPLATE),(ready_bead,InputRole.STRUCTURAL),(uv,InputRole.CONDITION),
              (ligase,InputRole.CATALYST)),(barcoded,),geometry=bead_ligation_geometry(repaired.state))
 recovery_source = source + " Methods, Single-cell DNA barcoding in droplets"
 inactivation_heat = graph.input("ligation_stop_heat", "70 °C for 15 minutes", MaterialKind.CONDITION)
 stopped = graph.product("stopped_ligation_droplets", "Intact droplets after enzyme inactivation",
                         MaterialKind.MOLECULAR)
 graph.react("stop_barcode_ligation", "Heat-inactivate ligase and end-repair enzymes",
             StepKind.THERMAL_TREATMENT,
             ((barcoded, InputRole.TEMPLATE), (inactivation_heat, InputRole.CONDITION)),
             (stopped,), changes_molecule=False, source=recovery_source)
 breaker = graph.input("recovery", "Perfluorooctanol for emulsion breaking", MaterialKind.CONDITION)
 aqueous = graph.product("ligation_aqueous", "Aqueous barcoded-DNA fraction", MaterialKind.MOLECULAR)
 oil = graph.product("ligation_oil_waste", "Separated emulsion oil", MaterialKind.WASTE)
 graph.react("break_ligation_droplets", "Break the droplets and retain the aqueous fraction",
             StepKind.EXTRACTION, ((stopped, InputRole.TEMPLATE), (breaker, InputRole.CONDITION)),
             (aqueous, oil), changes_molecule=False, source=recovery_source)
 graph.discard(oil, "Outside the transferred aqueous fraction.")
 proteinase = graph.input("ligation_proteinase_k", "Proteinase K for the recovered aqueous phase",
                           MaterialKind.CATALYST)
 digested = graph.product("ligation_deproteinized", "Barcoded DNA with protein digestion products",
                          MaterialKind.MOLECULAR)
 graph.react("digest_ligation_protein", "Digest protein in the recovered aqueous phase",
             StepKind.DEPROTEINIZATION,
             ((aqueous, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)),
             (digested,), source=recovery_source)
 purified = digested
 for key, ratio, action, recovery_label in (
     ("ligation_spri_first", "1.4×", "Retain barcoded DNA in the first bead purification",
      "DNA recovered from the first bead purification"),
     ("recover_barcoded", "1×", "Recover the purified barcoded DNA",
      "Barcoded DNA eluted in low-EDTA TE"),
 ):
  selection = graph.input(key + "_beads", ratio + " SPRIselect", MaterialKind.SELECTION)
  kept = graph.product(key + "_kept", recovery_label, MaterialKind.MOLECULAR)
  waste = graph.product(key + "_waste", "Removed SPRIselect fraction", MaterialKind.WASTE)
  graph.react(key, action, StepKind.CLEANUP,
              ((purified, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
              (kept, waste), changes_molecule=False, source=recovery_source)
  graph.discard(waste, "Removed during this bead workup.")
  purified = kept
 recovered = purified
 graph.declare_reviewed_scope((
     "ligation_stop_heat", "stop_barcode_ligation", "break_ligation_droplets",
     "ligation_proteinase_k", "digest_ligation_protein", "ligation_spri_first_beads",
     "ligation_spri_first", "recover_barcoded_beads",
 ), recovery_source)
 bisulfite=graph.input("bisulfite","MethylEdge bisulfite reagent in droplets (95 °C 5 min, 54 °C 1 h) after 95 °C denaturation",MaterialKind.CONDITION)
 converted=graph.product("converted_dna","bisulfite-converted barcoded DNA",MaterialKind.MOLECULAR)
 graph.react("bisulfite_conversion","Bisulfite-convert the barcoded DNA in droplets",
             StepKind.CHEMICAL_CONVERSION,
             ((recovered,InputRole.TEMPLATE),(bisulfite,InputRole.CONDITION)),(converted,))
 conversion_source = "Published Drop-BS Methods, Droplet-based bisulfite conversion"
 methyledge_source = "Promega MethylEdge N1301 protocol card FB0141, column cleanup; exact study revision open"
 breaker = graph.input("bisulfite_emulsion_break", "Study droplet break and aqueous transfer",
                       MaterialKind.CONDITION)
 aqueous = graph.product("bisulfite_aqueous", "Aqueous bisulfite-treated DNA after breaking the droplets",
                         MaterialKind.MOLECULAR)
 oil = graph.product("bisulfite_oil", "Separated emulsion fraction", MaterialKind.WASTE)
 graph.react("break_bisulfite_droplets", "Break the conversion droplets and transfer the aqueous phase",
             StepKind.EXTRACTION, ((converted, InputRole.TEMPLATE), (breaker, InputRole.CONDITION)),
             (aqueous, oil), changes_molecule=False, source=conversion_source)
 graph.discard(oil, "Outside the transferred aqueous fraction.")
 spin = graph.input("bisulfite_column", "MethylEdge spin column and ME Binding/Wash Buffers",
                    MaterialKind.SELECTION)
 bound = graph.product("bisulfite_bound", "Washed bisulfite-treated DNA on the spin column",
                       MaterialKind.MOLECULAR)
 flow = graph.product("bisulfite_flowthrough", "Column flowthrough and initial wash", MaterialKind.WASTE)
 graph.react("bind_converted_dna", "Bind and wash converted DNA on the MethylEdge column",
             StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (spin, InputRole.SELECTION)),
             (bound, flow), changes_molecule=False, source=methyledge_source)
 graph.discard(flow, "Outside the retained column fraction.")
 desulph = graph.input("desulphonation", "ME Desulphonation Buffer", MaterialKind.CONDITION)
 desulphonated = graph.product("desulphonated_dna", "Desulphonated DNA retained on the column",
                               MaterialKind.MOLECULAR)
 graph.react("desulphonate", "Desulphonate the column-bound DNA", StepKind.CHEMICAL_CONVERSION,
             ((bound, InputRole.TEMPLATE), (desulph, InputRole.CONDITION)), (desulphonated,),
             source=methyledge_source)
 wash = graph.input("column_wash_elute", "MethylEdge wash and elution buffers", MaterialKind.CONDITION)
 column_eluate = graph.product("bisulfite_column_eluate", "Eluted desulphonated DNA",
                               MaterialKind.MOLECULAR)
 bs_waste = graph.product("bisulfite_waste", "Removed column wash fractions", MaterialKind.WASTE)
 graph.react("elute_converted_dna", "Wash the column and recover the desulphonated DNA eluate",
             StepKind.CLEANUP, ((desulphonated, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
             (column_eluate, bs_waste), changes_molecule=False, source=methyledge_source)
 graph.discard(bs_waste, "Outside the desulphonated DNA eluate.")
 bs_beads = graph.input("bisulfite_spri_beads", "1.1× SPRIselect. Elute in 11 µl low-EDTA TE.",
                        MaterialKind.SELECTION)
 clean_converted = graph.product("clean_converted_dna", "Recovered bisulfite-treated DNA",
                                 MaterialKind.MOLECULAR)
 bs_bead_waste = graph.product("bisulfite_spri_waste", "Excluded SPRIselect fractions", MaterialKind.WASTE)
 graph.react("recover_bisulfite_spri", "Recover converted DNA for random priming",
             StepKind.CLEANUP, ((column_eluate, InputRole.TEMPLATE), (bs_beads, InputRole.SELECTION)),
             (clean_converted, bs_bead_waste), changes_molecule=False, source=conversion_source)
 graph.discard(bs_bead_waste, "Outside the eluate that feeds random priming.")
 graph.declare_reviewed_scope(("bisulfite_column", "bind_converted_dna", "desulphonation",
                               "desulphonate", "column_wash_elute", "elute_converted_dna"), methyledge_source)
 graph.declare_reviewed_scope(("bisulfite_emulsion_break", "break_bisulfite_droplets",
                               "bisulfite_spri_beads", "recover_bisulfite_spri"), conversion_source)
 rp=graph.input("random_primer","S5–ME–N9 random primer",MaterialKind.OLIGO,state=random_primer())
 klenow=graph.input("klenow","Klenow exo− (Enzymatics), slow ramp 4→37 °C, 37 °C 60 min",MaterialKind.CATALYST)
 original_template=graph.product("original_converted_template","original converted DNA templates after random extension",MaterialKind.MOLECULAR)
 extended=graph.product("extended_dna","random-primer-extended converted DNA",MaterialKind.MOLECULAR)
 graph.react("random_extension","Random-prime converted DNA to install the S5–ME handle",
             StepKind.EXTENSION,
             ((clean_converted,InputRole.TEMPLATE),(rp,InputRole.STRUCTURAL),
              (klenow,InputRole.CATALYST)),(extended,original_template))
 rp_clean=graph.input("rp_cleanup","First 1.1× SPRIselect cleanup",MaterialKind.SELECTION)
 first_recovered=graph.product("random_extension_eluate","Recovered random-extension reaction DNA",
                               MaterialKind.MOLECULAR)
 first_waste=graph.product("random_priming_first_waste","First SPRIselect supernatant and washes",
                            MaterialKind.WASTE)
 graph.react("recover_random_extension","Recover DNA after random extension",StepKind.CLEANUP,
             ((extended,InputRole.TEMPLATE),(original_template,InputRole.TEMPLATE),
              (rp_clean,InputRole.SELECTION)),(first_recovered,first_waste))
 graph.discard(first_waste,"Physical cleanup fractions; recovery by species is unassigned.")
 heat=graph.input("random_copy_heat","95 °C for 1.5 min followed by cooling on ice",
                  MaterialKind.CONDITION)
 random_state = random_copy_scene()
 random_reference = Construct(random_state.strands["copy"].segs,
                              name="Random-primed converted-DNA copy")
 denatured_copy=graph.product("denatured_random_copy","Denatured DNA mixture with random-primed copies",
                              MaterialKind.MOLECULAR,state=random_state,chemical_state=random_reference)
 graph.react("denature_random_copy","Denature the recovered DNA",
             StepKind.THERMAL_TREATMENT,((first_recovered,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),
             (denatured_copy,))
 second_beads=graph.input("second_rp_cleanup","Second 1.1× SPRIselect cleanup",MaterialKind.SELECTION)
 ss_copy=graph.product("single_stranded_copy","Recovered random-primed single strands for preamplification",
                        MaterialKind.MOLECULAR,state=random_state,chemical_state=random_reference)
 rp_waste=graph.product("random_priming_waste","Second SPRIselect supernatant and washes",MaterialKind.WASTE)
 graph.react("denature_cleanup","Recover denatured DNA in low-EDTA TE",StepKind.CLEANUP,
             ((denatured_copy,InputRole.TEMPLATE),(second_beads,InputRole.SELECTION)),(ss_copy,rp_waste))
 graph.discard(rp_waste,"Physical cleanup fractions; recovery by species is unassigned.")
 p5t=graph.input("p5_transposon_primer","P5 transposon primer",MaterialKind.OLIGO,state=p5_transposon_primer())
 p7t=graph.input("p7_transposon_bs_primer","P7 transposon BS primer (primes the converted bead site)",MaterialKind.OLIGO,state=p7_transposon_bs_primer())
 kapa=graph.input("kapa_uracil","KAPA HiFi HotStart Uracil+ ReadyMix with DMSO",MaterialKind.CATALYST)
 extension = PrimerExtension(random_reference,p7t.state,len(CONVERTED_PCR_SITE_RC),
                             "The published P7 BS primer binds the converted bead-site "
                             "complement and adds the Read 2 arm.")
 daughter = extension.product("First P7 BS extension product")
 first_scene = Scene()
 first_scene.strand("copy",list(daughter),label=daughter.name)
 first_copy = graph.product("first_p7_copy",daughter.name,MaterialKind.MOLECULAR,
                           state=first_scene,chemical_state=daughter)
 def carry_pre_pcr(stage, stocks):
  return tuple(graph.product(
   stage + "_" + role, stock.label + " in the same pre-PCR reaction", stock.kind,
   state=stock.state,
  ) for role, stock in zip(("p5", "p7", "kapa"), stocks, strict=True))
 def pre_pcr_ports(stocks):
  return tuple(zip(stocks, (InputRole.STRUCTURAL, InputRole.STRUCTURAL, InputRole.CATALYST)))
 initial_stocks = (p5t, p7t, kapa)
 after_first = carry_pre_pcr("pre_pcr_first", initial_stocks)
 graph.react("pre_pcr_first_copy","Extend the P7 BS primer within pre-PCR",
             StepKind.EXTENSION,((ss_copy,InputRole.TEMPLATE), *pre_pcr_ports(initial_stocks)),
             (first_copy, *after_first), geometry=extension)
 second = PrimerExtension(daughter,p5t.state,len(P5_TRANSPOSON_PRIMER),
                          "The P5 transposon primer can copy the first P7 BS product.")
 second_daughter = second.product("First P5 transposon extension product")
 if second_daughter.top().upper() != Construct(pre_pcr_scene().strands["prePCR"].segs).top().upper():
  raise ValueError("The first two copies do not reproduce the source-derived pre-PCR strand")
 primer_source = "Published Drop-BS Methods, pre-PCR and Supplementary Figure 1"
 paired_product = Scene.duplex(
  list(second_daughter), label="Representative duplex after the first P7 and P5 copies",
  unpaired=tuple(part.name + "'" for part in second_daughter if part.is_role_token()))
 pre_pcr_geometry = PCRGeometry.exact(
  second_daughter, PCRPrimer("P5 transposon primer", p5t.state.top(), len(p5t.state)),
  PCRPrimer("P7 transposon BS primer", p7t.state.top(), len(p7t.state)),
  statement="Both published pre-PCR primers match the representative duplex formed "
  "by the first P7 and P5 copies. This does not resolve other native duplex populations.")
 paired_copy = graph.product("first_p5_copy", second_daughter.name,
                             MaterialKind.MOLECULAR,state=paired_product,
                             chemical_state=second_daughter)
 after_second = carry_pre_pcr("pre_pcr_second", after_first)
 graph.react("pre_pcr_second_copy","Extend the P5 primer on the first P7 copy",
             StepKind.EXTENSION,((first_copy,InputRole.TEMPLATE), *pre_pcr_ports(after_first)),
             (paired_copy, *after_second), geometry=second,source=primer_source)
 pre=graph.product("pre_pcr_product","Pre-PCR product before cleanup",
                   MaterialKind.MOLECULAR,state=paired_copy.state,chemical_state=second_daughter)
 pre_program = graph.input("pre_pcr_program", "Five-cycle pre-PCR programme", MaterialKind.CONDITION,
                           source=primer_source)
 graph.declare_reviewed_scope((pre_program.id,), primer_source)
 graph.react("pre_pcr","Amplify the duplex formed by the first P7 and P5 copies",StepKind.PCR,
             ((paired_copy,InputRole.TEMPLATE), *pre_pcr_ports(after_second),
              (pre_program,InputRole.CONDITION)),(pre,),
             geometry=pre_pcr_geometry,source=primer_source,
             relations=(MolecularRelation.PCR_PRODUCT,))
 pre_beads = graph.input("pre_pcr_spri","Published 1× SPRIselect cleanup",MaterialKind.SELECTION)
 pre_recovered = graph.product("pre_pcr_recovered","Recovered pre-PCR stock for indexing",
                               MaterialKind.MOLECULAR,state=pre.state,chemical_state=pre.chemical_state)
 pre_waste = graph.product("pre_pcr_waste","Removed pre-PCR cleanup fractions",MaterialKind.WASTE)
 graph.react("clean_pre_pcr","Recover and elute the pre-PCR product",StepKind.CLEANUP,
             ((pre,InputRole.TEMPLATE),(pre_beads,InputRole.SELECTION)),
             (pre_recovered,pre_waste),changes_molecule=False,source=primer_source)
 graph.discard(pre_waste,"The Methods carry the recovered eluate into indexing.")
 # Figure S1 shows these 3′ footprints independently of variable index members.
 i5_site = "TCGTCGGCAGCGTC"
 i7_site = "TGTAGAGGCTCGGGTGCTCTG"[::-1]
 i5=graph.input("i5_primer","N5XX i5 index primer (Supplementary Fig. 1)",MaterialKind.OLIGO,
                state=Construct([FINAL_LIBRARY.segments[0], FINAL_LIBRARY.segments[1],
                                 seg("Figure S1 N5XX 3′ footprint", i5_site)]))
 i7=graph.input("i7_primer","Ad2.XX i7 index primer (Supplementary Fig. 1)",MaterialKind.OLIGO,
                state=Construct([seg("source Ad2.XX P7", il.P7),
                                 index_window("Ad2.XX i7 index", I7_FEATURE),
                                 seg("Figure S1 Ad2.XX 3′ footprint", i7_site)]))
 index_geometry = StrandPCRGeometry(
  pre_recovered.state,
  (PCRStrandContact("bottom", i5.id, i5.state, len(i5_site)),
   PCRStrandContact("top", i7.id, i7.state, len(i7_site))),
  "Figure S1 gives both local 3′ footprints on the representative recovered pre-PCR duplex. "
  "The article does not report the index members; contacts on other retained classes are not modelled.",
 )
 kapa2=graph.input("kapa_uracil_index","KAPA HiFi HotStart Uracil+ ReadyMix (KK2801)",MaterialKind.CATALYST)
 index_program=graph.input("index_pcr_program","EvaGreen-monitored indexing PCR: 25 µL 2× ReadyMix, "
                           "1.5 µL each 25 µM primer, 2.5 µL 20× EvaGreen; 98 °C 30 s, three cycles of "
                           "98 °C 10 s, 62 °C 30 s, 72 °C 30 s (for a >200 RFU rise), 72 °C 1 min",
                           MaterialKind.CONDITION,source=primer_source)
 graph.declare_reviewed_scope((index_program.id,),primer_source)
 amplified=graph.product("indexed_library","indexed Drop-BS library before cleanup",MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
 graph.react("library_pcr","Add library indexes with N5XX and Ad2.XX primers",StepKind.PCR,
             ((pre_recovered,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),
              (i7,InputRole.STRUCTURAL),(kapa2,InputRole.CATALYST),(index_program,InputRole.CONDITION)),(amplified,),
             geometry=index_geometry,source=primer_source)
 final_clean=graph.input("final_spri","0.85× SPRIselect",MaterialKind.SELECTION)
 library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 small=graph.product("final_spri_loss","primers and short fragments not retained at 0.85×",MaterialKind.WASTE)
 graph.react("final_cleanup","Purify the indexed library",StepKind.CLEANUP,
             ((amplified,InputRole.TEMPLATE),(final_clean,InputRole.SELECTION)),(library,small),changes_molecule=False)
 graph.discard(small,"left in the 0.85× SPRIselect supernatant")
 graph.annotate(SourceDiscrepancy("random_extension","Copied cell-barcode symbol in Supplementary Fig. 1",
     (SourceClaim("Methods 'Design and preparation of barcode beads' (PMC10400590 text line193) and Fig. S1 label","15-nt barcode of A, T, G bases, drawn D15"),
      SourceClaim("Supplementary Fig. 1 random-priming and pre-PCR strands (MOESM1 text lines84–100)","copy strand drawn V15 (IUPAC A/C/G)")),
     "Use the complement of the stated A/G/T alphabet (C/A/T, IUPAC H) for the copied barcode.",
     "Both symbols are printed in the published supplement; the complement of D is H, not V.",
     "Likely a labelling slip that does not change any printed base; not confirmed by the authors."))
 size_aliquot=graph.product("size_qc_aliquot","Analytical aliquot for TapeStation sizing",MaterialKind.QC)
 quant_aliquot=graph.product("quant_qc_aliquot","Analytical aliquot for KAPA concentration measurement",
                             MaterialKind.MOLECULAR,state=library.state)
 retained=graph.product("retained_library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 graph.react("allocate_library_qc","Allocate separate size and concentration samples from the purified library",
             StepKind.SPLIT,((library,InputRole.TEMPLATE),),(size_aliquot,quant_aliquot,retained),
             changes_molecule=False)
 graph.mark_terminal(Terminal(size_aliquot.id,Disposition.QC,"High Sensitivity D1000 ScreenTape, Agilent 5067-5584."))
 kapa_source = "KAPA KR0405 v11.20 (November 2020), pp. 1–2, kit KK4824."
 kapa_p5, kapa_p7 = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
 premix = graph.input("kapa_primer_premix", "KK4824 Library Quantification Primer Premix",
                      MaterialKind.MOLECULAR, source=kapa_source)
 forward = graph.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                         state=Construct([Segment("KAPA Primer 1", kapa_p5)]), source=kapa_source)
 reverse = graph.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                         state=Construct([Segment("KAPA Primer 2", kapa_p7)]), source=kapa_source)
 graph.react("describe_kapa_premix", "Identify the two oligos in the supplied primer premix",
             StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (forward, reverse),
             changes_molecule=False, source=kapa_source)
 qmix = graph.input("kapa_qpcr_master_mix", "KK4824 Universal SYBR FAST qPCR Master Mix",
                    MaterialKind.CATALYST, source=kapa_source)
 assayed = graph.product("kapa_qpcr_product", "Amplified analytical aliquot",
                         MaterialKind.QC, state=quant_aliquot.state)
 assay_source = "Published Drop-BS Methods, Library quantification and sequencing"
 graph.react("measure_kapa_qpcr", "Amplify the separate library aliquot for KAPA quantification",
             StepKind.PCR, ((quant_aliquot, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                            (reverse, InputRole.STRUCTURAL), (qmix, InputRole.CATALYST)),
             (assayed,), source=assay_source,
             geometry=PCRGeometry.exact(
                 quant_aliquot.state, PCRPrimer("KAPA Primer 1", kapa_p5), PCRPrimer("KAPA Primer 2", kapa_p7),
                 statement="The published KK4824 primer pair binds the terminal P5 and P7 ends. "
                           "The calibration standards are run separately."),
             relations=(MolecularRelation.PCR_PRODUCT,))
 standards = graph.input("kapa_standards", "KK4824 library calibration standards", MaterialKind.MOLECULAR,
                         source=kapa_source)
 standard_curve = graph.product("kapa_standard_curve", "Calibration curve from independent standards",
                                MaterialKind.CONDITION)
 reference_wells = graph.product("kapa_assayed_standards", "Assayed KAPA reference wells", MaterialKind.QC)
 graph.react("calibrate_kapa_qpcr", "Obtain the standard curve from the separate reference wells",
             StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, reference_wells),
             changes_molecule=False, source=kapa_source)
 graph.mark_terminal(Terminal(reference_wells.id, Disposition.QC, "Independent reference wells."))
 measured = graph.product("kapa_measured_sample", "Analytical sample after concentration estimation",
                          MaterialKind.QC)
 graph.react("estimate_library_concentration", "Estimate library concentration against the standard curve",
             StepKind.GENERIC, ((assayed, InputRole.TEMPLATE), (standard_curve, InputRole.CONDITION)),
             (measured,), changes_molecule=False, source=assay_source)
 graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical reactions."))
 graph.declare_reviewed_scope((premix.id, forward.id, reverse.id, qmix.id, "describe_kapa_premix",
                               standards.id, "calibrate_kapa_qpcr"), kapa_source)
 graph.declare_reviewed_scope(("measure_kapa_qpcr", "estimate_library_concentration"), assay_source)
 loading_background=graph.input("loading_background","Source PhiX or other high-complexity libraries",
                                MaterialKind.LIBRARY)
 loaded=graph.product("loaded_library","Mixed NovaSeq S4 sequencing preparation",MaterialKind.LIBRARY,
                      state=FINAL_LIBRARY)
 graph.react("mix_for_loading","Mix the retained Drop-BS library with the reported sequencing background",
             StepKind.POOL,((retained,InputRole.TEMPLATE),(loading_background,InputRole.TEMPLATE)),
             (loaded,),changes_molecule=False)
 graph.declare_reviewed_scope(("allocate_library_qc","retained_library","loading_background",
                               "mix_for_loading","loaded_library"),
                              "Published PMC10400590 Methods line 223, Library quantification and sequencing")
 graph.sequence(loaded,SequencingPlan(
     library=FINAL_LIBRARY,primers=SEQ_PRIMERS,
     acquired_roles=("Read 1", "Read 2"), read_lengths=READ_LENGTHS,
     unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
     limitation="Published Methods report paired 150-base reads on NovaSeq 6000 S4. "
                "GEO GSE204691 identifies Mouse_brain GSM6185943 as a corresponding mouse PFC "
                "library, distinct from the controlled-access human brain raw data. The article does "
                "not report index-read cycles.",
     read_uses=READ_USES))
 graph.declare_reviewed_scope((
     "nucleus","mnase","mnase_fragmentation","barcode_bead","blocked_complement","ligation_ready_bead",
     "anneal_complement","fusion_condition","droplet_fusion","paired_droplet","fusion_loss",
     "repair_enzymes","end_repair","repaired_fragments","uv_release","ligase","barcode_ligation","barcoded_dna",
     "recovery","recover_barcoded","bisulfite",
     "bisulfite_conversion","converted_dna","clean_converted_dna","bisulfite_waste",
     "random_primer","klenow","random_extension","original_converted_template","extended_dna","rp_cleanup","recover_random_extension","random_copy_heat","denature_random_copy","second_rp_cleanup","denature_cleanup","single_stranded_copy",
     "random_priming_waste","p5_transposon_primer","p7_transposon_bs_primer","kapa_uracil","pre_pcr_first_copy","pre_pcr_second_copy","pre_pcr","pre_pcr_product","pre_pcr_spri","clean_pre_pcr",
     "i5_primer","i7_primer","kapa_uracil_index","library_pcr","indexed_library","final_spri","final_cleanup",
     "library","final_spri_loss"),source)
 return graph.require_publishable()
