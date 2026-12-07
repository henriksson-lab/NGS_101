"""Hou2016: protocol-owned cytoplasmic/Tang and nuclear/scRRBS native routes."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene, ligation_product_scene
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from restriction import MSPI
import seqprimers as sp
TITLE="scTrio-seq — genome copy number, methylome and transcriptome"
NOTES="01_sctrio-seq.html"
SOURCE='<a href="https://doi.org/10.1038/cr.2016.23">Hou etal., CellResearch2016</a>, Methods152–166; explicitly cited Guo2013 scRRBS Methods105 and Tang component scope named locally.'
SUMMARY="Soft lysis and centrifugation separate4µl cytoplasm/ERCC RNA from3µl nuclear fraction. Tang-lineage cDNA is size-selected, Covaris-sheared and processed with NEBNextUltraE7370; nuclear/lambda DNA enters native scRRBS and supplies both CNV and methylation reads."
CAVEAT="No canonical TruSeq shell, fixed index width or borrowed cell barcode is supplied. Native NEBNextE7370 oligo/strand assembly and premethylated scRRBS adapters remain unassigned. INFERRED — the nuclear DNA branch shows an Illumina methylated dT adapter contact as a reference. The cited Tang 2010 second PCR uses AUP1 and AUP2 on first-round cDNA. Their sites are checked on the inferred scTrio precursor. The native scTrio reaction settings and end retention remain open. Historical SOLiD adapters are not substituted for E7370."
METHYLATED_ADAPTER_REFERENCE = (
    "https://support.illumina.com/content/dam/illumina-support/documents/documentation/"
    "chemistry_documentation/samplepreps_legacy/WGBS_for_Methylation_Analysis_Guide_15021861_B.pdf#page=2"
)
UP1_HANDLE="ATATGGATCCGGCGCGCCGTCGAC"
UP2_HANDLE="ATATCTCGAGGGCGCGCCGGATCC"
UP1=UP1_HANDLE+"T"*24
UP2=UP2_HANDLE+"T"*24
RNA=Construct([role("nativeNEBNextUltraE7370 end A"),role("cytoplasmic/ERCC cDNA-derived fragment"),role("nativeE7370 end B; index family/member/width unassigned")],name="scTrio transcriptome native endpoint")
DNA=Construct([role("native premethylated adapter-derived end A"),role("nuclear or lambda DNA insert; converted-site PCR readout T/A"),role("native adapter-derived end B; index member/width unassigned")],name="scTrio genome/methylome native endpoint")
RP=DP=()
READ_LENGTHS={"Read 1":100,"Read 2":100}
FINAL_LIBRARIES=(("Transcriptome library",RNA,(),"NativeE7370 endpoint roles; Tang/SOLiD sequencing ends not inherited.","Published HiSeq2000/2500 PE100."),("Genome and methylome library",DNA,(),"One physical scRRBS library supplies CNV and methylation observations.","Published HiSeq2000/2500 PE100; index acquisition unassigned."))
SHOW_READ_CONTENT=False
READ_USES = dict.fromkeys(READ_LENGTHS, "include")
READ_SPECS = {
    name: (
        *(sp.read_spec(role, length, content, READ_USES[role])
          for role, length in READ_LENGTHS.items()),
        sp.read_spec("Index 1 (i7)", "unassigned", "Native acquisition and width unassigned", "undetermined"),
        sp.read_spec("Index 2 (i5)", "unassigned", "Native acquisition and width unassigned", "undetermined"),
    )
    for name, content in (
        ("Transcriptome library", "RNA-derived cDNA"),
        ("Genome and methylome library", "Matched mate from the single nuclear DNA library"),
    )
}
READ_SPECS_NOTE = {
    "Transcriptome library": "RNA processing removes low-quality ends, adapters and "
                             "amplification primers before alignment.",
    "Genome and methylome library": "RRBS processing removes low-quality ends and adapters "
                                    "before alignment. The same library provides methylation "
                                    "calls and copy-number coverage. Simulated paired RRBS "
                                    "reads serve the coverage analysis only.",
}

def _rna_e7370_reference():
    """Trace founding copies for the E7335 oligo option in the E7370 v4.0 manual."""
    template = Construct((
        Segment("USER-opened universal-side arm", il.NEBNEXT_ARM_READ1, "r1", inferred=True),
        Segment("Selected sheared RNA-derived cDNA", "N" * 24, placeholder=True),
        Segment("Insert-derived dA", "A", inferred=True),
        Segment("USER-opened indexed-side arm", il.NEBNEXT_ARM_READ2, "r2", inferred=True),
    ), name="Selected denatured reference strand after USER")
    index = Construct((
        Segment("P7 arm", il.P7, "r2", inferred=True),
        Segment("E7335 reference index window", "NNNNNN", "cbc", placeholder=True, inferred=True,
                feature=feature("sctrio_e7335_reference_index", "sample_index", "unknown")),
        Segment("E7335 index-primer recognition arm", il.TRUSEQ_READ2, "r2", inferred=True,
                note="E7335 Set 1 primer table: terminal phosphorothioate bond"),
    ), name="E7335 indexed primer family")
    first = PrimerExtension(
        template, index, 1 + len(il.NEBNEXT_ARM_READ2),
        statement="The indexed primer's 3′ end spans the insert-derived dA and opened adapter arm.",
    )
    universal = Construct([
        Segment("E7335 universal primer", il.NEBNEXT_UNIVERSAL_PRIMER, "r1", inferred=True,
                note="E7335 Set 1 primer table: terminal phosphorothioate bond"),
    ], name="E7335 universal primer")
    second = PrimerExtension(
        first.product("Reference indexed first copy"), universal, len(il.NEBNEXT_ARM_READ1),
        statement="The universal primer binds the copied USER-opened universal region.",
    )
    return first, second


def populations(*labels):
 sc=Scene()
 for n,label in enumerate(labels):sc.strand(str(n),[role(label)],label=label)
 return sc

def rt_state(tailed=False,second=False,amine=False):
 sc=Scene()
 for name in ("cytoplasmic RNA","ERCC RNA"):
  sc.strand(name,[role(name)],label="independent RNA template; recovery/degradation unassigned")
  parts=[Segment("UP1",UP1),role("first-strand copy of "+name)]
  if tailed:parts.append(role("variable3′poly(dA) tail"))
  sc.strand(name+" first",parts,label="first-copy strand",mod5="amine" if amine else "")
  if second:sc.strand(name+" second",[Segment("UP2",UP2),role("UP2-initiated opposite copy; terminal extent unassigned")],label="separate complementary-copy role",mod5="amine" if amine else "")
 return sc

def representative_up_copies():
 first = Construct([
     Segment("UP1", UP1, inferred=True),
     Segment("cytoplasmic cDNA", "X"*20, placeholder=True),
     Segment("selected dA tract", "A"*24, inferred=True),
 ], name="Representative dA-tailed first strand")
 up2 = Construct([Segment("UP2 handle", UP2_HANDLE), Segment("UP2 oligo(dT)", "T"*24)])
 up1 = Construct([Segment("UP1", UP1)])
 second = PrimerExtension(first, up2, 24,
                          "UP2 anneals to a selected TdT-tail window; the native tail length is unknown.")
 third = PrimerExtension(second.product(), up1, len(UP1),
                         "UP1 anneals to the complement copied from the original UP1 handle and dT tract.")
 duplex = third.product("Representative UP1/UP2 cDNA duplex")
 geometry = PCRGeometry.exact(
     duplex, PCRPrimer("UP1", UP1), PCRPrimer("UP2", UP2),
     statement="Both full component primers face inward on the derived reference duplex.")
 return second, third, geometry



def oligo_state(name,seq,amine=False):
 sc=Scene();sc.strand(name,[Segment(name,seq)],mod5="NH2" if amine else "",label=name);return sc

def dna_population(stage,converted=False,carrier=False,*,strand_label="physical converted strand; U before PCR"):
 sc=Scene()
 for name in ("nuclear genomic DNA","unmethylated lambda spike-in"):
  if stage.startswith("PCR"):
   copied = Segment(name + " copied interval", "XXXX", placeholder=True)
   sc.strand(name + " PCR product", [copied], label=stage)
   complement = Segment(name + " complementary copy", "xxxx", placeholder=True)
   sc.anneal(name + " PCR complement", [complement], to=name + " PCR product",
             pair=(complement.name, copied.name))
   sc.strand(name+" carried originals",[role("carried converted U-bearing original "+name+"; native survival/recovery unassigned")],label="original templates are not assumed chemically erased by PCR")
  else:
   for n in range(2 if converted else 1):
    sc.strand(name+str(n),[role(name+": "+stage)],label=strand_label if converted else name)
 if carrier:sc.strand("tRNA",[role("10ng tRNA carrier; source added during conversion-column recovery")],label="independent RNA carrier; later fate unassigned")
 return sc

def restriction_state():
 rows=[]
 for name in ("nuclear DNA","lambda DNA"):
  core=[role(name+" paired MspI fragment body")]
  sc=Scene();sc.strand("top",[Segment("5′CG overhang","CG"),*core],label=name,mod5="p")
  sc.anneal("bottom",[Segment("opposite5′CG overhang","CG"),*complement_segments(core)],"top",pair=(core[0].name+"'",core[0].name),label=name,mod5="p",unpaired=(core[0].name+"'",))
  rows.extend(sc.rows())
 return rows

def _filled_mspi_fragment(name):
    return (
        Segment("left filled MspI site", MSPI.site[MSPI.top_cut:]),
        Segment(name + " fragment interior", "XXXX", placeholder=True),
        Segment("right filled MspI site", MSPI.site[:MSPI.bottom_cut]),
    )


def prepared_scenes():
    scenes = []
    fragments = (("nuclear DNA", _filled_mspi_fragment("nuclear DNA")),
                 ("lambda DNA", (Segment("lambda DNA fragment body", "XXXX", placeholder=True),)))
    for name, body in fragments:
        prepared = EndPreparedDuplex(Construct(body, name=name),
                                     five_prime_phosphate=True, three_prime_overhang="A")
        scenes.append(dA_tailed_scene(prepared, label=name + " with opposed 3′ dA ends"))
    return tuple(scenes)


def _methylated_ligation_reference():
    body = _filled_mspi_fragment("representative nuclear DNA")
    adapter_stem = Segment("methylated adapter paired region", "XXXX", placeholder=True)
    dt = Segment("candidate adapter 3′ dT", "T", inferred=True)
    ready = Scene()
    ready.strand("nuclear DNA", (*body, Segment("genomic 3′ dA", "A")))
    ready.anneal("reference methylated adapter", (adapter_stem, dt), to="nuclear DNA",
                 pair=(dt.name, "genomic 3′ dA"))
    ready.ligation_end("nuclear DNA", "genomic 3′ dA", kind="cohesive", polarity="3-prime", owner="substrate")
    ready.ligation_end("reference methylated adapter", dt.name, kind="cohesive", polarity="3-prime")

    product = Construct((
        Segment("left reference adapter stem", "XXXX", placeholder=True),
        dt, *body,
        Segment("genomic 3′ dA", "A"),
        Segment("right reference adapter stem", "XXXX", placeholder=True),
    ))
    joined = ligation_product_scene(product, body[0].name, "genomic 3′ dA",
                                    label="Conditional sealed dA/dT junctions")
    return ready, joined


def cleanup(g,key,template,label):
 select=g.input(key+"_selection",label,MaterialKind.SELECTION)
 kept=g.product(key+"_retained","physically recovered "+template.label,MaterialKind.MOLECULAR,state=template.state)
 waste=g.product(key+"_waste","removed physical fraction; molecular composition unassigned",MaterialKind.WASTE)
 g.react(key,label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(select,InputRole.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,"Physical non-retained fraction; species-specific recovery not inferred.")
 return kept

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cell=g.input("cell","one intact cell",MaterialKind.BIOLOGICAL,state=populations("RNA","nuclear genomic DNA"),primary=True)
 lysis=g.input("soft_lysis","7µl soft buffer;4°C30min, vortex1min,1000g5min",MaterialKind.CONDITION)
 cyto=g.product("cytoplasm","upper4µl cytoplasm transferred to RT tube",MaterialKind.MOLECULAR,state=populations("cytoplasmic poly(A) RNA"))
 nuc=g.product("nucleus","remaining3µl containing intact nucleus",MaterialKind.BIOLOGICAL,state=populations("nuclear genomic DNA"))
 g.react("separate","Soft-lyse, centrifuge and transfer upper cytoplasm",StepKind.SPLIT,((cell,InputRole.TEMPLATE),(lysis,InputRole.CONDITION)),(cyto,nuc),changes_molecule=False)
 ercc=g.input("ercc","ERCC spike-in RNA in RT tube",MaterialKind.MOLECULAR)
 p1=g.input("up1","Tang2009 UP1 component reference",MaterialKind.OLIGO,state=oligo_state("UP1",UP1))
 rt=g.input("rt","Tang-lineage RT; selected enzyme unassigned",MaterialKind.CATALYST)
 first=g.product("first","UP1-primed ss-cDNA/RNA mixture",MaterialKind.MOLECULAR,state=rt_state())
 g.react("rt_copy","Reverse-transcribe cytoplasmic RNA and ERCC",StepKind.REVERSE_TRANSCRIPTION,((cyto,InputRole.TEMPLATE),(ercc,InputRole.SPIKE_IN),(p1,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(first,))
 exo=g.input("exo","inherited Tang ExonucleaseI",MaterialKind.CATALYST)
 dig=g.product("digested","ExoI-treated RT mixture",MaterialKind.MOLECULAR,state=first.state)
 debris=g.product("primer_hydrolysate","UP1 digestion products; physical removal unassigned",MaterialKind.MOLECULAR)
 g.react("digest_up1","Digest unused UP1",StepKind.DIGESTION,((first,InputRole.TEMPLATE),(exo,InputRole.CATALYST)),(dig,debris))
 g.mark_terminal(Terminal(debris.id,Disposition.UNRESOLVED,"Chemical hydrolysis is not physical removal; later column/gel recovery unassigned."))
 tdt=g.input("tdt","inherited Tang TdT+dATP",MaterialKind.CATALYST)
 tailed=g.product("tailed","variable3′dA-tailed ss-cDNA mixture",MaterialKind.MOLECULAR,state=rt_state(tailed=True))
 g.react("tail","Poly(dA)-tail first copies",StepKind.TAILING,((dig,InputRole.TEMPLATE),(tdt,InputRole.CATALYST)),(tailed,))
 p2=g.input("up2","Tang2009 UP2 component reference",MaterialKind.OLIGO,state=oligo_state("UP2",UP2))
 copying=g.input("copy_polymerase","inherited Tang second-strand polymerase; identity unassigned",MaterialKind.CATALYST)
 copies=g.product("copies","UP2-initiated complementary copies",MaterialKind.MOLECULAR,state=rt_state(tailed=True,second=True))
 g.react("second_copy","Copy tailed first strand with UP2",StepKind.EXTENSION,((tailed,InputRole.TEMPLATE),(p2,InputRole.STRUCTURAL),(copying,InputRole.CATALYST)),(copies,))
 second, third, geometry = representative_up_copies()
 g.annotate(DetailView(tailed.id,"INFERRED — UP2 first landing",second.statement,state=second.rows()))
 g.annotate(DetailView(copies.id,"INFERRED — UP1 landing on the UP2-initiated copy",
                       third.statement,state=third.rows()))
 g.annotate(DetailView(copies.id,"INFERRED — opposing UP1 and UP2 sites",
                       geometry.statement,state=geometry.rows()))
 pol=g.input("cdna_polymerase","Tang cDNA PCR polymerase; selected identity unassigned",MaterialKind.CATALYST)
 amp_scene = Scene.duplex(list(geometry.template), label="INFERRED representative amplified cDNA")
 amp_scene.strand("co-carried", [role("other cytoplasmic and ERCC species; recovery unassigned")])
 amp=g.product("cdna_amplified","UP1/UP2 amplified cDNA population",MaterialKind.MOLECULAR,state=amp_scene)
 g.react("cdna_pcr","Amplify copied cDNA with UP1/UP2",StepKind.PCR,((copies,InputRole.TEMPLATE),(p1,InputRole.STRUCTURAL),(p2,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amp,),geometry=geometry)
 a1=g.input("aup1","Tang2009 NH2-UP1 reference; applicability inherited not newly resolved",MaterialKind.OLIGO,state=oligo_state("NH2-UP1",UP1,True))
 a2=g.input("aup2","Tang2009 NH2-UP2 reference",MaterialKind.OLIGO,state=oligo_state("NH2-UP2",UP2,True))
 blocked=g.product("blocked","amine-primer-derived cDNA reference population",MaterialKind.MOLECULAR,state=rt_state(tailed=True,second=True,amine=True))
 retained_unmodified=g.product("unmodified_cdna_precursors","unmodified UP1/UP2 precursors co-carried through amine-primer PCR",MaterialKind.MOLECULAR,state=amp.state)
 amine_geometry = PCRGeometry.exact(
     geometry.template, PCRPrimer("NH2-UP1", UP1), PCRPrimer("NH2-UP2", UP2),
     statement="Tang 2010 step 36 adds AUP1 and AUP2 to first-round PCR products. "
               "The Tang 2009 orders retain the UP1 and UP2 bodies with 5′ amines. "
               "Both contacts are checked on the duplex carried from the first PCR."
 )
 g.react("amine_pcr","INFERRED — inherited Tang amine-primer amplification",
         StepKind.PCR, ((amp,InputRole.TEMPLATE),(a1,InputRole.STRUCTURAL),
                        (a2,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),
         (blocked,retained_unmodified), geometry=amine_geometry)
 g.mark_terminal(Terminal(retained_unmodified.id,Disposition.UNRESOLVED,"Amine-primer PCR creates modified copies without chemically replacing all unmodified originals. Their recovery through the column/gel/native-kit route is unassigned; no physical isolation is implied."))
 rna_qc_source = "PMC4783472 Sample quality control and library construction for sequencing"
 rna_qc = g.product("rna_pre_library_qc", "Single-cell cDNA aliquot for GAPDH and ACTB qPCR",
                    MaterialKind.QC, state=blocked.state, inferred=True)
 rna_retained = g.product("rna_pre_library_retained", "Single-cell cDNA retained for purification",
                          MaterialKind.MOLECULAR, state=blocked.state, inferred=True)
 g.react("allocate_rna_pre_library_qc", "Reserve a sample for housekeeping-gene qPCR",
         StepKind.SPLIT, ((blocked, InputRole.TEMPLATE),), (rna_qc, rna_retained),
         changes_molecule=False, source=rna_qc_source)
 genes = g.input("rna_housekeeping_assay", "GAPDH and ACTB qPCR",
                 MaterialKind.CONDITION, source=rna_qc_source)
 rna_measurement = g.product("rna_pre_library_measurement", "Housekeeping-gene qPCR measurement",
                           MaterialKind.QC)
 g.react("measure_rna_pre_library_qc", "Quantify the analytical cDNA sample by housekeeping-gene qPCR",
         StepKind.GENERIC, ((rna_qc, InputRole.TEMPLATE), (genes, InputRole.CONDITION)),
         (rna_measurement,), changes_molecule=False, source=rna_qc_source)
 g.mark_terminal(Terminal(rna_measurement.id, Disposition.QC,
                         "RNA acceptance threshold and aliquot size are unassigned."))
 g.declare_reviewed_scope(("allocate_rna_pre_library_qc", genes.id, "measure_rna_pre_library_qc"),
                          rna_qc_source)
 selected=cleanup(g,"cdna_column",rna_retained,"DNA Clean&Concentrator5 column")
 selected=cleanup(g,"cdna_gel",selected,"2%agarose500–3000bp selection;VisClean recovery; source removes amplification primers")
 shear=g.input("covaris","CovarisS2 fragmentation to150–250bp",MaterialKind.CONDITION)
 frag=g.product("rna_fragments","150–250bp cDNA fragments; terminal amine classes unassigned",MaterialKind.MOLECULAR,state=populations("fragmented cytoplasmic cDNA","fragmented ERCC cDNA","residual RNA/native amine-terminal fragments; class recovery unassigned"))
 g.react("shear","Shear selected cDNA",StepKind.FRAGMENTATION,((selected,InputRole.TEMPLATE),(shear,InputRole.CONDITION)),(frag,))
 end_source = "NEB E7370 v4.0, June 2016, §1.1 and End Prep Enzyme Mix description"
 end_enzyme = g.input("rna_end_prep_enzyme", "Reference E7370 End Prep Enzyme Mix", MaterialKind.CATALYST,
                      inferred=True, source=end_source)
 end_buffer = g.input("rna_end_prep_buffer", "Reference E7370 End Repair Reaction Buffer", MaterialKind.CONDITION,
                      inferred=True, source=end_source)
 reference_duplex = EndPreparedDuplex(
     Construct([Segment("cDNA fragment interior", "NNNNNNNN", placeholder=True)]),
     five_prime_phosphate=True, three_prime_overhang="A")
 prepared = g.product("rna_prepared_ends", "Representative E7370-prepared cDNA ends",
                      MaterialKind.MOLECULAR,
                      state=dA_tailed_scene(reference_duplex, label="INFERRED cDNA ends"),
                      inferred=True)
 g.react("rna_end_prep", "INFERRED later E7370 guide — repair, phosphorylate and dA-tail fragments",
         StepKind.END_REPAIR,
         ((frag, InputRole.TEMPLATE), (end_enzyme, InputRole.CATALYST), (end_buffer, InputRole.CONDITION)),
         (prepared,), source=end_source)
 g.declare_reviewed_scope((end_enzyme.id, end_buffer.id, "rna_end_prep"), end_source)
 ligation_source = "NEB E7370 v4.0, June 2016, §1.2"
 kit = g.input("e7370", "Reference E7370 Blunt/TA Ligase Master Mix", MaterialKind.CATALYST,
               inferred=True, source=ligation_source)
 enhancer = g.input("rna_ligation_enhancer", "Reference E7370 Ligation Enhancer",
                    MaterialKind.CONDITION, inferred=True, source=ligation_source)
 rna_adapter_view = Scene()
 rna_adapter_view.strand("RNA-library adapter stock", [role("Study-selected adapter ends and order unassigned")])
 rna_adapter = g.input("rna_adapter_stock", "Separately supplied library adapter; historical stock unassigned",
                       MaterialKind.ADAPTER, state=rna_adapter_view, source=ligation_source)
 joined_state = Scene.duplex(
     reference_duplex.insert.segments,
     label="INFERRED — retained cDNA interior in the adapter ligation mixture",
 )
 joined_state.note("top", "The separately supplied adapter and its sealed junctions remain "
                          "outside this selected duplex interval.")
 joined=g.product("rna_joined","Candidate E7370 adapter-joined cDNA before bead workup",
                  MaterialKind.MOLECULAR,state=joined_state,inferred=True)
 g.react("e7370_prepare", "INFERRED — ligate adapters to E7370-prepared cDNA", StepKind.LIGATION,
         ((prepared, InputRole.TEMPLATE), (rna_adapter, InputRole.STRUCTURAL),
          (kit, InputRole.CATALYST), (enhancer, InputRole.CONDITION)), (joined,),
         geometry=AdapterLigationGeometry.unavailable(
             "The reference guide uses a separately ordered adapter. The study-selected adapter, "
             "sealed junctions and subsequent adapter-specific processing remain open.",
             prepared.state, rna_adapter.state),
         source=ligation_source)
 g.annotate(DetailView("e7370_prepare", "INFERRED — adapter-specific workup boundary",
                       "The reference guide opens its NEBNext hairpin with USER before bead cleanup. "
                       "The study does not identify the adapter or establish that opening reaction.",
                       state=joined.state))
 g.declare_reviewed_scope(("e7370_prepare", kit.id, enhancer.id, rna_adapter.id), ligation_source)
 workup_source="NEB E7370 v4.0, June 2016, §1.3A–B"
 beads=g.input("rna_adapter_cleanup_beads","Reference AMPure XP for post-ligation cleanup",MaterialKind.SELECTION,
               inferred=True,source=workup_source)
 native=g.product("rna_native","Candidate adapter-bearing eluate for the library PCR",
                   MaterialKind.MOLECULAR,state=joined.state,inferred=True)
 removed=g.product("rna_adapter_cleanup_waste","Removed workup fractions",MaterialKind.WASTE,inferred=True)
 g.react("rna_adapter_cleanup","INFERRED — recover adapter-bearing cDNA for indexing PCR",
         StepKind.CLEANUP,((joined,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(native,removed),
         changes_molecule=False,source=workup_source)
 g.discard(removed,"Reference cleanup removes physical fractions; composition and chosen size-selection route remain open.")
 g.declare_reviewed_scope((beads.id,"rna_adapter_cleanup"),workup_source)
 rf=g.input("rna_forward","nativeE7370 PCR primerA",MaterialKind.OLIGO)
 rr=g.input("rna_reverse","nativeE7370 PCR primerB",MaterialKind.OLIGO)
 rp=g.input("rna_polymerase","nativeE7370 PCR polymerase",MaterialKind.CATALYST)
 rna=g.product("rna_library",RNA.name,MaterialKind.LIBRARY,state=RNA)
 g.react("rna_index_pcr","Amplify source barcoded cDNA library",StepKind.PCR,((native,InputRole.TEMPLATE),(rf,InputRole.STRUCTURAL),(rr,InputRole.STRUCTURAL),(rp,InputRole.CATALYST)),(rna,),geometry=PCRGeometry.unavailable(native.state,reason="Actual nativeE7370 prepared input; exact kit primer/junction assembly unassigned."))
 first_reference, second_reference = _rna_e7370_reference()
 g.annotate(DetailView(
     "rna_index_pcr", "INFERRED — indexed primer contact on a USER-opened E7370 reference",
     "NEB E7370 v4.0 recommends the E7335 oligo set as one option. In this example, the "
     "indexed primer contacts the insert-derived dA and opened adapter arm. The guide "
     "postdates the study, so the historical oligo set, USER procedure and index remain unassigned.",
     state=first_reference,
 ))
 g.annotate(DetailView(
     "rna_index_pcr", "INFERRED — universal primer copies the first extension",
     "The universal primer binds the copied universal region of the computed first extension. "
     "The example applies to RNA-derived cDNA and leaves the scRRBS library chemistry separate.",
     state=second_reference,
 ))
 protease=g.input("protease","protease nuclear release",MaterialKind.CATALYST)
 lam=g.input("lambda","60fg unmethylated lambda DNA",MaterialKind.MOLECULAR)
 naked=g.product("naked","released nuclear DNA and independent lambda DNA",MaterialKind.MOLECULAR,state=dna_population("released DNA"))
 g.react("release_dna","Release nuclear DNA and add lambda control",StepKind.DEPROTEINIZATION,((nuc,InputRole.TEMPLATE),(lam,InputRole.SPIKE_IN),(protease,InputRole.CATALYST)),(naked,))
 mspi=g.input("mspi","inherited scRRBS9U MspI,37°C3h",MaterialKind.CATALYST)
 restriction=g.product("restriction","MspI fragments with opposed5′CG ends",MaterialKind.MOLECULAR,state=restriction_state())
 g.react("digest_mspi","Digest nuclear/lambda DNA with MspI",StepKind.DIGESTION,((naked,InputRole.TEMPLATE),(mspi,InputRole.CATALYST)),(restriction,))
 endprep_source = ("Hou et al. (2016), Single-cell segregation and library construction; "
                   "Guo et al. (2013), PMC3847781, Methods, single-cell RRBS")
 klenow = g.input("klenow", "Klenow fragment (exo−)", MaterialKind.CATALYST,
                  source=endprep_source)
 substrates = g.input("endprep_dntps", "dATP, dGTP and dCTP from the cited scRRBS end-prep reaction",
                      MaterialKind.MOLECULAR, source=endprep_source)
 prepared = prepared_scenes()
 prep=g.product("dna_prepared","filled and3′dA-tailed fragments",MaterialKind.MOLECULAR,
                state=tuple(row for scene in prepared for row in scene.rows()))
 g.react("endprep", "Fill recessed ends and add 3′ dA with the cited Klenow reaction",
         StepKind.END_REPAIR, ((restriction, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                               (substrates, InputRole.STRUCTURAL)), (prep,), source=endprep_source)
 g.declare_reviewed_scope(("endprep_dntps",), endprep_source)
 adapter_view = Scene()
 adapter_view.strand("adapter stock", [role("premethylated indexed Illumina adapters")],
                     label="Stock strands, ligating ends and index member unassigned")
 adapter=g.input("dna_adapter","standard premethylated indexed Illumina adapters; native strands/member unassigned",
                 MaterialKind.ADAPTER,state=adapter_view)
 ligase=g.input("ligase","30U concentratedT4DNA ligase",MaterialKind.CATALYST)
 ligated_view = Scene()
 for name, precursor in zip(("nuclear DNA", "lambda DNA"), prepared, strict=True):
  top = precursor.strands["top"].segs
  core = top[:-1]
  left = role(name + " left premethylated adapter", inferred=True)
  right = role(name + " right premethylated adapter", inferred=True)
  ligated_view.strand(name, [left, *top, right],
                      label="INFERRED — representative adapter-bearing " + name)
  core_complement = complement_segments(core)
  ligated_view.anneal(name + " complement", core_complement, to=name,
                       pair=(core_complement[-1].name, core[0].name),
                       label="Retained duplex interval")
  ligated_view.note(name, "The retained genomic strand includes its original dA. "
                     "Adapter termini and exact junctions remain unassigned.")
 ligated=g.product("ligated","adapter-ligated nuclear/lambda DNA",MaterialKind.MOLECULAR,
                   state=ligated_view, inferred=True)
 g.react("ligate","Ligate source premethylated indexed adapters",StepKind.LIGATION,((prep,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(ligated,),geometry=AdapterLigationGeometry.unavailable(
     "Guo et al. report dA-tailed MspI fragments and premethylated indexed Illumina adapters. "
     "The vendor's methylated dT adapter demonstrates a compatible contact. The study's exact "
     "stock, terminal strand orders and occupied junctions remain unassigned.", *prepared, adapter.state),
     source=SOURCE + f' <a href="{METHYLATED_ADAPTER_REFERENCE}">Illumina WGBS Rev. B contact reference</a>.')
 ready_ref, joined_ref = _methylated_ligation_reference()
 g.annotate(DetailView("ligate", "INFERRED — Illumina methylated adapter contact",
     "Illumina WGBS guide 15021861 Rev. B, p. 2, describes single-base T compatibility with "
     "dA-tailed DNA. The retained MspI sites are derived from the scRRBS digest and fill-in.",
     state=ready_ref))
 g.annotate(DetailView("ligate", "INFERRED — local sealed dA/dT junctions",
     "Conditional reference for this contact. The complete historical scRRBS adapter "
     "and selected index remain unassigned.",
     state=joined_ref))
 bs=g.input("bisulfite","MethyCode:98°C10min then64°C2.5h",MaterialKind.CONDITION)
 converted=g.product("converted","Single-stranded DNA before column desulfonation",
                     MaterialKind.MOLECULAR,state=dna_population(
                         "Bisulfite-treated bases including sulfonated uracil",
                         converted=True,strand_label="Bisulfite-treated strand before desulfonation"))
 g.react("convert","Bisulfite-convert adapter-ligated DNA",StepKind.CHEMICAL_CONVERSION,
         ((ligated,InputRole.TEMPLATE),(bs,InputRole.CONDITION)),(converted,))
 column=g.input("bs_column","Zymo-Spin column with desulfonation conditions",MaterialKind.CONDITION)
 desulfonated=g.product("desulfonated","Desulfonated single-stranded DNA on the recovery column",
                        MaterialKind.MOLECULAR,state=dna_population(
                            "Converted U-bearing strands on the recovery column",converted=True))
 g.react("desulfonate_conversion","Desulfonate the converted DNA on the column",StepKind.CHEMICAL_CONVERSION,
         ((converted,InputRole.TEMPLATE),(column,InputRole.CONDITION)),(desulfonated,))
 trna=g.input("trna","10 ng tRNA carrier for conversion-column recovery",MaterialKind.MOLECULAR)
 elution=g.input("bs_elution","30 µL elution buffer",MaterialKind.SELECTION)
 recovered=g.product("recovered","Column eluate containing converted DNA; carrier recovery unassigned",
                     MaterialKind.MOLECULAR,state=dna_population(
                         "Converted U-bearing originals",converted=True,carrier=True))
 waste=g.product("conversion_waste","Removed column fractions",MaterialKind.WASTE)
 g.react("recover_conversion","Recover converted DNA from the column with tRNA carrier",StepKind.CLEANUP,
         ((desulfonated,InputRole.TEMPLATE),(trna,InputRole.SPIKE_IN),(elution,InputRole.SELECTION)),
         (recovered,waste),changes_molecule=False)
 g.discard(waste,"Column fractions removed during recovery; individual DNA and carrier recovery unassigned.")
 current=recovered
 programs = (
  ("dna_round1", 25, "PfuTurbo Cx uracil-tolerant polymerase",
   "95 °C for 2 min; 25 cycles of 95 °C for 20 s, 60 °C for 30 s and 72 °C for 1 min"),
  ("dna_round2", 22, "Phusion High-Fidelity polymerase",
   "98 °C for 2 min; 22 cycles of 98 °C for 10 s, 60 °C for 30 s and 72 °C for 1 min"),
 )
 for key,cycles,enzyme,thermal in programs:
  f=g.input(key+"_forward","native scRRBS forward primer; sequence unassigned",MaterialKind.OLIGO)
  r=g.input(key+"_reverse","native scRRBS reverse primer; relation between rounds unassigned",MaterialKind.OLIGO)
  enzyme_port=g.input(key+"_polymerase",enzyme,MaterialKind.CATALYST)
  program_scope = "Guo et al. scRRBS, PMC3847781 Methods line 105; DNA-branch reference"
  program = g.input(key+"_program", thermal + "; 50 µL reaction",
                    MaterialKind.CONDITION, source=program_scope)
  g.declare_reviewed_scope((program.id,), program_scope)
  product_state = dna_population("PCR-copied DNA; converted-site A/T", carrier=True)
  product_state.strand(
   "possible converted parents",
   [role("original physical U-bearing nuclear and lambda strands; transfer unassigned")],
   label="Co-carried original templates if retained through the reaction workup",
  )
  product=g.product(key,"amplified nuclear/lambda DNA; copied U yields A/T",MaterialKind.MOLECULAR,state=product_state)
  g.react(key+"_pcr",str(cycles)+"-cycle "+enzyme+" amplification",StepKind.PCR,((current,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(enzyme_port,InputRole.CATALYST),(program,InputRole.CONDITION)),(product,),geometry=PCRGeometry.unavailable(current.state,reason="The preceding mixture can include converted U-bearing parents and PCR-derived A/T copies. The source does not assign which carry into the next PCR or specify the primers' occupied sites."))
  current=product
 page=g.input("page","12%nativeTBE PAGE200–500bp",MaterialKind.SELECTION)
 dna=g.product("dna_library",DNA.name,MaterialKind.LIBRARY,state=DNA)
 rejected=g.product("page_waste","nonrecovered PAGE size fraction",MaterialKind.WASTE)
 g.react("size_select","Retain200–500bp DNA library after twoPCRrounds",StepKind.SELECTION,((current,InputRole.TEMPLATE),(page,InputRole.SELECTION)),(dna,rejected))
 g.discard(rejected,"Physically nonrecovered PAGE size fraction; tRNA/other species class recovery unassigned.")
 qc_source = "Hou et al. (2016), Sample quality control and library construction for sequencing"
 qc=g.product("dna_qc_sample", "Aliquot for qPCR of the two genomic loci", MaterialKind.QC)
 retained=g.product("dna_retained_for_qc","Size-selected DNA library stock pending QC",
                    MaterialKind.LIBRARY,state=DNA)
 g.react("allocate_dna_qc","Reserve a DNA library aliquot for two-locus qPCR",StepKind.SPLIT,
         ((dna,InputRole.TEMPLATE),),(qc,retained),changes_molecule=False)
 qc_scope = []
 primer_ports = []
 for locus, direction, sequence in (
     ("Chr3", "forward", "GTTAGGGAAGAGTTGGTTAGAG"),
     ("Chr3", "reverse", "TCTAAAACCAAATCTAAATCCTAAA"),
     ("Chr17", "forward", "GGTTTTTGGTGAGTTTTTTTT"),
     ("Chr17", "reverse", "AACCTACACAAACCCAAAAT"),
 ):
  primer_id = f"qc_{locus.lower()}_{direction}"
  label = f"{locus} {direction} qPCR primer"
  primer = g.input(primer_id, label, MaterialKind.OLIGO,
                   state=Construct([Segment(label, sequence)]), source=qc_source)
  primer_ports.append((primer, InputRole.STRUCTURAL))
  qc_scope.append(primer_id)
 assay = g.product("dna_two_locus_qc", "Analytical two-locus qPCR preparation",
                   MaterialKind.QC)
 g.react("assign_qc_primers", "Assign the two reported primer pairs to the analytical aliquot",
         StepKind.GENERIC, ((qc, InputRole.TEMPLATE), *primer_ports), (assay,),
         changes_molecule=False, source=qc_source)
 measured = g.product("dna_two_locus_measurement", "Analytical two-locus qPCR measurement",
                      MaterialKind.QC)
 rule = g.product("dna_qc_rule", "Both genomic loci detected by qPCR", MaterialKind.SELECTION)
 g.react("check_dna_qc_loci", "Check detection of both genomic loci",
         StepKind.GENERIC, ((assay, InputRole.TEMPLATE),), (measured, rule),
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(
     measured.id, Disposition.QC,
     "The original checks both loci. The assay layout and exact amplified templates remain open."))
 g.declare_reviewed_scope((*qc_scope, "assign_qc_primers", "check_dna_qc_loci"), qc_source)
 passed=g.product("dna_sequencing_library","DNA library meeting the two-locus QC criterion",
                  MaterialKind.LIBRARY,state=DNA)
 failed=g.product("dna_failed_qc","DNA library stock outside the sequencing criterion",MaterialKind.LIBRARY)
 g.react("select_dna_for_sequencing","Select DNA libraries with both loci detected",StepKind.SELECTION,
         ((retained,InputRole.TEMPLATE),(rule,InputRole.SELECTION)),(passed,failed),changes_molecule=False)
 g.mark_terminal(Terminal(failed.id,Disposition.UNRESOLVED,"Excluded from sequencing; physical fate unspecified."))
 sequencer = g.input("library_sequencer", "Illumina HiSeq 2000 or HiSeq 2500",
                     MaterialKind.CONDITION, source=qc_source)
 g.declare_reviewed_scope((sequencer.id,), qc_source)
 for prefix, lib, endpoint in (("rna", rna, RNA), ("dna", passed, DNA)):
  loaded = g.product(prefix + "_loaded_library", "Library supplied to the Illumina sequencer",
                     MaterialKind.LIBRARY, state=lib.state)
  key = prefix + "_load_library"
  g.react(key, "Submit the retained library for paired-end sequencing", StepKind.GENERIC,
          ((lib, InputRole.TEMPLATE), (sequencer, InputRole.CONDITION)), (loaded,),
          source=qc_source, changes_molecule=False)
  g.declare_reviewed_scope((key, loaded.id), qc_source)
  g.sequence(loaded, SequencingPlan(library=endpoint, acquired_roles=tuple(READ_LENGTHS),
             read_lengths=READ_LENGTHS, read_uses=READ_USES,
             limitation="Published PE100; native read-primer and index acquisition unassigned."))

 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()

REVIEWED=("cell","soft_lysis","separate","ercc","up1","rt","rt_copy","exo","digest_up1","tdt","tail","up2","copy_polymerase","second_copy","cdna_polymerase","cdna_pcr","aup1","aup2","amine_pcr","unmodified_cdna_precursors","cdna_column_selection","cdna_column","cdna_gel_selection","cdna_gel","covaris","shear","rna_forward","rna_reverse","rna_polymerase","rna_index_pcr","rna_library","protease","lambda","release_dna","mspi","digest_mspi","klenow","endprep","dna_adapter","ligase","ligate","bisulfite","convert","trna","bs_column","desulfonate_conversion","bs_elution","recover_conversion","dna_round1_forward","dna_round1_reverse","dna_round1_polymerase","dna_round1_pcr","dna_round2_forward","dna_round2_reverse","dna_round2_polymerase","dna_round2_pcr","page","size_select","dna_library","allocate_dna_qc","dna_qc_rule","select_dna_for_sequencing","dna_sequencing_library")
