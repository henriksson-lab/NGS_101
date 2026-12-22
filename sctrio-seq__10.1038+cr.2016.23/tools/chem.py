"""Hou2016: protocol-owned cytoplasmic/Tang and nuclear/scRRBS native routes."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from dumbbell import Dumbbell, OpenedDumbbell
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from restriction import MSPI
import seqprimers as sp
TITLE="scTrio-seq — genome copy number, methylome and transcriptome"
NOTES="01_sctrio-seq.html"
SOURCE='<a href="https://doi.org/10.1038/cr.2016.23">Hou etal., CellResearch2016</a>, Methods152–166; explicitly cited Guo2013 scRRBS Methods105 and Tang component scope named locally.'
SUMMARY="Soft lysis and centrifugation separate4µl cytoplasm/ERCC RNA from3µl nuclear fraction. Tang-lineage cDNA is size-selected, Covaris-sheared and processed with NEBNextUltraE7370; nuclear/lambda DNA enters native scRRBS and supplies both CNV and methylation reads."
CAVEAT = ("Matched mouse RNA and RRBS reads support these inferred library models. "
          "The exact historical oligo lots and acquisition masks remain open. "
          "The same nuclear library supplies methylation and copy-number data.")
NEB_E7370_V3 = "NEB E7370S/L Ver 3.0, August 2015, §§1.1–1.5"
RNA_ARCHIVE = "https://www.ebi.ac.uk/ena/browser/view/SRR2544636"
RNA_INDEX = "GAGTGG"
RNA_INDEX_FLANK = "AT"
RNA_ARMS_SOURCE = ("Matched mouse RNA sample SRR2544636 and the E7500 Set 2 Index 23 order "
                   "in the NEB E7335/E7500 oligo guide v8.0_6/24; kit workflow in the 2015 E7370 original")
NEB_OLIGO_ORDERS = "NEB E7335/E7500 oligo manual v8.0_6/24, pp. 4–6"
RRBS_ARCHIVE = "https://www.ebi.ac.uk/ena/browser/view/SRR2544637"
RRBS_ARMS_SOURCE = (
    "Matched mouse cell GSM1900052/SRR2544637 and Guo et al. (2015) Nature Protocols, "
    "Table 1, index 5 adapter comparison"
)
RRBS_INDEX = "ACAGTG"
RRBS_R2_SITE = revcomp(il.TRUSEQ_READ2)
RRBS_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["R2"])
# Guo et al. (2013) ligate full-length "Illumina standard premethylated indexed adaptors"
# and amplify twice without naming the primers. The only sites shared by every such
# library are the P5/P7 flow-cell termini (read-backed here), so both rounds are drawn
# with INFERRED Illumina P5/P7 terminal primers.
RRBS_PCR_SOURCE = ("Guo et al. (2013), PMC3847781 Methods line 105 (two PCR rounds, primers not "
                   "named); INFERRED Illumina P5/P7 terminal primers on the full-length adapters")
METHYLATED_ADAPTER_REFERENCE = (
    "https://support.illumina.com/content/dam/illumina-support/documents/documentation/"
    "chemistry_documentation/samplepreps_legacy/WGBS_for_Methylation_Analysis_Guide_15021861_B.pdf#page=2"
)
UP1_HANDLE="ATATGGATCCGGCGCGCCGTCGAC"
UP2_HANDLE="ATATCTCGAGGGCGCGCCGGATCC"
UP1=UP1_HANDLE+"T"*24
UP2=UP2_HANDLE+"T"*24
READ_LENGTHS = {"Read 1": 100, "Read 2": 100}
READ_USES = dict.fromkeys(READ_LENGTHS, "include")


def _rna_e7370_reference():
    """Trace founding copies for the single-index multiplex option in the 2015 E7370 protocol."""
    hairpin = il.NEBNEXT_HAIRPIN_MODEL
    opening = hairpin.user_open_at(il.NEBNEXT_HAIRPIN_DU_POS)
    insert = Segment("Selected sheared RNA-derived cDNA", "XXXXXXXX...XXXXXXXX", placeholder=True)
    ligated = Dumbbell(
        Construct([insert]), hairpin.sequence, hairpin.sequence,
        name="Compatible cDNA with a ligated hairpin at each end",
        insert_overhang="A", adapter_overhang=hairpin.overhang_3,
        left_stem_length=hairpin.stem_len, right_stem_length=hairpin.stem_len,
    )
    opened = OpenedDumbbell(ligated, opening, opening)
    template = Construct((
        Segment("USER-opened universal-side arm", opening.right_arm, "r1", inferred=True),
        insert,
        Segment("Insert-derived dA", "A", inferred=True),
        Segment("USER-opened indexed-side arm", opening.left_arm, "r2", inferred=True),
    ), name="Selected denatured reference strand after USER")
    universal = Construct([
        Segment("NEB multiplex universal primer", il.NEBNEXT_UNIVERSAL_PRIMER, "r1", inferred=True,
                note="NEB E7335/E7500 tables: terminal phosphorothioate bond"),
    ], name="NEB multiplex universal primer")
    index = Construct((
        Segment("P7 arm", il.P7, "p7", inferred=True),
        Segment("Index 23 short flank", revcomp(RNA_INDEX_FLANK), "r2", inferred=True),
        Segment("Sample index", revcomp(RNA_INDEX), "cbc", inferred=True,
                feature=feature("sctrio_e7500_index", "sample_index", "fixed")),
        Segment("Multiplex index-primer recognition arm", il.TRUSEQ_READ2, "r2", inferred=True,
                note="NEB E7500 Index 23 order has a terminal phosphorothioate bond"),
    ), name="NEB E7500 Index 23 primer")
    first = PrimerExtension(
        template, index, 1 + len(opening.left_arm),
        statement="Index 23 contacts the insert-derived dA and opened adapter arm.",
    )
    second = PrimerExtension(
        first.product("Index 23 first copy"), universal, len(opening.right_arm),
        statement="The universal primer binds the copied USER-opened universal region.",
    )
    return ligated, opened, first, second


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


def inferred_rrbs_adapter_parts():
    left = (
        Segment("P5 region", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
        Segment("Read 1 distal adapter", il.TRUSEQ_READ1[:-13], "r1", inferred=True),
        Segment("Read 1 shared stem", il.TRUSEQ_READ1[-13:-1], "r1", inferred=True),
        Segment("Adapter 3′ dT", "T", "r1", inferred=True),
    )
    right = (
        Segment("Read 2 shared stem", RRBS_R2_SITE[1:13], "r2", inferred=True),
        Segment("Read 2 distal adapter", RRBS_R2_SITE[13:], "r2", inferred=True),
        Segment("Sample index", RRBS_INDEX, "cbc", inferred=True,
                feature=feature("sctrio_rrbs_sample_index", "sample_index", "fixed")),
        Segment("P7 complement", il.P7_RC, "p7", inferred=True),
    )
    return left, right


def converted_rrbs_strand(ligated_parts, *, nucleobase):
    """Follow one insert with unmethylated flanks through the chemical and copied states."""
    return tuple(
        Segment(part.name + " " + nucleobase, part.top.replace("C", nucleobase),
                inferred=True) if "filled MspI site" in part.name else part
        for part in ligated_parts
    )


def conversion_view(parts, label, *, recovered=False):
    scene = Scene()
    scene.strand("selected nuclear strand", parts, label=label)
    scene.note("selected nuclear strand", "An unmethylated insert example. Adapter cytosines "
               "are protected in the compatible premethylated model.")
    scene.strand("other templates", [role("Other converted nuclear and lambda strands")])
    if recovered:
        scene.strand("tRNA", [role("tRNA carrier; retained amount remains open")])
    return scene


def rrbs_pcr_view(library):
    scene = Scene.duplex(
        list(library), label="Copied nuclear DNA, selected compatible duplex",
        unpaired=tuple(part.name + "'" for part in library if part.is_role_token()),
    )
    scene.strand("other products", [role("Other amplified nuclear and lambda DNA")])
    scene.strand("carried material", [role("Original U-bearing strands and tRNA may remain")])
    return scene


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
 closed, opened, first_copy, reciprocal_copy = _rna_e7370_reference()
 indexed_daughter = reciprocal_copy.template
 rna_endpoint = reciprocal_copy.product("Compatible scTrio_mESC_1_RNA E7500 Index 23 library")
 end_source = NEB_E7370_V3 + "; E7370 End Prep Enzyme Mix description"
 end_enzyme = g.input("rna_end_prep_enzyme", "Reference E7370 End Prep Enzyme Mix", MaterialKind.CATALYST,
                      inferred=True, source=end_source)
 end_buffer = g.input("rna_end_prep_buffer", "Reference E7370 End Repair Reaction Buffer", MaterialKind.CONDITION,
                      inferred=True, source=end_source)
 reference_duplex = EndPreparedDuplex(
     closed.insert,
     five_prime_phosphate=True, three_prime_overhang="A")
 prepared = g.product("rna_prepared_ends", "Representative E7370-prepared cDNA ends",
                      MaterialKind.MOLECULAR,
                      state=dA_tailed_scene(reference_duplex, label="INFERRED cDNA ends"),
                      inferred=True)
 g.react("rna_end_prep", "INFERRED — repair, phosphorylate and dA-tail fragments",
         StepKind.END_REPAIR,
         ((frag, InputRole.TEMPLATE), (end_enzyme, InputRole.CATALYST), (end_buffer, InputRole.CONDITION)),
         (prepared,), source=end_source)
 g.declare_reviewed_scope((end_enzyme.id, end_buffer.id, "rna_end_prep"), end_source)
 ligation_source = NEB_E7370_V3 + "; ligation and USER"
 kit = g.input("e7370", "Reference E7370 Blunt/TA Ligase Master Mix", MaterialKind.CATALYST,
               inferred=True, source=ligation_source)
 enhancer = g.input("rna_ligation_enhancer", "Reference E7370 Ligation Enhancer",
                    MaterialKind.CONDITION, inferred=True, source=ligation_source)
 hairpin = il.NEBNEXT_HAIRPIN_MODEL
 rna_adapter_view = Scene()
 rna_adapter_view.strand(
     "compatible E7500 hairpin", [Segment("NEBNext hairpin", hairpin.sequence, "r2", inferred=True)],
     label="E7500-compatible hairpin with 5′ phosphate and terminal phosphorothioate", mod5="p")
 rna_adapter = g.input("rna_adapter_stock", "E7500-compatible adapter",
                       MaterialKind.ADAPTER, state=rna_adapter_view, source=NEB_OLIGO_ORDERS, inferred=True)
 joined = g.product("rna_joined", "Compatible E7500 hairpin–cDNA ligation product",
                    MaterialKind.MOLECULAR, state=closed, inferred=True)
 g.react("e7370_prepare", "Ligate the dT adapter ends to the dA-tailed cDNA",
         StepKind.LIGATION,
         ((prepared, InputRole.TEMPLATE), (rna_adapter, InputRole.STRUCTURAL),
          (kit, InputRole.CATALYST), (enhancer, InputRole.CONDITION)), (joined,),
         geometry=AdapterLigationGeometry.unavailable(
             "The compatible hairpin and dA-tailed insert constrain the inferred dT/dA junction. "
             "The exact historical adapter order and retained population remain open.",
             prepared.state, rna_adapter.state), source=ligation_source)
 user = g.input("rna_user_enzyme", "NEBNext USER enzyme", MaterialKind.CATALYST, source=ligation_source)
 opened_stock = g.product("rna_opened", "Compatible cDNA with both adapter loops opened",
                          MaterialKind.MOLECULAR, state=opened, inferred=True)
 g.react("rna_user", "Open both hairpin loops at the adapter dU residue", StepKind.DIGESTION,
         ((joined, InputRole.TEMPLATE), (user, InputRole.CATALYST)), (opened_stock,), source=ligation_source)
 g.declare_reviewed_scope(("e7370_prepare", kit.id, enhancer.id, rna_adapter.id, user.id, "rna_user"),
                          ligation_source)
 workup_source = NEB_E7370_V3 + "; adapter-bearing library recovery"
 beads = g.input("rna_adapter_cleanup_beads", "Reference AMPure XP for post-ligation cleanup",
                 MaterialKind.SELECTION, inferred=True, source=workup_source)
 native = g.product("rna_native", "Compatible USER-opened cDNA for indexing PCR",
                    MaterialKind.MOLECULAR, state=opened_stock.state, inferred=True)
 removed = g.product("rna_adapter_cleanup_waste", "Removed workup fractions", MaterialKind.WASTE, inferred=True)
 g.react("rna_adapter_cleanup", "Recover adapter-bearing cDNA for indexing PCR",
         StepKind.CLEANUP, ((opened_stock, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (native, removed),
         changes_molecule=False, source=workup_source)
 g.discard(removed, "Reference cleanup removes physical fractions; the selected size-selection option remains open.")
 g.declare_reviewed_scope((beads.id, "rna_adapter_cleanup"), workup_source)
 rf = g.input("rna_forward", reciprocal_copy.primer.name, MaterialKind.OLIGO,
              state=reciprocal_copy.primer, source=RNA_ARMS_SOURCE, inferred=True)
 rr = g.input("rna_reverse", first_copy.primer.name, MaterialKind.OLIGO,
              state=first_copy.primer, source=RNA_ARMS_SOURCE, inferred=True)
 rp = g.input("rna_polymerase", "E7370 guide Q5 PCR mix", MaterialKind.CATALYST, source=NEB_E7370_V3)
 heat = g.input("rna_index_denaturation", "Initial library PCR denaturation", MaterialKind.CONDITION,
                source=NEB_E7370_V3)
 ss = g.product("rna_index_template", first_copy.template.name, MaterialKind.MOLECULAR,
                state=first_copy.template, inferred=True)
 g.react("rna_denature", "Separate the opened strands in the library PCR",
         StepKind.THERMAL_TREATMENT, ((native, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (ss,),
         source=NEB_E7370_V3, changes_molecule=False)
 daughter = g.product("rna_index_daughter", indexed_daughter.name, MaterialKind.MOLECULAR,
                      state=indexed_daughter, inferred=True)
 g.react("rna_copy_index", "Copy the insert from E7500 Index 23",
         StepKind.EXTENSION, ((ss, InputRole.TEMPLATE), (rr, InputRole.STRUCTURAL), (rp, InputRole.CATALYST)),
         (daughter,), geometry=first_copy, source=RNA_ARMS_SOURCE)
 amplicons = g.product("rna_indexed_product", rna_endpoint.name, MaterialKind.MOLECULAR,
                      state=rna_endpoint, inferred=True)
 g.react("rna_index_pcr", "Complete the P5 side from the universal primer and amplify",
         StepKind.PCR, ((daughter, InputRole.TEMPLATE), (rf, InputRole.STRUCTURAL),
                        (rr, InputRole.STRUCTURAL), (rp, InputRole.CATALYST)), (amplicons,),
         geometry=PCRGeometry.exact(
             indexed_daughter, PCRPrimer(rr.label, first_copy.primer.top(), first_copy.anneal_nt),
             PCRPrimer(rf.label, reciprocal_copy.primer.top(), reciprocal_copy.anneal_nt),
             statement="The reciprocal universal copy adds the distal P5 region to the indexed template."),
         source=RNA_ARMS_SOURCE)
 rna = g.product("rna_library", "Recovered scTrio RNA library", MaterialKind.LIBRARY,
                state=rna_endpoint, inferred=True)
 waste = g.product("rna_index_cleanup_waste", "Removed final bead-cleanup fractions", MaterialKind.WASTE)
 g.react("rna_cleanup_indexed", "Recover the indexed duplex by bead cleanup",
         StepKind.CLEANUP, ((amplicons, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (rna, waste),
         source=NEB_E7370_V3, changes_molecule=False)
 g.discard(waste, "Only the recovered library is carried forward.")
 g.declare_reviewed_scope((rp.id, heat.id, "rna_denature", "rna_copy_index", "rna_cleanup_indexed"),
                          NEB_E7370_V3)
 g.declare_reviewed_scope((rf.id, rr.id, "rna_index_pcr"), RNA_ARMS_SOURCE)
 protease=g.input("protease","protease nuclear release",MaterialKind.CATALYST)
 lam=g.input("lambda","60fg unmethylated lambda DNA",MaterialKind.MOLECULAR)
 naked=g.product("naked","released nuclear DNA and independent lambda DNA",MaterialKind.MOLECULAR,state=populations("nuclear DNA", "unmethylated lambda DNA"))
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
 adapter_tip = Segment("Compatible methylated donor 3′ dT", "T", inferred=True)
 adapter_view.strand("adapter stock", (role("Stock order remains open"), adapter_tip),
                     label="Compatible TruSeq adapter window")
 adapter_view.ligation_end("adapter stock", adapter_tip.name, kind="cohesive", polarity="3-prime",
                            owner="adapter")
 adapter=g.input("dna_adapter","standard premethylated indexed Illumina adapters",
                 MaterialKind.ADAPTER,state=adapter_view,source=RRBS_ARMS_SOURCE)
 ligase=g.input("ligase","30U concentrated T4 DNA ligase",MaterialKind.CATALYST)
 left, right = inferred_rrbs_adapter_parts()
 nuclear_prepared, _ = prepared
 top = nuclear_prepared.strands["top"].segs
 bottom = nuclear_prepared.strands["bottom"].segs
 ligated_parts = (*left, *top, *right)
 ligated_view = Scene()
 ligated_view.strand("nuclear DNA", ligated_parts,
                     label="Inferred premethylated adapter-bearing representative strand")
 opposite_parts = tuple(Segment(
     part.name + " on the opposite strand", part.top, part.tag,
     placeholder=part.placeholder, inferred=part.inferred,
 ) for part in (*left, *bottom, *right))
 distal_names = {part.name for part in (*left[:2], *right[1:])}
 ligated_view.anneal("nuclear DNA complement", opposite_parts, to="nuclear DNA",
                      pair=(opposite_parts[len(left) + 1].name, top[1].name),
                      unpaired=tuple(part.name for part in opposite_parts
                                     if part.name.removesuffix(" on the opposite strand") in distal_names
                                     or part.placeholder),
                      label="Opposite strand, distal adapter arms unpaired")
 ligated_view.strand("lambda DNA", (role("Independent adapter-ligated lambda control"),))
 ligated_view.note("nuclear DNA", "The protected adapter bases and index are inferred for the "
                    "represented library. The precise stock orders remain open.")
 ligated=g.product("ligated","adapter-ligated nuclear/lambda DNA",MaterialKind.MOLECULAR,
                   state=ligated_view, inferred=True, source=RRBS_ARMS_SOURCE)
 g.react("ligate","Ligate source premethylated indexed adapters",StepKind.LIGATION,
         ((prep,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),
         (ligated,),geometry=AdapterLigationGeometry.known(
             "cohesive", nuclear_prepared, adapter.state,
             statement="The source gives 3′ dA and premethylated indexed adapters. "
                       "A compatible 3′ dT contact is inferred from the matched library and "
                       "the manufacturer's methylated adapter reference."),
         source=SOURCE + f' <a href="{METHYLATED_ADAPTER_REFERENCE}">Illumina WGBS Rev. B contact reference</a>.')
 bs=g.input("bisulfite","MethylCode bisulfite conversion",MaterialKind.CONDITION,
            source="Invitrogen MethylCode MECOV-50 Version A, 6 March 2007, pp. 6–7")
 converted_parts = converted_rrbs_strand(ligated_parts, nucleobase="U")
 converted=g.product("converted","Single-stranded DNA before column desulfonation",
                     MaterialKind.MOLECULAR,state=conversion_view(
                         converted_parts, "Selected bisulfite-treated strand with sulfonated uracil"))
 g.react("convert","Bisulfite-convert adapter-ligated DNA",StepKind.CHEMICAL_CONVERSION,
         ((ligated,InputRole.TEMPLATE),(bs,InputRole.CONDITION)),(converted,))
 column=g.input("bs_column","Zymo-Spin column with desulfonation conditions",MaterialKind.CONDITION)
 desulfonated=g.product("desulfonated","Desulfonated single-stranded DNA on the recovery column",
                        MaterialKind.MOLECULAR,state=conversion_view(
                            converted_parts,"Selected desulfonated strand bearing uracil"))
 g.react("desulfonate_conversion","Desulfonate the converted DNA on the column",StepKind.CHEMICAL_CONVERSION,
         ((converted,InputRole.TEMPLATE),(column,InputRole.CONDITION)),(desulfonated,))
 trna=g.input("trna","10 ng tRNA carrier for conversion-column recovery",MaterialKind.MOLECULAR)
 elution=g.input("bs_elution","30 µL elution buffer",MaterialKind.SELECTION)
 recovered=g.product("recovered","Column eluate containing converted DNA; carrier recovery unassigned",
                     MaterialKind.MOLECULAR,state=conversion_view(
                         converted_parts,"Selected U-bearing PCR template",recovered=True))
 waste=g.product("conversion_waste","Removed column fractions",MaterialKind.WASTE)
 g.react("recover_conversion","Recover converted DNA from the column with tRNA carrier",StepKind.CLEANUP,
         ((desulfonated,InputRole.TEMPLATE),(trna,InputRole.SPIKE_IN),(elution,InputRole.SELECTION)),
         (recovered,waste),changes_molecule=False)
 g.discard(waste,"Column fractions removed during recovery; individual DNA and carrier recovery unassigned.")
 dna_endpoint = Construct(converted_rrbs_strand(ligated_parts, nucleobase="T"),
                          name="Inferred archived mESC 1 scRRBS library")
 current=recovered
 programs = (
  ("dna_round1", 25, "PfuTurbo Cx uracil-tolerant polymerase",
   "95 °C for 2 min; 25 cycles of 95 °C for 20 s, 60 °C for 30 s and 72 °C for 1 min"),
  ("dna_round2", 22, "Phusion High-Fidelity polymerase",
   "98 °C for 2 min; 22 cycles of 98 °C for 10 s, 60 °C for 30 s and 72 °C for 1 min"),
 )
 p5_terminal = Construct([Segment("Illumina P5 terminal primer", il.P5, "p5", inferred=True)],
                         name="Illumina P5 terminal primer")
 p7_terminal = Construct([Segment("Illumina P7 terminal primer", il.P7, "p7", inferred=True)],
                         name="Illumina P7 terminal primer")
 for key,cycles,enzyme,thermal in programs:
  f=g.input(key+"_forward","INFERRED — Illumina P5 terminal primer",MaterialKind.OLIGO,
            state=p5_terminal,inferred=True,source=RRBS_PCR_SOURCE)
  r=g.input(key+"_reverse","INFERRED — Illumina P7 terminal primer",MaterialKind.OLIGO,
            state=p7_terminal,inferred=True,source=RRBS_PCR_SOURCE)
  g.declare_reviewed_scope((f.id, r.id), RRBS_PCR_SOURCE)
  enzyme_port=g.input(key+"_polymerase",enzyme,MaterialKind.CATALYST)
  program_scope = "Guo et al. scRRBS, PMC3847781 Methods line 105; DNA-branch reference"
  program = g.input(key+"_program", thermal + "; 50 µL reaction",
                    MaterialKind.CONDITION, source=program_scope)
  g.declare_reviewed_scope((program.id,), program_scope)
  product=g.product(key,"amplified nuclear/lambda DNA; copied U yields A/T",
                    MaterialKind.MOLECULAR,state=rrbs_pcr_view(dna_endpoint),
                    inferred=True, chemical_state=dna_endpoint)
  if key == "dna_round1":
   geometry = StrandPCRGeometry(current.state, (
       PCRStrandContact("selected nuclear strand", r.id, p7_terminal, len(il.P7)),),
       "The P7 primer pairs with the converted strand's protected P7 complement; the P5 "
       "primer acts on the copies. Guo et al. do not name the primers (inferred).")
  else:
   geometry = PCRGeometry.exact(
       dna_endpoint, PCRPrimer("Illumina P5 terminal primer", il.P5, 20, inferred=True),
       PCRPrimer("Illumina P7 terminal primer", il.P7, 20, inferred=True),
       statement="Both inferred terminal primers land on the read-backed adapter ends of "
                 "the round-1 product. Guo et al. do not name the primers.")
  g.react(key+"_pcr",str(cycles)+"-cycle "+enzyme+" amplification",StepKind.PCR,
          ((current,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),
           (enzyme_port,InputRole.CATALYST),(program,InputRole.CONDITION)),(product,),
          geometry=geometry, source=RRBS_PCR_SOURCE)
  current=product
 page=g.input("page","12%nativeTBE PAGE200–500bp",MaterialKind.SELECTION)
 dna=g.product("dna_library",dna_endpoint.name,MaterialKind.LIBRARY,state=current.chemical_state)
 rejected=g.product("page_waste","nonrecovered PAGE size fraction",MaterialKind.WASTE)
 g.react("size_select","Retain200–500bp DNA library after twoPCRrounds",StepKind.SELECTION,((current,InputRole.TEMPLATE),(page,InputRole.SELECTION)),(dna,rejected))
 g.discard(rejected,"Physically nonrecovered PAGE size fraction; tRNA/other species class recovery unassigned.")
 qc_source = "Hou et al. (2016), Sample quality control and library construction for sequencing"
 qc=g.product("dna_qc_sample", "Aliquot for qPCR of the two genomic loci", MaterialKind.QC)
 retained=g.product("dna_retained_for_qc","Size-selected DNA library stock pending QC",
                    MaterialKind.LIBRARY,state=dna.state)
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
                  MaterialKind.LIBRARY,state=dna.state)
 failed=g.product("dna_failed_qc","DNA library stock outside the sequencing criterion",MaterialKind.LIBRARY)
 g.react("select_dna_for_sequencing","Select DNA libraries with both loci detected",StepKind.SELECTION,
         ((retained,InputRole.TEMPLATE),(rule,InputRole.SELECTION)),(passed,failed),changes_molecule=False)
 g.mark_terminal(Terminal(failed.id,Disposition.UNRESOLVED,"Excluded from sequencing; physical fate unspecified."))
 sequencer = g.input("library_sequencer", "Illumina HiSeq 2000 or HiSeq 2500",
                     MaterialKind.CONDITION, source=qc_source)
 g.declare_reviewed_scope((sequencer.id,), qc_source)
 for prefix, lib, endpoint in (("rna", rna, rna_endpoint), ("dna", passed, dna_endpoint)):
  loaded = g.product(prefix + "_loaded_library", "Library supplied to the Illumina sequencer",
                     MaterialKind.LIBRARY, state=lib.state)
  key = prefix + "_load_library"
  g.react(key, "Submit the retained library for paired-end sequencing", StepKind.GENERIC,
          ((lib, InputRole.TEMPLATE), (sequencer, InputRole.CONDITION)), (loaded,),
          source=qc_source, changes_molecule=False)
  g.declare_reviewed_scope((key, loaded.id), qc_source)
  g.sequence(loaded, SequencingPlan(
      library=endpoint, primers=RRBS_PRIMERS,
      acquired_roles=tuple(READ_LENGTHS), read_lengths=READ_LENGTHS, read_uses=READ_USES,
      limitation=(
          "Matched archive reads support this single-index library model. Exact PCR primer "
          "orders and index-read acquisition remain open." if prefix == "dna" else
          "Matched mouse RNA reads support the E7500 Index 23 interval and both inner sequencing arms. "
          "The outer termini and primer orders are inferred from the matching stock family. Index cycles remain open."
      ),
  ))

 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()

REVIEWED=("cell","soft_lysis","separate","ercc","up1","rt","rt_copy","exo","digest_up1","tdt","tail","up2","copy_polymerase","second_copy","cdna_polymerase","cdna_pcr","aup1","aup2","amine_pcr","unmodified_cdna_precursors","cdna_column_selection","cdna_column","cdna_gel_selection","cdna_gel","covaris","shear","protease","lambda","release_dna","mspi","digest_mspi","klenow","endprep","dna_adapter","ligase","ligate","bisulfite","convert","trna","bs_column","desulfonate_conversion","bs_elution","recover_conversion","dna_round1_polymerase","dna_round1_pcr","dna_round2_polymerase","dna_round2_pcr","page","size_select","dna_library","allocate_dna_qc","dna_qc_rule","select_dna_for_sequencing","dna_sequencing_library")
