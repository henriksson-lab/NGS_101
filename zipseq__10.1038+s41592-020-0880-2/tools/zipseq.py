"""Source-owned ZipSeq tumor-v3 chemistry; unknown native kit boundaries explicit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp, complement_segments
from protocol_model import role
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal, Disposition, SourceClaim, SourceDiscrepancy
import seqprimers as sp
from illumina import INDEX1_PRIMER, P5, P7, STEM_COMPLEMENT, TRUSEQ_READ1, TRUSEQ_READ2
ZIP1="GTAGCAACCACAGATCGCACCCGAGAATTCCATGATGC"+"A"*28

TITLE="ZipSeq — sequential photo-uncaging of spatial zipcodes"
NOTES="01_zipseq.html"
SOURCE='<a href="https://doi.org/10.1038/s41592-020-0880-2">Hu et al., Nature Methods (2020)</a>'
SUMMARY="Independent RNA and hybridized DNA zipcodes acquire the same GEM cell identifier. Physical SPRI fractionation separates transcript and zipcode products before native library construction and a 1:10 zipcode:RNA molar sequencing pool."
CAVEAT = ("The tumor preparation used Chromium 3′ v3. Its guide revision and selected GEX index "
          "remain unassigned. The inferred transcript route follows CG000183 Rev A. The later author "
          "guide supports a compatible zipcode additive and indexing route. The historical RPI member remains open. The reported NPOM positions could not be "
          "verified in the published oligo table. Computational RNA-cell whitelisting is downstream "
          "of the physical sequencing pool.")
CELL=feature("cell_barcode","cell_barcode","whitelist",whitelist="10x Chromium v3")
UMI=feature("umi","umi","random")
INDEX=feature("sample_index_i7","sample_index","unknown")
ZIP_INDEX = feature("zipcode_rpi_i7", "sample_index", "unknown")
REGION=feature("zipseq_region","spatial_barcode","whitelist",whitelist="Hu named zipcodes")
O1_BLOCK="CGATCTGTGGTTGCTAC"
O1_CAGED=O1_BLOCK+"CCGTCAACATCAAAAAAAAAAAA"
O1_PRIME=revcomp(O1_BLOCK)
ZIPCODE1=ZIP1[-36:-28]
ZIP_HANDLE=ZIP1[len(O1_PRIME):-36]
CITE_RPI1="CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
ZIP_ADDITIVE_BASES = "GCACCCGAGAATTCCA"
ZIP_GUIDE = "Hu, ZipSeq Library Construction, 2020-12-30 corrected Rev B distribution, pp. 1–2 and 4"
ZIP_RPI_SOURCE = ZIP_GUIDE + "; Stoeckius CITE-seq original 2017-07-03 supplemental protocol pp. 5–7"
V3_GUIDE = "10x Chromium Single Cell 3′ v3, CG000183 Rev A Appendix pp. 54–55"
BEAD_HANDLE = "CTACACGACGCTCTTCCGATCT"
TSO_BASES = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
CDNA_TSO_PRIMER = "AAGCAGTGGTATCAACGCAGAG"
GEX_FORWARD = P5 + "TCTTTCCCTACACGACGCTC"
GEX_FORWARD_CONTACT = "CTACACGACGCTC"
GEX_REVERSE_BINDING = TRUSEQ_READ2[:20]
GEX_PRIMERS = tuple(sp.TRUSEQ[name] for name in ("R1", "I1", "R2"))


def cell_parts():
 return [Segment("v3 bead Read 1 handle", BEAD_HANDLE, "r1"),
         Segment("cell barcode", "N" * 16, "cbc", placeholder=True, feature=CELL),
         Segment("UMI", "N" * 12, "umi", placeholder=True, feature=UMI),
         Segment("bead poly(dT)", "T" * 30)]


def copied_parts(z=False):
 if z:
  return [*cell_parts(), Segment("copied zipcode", revcomp(ZIPCODE1), "cbc", feature=REGION),
          Segment("copied handle", revcomp(ZIP_HANDLE)), Segment("copied O1 prime", revcomp(O1_PRIME)),
          role("native opposite end; additive-primer footprint open")]
 return [*cell_parts(), Segment("transcript cDNA", "X" * 34, placeholder=True),
         Segment("copied v3 TSO", revcomp(TSO_BASES), "tso", inferred=True)]


ZIP_ADDITIVE = Construct([
    Segment("Additive contact", ZIP_ADDITIVE_BASES[:-2], "r2", inferred=True),
    Segment("Primer-derived first two zipcode bases", ZIP_ADDITIVE_BASES[-2:], "cbc",
            inferred=True, feature=REGION),
], name="Compatible ZipSeq additive PN#0001")
ZIP_FORWARD = Construct([Segment("P5", P5, "p5", inferred=True),
                         Segment("SI-PCR Read 1 arm", GEX_FORWARD[len(P5):], "r1", inferred=True)],
                        name="Compatible ZipSeq SI-PCR PN#0010")
ZIP_REVERSE = Construct([
    Segment("P7", P7, "p7", inferred=True),
    Segment("Six-base RPI index window", "N" * 6, "cbc", placeholder=True, feature=ZIP_INDEX),
    Segment("Small RNA RPI Read 2 arm", CITE_RPI1[len(P7) + 6:-2], "r2", inferred=True),
    Segment("Primer-derived first two zipcode bases", ZIP_ADDITIVE_BASES[-2:], "cbc",
            inferred=True, feature=REGION),
], name="Compatible six-base ZipSeq RPI family PN#0011-N")
HEADINGS=("Gene-expression library (tumor v3)","Zipcode 1 library (tumor v3)")
READ_LENGTHS={h:{"Read 1":28,"Index 1 (i7)":8,"Read 2":91} for h in HEADINGS}
ZIP_READS = (
    sp.read_spec("Index 1 (i7)", 8, "Sample index; selected RPI member and physical width open", "demultiplex"),
    sp.read_spec("Read 2", 91, "Spatial zipcode; occupied sequencing contact open", "extract"),
)
ZIP_LIMIT = (
    "The later author guide and original CITE-seq orders support the candidate shown. "
    "The later parts list describes eight i7 bases but prints six variable positions. "
    "The selected historical index, instrument index mask and occupied i7 and Read 2 primers remain open."
)

def anchor_scene(tagged=False,with_rna=False):
 sc=Scene(); a=[Segment("anchor prefix","ATCCAG"),Segment("anchor docking","T"*12+"GATGTTGACGG")]
 sc.strand("anchor",a,mod5="anti-CD45–Amine-C6",label="antibody-linked DNA anchor")
 sc.junction("anchor","anchor prefix","anchor docking","internal Cy5")
 c=[Segment("O1 overhang",O1_BLOCK),Segment("anchor complement",O1_CAGED[len(O1_BLOCK):])]
 sc.anneal("caged",c,to="anchor",pair=("anchor complement","anchor docking"),unpaired=("O1 overhang",),label="DNA; NPOM T positions unassigned before illumination")
 if tagged:
  sc.anneal("zipcode",[Segment("O1 prime",O1_PRIME),Segment("zipcode handle",ZIP_HANDLE),Segment("region zipcode",ZIPCODE1,"cbc",feature=REGION),Segment("poly(A)28","A"*28)],to="caged",pair=("O1 prime","O1 overhang"),unpaired=("zipcode handle","region zipcode","poly(A)28"),label="independent hybridized DNA zipcode")
 if with_rna: sc.strand("RNA",[role("independent cellular poly(A) RNA population; physical U")],label="RNA, not covalent to anchor or zipcode")
 return sc

def add_duplex(sc,key,parts,label):
 sc.strand(key,parts,label=label)
 bottom=complement_segments(parts)
 sc.anneal(key+" complement",bottom,to=key,pair=(bottom[-1].name,parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label=label)

def copies(which="both",amp=False,zip_copy=None):
 sc=Scene()
 for z,key in ((False,"transcript"),(True,"zipcode")):
  if which not in ("both",key): continue
  parts=zip_copy.segments if z and zip_copy is not None else copied_parts(z)
  if amp: add_duplex(sc,key,parts,"amplified "+key)
  else: sc.strand(key,parts,label="actual single-stranded "+key+" copy; native switched end bounded")
 sc.strand("residual",[role("possible original RNA, zipcode templates, anchor/blocker DNA and amplification precursors; partition/integrity unresolved")],label="independent possible co-carried lineages; no purity assumption")
 return sc


def zipcode_precursor(rt_copy, forward_cdna):
    additive = PrimerExtension(
        rt_copy, ZIP_ADDITIVE, len(ZIP_ADDITIVE),
        "The later author order pairs over the zipcode handle and its first two barcode bases.",
    )
    daughter = additive.product("Zipcode daughter synthesized from the additive")
    reciprocal = PrimerExtension(
        daughter, forward_cdna, len(forward_cdna),
        "The v3 cDNA forward primer pairs with the bead-derived end on the daughter.",
    )
    product = reciprocal.product()
    parts = [
        *cell_parts(),
        Segment("Copied zipcode", revcomp(ZIPCODE1), "cbc", feature=REGION, inferred=True),
        Segment("Compatible additive-derived arm", revcomp(ZIP_ADDITIVE_BASES[:-2]), "r2", inferred=True),
    ]
    duplex = Construct(parts, name="Compatible short zipcode duplex")
    if not PrimerExtension.matches_reference(duplex, product):
        raise ValueError("The source-aligned additive and bead primers do not yield the displayed zipcode copy")
    return duplex, reciprocal


def zipcode_library(precursor):
    first = PrimerExtension(
        precursor, ZIP_REVERSE, len(ZIP_ADDITIVE),
        "The RPI primer's 3′ end pairs with the additive-derived interval.",
    )
    daughter = first.product("Zipcode copy primed by Small RNA RPI")
    reciprocal = PrimerExtension(
        daughter, ZIP_FORWARD, len(GEX_FORWARD_CONTACT),
        "SI-PCR binds the copied bead arm and supplies the P5 end.",
    )
    product = reciprocal.product()
    parts = [
        Segment("P5-side end", GEX_FORWARD[:25], "p5", inferred=True),
        Segment("Read 1 arm", TRUSEQ_READ1, "r1", inferred=True),
        *cell_parts()[1:],
        Segment("Spatial zipcode", revcomp(ZIPCODE1), "cbc", feature=REGION, inferred=True),
        Segment("Small RNA Read 2 arm", revcomp(ZIP_REVERSE.segments[-2].top), "r2", inferred=True),
        Segment("Six-base i7 window", "N" * 6, "cbc", placeholder=True, feature=ZIP_INDEX),
        Segment("P7 complement", revcomp(P7), "p7", inferred=True),
    ]
    library = Construct(parts, name="Inferred indexed Zipcode 1 library")
    if not PrimerExtension.matches_reference(library, product):
        raise ValueError("The source-aligned SI-PCR and RPI primers do not yield the displayed library")
    return library, first, reciprocal


def v3_adapter_scene():
 sc=Scene()
 sc.strand("long adapter strand",[Segment("partial Read 2",INDEX1_PRIMER[:-1])])
 sc.anneal("short adapter strand",[Segment("stem",STEM_COMPLEMENT),Segment("terminal T","T")],
           to="long adapter strand",pair=("stem","partial Read 2"))
 sc.ligation_end("short adapter strand","terminal T",kind="cohesive",polarity="3-prime",
                 owner="adapter",text="3′-T ligation overhang")
 return sc

def gex_intermediate(ligated=False):
 parts = [*cell_parts(), Segment("fragmented transcript cDNA", "X" * 34, placeholder=True)]
 if ligated:
  stem_length=len(STEM_COMPLEMENT)
  stem=Segment("adapter stem",INDEX1_PRIMER[:stem_length])
  dA=Segment("dA junction","A")
  tail=Segment("unpaired Read 2 region",INDEX1_PRIMER[stem_length:-1])
  sc=Scene()
  sc.strand("adapted",[*parts,dA,stem,tail],label="One ligated end in the Rev A schematic")
  bottom=complement_segments((*parts,dA,stem))
  sc.anneal("opposite strand",bottom,to="adapted",pair=("adapter stem'","adapter stem"),
            unpaired=tuple(part.name for part in bottom if part.is_role_token()))
  sc.junction("adapted",dA.name,stem.name,"Sealed dA-to-adapter junction")
 else:
  sc=dA_tailed_scene(EndPreparedDuplex(Construct(parts),five_prime_phosphate=False,three_prime_overhang="A"),label="dA-tailed cDNA retaining the v3 bead end")
 sc.strand("residual",[role("possible original RNA/zipcode/anchor/blocker/copied products; partition unassigned")],label="independent unresolved residual lineages")
 return sc

def library_scene(library):
 sc=Scene()
 add_duplex(sc,"library",list(library),library.name)
 sc.strand("residual",[role("possible co-carried original/copy/template/anchor/blocker products; unresolved recovery")],label="independent possible molecular residuals")
 return sc


def gex_pcr(template):
    p5 = Construct([Segment("v3 P5 PCR order", GEX_FORWARD, "p5")], name="PN-2000095")
    p7 = Construct([
        Segment("P7", P7, "p7"),
        Segment("sample index", "N" * 8, "cbc", placeholder=True, feature=INDEX),
        Segment("partial Read 2", GEX_REVERSE_BINDING, "r2"),
    ], name="PN-220103 indexed PCR family")
    contact = StrandPCRGeometry(template, (
        PCRStrandContact("adapted", "rna_reverse", p7, len(GEX_REVERSE_BINDING) - 1),
    ), "The indexed primer can initiate on the 32-base ligated arm from the Rev A input drawing.")
    daughter = contact.bindings()[0].product("Indexed first PCR daughter")
    reciprocal = PrimerExtension(daughter, p5, len(GEX_FORWARD_CONTACT),
                                 "The v3 P5 primer copies the indexed daughter from the bead-derived end.")
    library = reciprocal.product("Inferred indexed tumor-v3 GEX duplex")
    expected = P5 + TRUSEQ_READ1[4:] + "N" * 28 + "T" * 30 + "X" * 34 + "A" + INDEX1_PRIMER + "N" * 8 + revcomp(P7)
    if library.top().upper() != expected:
        raise ValueError("The indexed GEX library differs from the v3 guide product")
    return library, contact, reciprocal, p5, p7


def oligos():
 yield oligo("tumor antibody anchor",[Segment("prefix","ATCCAG"),Segment("docking","T"*12+"GATGTTGACGG")],mods="Amine-C6; internal Cy5 between prefix and docking")
 yield oligo("O1 caged",[Segment("source bases",O1_CAGED)],mods="NPOM-modified T; exact published marks unassigned in this pass")
 yield oligo("O1 blocker",[Segment("source bases",O1_BLOCK)])
 yield oligo("Zipcode 1",[Segment("O1 prime",O1_PRIME),Segment("handle",ZIP_HANDLE),Segment("region",ZIPCODE1,"cbc",feature=REGION),Segment("poly(A)28","A"*28)])
 yield oligo("ZipSeq additive PN#0001", ZIP_ADDITIVE.segments)
 yield oligo("ZipSeq SI-PCR PN#0010", ZIP_FORWARD.segments)
 yield oligo("ZipSeq RPI family PN#0011-N, printed six-base pattern", ZIP_REVERSE.segments)
 yield oligo("Chromium v3 P5 PCR primer", [Segment("PN-2000095", GEX_FORWARD)])
 yield oligo("Chromium v3 i7 PCR family", [Segment("PN-220103", P7 + "N" * 8 + GEX_REVERSE_BINDING)])

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=MaterialKind.CONDITION,state=None): return g.input(i,l,k,state=state)
 def prod(i,l,state,k=MaterialKind.MOLECULAR): return g.product(i,l,k,state=state)
 def op(i,l,k,inputs,state):
  out=prod(i+"_out",l,state); g.react(i,l,k,inputs,(out,)); return out
 def clean(i,l,x,state=None):
  sel=inp(i+"_selection",l,MaterialKind.SELECTION); out=prod(i+"_out",l,state or x.state); waste=prod(i+"_waste","physically removed wash/supernatant fraction",None,MaterialKind.WASTE)
  g.react(i,l,StepKind.CLEANUP,((x,InputRole.TEMPLATE),(sel,InputRole.SELECTION)),(out,waste));g.discard(waste,"physically removed fraction; exact molecular partition unassigned");return out
 starting=Scene();starting.strand("RNA",[role("cellular poly(A) RNA population; physical U")],label="RNA within live cells")
 cells=g.input("cells","150 µm live tumor sections; independent cellular RNA",MaterialKind.BIOLOGICAL,state=starting,primary=True)
 antibody=inp("antibody_anchor","anti-CD45 internal-Cy5 DNA conjugate",MaterialKind.MOLECULAR)
 cage=inp("caged_oligo","O1 NPOM strand",MaterialKind.OLIGO,O1_CAGED)
 pre=op("prehybridize","Prehybridize anchor and caged strand 1:1,37°C15min; cool",StepKind.HYBRIDIZATION,((antibody,InputRole.TEMPLATE),(cage,InputRole.STRUCTURAL)),anchor_scene())
 coat=op("coat","ssDNA/BSA block; antibody-anchor stain 1h4°C",StepKind.BINDING,((cells,InputRole.TEMPLATE),(pre,InputRole.ANALYTE)),anchor_scene(with_rna=True))
 washed=clean("coat_wash","Wash unbound conjugates",coat)
 light=inp("light","365 nm patterned1000ms pulses")
 unc=op("uncage","Photolyze NPOM cages; DNA sequence retained",StepKind.CHEMICAL_CONVERSION,((washed,InputRole.TEMPLATE),(light,InputRole.CONDITION)),anchor_scene(with_rna=True))
 zipin=inp("zipcode","Zipcode1 poly(A) DNA",MaterialKind.OLIGO,ZIP1)
 tagged=op("hybridize","Hybridize zipcode to exposed O1 overhang",StepKind.HYBRIDIZATION,((unc,InputRole.TEMPLATE),(zipin,InputRole.STRUCTURAL)),anchor_scene(True,True))
 washed=clean("tag_wash","Wash excess zipcode",tagged)
 blocker=inp("blocker","O1 blocking strand",MaterialKind.OLIGO,O1_BLOCK)
 blocked=op("block","Hybridize blocker to carried zipcode; repeat spatial rounds as required",StepKind.HYBRIDIZATION,((washed,InputRole.TEMPLATE),(blocker,InputRole.STRUCTURAL)),anchor_scene(True,True))
 blocked.state.strand("blocker products",[role("independent blocked excess zipcode; not chemically destroyed")],label="possible carried blocking complexes")
 washed=clean("block_wash","Wash following blocking/labeling rounds",blocked)
 sort=inp("sort_gate","collagenase I/IV +mechanical dissociation; live Cy5+ FACS",MaterialKind.SELECTION)
 selected=prod("sorted","live Cy5+ cells",washed.state); rejected=prod("sort_waste","gate-excluded cells/debris",None,MaterialKind.WASTE)
 g.react("sort","Dissociate, strain and sort live Cy5+ cells",StepKind.SELECTION,((washed,InputRole.TEMPLATE),(sort,InputRole.SELECTION)),(selected,rejected));g.discard(rejected,"physical FACS gate")
 selected=clean("cell_wash","PBS0.04%BSA wash",selected)
 gem=inp("gem_conditions","10x3′v3 GEM partitioning;8k cell target")
 occupied=prod("occupied","represented cell-containing GEM population",selected.state)
 other=prod("other_gems","other GEM populations; unresolved molecular fates",None)
 g.react("partition","Partition cells into GEMs",StepKind.PARTITION,((selected,InputRole.TEMPLATE),(gem,InputRole.CONDITION)),(occupied,other))
 g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,"Empty/multiple/unassigned GEM populations; no physical discard inferred from barcode QC."))
 bead=inp("bead_primer","Chromium v3 cell barcode, UMI and oligo(dT) primer",
          MaterialKind.OLIGO,Construct(cell_parts(), name="v3 GEX bead primer"))
 rt=inp("rt_mix","native v3 RT mix",MaterialKind.CATALYST)
 copied=op("rt","Copy independent RNA and zipcode-DNA templates with bead primers",StepKind.REVERSE_TRANSCRIPTION,((occupied,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),copies())
 aqueous=clean("gem_phase_recovery",
               "Recover aqueous GEM-RT phase and remove Recovery Agent/partitioning oil (CG000183 Rev A §2.1a–b)",
               copied)
 recovered=clean("gem_silane_cleanup",
                 "Bind to SILANE beads, wash and elute mixed RT products (CG000183 Rev A §2.1c onward)",
                 aqueous)
 forward_cdna = Construct([Segment("partial Read 1", BEAD_HANDLE, "r1")], name="PN-2000089 forward")
 reverse_cdna = Construct([Segment("partial TSO", CDNA_TSO_PRIMER, "tso")], name="PN-2000089 reverse")
 f=inp("cdna_primer","v3 forward cDNA amplification primer",MaterialKind.OLIGO,forward_cdna)
 tso=inp("cdna_tso_primer","v3 reverse cDNA amplification primer",MaterialKind.OLIGO,reverse_cdna)
 r=inp("additive","Compatible late-guide ZipSeq additive PN#0001",MaterialKind.OLIGO,ZIP_ADDITIVE)
 zip_rt = Construct(recovered.state.strands["zipcode"].segs, name="Bead-derived first zipcode copy")
 zip_pre, zip_reciprocal = zipcode_precursor(zip_rt, forward_cdna)
 pol=inp("amp_mix","native cDNA amplification mix",MaterialKind.CATALYST)
 amp=prod("amplified","amplified transcript and short zipcode molecules",copies(amp=True, zip_copy=zip_pre))
 g.react("cdna_pcr","Amplify transcript and short zipcode copies",StepKind.PCR,
         ((recovered,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(tso,InputRole.STRUCTURAL),
          (r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amp,),
         geometry=StrandPCRGeometry(recovered.state, (
             PCRStrandContact("transcript", tso.id, reverse_cdna, len(reverse_cdna)),
             PCRStrandContact("zipcode", r.id, ZIP_ADDITIVE, len(ZIP_ADDITIVE)),
         ), "The transcript TSO primer and the compatible zipcode additive contact their separate copies."),
         source=ZIP_GUIDE)
 g.annotate(DetailView("cdna_pcr", "Reciprocal copy of the short zipcode product",
                       zip_reciprocal.statement, zip_reciprocal))
 spri=inp("split_selection","post-amplification SPRI",MaterialKind.SELECTION)
 rna=prod("rna_fraction","bead-bound transcript cDNA",copies("transcript",True));z=prod("zip_fraction","decanted <200bp zipcode supernatant",copies("zipcode",True,zip_pre))
 g.react("split","SPRI physical bead/supernatant split; purity unassigned",StepKind.SELECTION,((amp,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),(rna,z))
 z=clean("zip_clean1","First3×SPRI zipcode recovery",z);z=clean("zip_clean2","Second3×SPRI zipcode recovery",z)
 rna=clean("rna_bead_elution",
           "Wash the retained cDNA beads and transfer the eluate for fragmentation (CG000183 Rev A §2.3)",
           rna)
 g.declare_reviewed_scope(("rna_bead_elution", "rna_bead_elution_selection"),
                          "Hu et al. Methods, cDNA library construction; CG000183 Rev A §2.3 e–m")
 endmix=inp("fragment_endprep_mix","CG000183 Rev A fragmentation, end-repair and A-tailing mix",MaterialKind.CATALYST)
 rna=op("fragment_endprep","Fragment/end-repair/A-tail cDNA (CG000183 Rev A)",StepKind.END_REPAIR,((rna,InputRole.TEMPLATE),(endmix,InputRole.CATALYST)),gex_intermediate())
 rna=clean("rna_size","Double-sided SPRI3.2",rna)
 adapter=inp("rna_adapter","CG000183 Rev A Adaptor Oligos PN-2000094",MaterialKind.ADAPTER,v3_adapter_scene())
 lig=inp("ligase","native adapter-ligation mix",MaterialKind.CATALYST)
 adapted=prod("rna_ligate_out","Adapter-ligated cDNA",gex_intermediate(True))
 g.react("rna_ligate","Ligate the v3 transcript adapter",StepKind.LIGATION,
         ((rna,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(lig,InputRole.CATALYST)),(adapted,),
         geometry=AdapterLigationGeometry.known("cohesive",rna.state,adapter.state,
             statement="CG000183 Rev A Appendix p. 54 shows the PN-2000094 3′-T overhang for dA-tailed cDNA."))
 rna=adapted
 rna=clean("rna_lig_cleanup","Post-ligation cleanup3.4",rna)
 outputs=[]
 pool_stocks=[]
 gex_library, gex_contact, gex_reciprocal, gex_p5, gex_p7 = gex_pcr(rna.state)
 zip_template = Construct(z.state.strands["zipcode"].segs, name="Retained short zipcode strand")
 zip_lib, zip_contact, zip_final_copy = zipcode_library(zip_template)
 for prefix,x,iszip in (("rna",rna,False),("zip",z,True)):
  f=inp(prefix+"_forward","Compatible ZipSeq SI-PCR PN#0010" if iszip else "PN-2000095 v3 P5 PCR primer",
        MaterialKind.OLIGO,ZIP_FORWARD if iszip else gex_p5)
  r=inp(prefix+"_reverse","Compatible ZipSeq RPI family PN#0011-N" if iszip else "PN-220103 v3 i7 PCR family",
        MaterialKind.OLIGO,ZIP_REVERSE if iszip else gex_p7)
  pol=inp(prefix+"_polymerase","KAPA HiFi" if iszip else "native10x PCR mix",MaterialKind.CATALYST)
  library = zip_lib if iszip else gex_library
  out=prod(prefix+"_library",library.name,library_scene(library),MaterialKind.LIBRARY)
  geometry = StrandPCRGeometry(x.state, (
      PCRStrandContact("zipcode", r.id, ZIP_REVERSE, len(ZIP_ADDITIVE)),
  ), zip_contact.statement) if iszip else gex_contact
  g.react(prefix+"_index_pcr","Add P5 and indexed P7 ends to recovered zipcodes" if iszip else "Add the P5 and indexed P7 ends",
          StepKind.PCR,((x,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),
                        (pol,InputRole.CATALYST)),(out,), geometry=geometry,
          source=ZIP_RPI_SOURCE if iszip else V3_GUIDE)
  if not iszip: out=clean("rna_final_size","Final double-sided SPRI3.6",out)
  qc_source = ("Hu et al., published Methods, Library construction and sequencing" if iszip
               else "10x CG000183 Rev A, Library QC and Appendix, selected v3 GEX route")
  size_sample = g.product(prefix + "_size_qc", "Bioanalyzer fragment-analysis aliquot",
                          MaterialKind.QC, state=out.state)
  q_sample = g.product(prefix + "_quantitation_qc", "Library qPCR aliquot",
                       MaterialKind.QC, state=out.state)
  retained = g.product(prefix + "_pool_stock", "Library stock retained for the shared sequencing pool",
                       MaterialKind.LIBRARY, state=out.state)
  g.react(prefix + "_allocate_qc", "Allocate samples for fragment analysis and quantification",
          StepKind.SPLIT, ((out, InputRole.TEMPLATE),), (size_sample, q_sample, retained),
          changes_molecule=False, source=qc_source)
  g.mark_terminal(Terminal(size_sample.id, Disposition.QC, "Bioanalyzer; aliquot size unassigned."))
  assay = g.product(prefix + "_molarity_estimate", "Library molarity estimate for pooling",
                    MaterialKind.CONDITION)
  g.react(prefix + "_measure_molarity", "Estimate library molarity by qPCR",
          StepKind.GENERIC, ((q_sample, InputRole.TEMPLATE),), (assay,),
          changes_molecule=False, source=qc_source)
  g.declare_reviewed_scope((prefix + "_allocate_qc", prefix + "_measure_molarity",
                            assay.id), qc_source)
  outputs.extend(((retained, InputRole.TEMPLATE), (assay, InputRole.CONDITION)))
  pool_stocks.append((prefix, retained))
 g.annotate(DetailView("zip_index_pcr", "SI-PCR on the first indexed zipcode copy",
                       zip_final_copy.statement, zip_final_copy))
 g.annotate(DetailView("rna_index_pcr", "P5 primer on the first indexed GEX daughter",
                       "The second contact within the same PCR follows the indexed strand back to the bead handle.",
                       gex_reciprocal))
 poolstate=Scene()
 for name,stock in pool_stocks:
  library = stock.state.strands["library"]
  residual = stock.state.strands["residual"]
  add_duplex(poolstate,name,library.segs,"Independent "+name+" library molecules")
  poolstate.strand(name+" residual",residual.segs,
                   label=name+" stock: possible companion material")
 pooled=prod("sequencing_pool","1:10 zipcode:RNA molar pool after library quantification",poolstate,MaterialKind.LIBRARY)
 g.react("pool","Mix zipcode and associated RNA libraries1:10molar",StepKind.POOL,tuple(outputs),(pooled,),changes_molecule=False)
 gex_loaded = prod("loaded_rna_component", "GEX molecules in the shared sequencing pool",
                   library_scene(gex_library), MaterialKind.LIBRARY)
 zip_loaded = prod("loaded_zip_component", "Zipcode molecules in the same sequencing pool",
                   library_scene(zip_lib), MaterialKind.LIBRARY)
 g.react("sequence_pool_components", "Follow each independent library in the same loaded pool",
         StepKind.GENERIC, ((pooled, InputRole.TEMPLATE),), (gex_loaded, zip_loaded),
         changes_molecule=False, source=SOURCE,
         reason="Both library classes are sequenced together. The outputs identify independent "
                "molecular components carried within the same pool.")
 g.sequence(gex_loaded,SequencingPlan(library=gex_library, primers=GEX_PRIMERS,
                                 acquired_roles=("Read 1","Index 1 (i7)","Read 2"),
                                 read_lengths=READ_LENGTHS[HEADINGS[0]], read_length_basis="recommended",
                                 read_uses={"Read 1":"extract", "Index 1 (i7)":"demultiplex", "Read 2":"include"},
                                 limitation="The illustrated transcript library follows the v3 guide. The study does not identify the selected index member."))
 g.sequence(zip_loaded, SequencingPlan(
     library=zip_lib, primers=(GEX_PRIMERS[0],), acquired_roles=("Read 1",),
     read_lengths={"Read 1": READ_LENGTHS[HEADINGS[1]]["Read 1"]}, read_length_basis="recommended",
     read_uses={"Read 1": "extract"}, unplaced_reads=ZIP_READS, limitation=ZIP_LIMIT,
 ))
 g.declare_reviewed_scope((gex_loaded.id,zip_loaded.id,"sequence_pool_components"),SOURCE)
 g.declare_reviewed_scope((tso.id,), V3_GUIDE)
 # Manual source scope: local known operations only; no absence/full-review claim.
 g.declare_reviewed_scope(("gem_phase_recovery","gem_phase_recovery_selection","gem_silane_cleanup","gem_silane_cleanup_selection","prehybridize","coat","coat_wash","uncage","hybridize","tag_wash","block","block_wash","sort","cell_wash","partition","rt","cdna_pcr","split","zip_clean1","zip_clean2","fragment_endprep","rna_size","rna_ligate","rna_lig_cleanup","rna_index_pcr","zip_index_pcr","rna_final_size","pool","cells","antibody_anchor","caged_oligo","coat_wash_selection","light","zipcode","tag_wash_selection","blocker","block_wash_selection","sort_gate","cell_wash_selection","gem_conditions","bead_primer","rt_mix","cdna_primer","additive","amp_mix","split_selection","zip_clean1_selection","zip_clean2_selection","fragment_endprep_mix","rna_size_selection","rna_adapter","ligase","rna_lig_cleanup_selection","rna_forward","rna_reverse","rna_polymerase","zip_forward","zip_reverse","zip_polymerase","rna_final_size_selection","sequencing_pool"),SOURCE)
 g.annotate(SourceDiscrepancy(
     "rna_adapter", "Chromium PN-2000094 adapter terminal base",
     (SourceClaim("CG000183 Rev A, Appendix p. 54, Adaptor Oligos and Ligation Product",
                  "The v3 oligo input ends CAGTCA, and the same page shows CAGTCAC in the ligation product."),
      SourceClaim("CG000315 Rev F, v3.1 Appendix, Adaptor Oligos PN-2000094",
                  "The same catalogue number is printed with a 33-base top strand ending CAGTCAC.")),
     "The ZipSeq view follows the 32-base input oligo in the v3 guide.",
     "The selected ZipSeq tumor experiment names Chromium v3 and its exact guide revision is unpinned.",
     "The cross-guide difference leaves the supplied distal base open. The local 3′ dT joining end matches both drawings."))
 return g.require_publishable()
