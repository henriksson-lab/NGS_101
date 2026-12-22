"""Protocol-owned native spatial chemistry; molecular populations and source limits explicit."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
from chemdraw import Construct, Row, Scene, Segment, feature, oligo, revcomp, complement_segments
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy
from pcr import PCRStrandContact, StrandPCRGeometry
from tagmentation import loaded_tn5_adapter
import illumina as il
import nextera as nx
import seqprimers as sp

def add_duplex(sc,key,parts,label):
 sc.strand(key,parts,label=label);bottom=complement_segments(parts)
 sc.anneal(key+" complement",bottom,to=key,pair=(parts[0].name+"'",parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label=label)
def tools(g):
 def inp(i,label,kind=MaterialKind.CATALYST,state=None):return g.input(i,label,kind,state=state)
 def out(i,label,state=None,kind=MaterialKind.MOLECULAR):return g.product(i,label,kind,state=state)
 def op(i,label,kind,inputs,state,geometry=None,reason=""):
  product=out(i+"_out",label,state);g.react(i,label,kind,inputs,(product,),geometry=geometry,**({"reason":reason} if reason else {}));return product
 def clean(i,label,x,state=None):
  selection=inp(i+"_selection",label,MaterialKind.SELECTION);kept=out(i+"_out",label,x.state if state is None else state,x.kind);waste=out(i+"_waste","physically removed wash/flowthrough fraction",None,MaterialKind.WASTE)
  g.react(i,label,StepKind.CLEANUP,((x,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(kept,waste));g.discard(waste,"Source physical recovery fraction; exact molecular partition/purity unassigned.");return kept
 return inp,out,op,clean
HISTORICAL_SOURCE_NOTICES = ('The printed hash, section hash and transcript are separate molecules that are associated through shared nucleus indices; the final construct shows the spatial-hash branch, not a fictitious covalent fusion to a transcript. '
          '<b>Source differences.</b> The published Supplementary Materials (Materials and Methods, pp. 3-5) differ from the linked protocols.io guides on several conditions; the model follows the study-specific Supplementary Materials and the differences remain visible here: '
          'fixation of the scraped embryo section in 4% paraformaldehyde (SM p. 3, "Spatial transfer") versus 5% PFA in the transfer guide (steps 8-10) and in the SM hash-concentration test (p. 2); '
          'indexed oligo(dT) at 25 uM (SM p. 4) versus 10 uM barcoded RT primer (two-level guide step 15); an RT ramp starting at 10 C (SM) versus 4 C (guide); '
          'index PCR 75 C 3 min then 18 cycles with 1-min extension (SM p. 5) versus 72 C 5 min then 18-22 cycles (guide step 53); '
          'pooled Zymo DNA Clean & Concentrator plus 0.8x AMPure XP (SM p. 5) versus pooled 1x AMPure (guide step 55); and only a custom n7-loaded Tn5 in the SM, whereas the guide also allows dual-loaded Illumina Tn5. '
          'These are differences between a general guide and the study methods, not established publication errors.')

TITLE="sci-Space — native independent transcript and DNA-hash populations"
NOTES="01_sci_space.html"
SOURCE = ('<a href="https://doi.org/10.1126/science.abb9536">Srivatsan et al., Science (2021)</a>. '
          'Published Supplementary Methods and cited grid and two-level sci-RNA-seq guides.')
CAVEAT = (
    "The transcript and grid-hash molecular examples are inferred from the study, its cited two-level "
    "sci-RNA-seq guide and the grid-oligo order. The exact study RT and PCR index members, the loaded "
    "Tn5 order and the section-hash junction remain open. "
    + HISTORICAL_SOURCE_NOTICES
)
CELL=feature("sci_space.rt","cell_barcode","combinatorial",group="sci_space.cell",part="RTwell")
UMI=feature("sci_space.umi","umi","random")
IDX5=feature("sci_space.pcr5","sample_index","unknown",group="sci_space.cell",part="PCRwellP5index",note="Secondcellindex allocation, not spatial/section identity")
IDX7=feature("sci_space.pcr7","sample_index","unknown",group="sci_space.cell",part="PCRwellP7index",note="PairedP5/P7members identify PCRwell")
SPOT=feature("sci_space.spot","spatial_barcode","whitelist",group="sci_space.position",part="spot",whitelist="cited2021grid oligo panel")
SECTOR=feature("sci_space.sector","spatial_barcode","whitelist",group="sci_space.position",part="sector",whitelist="cited2021grid oligo panel")
SECTION=feature("sci_space.section","sample_index","unknown",note="Slide/section hash on independent DNA molecule; not PCRindex")
HASH_PREFIX = nx.ADAPTOR_S7
V2_EXAMPLE = "AATTAATAAC"
V2_SOURCE = "https://zenodo.org/records/4698159/files/Oligo_layout_2.zip?download=1"
INDEX_SOURCE = (
    "sci-Space Supplementary Methods pp. 4–5, ref. 39 and Cao et al. 2017, "
    "Supplementary Methods pp. 38–39, two-level indexing"
)
KINDS=("transcript","spot","sector","section")
def hash_parts(kind, barcode=None):
 if kind == "section":
     return [role("Native section-hash sequence and capture tail unassigned", molecular_feature=SECTION)]
 return [
     Segment("Grid N7 prefix", HASH_PREFIX),
     Segment(kind + " barcode", barcode or "N" * 10, "cbc", placeholder=barcode is None,
             feature=SPOT if kind == "spot" else SECTOR),
     Segment("sourceBanchor(C/G/T)", "B", placeholder=True),
     Segment("sourcepoly(A)32", "A" * 32),
 ]
def grid_scene():
 sc=Scene()
 for k in ("spot","sector"):sc.strand(k,hash_parts(k), label="Printed " + k + " DNA-hash family")
 return sc

def native_populations(*,section=False,grid=False):
 sc=Scene();sc.strand("RNA",[role("endogenous polyadenylated RNA; physical U")],label="independent RNA population")
 if section:sc.strand("sectionDNA",hash_parts("section"),label="independent slide/sectionDNAhash")
 if grid:
  for k in ("spot","sector"):sc.strand(k+"DNA",hash_parts(k, V2_EXAMPLE if k == "spot" else None),label="independent "+k+" DNA hash")
 return sc
RT_HANDLE = "ACGACGCTCTTCCGATCT"
RT_PRECEDENT = (
    "sci-Space Supplementary Methods p. 4, refs. 38–39 and Cao et al. 2017, "
    "Supplementary Methods p. 37, two-level indexing"
)


def rt_end(hash_kind=None, barcode=None):
    anchor_feature = SPOT if hash_kind == "spot" else SECTOR if hash_kind == "sector" else None
    return [
        Segment("reference sci-RNA-seq RT handle", RT_HANDLE, "r1", inferred=True),
        Segment("UMI window", "N" * 8, "umi", placeholder=True, feature=UMI, inferred=True),
        Segment("RT well barcode", "N" * 10, "cbc", placeholder=True, feature=CELL, inferred=True),
        Segment("reference dT30", "T" * 30, inferred=True),
        Segment("V anchor", "V", placeholder=True, inferred=True,
                note="Representative V pairs to the published hash B." if hash_kind else "Exact target register is unassigned."),
        Segment("N anchor", revcomp(barcode[-1]) if barcode else "N",
                placeholder=barcode is None, inferred=True, feature=anchor_feature,
                note="Pairs to the last hash base in the illustrated register." if hash_kind else "Exact target register is unassigned."),
    ]


def hash_capture_scene(kind):
    sc = Scene()
    barcode = V2_EXAMPLE if kind == "spot" else None
    sc.strand("hash", hash_parts(kind, barcode), label="source " + kind + " DNA template")
    sc.anneal("primer", rt_end(kind, barcode), to="hash",
              pair=("reference dT30", "sourcepoly(A)32"),
              label="inferred reference RT primer at the hash boundary")
    sc.arrow("primer", "Copy toward the hash 5′ end")
    return sc


def indexed_rt_material():
    unplaced = Scene()
    unplaced.strand("transcripts", [role("RNA transcripts")], label="RNA carried into RT")
    unplaced.strand("section", hash_parts("section"), label="Section DNA carried into RT")
    return (*hash_capture_scene("spot").rows(), Row(), *hash_capture_scene("sector").rows(),
            Row(), *unplaced.rows())


def copy_parts(kind):
    if kind == "transcript":
        return [*rt_end(), role("antisense transcript cDNA")]
    if kind == "section":
        return [*rt_end(), role("copied section hash; tail and junction open", molecular_feature=SECTION)]
    barcode = V2_EXAMPLE if kind == "spot" else None
    identity = SPOT if kind == "spot" else SECTOR
    return [
        *rt_end(kind, barcode),
        Segment("remaining nine bases of the copied " + kind + " barcode",
                revcomp(barcode[:-1]) if barcode else "N" * 9, "cbc",
                placeholder=barcode is None, feature=identity, inferred=True),
        Segment("Copied grid N7 prefix", revcomp(HASH_PREFIX), "r2", inferred=True),
    ]


def copies(duplex=False):
    sc = Scene()
    for kind in KINDS:
        parts = copy_parts(kind)
        if duplex:
            add_duplex(sc, kind, parts, "Double-stranded " + kind + " copy")
        else:
            sc.strand(kind, parts, label="First " + kind + " copy")
        if not duplex and kind in ("spot", "sector"):
            sc.junction(kind, "N anchor", "remaining nine bases of the copied " + kind + " barcode",
                        "Primer extension boundary")
    sc.strand("prior molecules", [role("Original RNA, original DNA hashes, residual primers and off-products")],
              label="Other populations")
    return sc


N7 = [
    Segment("N7 PCR site", nx.S7, "r2", inferred=True),
    Segment("Mosaic end", nx.ME, "r2", inferred=True),
]
P5_PRIMER = Construct([
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("i5", "N" * 10, "cbc", placeholder=True, feature=IDX5, inferred=True),
    Segment("Read 1 upstream arm", il.TRUSEQ_READ1.removesuffix(RT_HANDLE), "r1", inferred=True),
    rt_end()[0],
], name="Indexed P5 family")
P7_PRIMER = Construct([
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("i7", "N" * 10, "cbc", placeholder=True, feature=IDX7, inferred=True),
    N7[0],
], name="Indexed P7 family")


def transcript_gap():
    return Segment("Nine-base distal transcript tract", "N" * nx.TAGMENTATION_GAP,
                   placeholder=True, inferred=True)


def transcript_tagment_state(*, filled=False):
    transcript = copy_parts("transcript")
    sc = Scene()
    if filled:
        add_duplex(sc, "transcript", [*transcript, transcript_gap(), *complement_segments(N7)],
                   "Retained transcript fragment with filled N7 end")
    else:
        sc.strand("transcript", transcript, label="RT end to recessed transcript 3′ end")
        sc.anneal("transcript complement", [*N7, *complement_segments([*transcript, transcript_gap()])],
                  to="transcript", pair=(transcript[0].name + "'", transcript[0].name),
                  unpaired=(transcript[-1].name + "'",), label="Transferred N7 on transcript complement")
        sc.anneal("short ME strand", [Segment("Non-transferred ME complement", nx.ME_RC, "r2",
                                              inferred=True)],
                  to="transcript complement", pair=("Non-transferred ME complement", N7[1].name),
                  label="", above=True)
        sc.stack("transcript", "short ME strand", "transcript complement")
        sc.same_line("transcript", "short ME strand", inner_ends=False)
        sc.footer("9-nt gap at the recessed transcript end", "transcript complement",
                  transcript_gap().name + "'")
    for kind in ("spot", "sector"):
        add_duplex(sc, kind, copy_parts(kind), "Compatible uncleaved " + kind + " copy")
    sc.strand("section", copy_parts("section"),
              label="Section copy, opposite-end handoff unresolved")
    sc.strand("other fragments", [role("Other cut fragments and original templates")],
              label="Unassigned populations")
    return sc


def final_library(kind):
    if kind == "transcript":
        insert = [*copy_parts(kind), transcript_gap(), *complement_segments(N7)]
    elif kind in ("spot", "sector"):
        insert = [*copy_parts(kind)[:-1], *complement_segments(N7)]
    else:
        raise ValueError(f"No finished library geometry for {kind}")
    opposite_arm = complement_segments(list(P7_PRIMER)[:-1])
    return Construct([*P5_PRIMER, *insert[1:], *opposite_arm], name="Inferred " + kind + " library")


FINAL_LIBRARY = final_library("transcript")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"], sp.TRUSEQ["I2"], sp.NEXTERA["R2"])
SEQUENCING_ENDING = (
    "The study reports NextSeq 500 onboard primers. The arrows show compatible primer contacts "
    "inferred from the drawn libraries. Exact study index members and the section-hash "
    "Read 2 primer register remain open. Poly(A) trimming follows index assignment."
)
READ_LENGTHS = dict(zip(sp.ROLES, (18, 10, 10, 52), strict=True))
READ_USES = dict(zip(sp.ROLES, ("extract", "demultiplex", "demultiplex", "extract_then_include"), strict=True))



def section_library_parts():
    # The sequenced section daughter shares the indexed PCR (Supplementary
    # Methods p. 5). Only the ordered primer ends can be placed here.
    return [
        *P5_PRIMER,
        *rt_end()[1:3],
        role("Section hash, capture register and distal primer contact open",
             molecular_feature=SECTION),
        *complement_segments(list(P7_PRIMER)),
    ]

def library_state():
    sc = Scene()
    for kind in ("transcript", "spot", "sector"):
        add_duplex(sc, "daughter " + kind, list(final_library(kind)), "Indexed " + kind + " daughter")
    sc.strand("section", section_library_parts(), label="Inferred section daughter with shared PCR ends")
    sc.strand("other fragments", [role("Original templates, residual copies and off-products")],
              label="Unassigned populations")
    return sc


def oligos():
    for kind in ("spot", "sector"):
        yield oligo("Published " + kind + " DNA hash family",
                    hash_parts(kind, V2_EXAMPLE if kind == "spot" else None))
    yield oligo("Same-method indexed RT primer reference", rt_end())
    yield oligo("Compatible transferred N7 arm", N7)
    yield oligo("Cited P5 PCR family", P5_PRIMER)
    yield oligo("Cited P7 PCR family", P7_PRIMER)


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE);inp,out,op,clean=tools(g)
 tissue=g.input("tissue","freshfrozen embryosection selectedSlides1–6",MaterialKind.BIOLOGICAL,state=native_populations(),primary=True)
 section=inp("section_hash","Independent slide-specific DNA hash; capture-ready tail open",MaterialKind.OLIGO)
 buffer=inp("permeabilization","cold IGEPAL/RNaseinhibitor permeabilization buffer+DAPI",MaterialKind.CONDITION)
 labelled=op("section_label","Permeabilize and introduce independent sectionDNAhash",StepKind.BINDING,((tissue,InputRole.TEMPLATE),(section,InputRole.STRUCTURAL),(buffer,InputRole.CONDITION)),native_populations(section=True))
 grid=inp("grid","printed agarose grid with independent spot/sectorDNAhashes and SYBRfiducials",MaterialKind.OLIGO,grid_scene())
 labelled=op("grid_transfer","Diffuse gridDNAhashes into nuclei; image tissue/gridregistration",StepKind.BINDING,((labelled,InputRole.TEMPLATE),(grid,InputRole.STRUCTURAL)),native_populations(section=True,grid=True))
 pfa=inp("pfa","scrape sourceSlides1–6 into4%PFA;15min onice",MaterialKind.CONDITION)
 fixed=op("fix","Scrape and fix labeled nuclei; no Slides7–14sonication branch imposed",StepKind.CHEMICAL_CONVERSION,((labelled,InputRole.TEMPLATE),(pfa,InputRole.CONDITION)),labelled.state)
 fixed=clean("nuclei_recovery","800g10min pellet;NSBpool;flashfreeze",fixed)
 perm=inp("thaw_perm","thaw/pellet;NSB0.25%Triton3min;pellet/resuspend;12secsonication foraggregates",MaterialKind.CONDITION)
 nuclei=op("permeabilize","Recover and permeabilize nuclei before indexedRTallocation",StepKind.PERMEABILIZATION,((fixed,InputRole.TEMPLATE),(perm,InputRole.CONDITION)),fixed.state)
 primer=g.input("rt_primer", "Indexed 25 µM oligo(dT); inferred same-method reference",
                MaterialKind.OLIGO, state=Construct(rt_end()), source=RT_PRECEDENT, inferred=True)
 dntp=inp("rt_dntp", "0.25 µl of 10 mM dNTP mix per well", MaterialKind.CONDITION)
 loaded=op("rt_anneal", "Prepare indexed RT wells (55 °C for 5 min, then ice)",
           StepKind.HYBRIDIZATION, ((nuclei,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),
                                    (dntp,InputRole.CONDITION)),
           indexed_rt_material())

 rt=inp("ssiv","SuperscriptIV ramp10/20/30/40/50°C2mineach,55°C15min")
 first=op("rt","INFERRED register — copy RNA and each separate DNA hash from the resident RT primer",StepKind.REVERSE_TRANSCRIPTION,((loaded,InputRole.TEMPLATE),(loaded,InputRole.SELF_PRIMER),(rt,InputRole.CATALYST)),copies())
 peers=inp("peer_rt_wells","other independent indexedRTnuclear populations",MaterialKind.MOLECULAR,copies())
 pooled=op("pool_rt","Pool indexedRTwells,filtercap,DAPIstain",StepKind.POOL,((first,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),copies())
 sort=inp("sort_rule","Slides1–6:FACS200nuclei per96PCRwell;8RTplates. IndependentSlides7–14dilution250notthisbranch",MaterialKind.SELECTION)
 seeded=out("seeded","200sorted nuclei per downstream well",copies());other=out("unallocated","other/unallocated poolednuclei; fate unassigned",copies())
 g.react("redistribute","Sort independently sampled200nucleus wellallocations",StepKind.SELECTION,((pooled,InputRole.TEMPLATE),(sort,InputRole.SELECTION)),(seeded,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,"Unallocated nuclear population is not a fabricated alternative-cohort branch or computational QC discard."))
 second=inp("second_mix","NEBmRNAsecondstrand mix16°C150min")
 ds=op("second_strand","Second-strand synthesis on actual separate first-copy molecules",StepKind.EXTENSION,((seeded,InputRole.TEMPLATE),(second,InputRole.CATALYST)),copies(True))
 adapter = loaded_tn5_adapter(N7, mosaic_end=N7[1].name,
                              label="Inferred transferred N7 strand", mod5="")
 transposome = g.input("n7_transposome", "Custom N7-only transposome; compatible arm",
                       MaterialKind.ADAPTER, state=adapter, inferred=True,
                       source="sci-Space Supplementary Methods p. 5 and cited two-level/grid guides")
 tn5 = inp("tn5", "Study tagmentation at 55 °C for 5 minutes")
 tagged = op("tagment", "Tagment double-stranded cDNA with custom N7-loaded Tn5",
             StepKind.TAGMENTATION,
             ((ds, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)),
             transcript_tagment_state())
 stop=inp("zymo_stop","12µlZymoDNAbindingbuffer5minRT",MaterialKind.CONDITION)
 tagged=op("stop_tagment","Stop native tagmentation before physical recovery",StepKind.QUENCHING,((tagged,InputRole.TEMPLATE),(stop,InputRole.CONDITION)),tagged.state)
 tagged=clean("tag_cleanup","Recover tagmented material in 17 µL EB after AMPure cleanup",tagged)
 pcr_input=out("index_pcr_input","16 µL of eluate allocated to index PCR",tagged.state)
 retained_eluate=out("tag_cleanup_remainder","Eluate outside the 16 µL PCR allocation",tagged.state)
 allocation_source="Published sci-Space Supplemental Methods pp. 4–5, library preparation"
 g.react("allocate_index_pcr","Transfer 16 µL of the recovered 17 µL eluate to the index PCR plate",
         StepKind.SPLIT,((tagged,InputRole.TEMPLATE),),(pcr_input,retained_eluate),
         changes_molecule=False,source=allocation_source)
 g.mark_terminal(Terminal(retained_eluate.id,Disposition.UNRESOLVED,
                         "The defining supplement does not assign a downstream fate to the residual eluate."))
 g.declare_reviewed_scope(("allocate_index_pcr",pcr_input.id,retained_eluate.id),allocation_source)
 f = g.input("p5", "Indexed P5 primer family", MaterialKind.OLIGO,
             state=P5_PRIMER, source=INDEX_SOURCE, inferred=True)
 r = g.input("p7", "Indexed P7 primer family", MaterialKind.OLIGO,
             state=P7_PRIMER, source=INDEX_SOURCE, inferred=True)
 mix=inp("pcr_mix","20 µL NEBNext High-Fidelity master mix (M0541L)",MaterialKind.MOLECULAR)
 initial_enzyme=out("pcr_initial_enzyme","Polymerase in the NEBNext master mix",kind=MaterialKind.CATALYST)
 initial_components=out("pcr_initial_components","Other components of the same master mix")
 g.react("pcr_mix_inventory","Identify co-present master mix contributions",StepKind.GENERIC,
         ((mix,InputRole.TEMPLATE),),(initial_enzyme,initial_components),
         changes_molecule=False,source=allocation_source)
 extended = out("initial_extension_out", "DNA after the initial extension",
                transcript_tagment_state(filled=True))
 carried_f = out("p5_in_well", "P5 primer carried into cycling", P5_PRIMER, MaterialKind.OLIGO)
 carried_r = out("p7_in_well", "P7 primer carried into cycling", P7_PRIMER, MaterialKind.OLIGO)
 enzyme=out("pcr_enzyme_in_well","Polymerase carried into cycling",kind=MaterialKind.CATALYST)
 components=out("pcr_components_in_well","Other master mix components carried into cycling")
 g.react("initial_extension","Extend the tagged eluate at 75 °C for 3 minutes",
         StepKind.EXTENSION,((pcr_input,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),
                             (r,InputRole.STRUCTURAL),(initial_enzyme,InputRole.CATALYST),
                             (initial_components,InputRole.STRUCTURAL)),
         (extended,carried_f,carried_r,enzyme,components), source=allocation_source)
 program=inp("pcr_program","18 cycles at 98/66/72 °C with 1-minute extension",MaterialKind.CONDITION)
 g.declare_reviewed_scope(("pcr_mix_inventory",program.id),allocation_source)
 amp=out("amplified","perPCRwell indexed transcript/hash libraries",library_state(),MaterialKind.LIBRARY)
 g.react("pcr","INFERRED — amplify the extended tagged populations in the same well",StepKind.PCR,
         ((extended,InputRole.TEMPLATE),(carried_f,InputRole.STRUCTURAL),
          (carried_r,InputRole.STRUCTURAL),(enzyme,InputRole.CATALYST),
          (components,InputRole.STRUCTURAL),(program,InputRole.CONDITION)),(amp,),
         geometry=StrandPCRGeometry(
             extended.state,
             tuple(contact for kind in ("transcript", "spot", "sector") for contact in (
                 PCRStrandContact(kind + " complement", carried_f.id, P5_PRIMER, len(RT_HANDLE)),
                 PCRStrandContact(kind, carried_r.id, P7_PRIMER, len(nx.S7)),
             )),
             "Compatible local contacts inferred from the carried RT handle and N7 ends. "
             "Transcript receives the N7 arm by tagmentation. Intact grid hashes already carry it."))
 peerlibs=inp("peer_pcr_wells","other independently indexedPCRwelllibraries",MaterialKind.LIBRARY,library_state())
 pool=out("pooled_libraries","physically pooledPCRwell libraries",library_state(),MaterialKind.LIBRARY)
 g.react("pool_pcr","Pool actual PCRwell libraries",StepKind.POOL,((amp,InputRole.TEMPLATE),(peerlibs,InputRole.TEMPLATE)),(pool,),changes_molecule=False)
 pool=clean("concentrate","Zymo DNA Clean & Concentrator recovery",pool)
 pool=clean("final_cleanup","Recover the pooled library with 0.8× AMPure",pool)
 qubit=out("library_qubit","Qubit concentration aliquot",kind=MaterialKind.QC)
 sizing=out("library_tapestation","TapeStation fragment-size aliquot",kind=MaterialKind.QC)
 retained=out("retained_library","Purified library retained for sequencing",pool.state,MaterialKind.LIBRARY)
 g.react("allocate_final_qc","Withdraw separate concentration and size QC aliquots",
         StepKind.SPLIT,((pool,InputRole.TEMPLATE),),(qubit,sizing,retained),
         changes_molecule=False)
 assay_source = "Published sci-Space Supplemental Methods p. 5, Sequencing"
 for key, aliquot, instrument in (
     ("qubit", qubit, "Qubit fluorometer"),
     ("tapestation", sizing, "TapeStation D1000 DNA ScreenTape"),
 ):
  assay = g.input("final_" + key + "_assay", instrument, MaterialKind.CONDITION,
                  source=assay_source)
  observed = g.product("final_" + key + "_result", f"Library measurement by {instrument}",
                       MaterialKind.QC)
  step = "measure_final_" + key
  g.react(step, f"Measure the analytical aliquot with {instrument}", StepKind.GENERIC,
          ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)), (observed,),
          changes_molecule=False, source=assay_source)
  g.mark_terminal(Terminal(observed.id, Disposition.QC, "Independent analytical aliquot."))
  g.declare_reviewed_scope((assay.id, step), assay_source)
 g.declare_reviewed_scope(("allocate_final_qc",retained.id),assay_source)
 run_source = "Published sci-Space Supplemental Methods p. 5, Sequencing"
 loading = g.input("nextseq_prep_conditions", "Source library denaturation and dilution to 2 pM",
                   MaterialKind.CONDITION, source=run_source)
 strands = Scene()
 for kind in ("transcript", "spot", "sector"):
  library = final_library(kind)
  strands.strand(kind + " plus", list(library), label="Denatured " + kind + " strand")
  strands.strand(kind + " minus", complement_segments(list(library)), label="Complementary " + kind + " strand")
 strands.strand("section", section_library_parts(), label="Denatured section daughter with shared PCR ends")
 ready = out("nextseq_loading_library", "Denatured 2 pM library ready for NextSeq", strands,
             MaterialKind.LIBRARY)
 g.react("prepare_nextseq_loading", "Denature and dilute the library to 2 pM",
         StepKind.GENERIC, ((retained,InputRole.TEMPLATE),(loading,InputRole.CONDITION)),(ready,),
         changes_molecule=False,source=run_source)
 g.declare_reviewed_scope((loading.id,"prepare_nextseq_loading",ready.id),run_source)
 g.sequence(ready, SequencingPlan(library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
                                  acquired_roles=sp.ROLES, read_lengths=READ_LENGTHS,
                                  read_uses=READ_USES, limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(("tissue","section_hash","permeabilization","section_label","grid","grid_transfer","pfa","fix","nuclei_recovery_selection","nuclei_recovery","thaw_perm","permeabilize","rt_primer","rt_dntp","rt_anneal","ssiv","rt","peer_rt_wells","pool_rt","sort_rule","redistribute","second_mix","second_strand","n7_transposome","tn5","tagment","zymo_stop","stop_tagment","tag_cleanup_selection","tag_cleanup","p5","p7","pcr_mix","initial_extension","pcr","peer_pcr_wells","pool_pcr","concentrate_selection","concentrate","final_cleanup_selection","final_cleanup","final_cleanup_out"),SOURCE)
 return g.require_publishable()
