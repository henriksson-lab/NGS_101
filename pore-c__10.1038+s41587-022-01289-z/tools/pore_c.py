"""Molecular model for restriction-enzyme Pore-C."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      annotation_rows, complement_segments)
from restriction import RestrictionEnzyme
from endprep import LigationJunction, dA_tailed_scene, repair_and_dA_tail
from adapter_ligation import reported_adapter_end
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

def seg(name,top,tag=None,**kw): return Segment(name,top,tag,**kw)

NLAIII=RestrictionEnzyme('NlaIII','CATG',4,0)
MYC_NLAIII_FLANK = Segment(
    'MYC reference flank', 'GTAGGCGCGCGTAGTTAATT',
    note='GRCh38 chr8:127735837–127735856, immediately upstream of a CATG site'
)
MYC_REFERENCE_URL = (
    'https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&amp;position=chr8%3A127735837-127735860'
)

def chromatin_locus(letter):
    return Construct([
        seg(f'locus {letter} left','X'*12,placeholder=True),
        *([MYC_NLAIII_FLANK] if letter == 'A' else []),
        seg(f'NlaIII site {letter}',NLAIII.site,'me'),
        seg(f'locus {letter} right','X'*12,placeholder=True),
    ],name=f'crosslinked locus {letter}')

def chromatin_rows():
    out=[]
    for letter in 'ABC':
        out.extend(rows(chromatin_locus(letter),f'proximal locus {letter}'))
    return out
def restriction_fragment_scene(letter):
    """One physical NlaIII product with its enzyme-derived 3-prime overhang."""
    body = [seg(f'restriction fragment {letter} remainder', 'X'*24, placeholder=True)]
    if letter == 'A':
        body.append(MYC_NLAIII_FLANK)
    anchor = body[-1]
    over=seg(f'{letter} cohesive {NLAIII.overhang} end',NLAIII.overhang,'me')
    sc=Scene(); sc.strand('top',[*body,over],label=f'fragment {letter}')
    sc.anneal('bottom',complement_segments(body),to='top',
              pair=(anchor.name+"'",anchor.name),label=f'fragment {letter}')
    sc.mark('top',over.name,f'NlaIII {NLAIII.end} overhang')
    return sc

def digested_rows():
    out=[]
    for letter in 'ABC':
        out.extend(restriction_fragment_scene(letter).rows())
    return out
CONCATEMER=Construct([
    seg('contact fragment A','X'*24,placeholder=True), MYC_NLAIII_FLANK,
    seg('A-B NlaIII ligation junction',NLAIII.site,'me'),
    seg('contact fragment B','X'*24,placeholder=True),seg('B-C NlaIII ligation junction',NLAIII.site,'me'),
    seg('contact fragment C','X'*24,placeholder=True),
],name='multiway Pore-C concatemer')
DA_CONCATEMER=repair_and_dA_tail(CONCATEMER)
TA_JUNCTION=LigationJunction('T','A')
FINAL_LIBRARY=Construct([
    seg('left motor-loaded ONT adapter','[ONT ligation adapter]','r1',placeholder=True),
    seg('left T:A junction',TA_JUNCTION.adapter_overhang,
        bottom=TA_JUNCTION.insert_overhang,inferred=True),*CONCATEMER.segments,
    seg('right A:T junction',TA_JUNCTION.insert_overhang,
        bottom=TA_JUNCTION.adapter_overhang,inferred=True),
    seg('right ONT adapter','[ONT ligation adapter]','r2',placeholder=True),
],name='Pore-C nanopore library')

def rows(con,label=''):
    unknown=tuple(s.name+"'" for s in con if s.is_role_token())
    return [*Scene.duplex(list(con),label=label,unpaired=unknown).rows(),*annotation_rows(con)]

LSK109_GUIDE = ("https://ostr.ccr.cancer.gov/wp-content/uploads/2023/06/"
                "gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf")
LSK109_SCOPE = ("ONT SQK-LSK109 Genomic DNA by Ligation, GDE_9063_v109_revAJ_14Aug2019, "
                "pp. 7–11, period comparator for the kit named in the paper. "
                "The exact study revision remains open.")


def final_scene():
    unknown = tuple(s.name + "'" for s in FINAL_LIBRARY if s.is_role_token())
    sc = Scene.duplex(list(FINAL_LIBRARY), label='Pore-C', unpaired=unknown)
    sc.junction('top', 'left T:A junction', 'contact fragment A', 'inferred seal')
    sc.junction('bottom', "left motor-loaded ONT adapter'", "left T:A junction'", 'inferred seal')
    sc.junction('top', 'right A:T junction', 'right ONT adapter', 'inferred seal')
    sc.junction('bottom', "contact fragment C'", "right A:T junction'", 'inferred seal')
    return sc


def final_rows():
    return [*final_scene().rows(), *annotation_rows(FINAL_LIBRARY)]


def lsk109_geometry(substrate=None):
    if substrate is None:
        substrate = dA_tailed_scene(DA_CONCATEMER)
    return reported_adapter_end(
        "SQK-LSK109 Adapter Mix (AMX)", kind="cohesive", polarity="3-prime",
        terminal_sequence="T", inferred=True, substrate_scenes=(substrate,),
        statement=(LSK109_SCOPE + ": direct ligation of AMX to dA-tailed DNA with Quick "
                   "T4 ligase supports a compatible 3′ dT end. Exact adapter strands, "
                   "motor assembly and end occupancy remain open."))

INITIAL_NAME='Formaldehyde-crosslinked proximal chromatin'
INITIAL_ROWS=tuple(chromatin_rows())

def workflow():
    wf=Workflow(MolecularState(INITIAL_NAME,INITIAL_ROWS))
    wf.react('SDS denaturation (65 °C, 10 min) and detergent quench, then NlaIII digest in nuclei (1 U/µl, 37 °C, 18 h)',digested_rows(),
             note='NlaIII cuts CATG and exposes mutually compatible cohesive ends while spatial contacts remain crosslinked (ONT extraction protocol v5, Day 1).')
    ligrows=rows(CONCATEMER,'multiway contact')
    # Exact covalent boundaries are owned by Scene junction markers.
    sc=Scene.duplex(list(CONCATEMER),label='multiway contact')
    sc.junction('top','A-B NlaIII ligation junction','contact fragment B','proximity ligation')
    sc.junction('top','B-C NlaIII ligation junction','contact fragment C','proximity ligation')
    ligrows=[*sc.rows(),*annotation_rows(CONCATEMER)]
    wf.react('Heat-inactivate NlaIII (65 °C, 20 min); T4 DNA ligase in intact crosslinked nuclei (16 °C, 6 h)',ligrows,
             note='Compatible ends from several proximal loci become one chimeric dsDNA polymer. ONT protocol v5 "Proximity ligation A with heat denaturation"; enzymes not heat-labile at 65 °C (e.g. HindIII) use SDS/detergent inactivation instead.')
    wf.react('Proteinase K/SDS reverse-crosslinking (56 °C, 18 h); phenol:chloroform extraction and ethanol precipitation',rows(CONCATEMER,'released concatemer'),
             note='The covalent multiway DNA concatemer is released intact; no PCR is performed.')
    tailed = dA_tailed_scene(DA_CONCATEMER)
    wf.react('SPRI size selection (>1.5 kb), then repair and dA-tailing',tailed.rows(),
             note='Published Methods and GEO use >1.5 kb SPRI selection and SQK-LSK109. '
                  'The ONT guide for that kit supplies the same-kit end-prep reference.')
    wf.react('INFERRED — recover the end-prepared concatemer from beads',
             tailed.rows(),
             note='Rev AJ recommends this cleanup but permits direct entry into ligation. '
                  'The path shown includes cleanup and its use in the study remains unassigned.')
    wf.ligate_adapter('INFERRED — attach SQK-LSK109 AMX', lsk109_geometry(tailed), final_rows(),
                      name='Pore-C AMX-ligated product',
                      note='The inferred dA/dT junction geometry applies at a successfully '
                           'adapted end. Adapter occupancy and exact lot remain open.')
    return wf

def protocol_graph():
    source="Defining source: https://doi.org/10.1038/s41587-022-01289-z"
    vendor=LSK109_SCOPE
    graph=ProtocolGraph("Pore-C",authority=source)
    chromatin=graph.input("chromatin","formaldehyde-crosslinked proximal chromatin",
                          MaterialKind.BIOLOGICAL,state=tuple(chromatin_rows()),primary=True)
    nla=graph.input("nlaiii","NlaIII restriction enzyme",MaterialKind.CATALYST)
    fragments=graph.product("restriction_fragments","crosslinked NlaIII restriction fragments",
                            MaterialKind.MOLECULAR,state=tuple(digested_rows()))
    graph.react("digest","Digest SDS-denatured, detergent-quenched crosslinked chromatin with NlaIII (37 °C, 18 h)",StepKind.DIGESTION,
                ((chromatin,InputRole.TEMPLATE),(nla,InputRole.CATALYST)),(fragments,))
    ligase=graph.input("t4_ligase","T4 DNA ligase",MaterialKind.CATALYST)
    concatemer=graph.product("crosslinked_concatemer","crosslinked multiway proximity concatemer",
                             MaterialKind.MOLECULAR,state=CONCATEMER)
    graph.react("proximity_ligation","Heat-inactivate NlaIII (65 °C, 20 min), then ligate proximal restriction fragments in intact nuclei (16 °C, 6 h)",
                StepKind.PROXIMITY_LIGATION,
                ((fragments,InputRole.TEMPLATE),(ligase,InputRole.CATALYST)),(concatemer,))
    proteinase=graph.input("proteinase_k","proteinase K and reverse-crosslink conditions",
                           MaterialKind.CATALYST)
    released=graph.product("released_concatemer","Intact concatemer in the reverse-crosslink mixture",
                           MaterialKind.MOLECULAR,state=CONCATEMER)
    graph.react("deproteinize","Reverse crosslinks with proteinase K/SDS (56 °C, 18 h)",
                StepKind.DEPROTEINIZATION,
                ((concatemer,InputRole.TEMPLATE),(proteinase,InputRole.CATALYST)),(released,))
    solvent=graph.input("extraction_solvent","Phenol–chloroform",MaterialKind.CONDITION)
    aqueous=graph.product("aqueous_concatemer","Transferred DNA-bearing aqueous phase",
                          MaterialKind.MOLECULAR,state=CONCATEMER)
    organic=graph.product("organic_waste","Excluded organic and interphase material",MaterialKind.WASTE)
    graph.react("extract_concatemer","Recover the aqueous phase after phenol–chloroform extraction",
                StepKind.EXTRACTION,
                ((released,InputRole.TEMPLATE),(solvent,InputRole.CONDITION)),(aqueous,organic))
    graph.discard(organic,"Excluded at aqueous phase transfer; exact carryover open.")
    ethanol=graph.input("precipitation_ethanol","Ethanol precipitation supplies",MaterialKind.SELECTION)
    recovered=graph.product("precipitated_concatemer","DNA recovered for long-fragment SPRI selection",
                            MaterialKind.MOLECULAR,state=CONCATEMER)
    liquid=graph.product("precipitation_waste","Excluded precipitation liquid",MaterialKind.WASTE)
    graph.react("precipitate_concatemer","Precipitate and recover the extracted DNA",StepKind.CLEANUP,
                ((aqueous,InputRole.TEMPLATE),(ethanol,InputRole.SELECTION)),(recovered,liquid))
    graph.discard(liquid,"Excluded during recovery of precipitated DNA; recovery remains open.")
    selector=graph.input("long_fragment_selection","SPRI beads selecting fragments >1.5 kb (published Methods; GEO GSE149117)",
                         MaterialKind.SELECTION)
    selected=graph.product("selected_concatemer","long selected multiway concatemer",
                           MaterialKind.MOLECULAR,state=CONCATEMER)
    rejected=graph.product("short_fragments","rejected short DNA fragments",MaterialKind.WASTE)
    graph.react("size_selection","SPRI-select purified concatemers >1.5 kb (published Methods; GEO GSE149117)",StepKind.SELECTION,
                ((recovered,InputRole.TEMPLATE),(selector,InputRole.SELECTION)),(selected,rejected))
    graph.discard(rejected,"short fragments are removed to preserve multi-contact molecules")
    endprep=graph.input("end_repair_mix","end-repair and dA-tailing enzymes",MaterialKind.CATALYST)
    tailed=graph.product("a_tailed_concatemer","end-repaired dA-tailed concatemer",
                         MaterialKind.MOLECULAR,state=dA_tailed_scene(DA_CONCATEMER))
    graph.react("end_prepare","End-repair and dA-tail the selected concatemer",StepKind.END_REPAIR,
                ((selected,InputRole.TEMPLATE),(endprep,InputRole.CATALYST)),(tailed,))
    endprep_beads = graph.input("endprep_cleanup_beads", "AMPure XP for the optional Rev AJ end-prep cleanup",
                                MaterialKind.SELECTION, inferred=True, source=vendor)
    cleaned_tailed = graph.product("cleaned_tailed_concatemer", "dA-tailed concatemer in the retained eluate",
                                   MaterialKind.MOLECULAR, state=tailed.state, inferred=True, source=vendor)
    endprep_waste = graph.product("endprep_cleanup_waste", "Removed end-prep supernatant, washes and beads",
                                  MaterialKind.WASTE, inferred=True, source=vendor)
    graph.react("recover_end_prepared",
                "INFERRED — recover the end-prepared concatemer from beads",
                StepKind.CLEANUP, ((tailed, InputRole.TEMPLATE), (endprep_beads, InputRole.SELECTION)),
                (cleaned_tailed, endprep_waste), changes_molecule=False, source=vendor,
                reason="Rev AJ recommends this cleanup and permits direct entry into ligation. "
                       "The path shown includes cleanup and its use in the study remains unassigned.")
    graph.discard(endprep_waste, "Removed while recovering the end-prepared DNA eluate.")
    adapter=graph.input("ont_adapter","SQK-LSK109 Adapter Mix (AMX)",MaterialKind.ADAPTER,
                        inferred=True,source=vendor)
    adapter_ligase = graph.input("ont_quick_t4_ligase", "Quick T4 DNA Ligase from the guide",
                                 MaterialKind.CATALYST, inferred=True, source=vendor)
    ligation_buffer = graph.input("ont_lnb", "Separate LSK109 Ligation Buffer (LNB)",
                                   MaterialKind.CONDITION, inferred=True, source=vendor)
    ligated = graph.product("amx_ligated", "AMX-ligated concatemers before cleanup",
                            MaterialKind.MOLECULAR, state=final_scene(), inferred=True, source=vendor)
    graph.react("adapter_ligation", "INFERRED — seal SQK-LSK109 AMX junctions",
                StepKind.LIGATION,
                ((cleaned_tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (adapter_ligase, InputRole.CATALYST), (ligation_buffer, InputRole.CONDITION)),
                (ligated,), geometry=lsk109_geometry(cleaned_tailed.state), source=vendor)
    cleanup = graph.input("ont_postligation_cleanup", "Guide-reference post-ligation AMPure XP",
                          MaterialKind.SELECTION, inferred=True, source=vendor)
    wash = graph.input("ont_postligation_wash", "Guide-reference LFB or SFB; study choice open",
                       MaterialKind.SELECTION, inferred=True, source=vendor)
    pellet = graph.product("ont_postligation_pellet", "Washed bead fraction retaining adapted concatemers",
                           MaterialKind.MOLECULAR,state=ligated.state,inferred=True,source=vendor)
    rejected = graph.product("ont_postligation_rejected", "Separated supernatant and washes",
                             MaterialKind.WASTE, inferred=True, source=vendor)
    graph.react("recover_amx_library", "INFERRED — retain ligated DNA on washed beads",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE),(cleanup,InputRole.SELECTION),
                                   (wash,InputRole.SELECTION)), (pellet,rejected),
                changes_molecule=False,source=vendor,
                reason="The guide permits short- or long-fragment buffer. Study-specific use is unassigned.")
    graph.discard(rejected, "Guide-reference workup fractions outside the retained beads.")
    eb = graph.input("ont_postligation_eb", "Guide-reference Elution Buffer",
                     MaterialKind.CONDITION,inferred=True,source=vendor)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=pellet.state,inferred=True,source=vendor)
    spent = graph.product("ont_spent_beads", "Separated beads after recovering the cleared eluate",
                          MaterialKind.WASTE)
    graph.react("elute_amx_library", "INFERRED — recover the cleared ligated DNA eluate",
                StepKind.EXTRACTION, ((pellet,InputRole.TEMPLATE),(eb,InputRole.CONDITION)),
                (library,spent),changes_molecule=False,source=vendor)
    graph.discard(spent,"Magnetically separated beads outside the recovered eluate.")
    graph.declare_reviewed_scope((wash.id,eb.id,"elute_amx_library"),vendor)
    graph.sequence(library,SequencingPlan(
        limitation="Nanopore sequencing is primer-free. The defining 2022 paper's Methods record SQK-LSK109; the same-kit ONT guide supports the inferred dA/dT attachment. The complete AMX structure and study revision remain open.",
        acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "Keep one read identity when splitting its alignment into fragment contacts"}))
    graph.declare_reviewed_scope((
        "chromatin","nlaiii","digest","t4_ligase","proximity_ligation","proteinase_k",
        "deproteinize","extraction_solvent","extract_concatemer","precipitation_ethanol",
        "precipitate_concatemer","long_fragment_selection","size_selection","end_repair_mix",
        "end_prepare", "endprep_cleanup_beads", "recover_end_prepared", "ont_adapter", "ont_quick_t4_ligase", "ont_lnb", "adapter_ligation",
        "ont_postligation_cleanup", "recover_amx_library", "library"), vendor)
    return graph.require_publishable()
