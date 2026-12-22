"""PARIS2016 adapter route with explicit physical RT primer, ss circle and source boundaries."""
from types import SimpleNamespace
from chemdraw import Construct,Row,Scene,Segment,feature,oligo,revcomp
from protocol_model import Drawing,molecule,role
from adapter_ligation import AdapterLigationGeometry
from circular import circularize_ssdna,CircularizationGeometry
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import DetailView,ProtocolGraph,InputRole,MaterialKind,StepKind,SequencingPlan,Terminal,Disposition
import seqprimers as sp
from paris_2018_oligos import oligos as later_oligos
TITLE='PARIS — psoralen analysis of RNA interactions and structures'
NOTES='01_paris.html'
SOURCE='Lu et al., Cell2016, <a href="https://doi.org/10.1016/j.cell.2016.04.028">doi:10.1016/j.cell.2016.04.028</a>; original mmc1 Steps1–3 and expressly inherited Flynn2016 icSHAPE Steps26–61, PMC4896316.'
SUMMARY=('The selected 2016 NextSeq library reports RNA-proximity fragments after tag-based '
         'duplicate removal and demultiplexing. Gapped or chimeric alignments identify the RNA '
         'partners. The physical run mask and primer placements remain open.')
CAVEAT='Three distinct source scopes: original2016 HeLa random-hexamer RT is a separate route; selected2016 HEK293/mES inherits Flynn2016 adapter priming;2018 comparison reagents remain outside actual graph molecules/read plans. INFERRED 3′-biotin linker: PARIS does not name the linker variant; Flynn2016 Step 26 (critical step) assigns the 3′-biotin linker to samples in which every RNA must be recovered (DMSO), while the 3′-ddC linker serves click-biotinylated NAI-N3 RNA. PARIS chimeras carry no click biotin, so streptavidin recovery (Flynn Steps 43–50) needs the 3′-biotin linker. INFERRED library: the P5-Solexa primer on the circle copies away from both iSp18 spacers, through the RT tags and the RNA chimera into the adapter, where P3-Solexa anneals; no spacer bypass is required. The physical read lengths and run mask of the NextSeq run are not printed.'
ADAPTER='AGATCGGAAGAGCGGTTCAG'
RT_BODY='AGATCGGAAGAGCGTCGTGGA'
RT_BIND='TACTGAACCGC'
P5='AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
P3='CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT'
INDEX=feature('paris_2016_sample','sample_index','unknown',note='4-base sample barcode; no historical member assigned')
UMI1=feature('paris_2016_tag_part1','umi','random',group='paris_2016_tag',part=1)
UMI2=feature('paris_2016_tag_part2','umi','random',group='paris_2016_tag',part=2)
def rt_parts():return [Segment('source DDDNN tag','DDDNN',placeholder=True,length_bp=5,feature=UMI1),Segment('source4nt sample barcode','NNNN',placeholder=True,length_bp=4,feature=INDEX),Segment('source N4 tag','NNNN',placeholder=True,length_bp=4,feature=UMI2),Segment('2016 RT body',RT_BODY),role('non-nucleotide iSp18 spacer1'),Segment('spacer-flanked BamHI tract','GGATCC'),role('non-nucleotide iSp18 spacer2'),Segment('adapter-binding RT arm',RT_BIND)]
# Compute the longest source-compatible3′ overlap instead of copying the blocked adapter suffix.
BIND_NT=max(n for n in range(1,len(RT_BIND)+1) if ADAPTER.endswith(revcomp(RT_BIND[-n:])))
def cdna_parts():return [*rt_parts(),Segment('copied upstream adapter sequence',revcomp(ADAPTER[:-BIND_NT])),role('RNA B-derived cDNA interval'),role('RNA A-derived cDNA interval')]
CDNA=Construct(cdna_parts(),name='PARIS actual2016 adapter-route first-strand cDNA')
def cdna_scene():
 sc=Scene();sc.strand('cDNA',list(CDNA),label='actual first-strand target',mod5='P',mod3='OH');return sc

def duplex_scene():
 sc=Scene();sc.strand('RNA A',[role('RNA partner A paired interval; variable extent')],label='RNA A');sc.strand('RNA B',[role('RNA partner B paired interval; variable extent')],label='independent RNA B')
 sc.note('RNA A','AMT crosslinked base-paired duplex; each duplex pairs variable endogenous sequences, not fixed 24-nt fragments.')
 return sc

LINKER_3PRIME='3′ biotin (inferred)'
def chimera_scene(*,adapted=False):
 parts=[role('RNA A fragment'),role('RNA B fragment')]
 if adapted:parts.append(Segment('inherited adapter core',ADAPTER))
 sc=Scene();sc.strand('chimera',parts,label='single covalent RNA chimera'+(' with adapter' if adapted else ''),mod3=LINKER_3PRIME if adapted else 'OH')
 sc.junction('chimera',parts[0].name,parts[1].name,'RNA proximity ligation')
 if adapted:
  sc.junction('chimera',parts[1].name,parts[2].name,'3′ adapter ligation')
 else:
  sc.ligation_end('chimera',parts[1].name,kind='single-strand',polarity='3-prime',
                  owner='substrate',text='RNA 3′ OH')
 return sc
def adapter_scene():
 sc=Scene()
 sc.strand('adapter',[Segment('adapter 5′ base',ADAPTER[:1]),
                      Segment('remaining adapter core',ADAPTER[1:])],
           label='Flynn 2016 linker; 3′-biotin variant inferred',mod5='rApp',mod3=LINKER_3PRIME)
 sc.ligation_end('adapter','adapter 5′ base',kind='single-strand',polarity='5-prime',
                 owner='adapter',text='5′-adenylated donor end')
 return sc


SEQ_PRIMERS=()
READ_LENGTHS=None
SEQUENCING_ENDING = (
    "The 2016 PARIS supplement reports multiplexed NextSeq. Preprocessing trims "
    "the 3′ adapter, collapses duplicate records while retaining their tag sequence, "
    "splits libraries by barcode and trims the 5′ adapter before alignment. "
    "Gapped and chimeric alignments are analysis outputs. The supplement prints no "
    "read lengths or index-read setting for the NextSeq run.")
SEQUENCING_INTRO=SEQUENCING_ENDING
SEQUENCING_UNAVAILABLE='The library structure is computed from the inherited primers; the NextSeq read lengths are not printed.'
READ_SPECS=tuple(sp.read_spec(x,None,'Not printed for the selected2016 route; no2018 or2015 run mask substituted','undetermined') for x in ('Read 1','Read 2','Index 1 (i7)','Index 2 (i5)'))
# INFERRED first copy of the closed cDNA circle: P5-Solexa anneals to the RT body
# and extends 5′-ward on the template, through the N4 tag, barcode and DDDNN tag,
# across the CircLigase junction into the RNA-derived cDNA and the copied adapter,
# then stops at iSp18 spacer 2. P3-Solexa's 3′ end is the reverse complement of
# the whole adapter core, so it anneals there on that first copy.
if not revcomp(P3).startswith(ADAPTER):
 raise ValueError('P3-Solexa no longer anneals across the adapter core')
FINAL_LIBRARY=Construct([
 Segment('P5-Solexa primer',P5,'p5',inferred=True),
 Segment('copied N4 tag','NNNN',placeholder=True,length_bp=4,feature=UMI2,inferred=True),
 Segment('copied 4nt sample barcode','NNNN','cbc',placeholder=True,length_bp=4,feature=INDEX,inferred=True),
 Segment('copied DDDNN tag','NNHHH',placeholder=True,length_bp=5,feature=UMI1,inferred=True),
 role('RNA A-derived interval'),role('RNA B-derived interval'),
 Segment('ligated adapter core',ADAPTER,'r2',inferred=True),
 Segment('P3-Solexa 5′ tail (reverse complement)',revcomp(P3)[len(ADAPTER):],'p7',inferred=True)],
 name='PARIS2016 inferred PCR library')
FINAL_CAPTION='INFERRED — first copy of the closed cDNA circle primed by P5-Solexa, then P3-Solexa across the adapter core; neither iSp18 spacer is copied.'
def oligos():return ('<b>Actual2016 selected adapter route; four-base index member unassigned</b>',oligo('2016 inherited RT-primer family',rt_parts(),five='5′-/5Phos/-'),oligo('2016 inherited linker (Flynn 3′-biotin variant, inferred)',[Segment('adapter core',ADAPTER)],five='5′-/5rApp/-',three='-/3Biotin/-3′'),oligo('2016 inherited P5-Solexa',[Segment('P5',P5)]),oligo('2016 inherited P3-Solexa',[Segment('P3',P3)]),'<b>Separate2016 HeLa random-hexamer route</b> —5′-/5phos/DDDNNXXXXNNNNNNTACCCTTCGCTTCACACACAAG/iSp18/GGATCC/iSp18/TACTGAACCGCNNNNNN-3′; XXXX=4nt sample barcode; firstN6 duplicate tag, terminalN6 RNA priming','<b>Later2018 comparator inventory only; not used in actual2016 graph/read plans</b>',*later_oligos())
def protocol_graph():
    """Build a psoralen contact graph from source-specific reagent choices."""
    source = SOURCE
    reagent="AMT psoralen"
    selection_label="12%native then20%urea2Dgel;excise crosslinkedRNA above diagonal"
    graph = ProtocolGraph(TITLE, authority=source)
    rna = graph.input("rna", "cellular RNA containing paired regions",
                      MaterialKind.BIOLOGICAL,
                      state=duplex_scene(), primary=True)
    crosslinker = graph.input("crosslinker", reagent + " 0.5 mg/ml in PBS; UV365 nm, 30 min on ice (mmc1 Step 1)",
                              MaterialKind.CONDITION)
    crosslinked = graph.product("crosslinked", reagent + "-crosslinked RNA duplexes",
                                MaterialKind.MOLECULAR,
                                state=duplex_scene())
    graph.react("crosslink", "Photocrosslink paired RNA with " + reagent,
                StepKind.CROSS_LINKING,
                ((rna, InputRole.TEMPLATE), (crosslinker, InputRole.CONDITION)),
                (crosslinked,))
    s1 = graph.input("s1_nuclease", "S1 nuclease in urea/SDS lysate, room temperature 10 min (mmc1 Step 1)",
                     MaterialKind.CATALYST)
    digested = graph.product("s1_digest", "S1-digested crosslinked lysate",
                             MaterialKind.MOLECULAR, state=crosslinked.state)
    graph.react("s1_extract", "Digest the crosslinked lysate with S1 nuclease",
                StepKind.DIGESTION,
                ((crosslinked, InputRole.TEMPLATE),(s1, InputRole.CATALYST)),(digested,))
    proteinase = graph.input("extraction_proteinase_k", "Proteinase K with SDS (50 °C, 30 min)",
                             MaterialKind.CATALYST)
    treated = graph.product("proteinase_treated_lysate", "Lysate containing crosslinked RNA and digest products",
                            MaterialKind.MOLECULAR, state=crosslinked.state)
    graph.react("digest_proteins", "Treat the S1-digested lysate with SDS and proteinase K",
                StepKind.DEPROTEINIZATION,
                ((digested, InputRole.TEMPLATE),(proteinase, InputRole.CATALYST)),(treated,))
    trizol = graph.input("trizol", "TRIzol RNA extraction supplies", MaterialKind.CONDITION)
    extracted = graph.product("extracted", "Recovered crosslinked RNA resuspended in water",
                              MaterialKind.MOLECULAR, state=crosslinked.state)
    excluded = graph.product("trizol_excluded", "Excluded TRIzol workup fractions", MaterialKind.WASTE)
    graph.react("trizol_extract", "Purify RNA with TRIzol and recover the RNA fraction",
                StepKind.EXTRACTION,
                ((treated, InputRole.TEMPLATE),(trizol, InputRole.CONDITION)),(extracted,excluded))
    graph.discard(excluded, "Excluded by physical extraction; class-specific recovery remains open.")
    fragmentation = graph.input("fragmentation_condition",
                                "ShortCut RNase III with MnCl2, 37 °C 20 min (mmc1 Step 2)",
                                MaterialKind.CATALYST)
    fragments = graph.product("fragments", "fragmented crosslinked RNA duplexes",
                              MaterialKind.MOLECULAR, state=crosslinked.state)
    graph.react("fragment", "Fragment the crosslinked RNA with RNase III", StepKind.FRAGMENTATION,
                ((extracted, InputRole.TEMPLATE),
                 (fragmentation, InputRole.CATALYST)), (fragments,))
    selector = graph.input("selector", selection_label, MaterialKind.SELECTION)
    selected = graph.product("selected", "enriched crosslinked RNA duplexes",
                             MaterialKind.MOLECULAR, state=fragments.state)
    rejected = graph.product("rejected", "nonselected RNA fragments", MaterialKind.WASTE)
    graph.react("select_duplexes", "Enrich crosslinked RNA duplexes",
                StepKind.SELECTION,
                ((fragments, InputRole.TEMPLATE), (selector, InputRole.SELECTION)),
                (selected, rejected))
    graph.discard(rejected, "does not retain the selected crosslinked duplex population")
    ligase = graph.input("proximity_ligase", "T4 RNA ligase 1 (NEB M0437M), room temperature 16–20 h; boiled 2 min to stop (mmc1 Step 3)",
                         MaterialKind.CATALYST)
    chimera = graph.product("chimera", "proximity-ligated RNA chimera",
                            MaterialKind.MOLECULAR, state=chimera_scene())
    graph.react("proximity_ligation", "Proximity-ligate the paired RNA fragments",
                StepKind.PROXIMITY_LIGATION,
                ((selected, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (chimera,))
    reversal = graph.input("photoreversal", "UV254 nm, 15 min on ice (mmc1 Step 3)",
                           MaterialKind.CONDITION)
    reversed_chimera = graph.product("reversed_chimera", "photoreversed RNA chimera",
                                     MaterialKind.MOLECULAR, state=chimera.state)
    graph.react("photoreverse", "Photoreverse the psoralen crosslink",
                StepKind.CHEMICAL_CONVERSION,
                ((chimera, InputRole.TEMPLATE), (reversal, InputRole.CONDITION)),
                (reversed_chimera,))
    adapter=graph.input("rna_adapter","Flynn 2016 5′App linker, 3′-biotin variant (inferred)",MaterialKind.ADAPTER,state=adapter_scene(),inferred=True)
    adapter_ligase=graph.input("adapter_ligase","T4 RNA ligase 1, high concentration (Flynn Step 26)",MaterialKind.CATALYST)
    ligation_condition=graph.input("adapter_ligation_condition","15% PEG8000, 25 °C 3 h (Flynn Step 26)",MaterialKind.CONDITION)
    tagged=graph.product("tagged_rna","adapter-tagged RNA chimera",MaterialKind.MOLECULAR,state=chimera_scene(adapted=True))
    graph.react("ligate_adapter","Ligate source adapter on selected2016 HEK293/mES route",StepKind.LIGATION,((reversed_chimera,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(adapter_ligase,InputRole.CATALYST),(ligation_condition,InputRole.CONDITION)),(tagged,),geometry=AdapterLigationGeometry.known(
        "single-strand", adapter.state, reversed_chimera.state,
        statement="The inherited ligation uses the adapter's 5′-adenylated donor end "
                  "and the chimera's 3′ OH. The 3′-biotin blocker is inferred from the Flynn Step 26 critical step."))
    rna_gel=graph.input("rna_gel","denaturingPAGE;PARIS retains>40nt inserts;FlynnSteps27–39",MaterialKind.SELECTION)
    sized=graph.product("sized_tagged_rna","gel-recovered adapter-tagged chimera",MaterialKind.MOLECULAR,state=tagged.state)
    free=graph.product("free_linker","gel-excluded linker/short RNA products",MaterialKind.WASTE)
    graph.react("rna_size_select","Gel-purify adapter-ligatedRNA",StepKind.SELECTION,((tagged,InputRole.TEMPLATE),(rna_gel,InputRole.SELECTION)),(sized,free));graph.discard(free,"Outside physically excised source gel band.")
    primer=graph.input("library_rt_primer","Flynn2016 RT-primer family;AACC example not assigned",MaterialKind.OLIGO,state=Construct(rt_parts(),name="inherited source RT-primer family"))
    rt=graph.input("library_rt_enzyme","SuperScriptIII;25°C3min,42°C5min,52°C30min;FlynnStep42",MaterialKind.CATALYST)
    first_strand = cdna_scene()
    rt_products = Drawing((*first_strand.rows(), Row(), *sized.state.rows()))
    cdna = graph.product("library_cdna", "First-strand cDNA and adapter-tagged RNA in the RT reaction",
                         MaterialKind.MOLECULAR, state=rt_products)
    graph.react("library_rt", "Reverse-transcribe adapted RNA using the inherited primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((sized,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),
                (cdna,))
    recovery_source = "PARIS Cell 2016 mmc1 step 3 and cited Flynn et al. 2016 steps 43–50"
    handling = graph.input("post_rt_handling", "Variant-dependent post-RT handling",
                           MaterialKind.CONDITION, source=recovery_source)
    remaining_rna = Scene()
    remaining_rna.strand("possible companions", [role("possible RNA templates or RNA products")],
                         label="RNA templates removed by the RNase step of the inferred Flynn recovery")
    post_rt_view = Drawing((*first_strand.rows(), Row(), *remaining_rna.rows()))
    recovered = graph.product("recovered_cdna", "cDNA-containing preparation before column recovery",
                               MaterialKind.MOLECULAR, state=post_rt_view)
    graph.react("post_rt_recovery", "Recover the RT-derived cDNA before the column",
                StepKind.MAGIC, ((cdna, InputRole.TEMPLATE), (handling, InputRole.CONDITION)),
                (recovered,), source=recovery_source,
                reason="The HEK293/mES branch delegates this stage to Flynn et al. from step 26. "
                       "With the inferred 3′-biotin linker, Flynn steps 43–50 capture the RNA–cDNA "
                       "hybrids on streptavidin, digest RNA and heat-elute the cDNA; PARIS does not "
                       "itself describe this stage.")
    graph.annotate(DetailView(
        recovered.id, "Inferred — Flynn streptavidin recovery for the 3′-biotin linker",
        "In the source reference, a preparation with a biotin handle is captured on "
        "streptavidin and washed (steps 43–48). RNase treatment in the elution mixture follows "
        "(step 49), then heat elution, magnetic separation and transfer to a new tube (step 50). "
        "The cDNA enters the column in step 51. The capture follows from the inferred "
        "3′-biotin linker.",
        state=first_strand,
    ))
    column_source = "Flynn et al. 2016, cited library preparation, step 51"
    cdna_column = graph.input("pre_page_cdna_column", "Zymo DNA Clean & Concentrator-5",
                              MaterialKind.SELECTION, source=column_source)
    column_cdna = graph.product("column_cdna", "Column-recovered cDNA before denaturing PAGE",
                                MaterialKind.MOLECULAR, state=recovered.state)
    column_waste = graph.product("column_waste", "Excluded pre-PAGE column fractions",
                                 MaterialKind.WASTE)
    graph.react("clean_cdna_before_page", "Purify recovered cDNA before loading the gel",
                StepKind.CLEANUP, ((recovered, InputRole.TEMPLATE), (cdna_column, InputRole.SELECTION)),
                (column_cdna, column_waste), changes_molecule=False, source=column_source)
    graph.discard(column_waste, "Excluded during column recovery. Exact species remain unassigned.")
    graph.declare_reviewed_scope((cdna_column.id, "clean_cdna_before_page"), column_source)
    gel_source = "Flynn et al. 2016, cited library preparation, steps 51–54"
    dried = graph.product("dried_column_cdna", "Dried column-recovered cDNA",
                          MaterialKind.MOLECULAR, state=column_cdna.state)
    removed_solvent = graph.product("removed_column_solvent", "Solvent removed during freeze-drying",
                                    MaterialKind.WASTE)
    graph.react("dry_column_cdna", "Freeze-dry the column eluate", StepKind.CLEANUP,
                ((column_cdna, InputRole.TEMPLATE),), (dried, removed_solvent),
                changes_molecule=False, source=gel_source)
    graph.discard(removed_solvent, "Solvent leaves the preparation during freeze-drying.")
    graph.declare_reviewed_scope(("dry_column_cdna",), gel_source)
    gel=graph.input("cdna_gel","FlynnSteps52–57 denaturingPAGE;above unextendedprimer;PARIS>40ntinserts",MaterialKind.SELECTION)
    selected=graph.product("sized_cdna","gel-purified ssDNA target",MaterialKind.MOLECULAR,state=cdna_scene())
    primer_waste=graph.product("free_rt_primer","unextended RT primer/excluded gel products",MaterialKind.WASTE)
    page_source = 'Flynn et al. 2016, cited library preparation, steps 52–53'
    loading_buffer = graph.input("cdna_page_buffer", "Gel loading buffer II",
                                 MaterialKind.CONDITION, source=page_source)
    page_heat = graph.input("cdna_page_heat", "Heat to 95 °C and cool on ice",
                            MaterialKind.CONDITION, source=page_source)
    pretreated = graph.product("page_ready_cdna", "Heat-conditioned cDNA sample for denaturing PAGE",
                               MaterialKind.MOLECULAR, state=dried.state)
    graph.react("condition_cdna_for_page", "Prepare recovered cDNA in loading buffer before PAGE",
                StepKind.THERMAL_TREATMENT,
                ((dried,InputRole.TEMPLATE),(loading_buffer,InputRole.CONDITION),
                 (page_heat,InputRole.CONDITION)), (pretreated,), changes_molecule=False, source=page_source)
    graph.declare_reviewed_scope((loading_buffer.id,page_heat.id,"condition_cdna_for_page"),page_source)
    graph.react("cdna_size_select","Separate actual cDNA from unextended primer",StepKind.SELECTION,((pretreated,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(selected,primer_waste));graph.discard(primer_waste,"Excluded by source physical gel excision.")
    circligase=graph.input("circle_ligase","CircLigaseII/MnCl2;60°C2h;FlynnStep58",MaterialKind.CATALYST)
    closing_strand = selected.state.strands["cDNA"]
    closed = circularize_ssdna(Construct(closing_strand.segs, name=CDNA.name),
                              five_prime_phosphate=closing_strand.mod5 == "P",
                              three_prime_oh=closing_strand.mod3 == "OH")
    circle=graph.product("cdna_circle","actual spacer-containing ssDNA circle",MaterialKind.MOLECULAR,state=closed)
    graph.react("circularize_cdna","Seal cDNA3′OH to source5′phosphate",StepKind.CIRCULARIZATION,((selected,InputRole.TEMPLATE),(circligase,InputRole.CATALYST)),(circle,),geometry=CircularizationGeometry.known("single-strand intramolecular ligation",statement="Source inherited5′P primer andCircLigaseII close actualss cDNA. Physical iSp18 features remain in circle; this does not establish PCR copying through spacers."))
    column=graph.input("circle_column","FlynnStep59 ZymoDNAclean/concentrator5;elute~20µL",MaterialKind.SELECTION)
    clean=graph.product("clean_circle","purified ssDNA circle target",MaterialKind.MOLECULAR,state=circle.state)
    wash=graph.product("circle_wash","column flowthrough and wash fractions",MaterialKind.WASTE)
    graph.react("purify_circle","Purify circles before qPCR-monitored amplification",StepKind.CLEANUP,((circle,InputRole.TEMPLATE),(column,InputRole.SELECTION)),(clean,wash));graph.discard(wash,"Physically separated source column fractions.")
    pcr_source = "Flynn et al. 2016, cited library preparation, steps 59–61"
    f = graph.input("library_forward", "Flynn 2016 P5-Solexa primer", MaterialKind.OLIGO,
                    state=Construct([Segment("P5-Solexa", P5)]), source=pcr_source)
    r = graph.input("library_reverse", "Flynn 2016 P3-Solexa primer", MaterialKind.OLIGO,
                    state=Construct([Segment("P3-Solexa", P3)]), source=pcr_source)
    pol=graph.input("library_polymerase","PhusionHF/SYBRGreen;source qPCR-monitoredcycles",MaterialKind.CATALYST)
    library=graph.product("library_library","source-limited expected2016 PCR library",MaterialKind.LIBRARY,state=FINAL_LIBRARY)
    rt_body = next(part.top for part in clean.state.linear if part.name == '2016 RT body')
    primer = f.state.top()
    footprint_length = max(n for n in range(1, len(rt_body) + 1)
                           if rt_body.startswith(revcomp(primer[-n:])))
    graph.react(
        "library_pcr", "INFERRED contact — amplify the native ss-circle with the inherited primer pair",
        StepKind.PCR, ((clean, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
                       (r, InputRole.STRUCTURAL), (pol, InputRole.CATALYST)),
        (library,), geometry=StrandPCRGeometry(
            clean.state,
            (PCRStrandContact("circle", f.id, f.state, footprint_length),),
            "The inherited P5-Solexa 3′ arm contacts the RT body on the selected circle. "
            "The first-copy extent, the P3 contact and copying through either spacer remain open."))
    run_source = "Published PARIS Supplementary Methods, library preparation, lines 100–108"
    companions = graph.input("other_paris_libraries", "Other PARIS libraries in the reported multiplex",
                             MaterialKind.LIBRARY, source=run_source)
    multiplex = graph.product("multiplexed_library", "Multiplexed PARIS libraries",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("pool_paris_libraries", "Combine the selected library with the other multiplex contributions",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (companions, InputRole.TEMPLATE)),
                (multiplex,), changes_molecule=False, source=run_source)
    nextseq = graph.input("nextseq", "Illumina NextSeq", MaterialKind.CONDITION, source=run_source)
    loaded = graph.product("loaded_library", "Multiplexed library supplied to the NextSeq",
                           MaterialKind.LIBRARY, state=multiplex.state)
    graph.react("load_paris_libraries", "Load multiplexed libraries for acquisition",
                StepKind.GENERIC, ((multiplex, InputRole.TEMPLATE), (nextseq, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((companions.id, "pool_paris_libraries", multiplex.id,
                                  nextseq.id, "load_paris_libraries", loaded.id), run_source)
    graph.sequence(loaded,SequencingPlan(library=loaded.state,acquisition="unspecified",limitation=SEQUENCING_ENDING+' '+SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(('rna','crosslinker','crosslink','s1_nuclease','s1_extract','extraction_proteinase_k','digest_proteins','trizol','trizol_extract','fragmentation_condition','fragment','selector','select_duplexes','proximity_ligase','proximity_ligation','photoreversal','photoreverse','rna_adapter','adapter_ligase','adapter_ligation_condition','ligate_adapter','rna_gel','rna_size_select','library_rt_primer','library_rt_enzyme','library_rt','post_rt_handling','post_rt_recovery','cdna_gel','cdna_size_select','circle_ligase','circularize_cdna','circle_column','purify_circle','library_forward','library_reverse','library_polymerase','library_pcr','library_library'),SOURCE)
    return graph.require_publishable()

SPEC=SimpleNamespace(**{k:v for k,v in globals().copy().items() if k.isupper()},oligos=oligos,protocol_graph=protocol_graph)
