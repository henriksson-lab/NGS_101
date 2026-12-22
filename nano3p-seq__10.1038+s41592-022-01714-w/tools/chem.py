"""Nano3P source-owned starter duplex, native3′ capture and AMX boundary."""

from copy import deepcopy
from dataclasses import replace
from chemdraw import Construct,Scene,Segment,revcomp
import nanopore_library as ont_lib
from adapter_ligation import reported_adapter_end
from protocol_graph import Disposition,Terminal,InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind,Highlight,AnnotationSlot
from protocol_model import molecule,role
from nano3p_chem import R_RNA,D_DNA,COMPA_DNA,oligos
TITLE='Nano3P-seq — Nanopore3′-end capture'
NOTES='01_nano3p_seq.html'
SOURCE='Begik et al., Nature Methods(2023), <a href="https://doi.org/10.1038/s41592-022-01714-w">doi:10.1038/s41592-022-01714-w</a>; published Methods and SupplementaryProtocol.'
SUMMARY=('TGIRT copies native RNA starting at its 3′ end. CompA forms a short duplex '
         'at the cDNA handle for PCR-free motor-adapter ligation.')
CAVEAT=('The AMX 3′ dT is inferred from the published CompA 3′ dA and the historical '
        'SQK-DCS109 protocol. The drawn AMX top strand (AATGT start, 22-nt arm, dT) and its 22-nt partner follow ONT\'s '
        'Dorado SQK-LSK109 adapter templates, marked inferred for the R9-era DCS109 AMX. ONT does not '
        'publish the AMX leader, spacers, motor protein, the partner strand\'s 3′ continuation or its '
        '5′-end chemistry, so whether that strand is sealed to CompA is not known.')
FINAL_LIBRARY=None
SEQ_PRIMERS=()
FINAL_CAPTION='PCR-free cDNA contains the actual D_DNA handle and RNA-derived copy. The inferred AMX 3′ dT forms the sequenced-strand junction to the D_DNA handle.'
SEQUENCING_MECHANISM='nanopore_motor'
MOTOR_ADAPTER_NAME='SQK-DCS109 AMX motor adapter'
READ_LENGTHS=None
SEQUENCING_INTRO=("The article Methods report Flongle or MinION R9.4.1 flow cells "
                  "with MinKNOW 3.5.5. In the proposed physical read direction, "
                  "the motor feeds cDNA from the starter handle into the copy of the "
                  "native RNA’s 3′ end. Porechop then removes adapter sequence; the paper does not state which base begins the trimmed read.")
SEQUENCING_ENDING=SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE=('ONT does not publish the AMX leader, spacers and motor protein, or the 5′-end '
                        'chemistry of the AMX partner strand that meets CompA; the drawn 28-base AMX top '
                        'strand is inferred from ONT\'s Dorado SQK-LSK109 adapter templates.')
# INFERRED standard vendor part (2026-12-20 rule): ONT's Dorado SQK-LSK109 front/rear
# templates give the AMX top strand AATGT + 22-nt arm + dT and the 22-nt partner
# (ref/concepts/ont_adapter_disclosure.md, class b).
AMX = ont_lib.ligation_adapter('SQK-DCS109')
ONT_ARM = ont_lib.ADAPTER_ARM
AMX_BOTTOM = revcomp(ONT_ARM)

def dna_parts(*,copied=False):
    p=[Segment('D_DNA core',D_DNA[:-1]),Segment('starter3′N','N',placeholder=True,length_bp=1,note='overhang/capture base; not UMI')]
    if copied:p.append(role('RNA-derived cDNA after matched terminalN; nativeRNA3′→5′'))
    return p

def starter_scene():
    sc=Scene();sc.strand('RNA',[Segment('R_RNA starter',R_RNA)],label='source RNA starter',mod3='3SpC3')
    sc.anneal('DNA',dna_parts(),to='RNA',pair=('D_DNA core','R_RNA starter'),unpaired=('starter3′N',),label='5′phosphorylated DNA starter',mod5='P')
    return sc

def cdna_scene():
    sc=Scene();sc.strand('cDNA',dna_parts(copied=True),label='tracked first-strand cDNA target',mod5='P',mod3='OH');return sc

def ready_scene(cdna, compa):
    sc = deepcopy(cdna)
    sc.anneal('CompA',[Segment('CompA paired core',compa[:-1]),Segment('CompA3′A overhang',compa[-1])],to='cDNA',pair=('CompA paired core','D_DNA core'),label='source CompA local complement')
    sc.overhang('CompA','CompA3′A overhang',polarity='3-prime',owner='substrate',text='reported CompA3′A end')
    return sc

def amx_ligation_geometry(prepared_cdna):
    return reported_adapter_end(
        'SQK-DCS109 AMX', kind='cohesive', polarity='3-prime', terminal_sequence='T',
        substrate_scenes=(prepared_cdna,), inferred=True,
        statement='INFERRED — the source CompA 3′ dA supplies the local duplex end. '
                  'ONT SQK-DCS109 revL pp. 4–5 ligates Adapter Mix to dA-tailed cDNA, '
                  'supporting the inferred complementary 3′ dT. ONT does not publish the '
                  'AMX leader, motor or partner-strand 5′ chemistry.',
    )


def amx_ligated_scene(prepared):
    cdna = prepared.strands["cDNA"]
    compa = prepared.strands["CompA"]
    parts = [role('AMX motor protein, leader and spacers; ONT does not publish them'),
             *ont_lib.adapter_top_segments(AMX, prefix='AMX', tag=None, dT=False),
             Segment('AMX-derived dT', 'T', inferred=True), *cdna.segs]
    scene = Scene()
    scene.strand('cDNA', parts, label='Inferred AMX ligation to the sequenced strand', mod3=cdna.mod3)
    scene.anneal('AMX bottom', ont_lib.adapter_bottom_segments(AMX, prefix='AMX', tag=None),
                 to='cDNA', pair=ont_lib.adapter_pair_names('AMX'),
                 label='AMX partner strand (5′ chemistry and 3′ continuation not published)')
    scene.anneal('CompA', [*compa.segs[:-1], replace(compa.segs[-1], name='CompA terminal dA')],
                 to='cDNA', pair=('CompA paired core', 'D_DNA core'), label='CompA complement')
    scene.junction('cDNA', 'AMX-derived dT', 'D_DNA core', 'inferred sealed cDNA junction')
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    rna=g.input('rna','native50ngRNA; selected source baseline',MaterialKind.BIOLOGICAL,state=molecule('nativeRNA',(role('RNA with native3′end; tail status variable'),)),primary=True)
    starter=g.input('rt_starter','Preannealed 3′ C3-blocked R_RNA and 5′-phosphorylated D_DNA starter',MaterialKind.OLIGO,state=starter_scene(),source='Published Methods243/SuppProtocol oligo table')
    rt=g.input('reverse_transcriptase','TGIRT reverse transcriptase',MaterialKind.CATALYST)
    starter_anneal=g.input('starter_annealing','Starter preannealing at 94 °C for 1 min, then 25 °C',MaterialKind.CONDITION,source='Published Methods243')
    cdna=g.product('full_cdna','single-strand template-switched cDNA target',MaterialKind.MOLECULAR,state=cdna_scene())
    templates=Scene();templates.strand('nativeRNA',[role('nativeRNA templates')],label='independent nativeRNA');templates.strand('starterRNA',[Segment('R_RNA starter',R_RNA)],label='independent starterRNA',mod3='3SpC3')
    residual=g.product('rt_product_rna','Native and starter RNAs retained after copying',MaterialKind.MOLECULAR,state=templates)
    g.react('template_switch_rt','TGIRT switches from starter duplex to nativeRNA3′end',StepKind.TEMPLATE_SWITCHING,((rna,InputRole.TEMPLATE),(starter,InputRole.STRUCTURAL),(rt,InputRole.CATALYST),(starter_anneal,InputRole.CONDITION)),(cdna,residual))
    stop_source = 'Published Nano3P-seq Methods, Nano3P-Seq library preparation, line 243'
    program = g.input('tgirt_stop_program', '75 °C hold followed by ice', MaterialKind.CONDITION,
                      source=stop_source)
    stopped_cdna = g.product('stopped_cdna', 'Standalone cDNA target retained after the RT stop',
                             MaterialKind.MOLECULAR, state=cdna.state)
    stopped_rna = g.product('rt_template_rna', 'Independent native and starter RNAs after the RT stop',
                            MaterialKind.MOLECULAR, state=residual.state)
    g.react('stop_rt', 'Heat-inactivate TGIRT before the RNA treatment', StepKind.THERMAL_TREATMENT,
            ((cdna, InputRole.TEMPLATE), (residual, InputRole.TEMPLATE), (program, InputRole.CONDITION)),
            (stopped_cdna, stopped_rna), changes_molecule=False, source=stop_source)
    g.declare_reviewed_scope((program.id, 'stop_rt'), stop_source)
    rnase=g.input('rnase_cocktail','RNase Cocktail (AM2286)',MaterialKind.CATALYST)
    rnase_cond=g.input('rnase_condition','37 °C for 10 min',MaterialKind.CONDITION,source='Published Methods243')
    digested=g.product('digested_cdna','cDNA target after RNase',MaterialKind.MOLECULAR,state=cdna.state)
    fragments=g.product('rna_fragments','hydrolysed native/starter RNA products',MaterialKind.MOLECULAR)
    g.react('digest_rna','Digest native and starterRNA',StepKind.DIGESTION,((stopped_cdna,InputRole.TEMPLATE),(stopped_rna,InputRole.TEMPLATE),(rnase,InputRole.CATALYST),(rnase_cond,InputRole.CONDITION)),(digested,fragments))
    beads=g.input('first_cleanup','0.8×AMPureXP;physical supernatant/70%ethanol removal;16µLwater elution',MaterialKind.SELECTION)
    purified=g.product('purified_cdna','purified cDNA target component',MaterialKind.MOLECULAR,state=digested.state)
    wash=g.product('first_cleanup_wash','excluded small molecules/adapters and ethanol washes',MaterialKind.WASTE)
    g.react('purify_cdna','Purify cDNA targets on0.8×AMPureXP',StepKind.CLEANUP,((digested,InputRole.TEMPLATE),(fragments,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(purified,wash),changes_molecule=False);g.discard(wash,'physical magnet/supernatant and ethanol removals in source')
    comp=g.input('compa','CompA_DNA complement oligo',MaterialKind.OLIGO,state=COMPA_DNA,source='Published Methods243/SuppProtocol')
    ready=g.product('ligation_ready','partially duplex CompA-bound cDNA;3′A on CompA',MaterialKind.MOLECULAR,state=ready_scene(purified.state, comp.state))
    compa_buffer = g.input('compa_annealing_buffer', '1 µL 10 µM CompA with Tris, NaCl and water; 94 °C for 1 min, then 25 °C',
                          MaterialKind.CONDITION, source=stop_source)
    g.react('anneal_compa','Anneal CompA to actual cDNA handle',StepKind.HYBRIDIZATION,
            ((purified,InputRole.TEMPLATE),(comp,InputRole.STRUCTURAL),
             (compa_buffer,InputRole.CONDITION)),(ready,),source=stop_source)
    amx=g.input('motor_adapter','SQK-DCS109 AMX motor adapter; inferred compatible 3′ dT end',MaterialKind.ADAPTER)
    ligase=g.input('adapter_ligase','Blunt/TA Ligase Mix',MaterialKind.CATALYST)
    water = g.input('ligation_water', 'RNase-free water for the article ligation mixture',
                    MaterialKind.CONDITION, source=stop_source)
    ligated=g.product('amx_ligated','AMX-ligated cDNA target',MaterialKind.MOLECULAR,state=amx_ligated_scene(ready.state),inferred=True)
    g.react('ligate_motor','INFERRED — ligate AMX to the CompA-bound cDNA end',StepKind.LIGATION,((ready,InputRole.TEMPLATE),(amx,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST),(water,InputRole.CONDITION)),(ligated,),
            geometry=amx_ligation_geometry(ready.state),source=stop_source)
    g.declare_reviewed_scope((compa_buffer.id, water.id), stop_source)
    post=g.input('motor_cleanup','0.8×AMPureXP;WSB washes,elutionbuffer',MaterialKind.SELECTION)
    lib=g.product('library','purified PCR-free Nano3P library',MaterialKind.LIBRARY,
                  state=ligated.state,inferred=True)
    waste=g.product('motor_cleanup_waste','WSB/supernatant and unbound adapter material',MaterialKind.WASTE)
    g.react('motor_cleanup_step','Purify AMX-ligated targets before loading',StepKind.CLEANUP,((ligated,InputRole.TEMPLATE),(post,InputRole.SELECTION)),(lib,waste),changes_molecule=False);g.discard(waste,'source physical postligation bead/WSB wash removal')
    loading_source = "Published Nano3P-seq Methods, Nano3P-Seq library preparation"
    sequencing_buffer = g.input('sequencing_buffer', 'Sequencing buffer',
                                MaterialKind.CONDITION, source=loading_source)
    loading_beads = g.input('loading_beads', 'Flow-cell loading beads',
                            MaterialKind.CONDITION, source=loading_source)
    flow_cell = g.input('primed_flow_cell', 'Primed R9.4.1 Flongle or MinION flow cell',
                        MaterialKind.CONDITION, source=loading_source)
    mix = g.product('loading_mix', 'Purified AMX-bearing library in the loading mixture',
                    MaterialKind.LIBRARY, state=lib.state, inferred=True)
    g.react('prepare_loading_mix', 'Mix the recovered library with sequencing buffer and loading beads',
            StepKind.GENERIC, ((lib, InputRole.TEMPLATE), (sequencing_buffer, InputRole.CONDITION),
                               (loading_beads, InputRole.CONDITION)), (mix,),
            changes_molecule=False, source=loading_source)
    loaded = g.product('loaded_library', 'AMX-ligated cDNA preparation at the flow cell',
                       MaterialKind.LIBRARY, state=mix.state, inferred=True)
    g.react('load_library', 'Load the prepared mixture onto the primed flow cell',
            StepKind.GENERIC, ((mix, InputRole.TEMPLATE), (flow_cell, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=loading_source)
    g.declare_reviewed_scope((sequencing_buffer.id, loading_beads.id, 'prepare_loading_mix',
                              'primed_flow_cell', 'load_library', loaded.id),
                              loading_source)
    read_strand = Construct(loaded.state.strands['cDNA'].segs,
                            name='AMX-bearing strand of the recovered Nano3P cDNA')
    g.sequence(loaded, SequencingPlan(
        library=read_strand, acquired_roles=('Nanopore strand',),
        limitation=SEQUENCING_INTRO + ' ' + SEQUENCING_UNAVAILABLE
        + ' The proposed sequencing strand comes from the loaded AMX/CompA state; '
          'the bound CompA strand is drawn separately.',
    ))
    g.annotate(Highlight('ligate_motor','Published condition alternatives','This graph selects article Methods100µLligation. SupplementaryProtocol lists22.5µLcDNA+2.5µLAMX+25µLligasemix and90°CCompA anneal; article lists100µLligation and94°Canneal. These are retained as separate stated recipes, not silently merged.',slot=AnnotationSlot.AFTER_WORKFLOW))
    g.declare_reviewed_scope(('rna','rt_starter','reverse_transcriptase','starter_annealing','template_switch_rt','rnase_cocktail','rnase_condition','digest_rna','first_cleanup','purify_cdna','compa','anneal_compa','motor_adapter','adapter_ligase','ligate_motor','motor_cleanup','motor_cleanup_step','library'),SOURCE)
    return g.require_publishable()



def final_rows():
    return protocol_graph().materials["loaded_library"].state.rows()
