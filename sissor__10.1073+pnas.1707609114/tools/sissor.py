"""Published SISSOR strand separation/partitioning and two source library routes."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments, feature,
                      oligo, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
from adapter_ligation import AdapterLigationGeometry
from illumina import NEBNEXT_HAIRPIN_MODEL, NEBNEXT_USER_OPENED
from pcr import PCRGeometry
from page import head,info,table
from seqprimers import read_spec, read_spec_table
PAGE_FILE='sissor.html'
SOURCE='Chu et al.2017 DOI10.1073/pnas.1707609114,publishedPMC5703283 mainResults64–74/Methods164,SIAppendixI.1–I.5'
CHAMBERS=24
PRIMER_NOTE='Main Methods164/originalPDFp6 prints 84µM “3′ phosphorylated random hexamers”. That wording is retained;full source priming/initiation chemistry is unassembled. No ordinary3′OH,phosphorothioate protection or deblocking reaction is substituted.'
CHAMBER_INDEX=feature('sissor.chamber_library','sample_index','unknown',note='Identifies a separately recovered chamber library;not a unique genomic molecule or cell barcode.')
ARCHIVE_LAYOUT = (
    'NCBI RunInfo labels the SRP106579 chamber runs as paired and records zero spots with mates. '
    'The exact Cell 3 Chamber 01 record SRR5514743 has one populated read field with a '
    '98.83-base mean and 7.49-base standard deviation. The archive field does not '
    'identify a second mate or the reported second-round acquisition.'
)

@dataclass(frozen=True)
class Strand:
    ident:str
    dna5to3:str
    inferred:bool=True
    def __post_init__(self):
        if not self.ident or not self.dna5to3 or set(self.dna5to3)-set('ACGT'):raise ValueError('Explicit finite DNA strand and stable identity required')

def separate_duplex(ident,top,*,inferred=True):
    """Caller-supplied finite duplex example;not an inferred human genome sequence."""
    first=Strand(ident+'.top',top,inferred)
    second=Strand(ident+'.bottom',revcomp(top),inferred)
    # Verify the relation by placement before returning either physical strand.
    sc=Scene();sc.strand('top',[Segment('top',first.dna5to3,inferred=inferred)])
    sc.anneal('bottom',[Segment('bottom',second.dna5to3,inferred=inferred)],to='top',pair=('bottom','top'))
    return first,second

@dataclass(frozen=True)
class Partition:
    chambers:tuple[tuple[Strand,...],...]
    unrecovered:tuple[Strand,...]

def partition_selected(strands,assignment,*,n_chambers=CHAMBERS):
    """Explicit caller-selected destinations,including None;not a stochastic predictor."""
    strands=tuple(strands);ids=[x.ident for x in strands]
    if not isinstance(n_chambers,int) or isinstance(n_chambers,bool) or n_chambers<1:raise ValueError('Positive chamber count required')
    if len(set(ids))!=len(ids) or set(assignment)!=set(ids):raise ValueError('Account for every supplied strand exactly once')
    bins=[[] for _ in range(n_chambers)];lost=[]
    for strand in strands:
        dest=assignment[strand.ident]
        if dest is None:lost.append(strand)
        elif not isinstance(dest,int) or isinstance(dest,bool) or not 0<=dest<n_chambers:raise ValueError('Destination outside explicitly supplied chambers')
        else:bins[dest].append(strand)
    return Partition(tuple(tuple(x) for x in bins),tuple(lost))

def unknown(label):
    sc=Scene();sc.strand('source',[role(label)],label='Source molecular assembly boundary;not absent-disclosure evidence');return sc

def index_inventory(label):
    sc=Scene();sc.strand('index',[role(label,molecular_feature=CHAMBER_INDEX)],label='Known chamber-index meaning;sequence,width,member and strand order unassembled');return sc

def core_interval():
    return (
        Segment('Flank left of dU site', 'X' * 12, placeholder=True),
        Segment('Template base facing the dU-derived gap', 'A', inferred=True),
        Segment('Flank right of dU site', 'X' * 12, placeholder=True),
    )


def core_fragment_state(*, filled):
    prefix = 'INFERRED representative CoRE DNA'
    left, exposed, right = core_interval()
    if filled:
        scene = Scene.duplex(
            [left, exposed, right], on=exposed.name,
            label=prefix+' after Klenow copying',
        )
    else:
        opposite_left, = complement_segments((left,))
        opposite_right, = complement_segments((right,))
        scene = Scene()
        scene.strand('intact template', [left, exposed, right], label=prefix+' before copying')
        scene.anneal('left fragment', [opposite_left], to='intact template',
                     pair=(opposite_left.name, left.name), label='Separate fragment across the gap')
        scene.anneal('extendable fragment', [opposite_right], to='intact template',
                     pair=(opposite_right.name, right.name), mod3='OH',
                     label='Representative 3′ end from which Klenow can extend')
        scene.mark('intact template', exposed.name, 'One-base gap in the opposing strand')
    scene.strand('other',[role('co-carried original DNA and reaction products')],
                 label='Complete strand boundaries and recovery unassigned')
    return scene



def graph_for_route(route='core'):
    if route not in {'core','transposon'}:raise ValueError('Choose a source-described library route')
    g=ProtocolGraph('SISSOR / '+route,authority=SOURCE,representation='published_instance')
    def inp(key,label,kind=K.CATALYST,state=None,**kw):return g.input(key,label,kind,state=state,**kw)
    def op(key,x,label,kind,reagents=(),*,state=None,**kw):
        y=g.product(key+'_mixture',label+' preparation;original and reaction species retained until actual workup',K.MOLECULAR,state=state)
        templates=tuple((part,R.TEMPLATE) for part in x) if isinstance(x,tuple) else ((x,R.TEMPLATE),)
        g.react(key,label,kind,(*templates,*reagents),(y,),**kw);return y
    def separate(key,x,label,reagents):
        strands=tuple(g.product(key+'_'+side,'Separated '+side+' DNA strand population in the SAME source mixture;residual duplex/lysate fate unquantified',K.MOLECULAR) for side in ('first','complementary'))
        g.react(key,label,S.STRAND_SEPARATION,((x,R.TEMPLATE),*reagents),strands);return strands
    def clean(key,x,label,*,kind=K.MOLECULAR):
        condition=inp(key+'_procedure',label,K.SELECTION);y=g.product(key,'Recovered source DNA;carryover/recovery unquantified',kind,state=x.state)
        waste=g.product(key+'_reject','Physically removed workup fractions;exact composition unassigned',K.WASTE)
        g.react(key+'_step',label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.SELECTION)),(y,waste));g.discard(waste,'Actual source physical separation;no perfect recovery or chemical-class purity predicted.');return y
    def pcr(key, x, f, r, poly, label, reason, *, index, interval=None):
        body = interval or (Segment('Unassigned amplicon interior', 'X' * 24, placeholder=True),)
        opposite = complement_segments(body)
        amplified = Scene()
        amplified.strand('indexed daughter', (index, *body),
                         label='Representative chamber-indexed PCR product')
        amplified.anneal('opposite interior', opposite, to='indexed daughter',
                         pair=(opposite[-1].name, body[0].name), label='Paired insert region')
        amplified.note('indexed daughter', 'The chamber identifier is carried by this copy. '
                       'Exact index member, position and complementary span remain open.')
        return op(key, x, label, S.PCR, ((f, R.STRUCTURAL), (r, R.STRUCTURAL), (poly, R.CATALYST)),
                  geometry=PCRGeometry.unavailable(
                      x.state or unknown('Recovered precursor of ' + key), reason=reason),
                  state=amplified)
    cell=inp('cell',('SourcePGP1Cell3 CoREroute' if route=='core' else 'SourcePGP1Cell2 transposonroute')+';culture/harvest outside graph',K.BIOLOGICAL,primary=True)
    device=inp('device','Pre-coated PDMS device:sourceBSA/randomhexamer/dNTP coating,purge/dry,UV15min BEFOREcellloading;full hardwarepreparation outside graph',K.CONDITION)
    x=op('capture',cell,'Source-imaged cell capture in the prepared device',S.GENERIC,((device,R.CONDITION),),changes_molecule=False)
    als=inp('als','SourceALS400mMKOH/10mMDTT/1%Tween20;ringmixer5Hz10min20°C',K.CONDITION)
    x=separate('lyse_separate',x,'Source alkaline cell lysis and chromosomal strand separation',((als,R.CONDITION),))
    representative=g.product('representative','One representative source partition;actual strand/homolog mixture unknown',K.MOLECULAR,state=unknown('Separated source ssDNA fragments in one chamber'))
    remaining=g.product('remaining_partitions','Other23source chamber preparations;actual strand/homolog mixtures unknown',K.MOLECULAR)
    unrecovered=g.product('unrecovered','Possible DNA/material not recovered to anychamber;amount unknown,may be empty',K.MOLECULAR)
    g.react('partition','Randomly distribute source fragments into24chambers;one representative class expanded',S.PARTITION,tuple((part,R.TEMPLATE) for part in x),(representative,remaining,unrecovered))
    g.mark_terminal(Terminal(unrecovered.id,Disposition.UNRESOLVED,'Source discusses possible material loss;not assigned a quantity,genotype or disposal fate.'))
    ns=inp('ns','Source on-chipNS400mMHCl/600mMTrisHCl/1%Tween20',K.CONDITION)
    x=op('neutralize',representative,'Neutralize source partition and push into MDA chamber',S.QUENCHING,((ns,R.CONDITION),))
    mix=inp('mda_mix','Actual source NexteraMDA mastermix allocation; source1xbuffer/84uM3prime-phosphorylatedhexamers/2mMdNTPs/150uMdUTP/0.84ugPhi29; stockvolume/per-chamberdose and initiation unassembled',K.MOLECULAR)
    primer=g.product('mda_hexamers','Primer component of same actual MDA stock. '+PRIMER_NOTE,K.OLIGO,state=unknown('Source randomhexamer/MDA end notation unresolved'))
    phi=g.product('mda_phi29','Phi29 component of same actual MDA stock; not an additional enzyme dose',K.CATALYST)
    nt=g.product('mda_nucleotides','Copresent dNTP/dUTP molecular substrates in same actual MDA stock',K.MOLECULAR)
    buf=g.product('mda_buffer','Buffer component of same actual MDA stock; historical formulation unassembled',K.CONDITION)
    g.react('mda_components','Functional component views of one actual source MDA stock',S.GENERIC,((mix,R.TEMPLATE),),(primer,phi,nt,buf),changes_molecule=False,reason='Source main164 explicitly lists these copresent MasterMix components. This is inventory, not physical separation, independent fresh doses or a verified molecular initiation mechanism.')
    interval = core_interval()
    mda_opposite = complement_segments(interval)
    mda_opposite[1] = replace(mda_opposite[1], top='U',
                              note='Physical deoxyuridine in the representative daughter.')
    mda_view = Scene.duplex(
        interval, bottom=mda_opposite, on=interval[1].name,
        label='INFERRED — representative duplex within the MDA product population',
    )
    mda_view.strand('parent',
                    [role('Original partitioned genomic strand and possible other carryover')],
                    label='Independent original material')
    x=op('mda',x,'Source MDA30°C15h in separate chambers;original templates and dU-containing copies/carryover',S.MAGIC,((primer,R.STRUCTURAL),(phi,R.CATALYST),(nt,R.STRUCTURAL),(buf,R.CONDITION)),state=mda_view,reason=PRIMER_NOTE+' Observed amplification is source-reported;this is not a modeled extension from a guessed primer terminus.')
    retrieve=inp('retrieval','Flushfeedlinesair/TE;push eachchamber product to its own tip withTE;collect5µL',K.CONDITION)
    x=op('retrieve',x,'Separately recover one source chamber product;no chamber pooling',S.GENERIC,((retrieve,R.CONDITION),),state=x.state,changes_molecule=False)
    heat=inp('inactivate_phi29','65°C15min',K.CONDITION)
    x=op('mda_heat',x,'Heat-inactivate Phi29;not physical purification',S.THERMAL_TREATMENT,
         ((heat,R.CONDITION),),state=x.state)
    if route=='core':
        core_source = 'SISSOR Appendix §I.3; Peters et al. 2012 Supplementary Methods, CoRE fragmentation'
        udg = inp('core_udg', 'Uracil DNA glycosylase', source=core_source)
        endo = inp('core_endonuclease_iv', 'Endonuclease IV', source=core_source)
        incision_buffer = inp('core_incision_buffer', 'Exonuclease-deficient Klenow buffer; 37 °C for 2 hours',
                              K.CONDITION, source=core_source)
        x = op('core_incision', x, 'Excise uracil and incise at the resulting sites',
               S.DIGESTION, ((udg, R.CATALYST), (endo, R.CATALYST), (incision_buffer, R.CONDITION)),
               state=core_fragment_state(filled=False), source=core_source)
        heat_incision = inp('core_incision_heat', '65 °C for 15 minutes after incision',
                            K.CONDITION, source=core_source)
        x = op('core_incision_inactivate', x, 'Heat the incised preparation before adding Klenow',
               S.THERMAL_TREATMENT, ((heat_incision, R.CONDITION),), state=x.state,
               source=core_source)
        g.declare_reviewed_scope((udg.id, endo.id, incision_buffer.id, heat_incision.id,
                                  'core_incision_inactivate'), core_source)
        pol=inp('core_klenow','Source exonuclease-deficient Klenow')
        dntp=inp('core_dntps','dNTPs added with Klenow',K.MOLECULAR)
        x=op('core_fill',x,'Source Klenow copies from incised sites to produce duplex fragments',
             S.EXTENSION,((pol,R.CATALYST),(dntp,R.STRUCTURAL)),
             state=core_fragment_state(filled=True), source=core_source)
        heat_fill = inp('core_fill_heat', '75 °C hold after CoRE Klenow copying',
                        K.CONDITION, source=core_source)
        x = op('core_fill_hold', x, 'Heat the copy products before adding the loop adapter',
               S.THERMAL_TREATMENT, ((heat_fill, R.CONDITION),), state=x.state, source=core_source)
        g.declare_reviewed_scope((heat_fill.id, 'core_fill_hold'), core_source)
        adapter=inp('neb_loop','Historical sourceNEBNext loop adapter containing uracil;full polymer/ends unreviewed',K.ADAPTER,state=unknown('Source NEBNext loop adapter'))
        ligase=inp('core_ligation','T4 DNA ligase in the source ligation mixture',source=core_source)
        buffer=inp('core_rapid_buffer','KAPA rapid ligation buffer in the same mixture',K.CONDITION,
                   source=core_source)
        geometry=AdapterLigationGeometry.unavailable(
            'The appendix adds the NEBNext loop adapter to the CoRE copy products. '
            'The historical adapter ends and exact genomic junction remain open.',
            x.state, adapter.state)
        ligated_view = Scene.duplex(
            x.state.strands['top'].segs, on=interval[1].name,
            label='Selected duplex core of the loop-adapter product',
        )
        ligated_view.note('top', 'The attached loop adapter carries a separate dU beyond this genomic interval. '
                          'The native joined ends remain open.')
        ligated = g.product('core_ligate_mixture', 'Loop-adapter-bearing CoRE products',
                            K.MOLECULAR, state=ligated_view)
        free_adapter = g.product('core_unligated_adapter', 'Unligated loop adapter in the same mixture',
                                 K.MOLECULAR)
        g.react('core_ligate', 'Source NEBNext loop-adapter ligation', S.LIGATION,
                ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),(buffer,R.CONDITION)),
                (ligated, free_adapter), geometry=geometry, source=core_source)
        g.declare_reviewed_scope(('core_rapid_buffer',), core_source)
        user_source = 'Published SI §I.3 and NEB FAQ on cleavage of NEBNext DNA loop adaptors'
        user = inp('loop_user', 'Source USER enzyme stock for adapter opening', K.MOLECULAR,
                   source=user_source)
        user_udg = g.product('loop_user_udg', 'Uracil DNA glycosylase component of USER',
                             K.CATALYST)
        user_endo = g.product('loop_user_endo', 'Endonuclease VIII component of USER',
                              K.CATALYST)
        g.react('loop_user_components', 'Identify the two enzymes in the same USER stock',
                S.GENERIC, ((user, R.TEMPLATE),), (user_udg, user_endo),
                changes_molecule=False, source=user_source)
        opened_view = Scene.duplex(
            ligated.state.strands['top'].segs, on=interval[1].name,
            label='Selected duplex core retained after adapter opening',
        )
        opened_view.note('top', 'The adapter loop is open. The physical end chemistry remains unassigned.')
        x = g.product('loop_open_mixture', 'Adapter-opened CoRE precursor', K.MOLECULAR,
                      state=opened_view)
        adapter_products = g.product('loop_adapter_products',
                                     'Unligated adapter and possible USER-generated fragments',
                                     K.MOLECULAR)
        g.react('loop_open', 'Excise the loop uracil and cleave the backbone around the abasic site',
                S.DIGESTION, ((ligated,R.TEMPLATE),(free_adapter,R.TEMPLATE),
                              (user_udg,R.CATALYST),(user_endo,R.CATALYST)),
                (x, adapter_products), source=user_source)
        beads = inp('loop_beads', 'Source AMPure XP bead suspension (50 µL)', K.SELECTION)
        bound = g.product('loop_bead_bound', 'CoRE library precursor retained on AMPure XP beads',
                          K.MOLECULAR, state=x.state)
        rejected = g.product('loop_cleanup_reject', 'Removed material enriched in unligated adapter',
                             K.WASTE)
        g.react('loop_bead_capture', 'Capture the CoRE precursor and remove excess unligated adapter',
                S.CLEANUP, ((x, R.TEMPLATE), (adapter_products, R.TEMPLATE), (beads, R.SELECTION)),
                (bound, rejected), changes_molecule=False)
        g.discard(rejected, 'Removed workup fractions; exact composition and recovery remain open.')
        water = inp('loop_elution_water', 'Source water for elution (20 µL)', K.CONDITION)
        x = g.product('loop_cleanup', 'Water eluate of the CoRE library precursor',
                      K.MOLECULAR, state=bound.state)
        remaining_beads = g.product('loop_elution_beads', 'Beads left after collecting the water eluate',
                                    K.MOLECULAR)
        g.react('loop_water_elution', 'Elute the bead-retained CoRE precursor for indexed PCR',
                S.EXTRACTION, ((bound, R.TEMPLATE), (water, R.CONDITION)), (x, remaining_beads),
                changes_molecule=False, source=core_source)
        g.mark_terminal(Terminal(remaining_beads.id, Disposition.UNRESOLVED,
                                 'DNA remaining with the eluted beads is unassigned.'))
        f=inp('core_f','SourceforwardPCRprimer;historical exactpolymer unreviewed',K.OLIGO)
        r=inp('core_index','SourceNEBNext sequencing index primer;actualchambermember/width unassigned',K.OLIGO,state=index_inventory('Chamber sequencing index'))
        poly=inp('core_poly','SourceKAPASYBRmastermix;12cycles98/65/72')
        x=pcr('core_pcr',x,f,r,poly,'Source12cycle indexed PCR',
              'The selected CoRE precursor enters index PCR. Native primer ends and contacts remain open.',
              index=r.state.strands['index'].segs[0], interval=tuple(x.state.strands['top'].segs))
    else:
        als2=inp('library_als','SourceSIlibraryALS400mMKOH/10mMDTT/1%Tween20,roomtemperature3minthenice',K.CONDITION)
        x=separate('mda_denature',x,'Denature source MDA amplicon aliquot for second-strand processing',((als2,R.CONDITION),))
        ns2=inp('library_ns','SourceSI NS400mMHCl/600mMTrisHCl;do not importonchipTweenaddition',K.CONDITION)
        x=op('library_neutralize',x,'Neutralize source library aliquot',S.QUENCHING,((ns2,R.CONDITION),))
        hexa=inp('unmodified_hexamers','SI250ng unmodifiedrandomhexamers;distinct from mainMDAendnotation',K.OLIGO)
        pol1=inp('pol1','DNApolymeraseI/Ampligasebuffer/NEBbuffer2/dNTPs37°C1h,65°C10min')
        x=op('second_strand',x,'Source PolI treatment creates transposase-accessible duplex DNA',S.EXTENSION,((hexa,R.STRUCTURAL),(pol1,R.CATALYST)))
        seal=inp('ampligase','Ampligase37°C10minthen65°C10min')
        x=op('nick_seal',x,'Source nick sealing;chemical debris remain',S.NICK_SEALING,((seal,R.CATALYST),))
        x=clean('ethanol_recovery',x,'Sourceethanol precipitation/elution')
        tag=inp('nextera','Historical Nexteratransposase/HMWbuffer55°C5min')
        tags=inp('tag_adapters','Unassembled source transposase-loaded adapter components',K.ADAPTER)
        x=op('tagment',x,'Source transposon tagmentation',S.TAGMENTATION,((tag,R.CATALYST),(tags,R.STRUCTURAL)))
        protease=inp('transposase_protease','Sourceprotease50°C10min/70°C20min')
        x=op('inactivate_transposase',x,'Protease inactivate transposase;no physical protein removal asserted',S.DEPROTEINIZATION,((protease,R.CATALYST),))
        fill = inp('tag_klenow', 'Exonuclease-deficient Klenow')
        fill_nt = inp('tag_fill_dntp', 'Source separately added end-fill dNTPs', K.MOLECULAR)
        fill_condition = inp('tag_fill_condition', 'End-fill incubation and enzyme inactivation',
                             K.CONDITION)
        x = op('tag_fill', x, 'Extend single-stranded ends after transposase inactivation',
               S.EXTENSION, ((fill, R.CATALYST), (fill_nt, R.STRUCTURAL),
                             (fill_condition, R.CONDITION)),
               state=unknown('Filled-in tagged DNA ends; exact adapter and genomic sequence unassigned'))
        a=inp('adapter1','Source adapter1PCRprimer;historical source polymerunreviewed',K.OLIGO)
        b=inp('barcode_adapter','Sourcechamber barcodeadapterPCRprimer;member/widthunassigned',K.OLIGO,state=index_inventory('Chamber barcodeadapter index'))
        kapa=inp('tag_poly','SourceKAPASYBRfast mastermix')
        x=pcr('tag_pcr1',x,a,b,kapa,'First source7cyclePCR adds adapter/index sequences',
              'The actual substrate is tagged DNA after Klenow fill. Exact installed arms and first primer contacts remain open.',
              index=b.state.strands['index'].segs[0])
        p1=inp('illumina1','SourceIlluminaprimer1;fullsourcepolymerunreviewed',K.OLIGO)
        p2=inp('illumina2','SourceIlluminaprimer2;fullsourcepolymerunreviewed',K.OLIGO)
        second_kapa=inp('tag_poly2','KAPA SYBR FAST master mix for the second PCR, same formulation as PCR1')
        x=pcr('tag_pcr2',x,p1,p2,second_kapa,'Second source7cyclePCR;no unprinted interveningcleanup added',
              'The first PCR product supplies the second template. Exact PCR1-derived arms and '
              'the Illumina primer contacts remain open.',
              index=x.state.strands['indexed daughter'].segs[0])
        verification_source = 'Published SISSOR SI Appendix §I.4, post-PCR PAGE verification'
        verify_gel = inp('tag_verification_gel', 'PAGE for transposon-library verification',
                         K.CONDITION)
        aliquot = g.product('tag_verification_aliquot', 'Analytical PCR product aliquot',
                            K.QC, state=x.state, inferred=True)
        retained = g.product('tag_verification_retained', 'PCR stock retained for AMPure cleanup',
                             K.MOLECULAR, state=x.state, inferred=True)
        g.react('tag_allocate_verification', 'INFERRED — allocate PCR product to PAGE verification',
                S.SPLIT, ((x, R.TEMPLATE),), (aliquot, retained), changes_molecule=False,
                source=verification_source)
        verified = g.product('tag_verification_result', 'Analytical gel fraction outside the library',
                             K.QC, state=x.state)
        g.react('tag_verify_page', 'Verify the PCR product on the analytical gel', S.GENERIC,
                ((aliquot, R.TEMPLATE), (verify_gel, R.CONDITION)), (verified,),
                changes_molecule=False, source=verification_source)
        g.mark_terminal(Terminal(verified.id, Disposition.QC, 'PAGE verification; aliquot size is unassigned.'))
        g.declare_reviewed_scope((verify_gel.id, 'tag_allocate_verification', 'tag_verify_page'),
                                 verification_source)
        x = clean('tag_ampure', retained, 'Recover the transposon PCR products with AMPure XP')

    suffix = 'core' if route == 'core' else 'tag'
    selection_source = 'Published SISSOR SI Appendix §§ I.3–I.4'
    gel = inp(suffix + '_size_gel', 'PAGE selection for 300–700 bp products', K.SELECTION)
    selected = g.product(suffix + '_size_selected', 'Selected DNA-bearing gel fraction',
                         K.MOLECULAR, state=x.state)
    excluded = g.product(suffix + '_size_excluded', 'Eluted or gel-bound regions outside the chosen interval',
                         K.WASTE)
    g.react(suffix + '_size_select', 'Separate PCR products and retain the 300–700 bp fraction',
            S.SELECTION, ((x, R.TEMPLATE), (gel, R.SELECTION)), (selected, excluded),
            changes_molecule=False, source=selection_source)
    g.discard(excluded, 'Outside the library size window.')
    out = clean(suffix + '_library', selected, 'Extract the selected DNA library for same-cell pooling',
                kind=K.LIBRARY)
    g.declare_reviewed_scope((suffix + '_size_gel', suffix + '_size_select'), selection_source)
    parallel=g.product('other_chamber_libraries','Other23individually amplified/barcoded same-cell chamber libraries;matched source route,full molecular geometry unassembled',K.LIBRARY)
    g.react('parallel_preparations','Summarize known parallel neutralization/MDA/recovery/'+route+' library processing forother23chambers',S.MAGIC,((remaining,R.TEMPLATE),),(parallel,),reason='Same source operation program as representative chamber;separate molecular assignments,barcodes and exact products not individually expanded. No unrecovered DNA is assigned to these libraries.')
    pooled = g.product('cell_pool', 'Pool of separately barcoded libraries from the same source cell',
                       K.LIBRARY, state=out.state, source=selection_source)
    g.react('pool_libraries', 'Combine separately indexed libraries from the same cell before sequencing',
            S.POOL, ((out, R.TEMPLATE), (parallel, R.TEMPLATE)), (pooled,),
            source=selection_source)
    selected_archive = (
        ' SISSOR SI Appendix §I.3 assigns the CoRE method to Cell 3; SRP106579 '
        'identifies Cell 3 Chamber 01 as SRR5514743, Illumina HiSeq 2500. NCBI SRA '
        'reports one populated archive read field with mean length 98.83 bases. '
        'The pooled cycle program and the archive layout are separate evidence.'
        if route == 'core' else ''
    )
    run_source = 'Published SI Appendix §I.5, DNA sequencing using next-generation short-read sequencing'
    pilot = g.product('pilot_intake', 'Same-cell pool contribution for pilot fragment assessment',
                      K.LIBRARY, state=pooled.state, source=run_source)
    second_round = g.product('rapid_run_intake', 'Same-cell pool contribution for second-round sequencing',
                             K.LIBRARY, state=pooled.state, source=run_source)
    further_round = g.product('further_run_reserve', 'Stock for supplemental third-round sequencing if needed',
                              K.LIBRARY, state=pooled.state, source=run_source)
    g.react('allocate_sequencing_rounds', 'INFERRED — distinguish library contributions to successive runs',
            S.SPLIT, ((pooled, R.TEMPLATE),), (pilot, second_round, further_round), source=run_source)
    g.mark_terminal(Terminal(pilot.id, Disposition.UNRESOLVED,
                             'The reported 36- and 50-base pilot configurations differ by preparation.'))
    g.mark_terminal(Terminal(further_round.id, Disposition.UNRESOLVED,
                             'Use of the reserve and single- or paired-end format depend on the preparation.'))
    run_program = g.input('illumina_rounds', 'Second-round HiSeq rapid run',
                          K.CONDITION, source=run_source)
    submitted = g.product('submitted_cell_pool', 'Second-round same-cell pool at sequencing submission',
                          K.LIBRARY, state=second_round.state, source=run_source)
    g.react('submit_cell_pool', 'Submit the second-round library contribution to HiSeq',
            S.GENERIC, ((second_round, R.TEMPLATE), (run_program, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('allocate_sequencing_rounds', run_program.id,
                              'submit_cell_pool', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 100},
        read_uses={'Read 1': 'Use the second-round acquisition for coverage and base calling.'},
        limitation='SI Appendix §I.5 specifies 100-base single-end sequencing for the second rapid run. '
                   'This cycle count is for the reported second-round pool. No archive record is '
                   'assigned to that acquisition here. Some supplemental third-round acquisitions '
                   'used paired-end sequencing. Native primer, adapter and index contacts remain open.'
                   + selected_archive))

    g.declare_reviewed_scope(COMMON_SCOPE+(CORE_SCOPE if route=='core' else TRANSPOSON_SCOPE),SOURCE)
    g.add_source_item(SourceItem(
        'mda_initiation', 'Historical initiation chemistry of the chamber MDA primer',
        PRIMER_NOTE))
    if route == 'core':
        g.add_source_item(SourceItem(
            'core_library_contacts', 'CoRE termini and occupied historical NEBNext contacts',
            'SISSOR SI Appendix §I.3 and Peters Supplementary Methods describe the incision '
            'and fill route. The historical adapter junction after loop opening and the '
            'occupied PCR primer contacts remain unassigned.'))
    else:
        g.add_source_item(SourceItem(
            'transposon_library_contacts', 'Historical Nextera and two-stage PCR contacts',
            'SISSOR SI Appendix §I.4 describes end filling and two PCR stages. The occupied '
            'transposon, barcode and second-PCR primer contacts remain unassigned.'))
    g.add_source_item(SourceItem(
        'chamber_run_geometry', 'Native index, sequencing-primer landing and acquired layout',
        'SISSOR SI Appendix §I.5 specifies several run programs. The pooled endpoint leaves '
        'the selected cycle counts and occupied primer and index geometry unresolved.'))
    return g


# Literal source inventory from main Fig1/Results74/Methods164 and SI I.3-I.5.
# Unresolved source items are tracked separately for shared and route-specific obligations.
COMMON_SCOPE=tuple('cell device capture als lyse_separate partition ns neutralize mda_mix mda_components mda retrieval retrieve inactivate_phi29 mda_heat parallel_preparations pool_libraries cell_pool'.split())
CORE_SCOPE=tuple('core_incision core_klenow core_dntps core_fill neb_loop core_ligation core_ligate loop_user loop_user_components loop_open loop_beads loop_bead_capture loop_elution_water loop_water_elution core_f core_index core_poly core_pcr core_library_procedure core_library_step'.split())
TRANSPOSON_SCOPE=tuple('library_als mda_denature library_ns library_neutralize unmodified_hexamers pol1 second_strand ampligase nick_seal ethanol_recovery_procedure ethanol_recovery_step nextera tag_adapters tagment transposase_protease inactivate_transposase tag_klenow tag_fill_dntp tag_fill_condition tag_fill adapter1 barcode_adapter tag_poly tag_pcr1 illumina1 illumina2 tag_poly2 tag_pcr2 tag_ampure_procedure tag_ampure_step tag_library_procedure tag_library_step'.split())

def protocol_graph():return graph_for_route('core')
def _route_page(route, title):
    graph = graph_for_route(route)
    return ('<details><summary>' + title + '</summary>'
            + workflow_panel(workflow_from_protocol_graph(graph, 'submitted_cell_pool'))
            + '</details>')


def loop_adapter_reference():
    """The vendor's free adapter after opening, separate from the CoRE product."""
    hairpin = NEBNEXT_HAIRPIN_MODEL
    arms = NEBNEXT_USER_OPENED
    stem_width = hairpin.stem_len
    right_stem_start = len(arms.right_arm) - stem_width - len(hairpin.overhang_3)
    scene = Scene()
    scene.strand('left', [
        Segment('left stem', hairpin.left_stem),
        Segment('left fork', arms.left_arm[stem_width:]),
    ], mod5='P', mod3=arms.left_new_end, label='Reference left arm after USER')
    scene.anneal('right', [
        Segment('right fork', arms.right_arm[:right_stem_start]),
        Segment('right stem', hairpin.right_stem),
        Segment('free T overhang', hairpin.overhang_3, note='Preceding phosphorothioate bond'),
    ], to='left', pair=('right stem', 'left stem'), unpaired=('right fork',),
       mod5=arms.right_new_end, label='Reference right arm after USER')
    scene.overhang('right', 'free T overhang', polarity='3-prime', owner='adapter')
    return scene


def retained_core_route(graph):
    states = graph.materials
    route = Workflow(MolecularState('Separated genomic strands in one chamber',
                                    tuple(states['representative'].state.rows())),
                     track_graph=False)
    route.react('Produce dU-bearing copies in one chamber',
                states['retrieve_mixture'].state.rows(), name='Separately recovered MDA product',
                note='The published primer notation leaves the initiation chemistry open.')
    route.react('Excise dU and incise the copied strand',
                states['core_incision_mixture'].state.rows(), name='INFERRED — representative productive gap',
                note='The complementary strand retains the template base opposite the gap.')
    route.react('Copy from the incised site',
                states['core_fill_mixture'].state.rows(), name='INFERRED — copied genomic fragment',
                note='The recovered duplex replaces the representative dU-derived gap with a DNA base.')
    route.react('Attach the NEBNext loop adapter to the copied fragment',
                states['core_ligate_mixture'].state.rows(), name='CoRE duplex carrying the closed adapter',
                note='The genomic interval stays in the copied DNA. The exact ligation register remains open.')
    route.react('Open the attached adapter loop with USER',
                states['loop_cleanup'].state.rows(), name='Recovered CoRE duplex after USER opening',
                note='Opening the adapter acts outside the retained genomic duplex interval.')
    route.react('Add the chamber index and recover the library',
                states['submitted_cell_pool'].state.rows(), name='Representative CoRE contribution to sequencing',
                note='Index PCR and size selection preserve chamber identity in the pooled reads.')
    return workflow_panel(route, cls='long')


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['submitted_cell_pool']
    return '\n'.join((
        head('SISSOR — source-limited strand and chamber model'),
        '<main class="wrap"><h1>SISSOR</h1>',
        '<p><a href="01_sissor.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', plan.read_lengths['Read 1'],
                                   'Genomic sequence from one separately recovered chamber library',
                                   'include'),),
                        'Reported second HiSeq round. The sample index identifies a chamber. '
                        'Independent complementary fragments can support consensus when recovered.'),
        '<p>The Cell 3 Chamber 01 archive has one populated variable-length field. The run '
        'record leaves its acquisition round and physical index read open. The chamber identifier '
        'tracks the partition of recovery, while genomic sequence is aligned separately.</p>',
        '<h2>Retained CoRE molecular route</h2>',
        retained_core_route(graph),
        '<details><summary>Published acquisition programs and source limits</summary>',
        table(
            ('Sequencing round (SI Appendix §I.5)', 'Reported equipment and reads'),
            (('Initial library assessment', 'Genome Analyzer II, 36 bp single-end, PGP1#21 and #22; MiSeq, 50 bp single-end, PGP1#A1'),
             ('Second round', 'HiSeq rapid run, 100 bp single-end'),
             ('Third round as needed', 'HiSeq rapid and high-output modes, 100 bp single-end or paired-end')),
        ),
        info(plan.limitation), info(ARCHIVE_LAYOUT), info(PRIMER_NOTE),
        '<p><a href="https://www.ncbi.nlm.nih.gov/sra/SRR5514743">Cell 3 Chamber 01 archive record</a></p>',
        '</details>',
        '<details><summary>NEBNext free loop adapter and USER reference</summary>',
        info('The NEB E7335 v2.0 manual identifies the 5′ phosphate, internal dU '
             'and phosphorothioate bond preceding the terminal T. Its 3′ T '
             'normally pairs with a substrate dA. The CoRE appendix does not describe '
             'a dA-tailing step, so the study insert–adapter junction remains unresolved.'),
        oligo('Reference NEBNext loop adapter', [Segment('ordered adapter', NEBNEXT_HAIRPIN_MODEL.sequence)],
              mods='phosphate'),
        panel(loop_adapter_reference().rows(), caption='INFERRED — USER opening of the free vendor adapter'),
        '</details>',
        '<details><summary>Full chamber separation, CoRE preparation and sequencing handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_cell_pool')), '</details>',
        _route_page('transposon', 'Independent transposon library route'),
        '</main>',
    ))

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();a,b=separate_duplex('example','ACGTCAGGTTACGATC');p=partition_selected((a,b),{a.ident:0,b.ident:1})
    c('Complementary fragments can occupy different chambers',(p.chambers[0],p.chambers[1]),((a,),(b,)))
    same=partition_selected((a,b),{a.ident:0,b.ident:0})
    c('A chamber may contain multiple template strands',len(same.chambers[0]),2)
    missing=partition_selected((a,b),{a.ident:0,b.ident:None})
    c('Unrecovered DNA remains accounted separately',missing.unrecovered,(b,))
    try:partition_selected((a,b),{a.ident:0});bad=False
    except ValueError:bad=True
    c('No implicit strand disappearance with incomplete assignments',bad,True)
    try:partition_selected((a,b),{a.ident:0,b.ident:24});bad=False
    except ValueError:bad=True
    c('Destinations must be within the explicit chamber set',bad,True)
    c('Caller-supplied unverified sequences are inferred by default',a.inferred,True)
    g=protocol_graph();t=graph_for_route('transposon')
    c('Capture/retrieval preserve molecular identity',(g.steps['capture'].changes_molecule,g.steps['retrieve'].changes_molecule),(False,False))
    c('One stock supplies primer and nucleotide components',tuple(g.steps['mda_components'].outputs),('mda_hexamers','mda_phi29','mda_nucleotides','mda_buffer'))
    c('MDA nucleotide contribution is molecular substrate',next(i.role for i in g.steps['mda'].inputs if i.material=='mda_nucleotides'),R.STRUCTURAL)
    c('CoRE fill consumes the heat-treated, incised preparation',
      tuple(g.steps[key].inputs[0].material for key in ('core_incision_inactivate', 'core_fill')),
      ('core_incision_mixture', 'core_incision_inactivate_mixture'))
    c('Loop ligation consumes the separately heated Klenow product',
      tuple(g.steps[key].inputs[0].material for key in ('core_fill_hold', 'core_ligate')),
      ('core_fill_mixture', 'core_fill_hold_mixture'))
    incision = g.materials['core_incision_mixture'].state
    c('CoRE incision retains one base opposite a gap and a 3′ extension end',
      (incision.strands['intact template'].segs[1].top, incision.strands['extendable fragment'].mod3),
      ('A', 'OH'))
    mda = g.materials['mda_mixture'].state
    copied = g.materials['core_fill_mixture'].state
    c('The same representative MDA dU interval is filled with T after incision',
      (mda.strands['bottom'].segs[1].top, copied.strands['bottom'].segs[1].top), ('U', 'T'))
    final = g.materials['submitted_cell_pool'].state
    c('The CoRE indexed library preserves the copied duplex interval',
      tuple(part.top for part in final.strands['indexed daughter'].segs[1:]),
      tuple(part.top for part in copied.strands['top'].segs))
    c('CoRE PCR geometry references the recovered USER-treated precursor',
      g.steps['core_pcr'].geometry.template is g.materials['loop_cleanup'].state, True)
    for route_graph, route_item in ((g, 'core_library_contacts'),
                                    (t, 'transposon_library_contacts')):
        missing = ('mda_initiation', route_item, 'chamber_run_geometry')
        c(f'{route_item} keeps shared and route-specific source gaps open',
          route_graph.publication_problems(),
          [f"authoritative source item '{item}' is not accounted for" for item in missing])
    c('Both source routes remain incomplete',(g.publishable,t.publishable),(False,False))
    c('No finished-page marker','data-protocol-complete=' in render_page(),False)
    c('Separate bulk library routes do not physically combine','core_pcr' not in t.steps and 'tag_pcr1' not in g.steps,True)
    c('Protease does not erase transposase digestion material',t.steps['tag_fill'].inputs[0].material,'inactivate_transposase_mixture')
    main=sources_root()/HERE.parent.name/'pnas.1707609114_PMC5703283.xml.txt'
    if main.exists():
        text=main.read_text();c('Original end wording retained without replacing it','3′ phosphorylated random hexamers' in text,True)
    else:c.skip('Published end-notation transcription','External source unavailable')
    c.report()
