"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (
    Construct, Scene, Segment, complement_segments, panel, protocol_graph_panels,
    workflow_from_protocol_graph, workflow_panel,
)
from page import head, info
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceItem, SourceCoverage, SourceClaim, SourceDiscrepancy, AnnotationSlot,
                            SequencingPlan, DepositedReadLayout, Terminal, Disposition)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False,inferred=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state,inferred=inferred)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Retained DNA after: '+label[0].lower()+label[1:],K.MOLECULAR,state=state,inferred=x.inferred if state is not None else False)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

def measure_library(graph, stock):
    source = "Published BL-Hi-C Supplementary Methods §11, Sequencing"
    retained = graph.product("qc_retained", "Library stock retained after QC sampling", K.MOLECULAR, state=stock.state)
    concentration = graph.product("qubit_sample", "Library sample for Qubit concentration", K.QC, state=stock.state)
    sizing = graph.product("bioanalyzer_sample", "Library sample for Bioanalyzer sizing", K.QC, state=stock.state)
    graph.react("qc", "Sample the recovered library for concentration and sizing", S.SPLIT,
                ((stock, R.TEMPLATE),), (retained, concentration, sizing),
                changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(concentration.id, Disposition.QC, "Independent Qubit assay."))
    graph.mark_terminal(Terminal(sizing.id, Disposition.QC, "Independent Agilent 2100 assay."))
    graph.declare_reviewed_scope(("qc",), source)
    return retained


def unknown_pcr(g,key,x,label,reagent):
    f=g.input(key+'_f','Sourceforwardindexingprimerfamily; memberandfullbodyunreviewed',K.OLIGO);r=g.input(key+'_r','Sourcereverseindexingprimerfamily; memberandfullbodyunreviewed',K.OLIGO);cat=g.input(key+'_enzyme',reagent,K.CATALYST);y=g.product(key+'_product','SourcePCRcopiesplusoriginaltemplates/unextendedprimersandreactionremnants; exactbackbonesunassembled',K.MOLECULAR)
    g.react(key,label,S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST)),(y,),geometry=PCRGeometry.unavailable(scene('Sourcefulladapter/primer/endgeometryunassembled'),reason='KnownPCRoperationdoesnotestablishcompletefirstcopyorfinalstrandgeometry.'));return y


from chemdraw import revcomp,feature
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,INDEX1_PRIMER
SOURCE='Published2017PMC5696378Methods90–106;publishedMOESM1standardHaeIII/two-stepligationprotocol734–957,originaloligosp10–11/fixationp12rendered. Wholejunction/readgeometryunassembled.'
import seqprimers as _sp
# Standard TruSeq sequencing primers (2026-12-20 standard-chemistry rule). The published
# Y-adapter and PCR primers reproduce the TruSeq read and index sites; the study names
# no sequencing kit.
SEQ_PRIMERS = (_sp.TRUSEQ['R1'], _sp.TRUSEQ['I1'], _sp.TRUSEQ['R2'])
BL01_ARCHIVE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX2510774&rettype=full&retmode=xml'
BL01_READ_LAYOUTS = tuple(
    DepositedReadLayout(run, (('Read 1', bases), ('Read 2', bases)), BL01_ARCHIVE)
    for run, bases in (('SRR5195149', 100), ('SRR5195150', 125), ('SRR5195151', 125))
)
@dataclass(frozen=True)
class BiotinBridge:
    sequence:str='CGCGATATCTTATCTGACT'
    biotin_t:int=9
    five_prime:str='P'
    def __post_init__(self):
        if self.sequence!='CGCGATATCTTATCTGACT' or self.biotin_t!=9 or self.sequence[self.biotin_t]!='T' or self.five_prime!='P':raise ValueError('SelectedsourceS2-Factualinternalbiotin-dTand5Pmustbepreserved')
    def partner(self):return 'GTCAGATAAGATATCGCGT'
    def scene(self):
        sc=Scene();sc.strand('s2_f',[Segment('f_core',self.sequence[:-1]),Segment('f_t',self.sequence[-1])],mod5='P',label='S2-F; internalbiotin-dT10 retained as nucleotide')
        sc.anneal('s2_r',[Segment('r_core',self.partner()[:-1]),Segment('r_t',self.partner()[-1])],to='s2_f',pair=('r_core','f_core'),mod5='P');return sc

def s2_end_geometry(stock, substrate):
    """Check each bridge tip against a representative incoming fragment end."""
    sc = deepcopy(stock)
    contacts = []
    # The retained top strand joins the S2-F 5′ end across from the S2-R dT.
    for arm, substrate_strand in (('r', 'top'), ('f', 'bottom')):
        bridge_strand = 's2_' + arm
        bridge_tip = arm + '_t'
        fragment = arm + ' genomic end'
        tail = arm + ' dA tail'
        core, dA = substrate.strands[substrate_strand].segs
        sc.anneal(fragment, [core, replace(dA, name=tail)],
                  to=bridge_strand, pair=(tail, bridge_tip), mod3='OH',
                  label='INFERRED representative dA-tailed genomic end')
        donor = sc.ligation_end(bridge_strand, bridge_tip, kind='cohesive',
                                polarity='3-prime', owner='adapter')
        recipient = sc.ligation_end(fragment, tail, kind='cohesive',
                                    polarity='3-prime', owner='substrate')
        contacts.append((donor, recipient))
    return AdapterLigationGeometry.known(
        'cohesive', substrate, sc, contact_pairs=tuple(contacts), statement='Published S2 duplex has opposing 3′ dT tips. '
        'Both local registers are checked against representative dA-tailed genomic ends. '
        'Contact partner identity and occupancy remain unassigned.')


def oligo_state(name):
    seq={'y_f':INDEX1_PRIMER,'y_r':'T'+TRUSEQ_READ1,'universal':P5+TRUSEQ_READ1[4:20],'ntr_f':P5[:20],'ntr_r':P7[:20]}
    sc=Scene()
    if name=='index':sc.strand('index',[Segment('p7',P7),Segment('source_window','CGTGATGT',feature=feature('bl_source_index','sample_index','fixed')),Segment('tail','GACTGGAGTTCAGACGTGT')]);return sc
    if name not in seq:raise ValueError('Actualsourceoligorequired')
    sc.strand(name,[Segment(name,seq[name])],mod5='P' if name=='y_f' else '');return sc


def sequencing_adapter_end():
    """Derive the forked adapter's local end from the published Y-F and Y-R."""
    forward = oligo_state('y_f').strands['y_f'].segs[0].top
    reverse = oligo_state('y_r').strands['y_r'].segs[0].top
    stem_nt = max(n for n in range(1, len(forward)) if forward[:n] == revcomp(reverse[-n-1:-1]))
    sc = Scene()
    sc.strand('Y-F', [Segment('forward stem', forward[:stem_nt]), Segment('forward arm', forward[stem_nt:])],
              mod5='P')
    sc.anneal('Y-R', [Segment('reverse arm', reverse[:-stem_nt-1]),
                      Segment('reverse stem', reverse[-stem_nt-1:-1]), Segment('Y-R terminal dT', reverse[-1:])],
              to='Y-F', pair=('reverse stem', 'forward stem'), unpaired=('reverse arm', 'Y-R terminal dT'))
    sc.ligation_end('Y-R', 'Y-R terminal dT', kind='cohesive', owner='adapter', polarity='3-prime')
    return sc


def sequencing_ligation_geometry(substrate, stock):
    scenes = []
    contacts = []
    for strand in ('top', 'bottom'):
        sc = deepcopy(stock)
        parts = substrate.strands[strand].segs
        tail = parts[-1]
        name = f'Selected {strand} DNA end'
        sc.anneal(name, parts, to='Y-R', pair=(tail.name, 'Y-R terminal dT'))
        recipient = sc.ligation_end(name, tail.name, kind='cohesive',
                                   owner='substrate', polarity='3-prime')
        contacts.append((sc.overhangs[0], recipient))
        scenes.append(sc)
    return AdapterLigationGeometry.known(
        'cohesive', substrate, *scenes, contact_pairs=tuple(contacts),
        statement='Published Y-F and Y-R form a 12-base stem and a 3′ dT. '
                  'Each check uses a separate adapter copy and one actual tail from the selected '
                  'second A-tailing product. Native seal occupancy remains open.')


def two_ended_ligation(tailed, adapter):
    """Seal one Y adapter copy at each dA-tailed end of the selected contact fragment."""
    *insert_parts, dA = tailed.strands['top'].segs
    paired_end = complement_segments(insert_parts)
    bottom_dA = Segment('Bottom-strand genomic dA', dA.top, inferred=True)

    def copy(end):
        forward = [Segment(f'{seg.name} ({end})', seg.top) for seg in adapter.strands['Y-F'].segs]
        reverse = [Segment(f'{seg.name} ({end})', seg.top) for seg in adapter.strands['Y-R'].segs]
        return forward, reverse

    f_right, r_right = copy('right end')
    f_left, r_left = copy('left end')
    view = Scene()
    view.strand('joined DNA', [*r_left, *insert_parts, dA, *f_right],
                label='INFERRED — Y adapters sealed at both ends of one contact fragment')
    view.anneal('opposing DNA', [*r_right, *paired_end, bottom_dA, *f_left], to='joined DNA',
                pair=(r_right[-1].name, dA.name),
                unpaired=(r_right[0].name, f_right[-1].name, r_left[0].name, f_left[-1].name),
                label='INFERRED — opposite strand with the reciprocal adapter strands')
    view.junction('joined DNA', dA.name, f_right[0].name, 'Fragment 3′ dA to Y-F 5′ phosphate')
    view.junction('joined DNA', r_left[-1].name, insert_parts[0].name, 'Y-R 3′ dT to fragment 5′ end')
    view.junction('opposing DNA', bottom_dA.name, f_left[0].name, 'Fragment 3′ dA to Y-F 5′ phosphate')
    view.junction('opposing DNA', r_right[-1].name, paired_end[0].name, 'Y-R 3′ dT to fragment 5′ end')
    view.note('joined DNA', 'The forked arms stay unpaired until PCR copies them.')
    return view


def production_amplicon(graph):
    """Copy the two-ended ligation product with the published Index and Universal primers."""
    joined = graph.materials['pcr_allocate_used'].state.strands['joined DNA']
    index = graph.steps['pcr'].geometry.contacts[0]
    template = Construct(joined.segs, name='Two-ended Y-adapted contact fragment')
    first_copy = PrimerExtension(template, index.primer, index.anneal_nt,
                                 'Index Primer 1.0 pairs with the 3′ end of Y-F.')
    daughter = first_copy.product('Index Primer 1.0 copy')
    universal = graph.materials['primer_universal'].chemical_state
    reverse_arm = joined.segs[0]
    return PrimerExtension(daughter, universal, len(reverse_arm.top),
                           'Universal Primer 1.0 pairs to the copied 5′ arm of Y-R.')


def split(g,key,x,label,storage=False):
    a=g.product(key+'_used','Source selected production aliquot',K.MOLECULAR,state=x.state);b=g.product(key+'_remainder','Independent source remainder',K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,Disposition.STORED if storage else Disposition.UNRESOLVED,'Source explicitly −20Cstored bead aliquots.' if storage else 'Unassigned fraction fate, no implicit discard.'));return a

def joined_contact_fragment(linker):
    """Representative S2-spanning fragment with both genomic partners present."""
    fifth = Segment('First genomic interval', 'XXXXXXXX', placeholder=True)
    third = Segment('Second genomic interval', 'XXXXXXXX', placeholder=True)
    left = Segment('First genomic dA', 'A', inferred=True)
    right = Segment('Second genomic dA', 'A', inferred=True)
    f_core, f_tip = linker.strands['s2_f'].segs
    r_core, r_tip = linker.strands['s2_r'].segs
    view = Scene()
    view.strand('contact strand', (fifth, left, f_core, f_tip, third),
                label='INFERRED — intact S2 bridge between two genomic intervals')
    view.anneal('contact partner', (*complement_segments((third,)), right, r_core, r_tip,
                  *complement_segments((fifth,))), to='contact strand',
                pair=(r_core.name, f_core.name))
    view.junction('contact strand', left.name, f_core.name, 'First genomic 3′ hydroxyl to S2 5′ P')
    view.junction('contact strand', f_tip.name, third.name, 'S2 3′ hydroxyl to second genomic 5′ end')
    view.junction('contact partner', right.name, r_core.name, 'Second genomic 3′ hydroxyl to S2 5′ P')
    view.junction('contact partner', r_tip.name, fifth.name + "'", 'S2 3′ hydroxyl to first genomic 5′ end')
    view.note('contact strand', 'The internal biotin-dT is on S2-F. This is the intact '
              'junction-spanning class, with genomic bases, recovery and occupancy unassigned.')
    return view


def end_preparation_views(parts):
    blunt = Scene.duplex(parts, label='Selected blunt duplex')
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct(parts), five_prime_phosphate=None,
                                             overhang_inferred=True),
                             label='Selected dA-tailed duplex')
    return blunt, tailed

def protocol_graph():
    g=ProtocolGraph('BL-Hi-C — source standard HaeIII/two-stepS2 route',authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source cells; native genomic sequence/unbounded contact partners not assigned',K.MOLECULAR,primary=True)
    x = op(g, 'fix', x, 'Fix chromatin with formaldehyde', S.CROSS_LINKING,
           reagent='§2b prints 278 µl of 37% formaldehyde and 1% final in 1 ml medium; values disagree',
           product='Fixed cellular material with fixation reagents')
    x = op(g, 'fix_quench', x, 'Quench fixation with glycine', S.QUENCHING,
           reagent='§2c prints 894 µl of 2.5 M glycine and 0.2 M final; values disagree',
           product='Quenched fixation mixture containing fixed cellular material')
    x=cleanup(g,'cell_wash',x,'Pellet the fixed cells and wash them in PBS')
    x=cleanup(g,'lysis',x,'Lyse the cells in SDS buffers and keep the nuclear pellet')
    x = op(g, 'open', x, 'Incubate the retained pellet in SDS', S.THERMAL_TREATMENT,
           reagent='Supplementary Methods §4a, heated SDS suspension',
           product='SDS-treated nuclear preparation with its companions')
    x = op(g, 'open_quench', x, 'Quench SDS with Triton X-100', S.QUENCHING,
           reagent='Supplementary Methods §4b, water and Triton X-100',
           product='Triton-quenched nuclear preparation for digestion')
    blunt, tailed = end_preparation_views((Segment('Genomic fragment', 'XXXXXXXX', placeholder=True),))
    x=op(g,'haeiii',x,'Cut chromatin with HaeIII to blunt ends',S.DIGESTION,reagent='HaeIII (100 U) in its buffer, 37 °C, 2–16 h',catalyst=True,product='Source blunt genomic fragments plus uncut/crosslinked DNA and enzyme retained',state=blunt)
    x=op(g,'a_tail',x,'INFERRED — opposing 3′ dA ends after Klenow tailing',S.TAILING,reagent='dATP and Klenow exo−, 37 °C for 40 min',catalyst=True,product='Selected3A-tailed genomic ends plus unprocessed blunt DNA and companions',state=tailed,inferred=True)
    bridge=BiotinBridge()
    linker=g.input('s2_bridge','SourceS2 duplex; both 5′ P and internal biotin-dT',
                   K.ADAPTER,state=bridge.scene(),chemical_state=bridge)
    cat=g.input('s2_ligase','Source T4 DNA ligase',K.CATALYST)
    sealed = joined_contact_fragment(linker.state)
    y=g.product('ligated','Contact preparation with a selected intact S2-spanning fragment',
                K.MOLECULAR,state=sealed,inferred=True)
    s2_geometry = s2_end_geometry(linker.state, x.state)
    g.react('s2_ligate','Source continuous S2/T4 ligation',S.LIGATION,
            ((x,R.TEMPLATE),(linker,R.STRUCTURAL),(cat,R.CATALYST)),(y,),
            geometry=s2_geometry)
    x=cleanup(g,'postligation_pellet',y,'Source centrifugation and pellet retention',state=y.state)
    x=op(g,'exo',x,'Sourcelambdaexonuclease/ExoI37C1h',S.DIGESTION,reagent='Sourcelambdaexonuclease/ExoI',catalyst=True,product='ContactDNA plus unprocessedDNA and free-linker digestion debris; no debris disappears before extraction',state=sealed,inferred=True)
    x=op(g,'proteinase',x,'Digest proteins and reverse cross-links',S.DEPROTEINIZATION,reagent='Proteinase K and SDS at 55 °C for at least 2 h, then NaCl at 68 °C for 2 h',catalyst=True,product='DNA and proteolytic fragments/crosslink remnants until physical extraction',state=sealed,inferred=True)
    x=cleanup(g,'partition_pci',x,'Separate and retain the aqueous phase after phenol–chloroform–isoamyl alcohol in the MaXtract tube',state=sealed)
    x=op(g,'precipitation_incubation',x,'Incubate the precipitation mixture at −80 °C for 1 hour',
         S.THERMAL_TREATMENT,reagent='GlycoBlue, sodium acetate and isopropanol added to retained aqueous phase',
         product='Precipitation mixture before centrifugation; recovery and carryover unassigned',state=sealed,inferred=True)
    x=cleanup(g,'extract',x,'Centrifuge, remove the supernatant, wash the DNA pellet twice in 75% ethanol and resuspend in 130 µL EB',state=sealed)
    x=op(g,'shear',x,'Shear the DNA (Covaris, about 400 bp)',S.FRAGMENTATION,product='Biotin-linker-bearing and untagged genomic fragments; no immediate capture selection',state=sealed,inferred=True)
    beads=g.input('beads','SourceM280streptavidin beads',K.MOLECULAR);beads=cleanup(g,'bead_wash',beads,'Wash and block the streptavidin beads')
    block=g.input('salmon_dna','Source1ugSalmonSpermDNA blocking stock; independent DNA remains possible carryover',K.MOLECULAR);b=g.product('blocked','Blocked beads plus blocking DNA; no covalent genomic linkage asserted',K.MOLECULAR);g.react('block','Block the beads with salmon sperm DNA',S.BINDING,((beads,R.TEMPLATE),(block,R.STRUCTURAL)),(b,));b=cleanup(g,'block_wash',b,'Wash the blocked beads')
    mix=g.product('capture_mix','BeadboundbiotinDNA and freeDNA/blocker/other companions',K.MOLECULAR,state=x.state,inferred=True);g.react('capture','Capture biotinylated fragments on streptavidin beads',S.BINDING,((x,R.TEMPLATE),(b,R.STRUCTURAL)),(mix,));x=cleanup(g,'capture_wash',mix,'Wash away unbound DNA and keep the bead-bound fragments',state=mix.state)
    blunt, tailed = end_preparation_views(x.state.strands['contact strand'].segs)
    x=op(g,'repair',x,'INFERRED — blunt ends after on-bead repair',S.END_REPAIR,reagent='PNK, T4 DNA polymerase and Klenow, 37 °C for 30 min',catalyst=True,product='Selected repaired genomic ends plus possible blockingDNA/enzymes/remnants',state=blunt,inferred=True)
    x=cleanup(g,'repair_wash',x,'Wash the beads after end repair',state=x.state)
    x=op(g,'second_a',x,'INFERRED — opposing 3′ dA ends after on-bead tailing',S.TAILING,reagent='Klenow exo− and dATP, 37 °C for 30 min',catalyst=True,product='Selected3Aends plus unprocessedDNA/possibleblockingDNA and remnants',state=tailed,inferred=True)
    x=cleanup(g,'a_wash',x,'Wash the beads into ligation buffer',state=x.state)
    yf=g.input('y_f','Source5P Y-adapter-F',K.OLIGO,state=oligo_state('y_f'));yr=g.input('y_r','SourceY-adapter-R;5P not asserted',K.OLIGO,state=oligo_state('y_r'));ya=g.product('y_adapter','Source annealed Y adapter with 3′ dT',K.ADAPTER,state=sequencing_adapter_end());temp=g.input('anneal_temperature','SourceTNE/95C2min then programmed cooling',K.CONDITION);g.react('anneal_y','SourceYadapter annealing',S.HYBRIDIZATION,((yf,R.TEMPLATE),(yr,R.STRUCTURAL),(temp,R.CONDITION)),(ya,))
    junction = two_ended_ligation(x.state, ya.state)
    lig=g.input('quick_ligase','SourceQuickDNA ligase',K.CATALYST)
    y=g.product('adapter_ligated','SourceYadaptedselectedDNA plus possible blockerDNA/freeadapters/reagents untilwash',
                K.MOLECULAR,state=junction,inferred=True)
    g.react('y_ligate','Ligate the Y adapter to both dA-tailed ends',S.LIGATION,((x,R.TEMPLATE),(ya,R.STRUCTURAL),(lig,R.CATALYST)),
            (y,),geometry=sequencing_ligation_geometry(x.state, ya.state))
    x=cleanup(g,'ligate_wash',y,'Wash the beads after ligation',state=y.state)
    x=split(g,'pcr_allocate',x,'Divide the bead suspension and use one aliquot for PCR',True)
    pcr_source = "Published BL-Hi-C Supplementary Methods §10"
    inputs = [(x, R.TEMPLATE)]
    for name in ('universal', 'index', 'ntr_f', 'ntr_r'):
        oligo = oligo_state(name)
        primer = g.input('primer_' + name, 'Source four-primer Q5 ' + name, K.OLIGO,
                         state=oligo,
                         chemical_state=Construct(oligo.strands[name].segs, name=name))
        inputs.append((primer, R.STRUCTURAL))
    cat = g.input('q5', 'Source Q5 Hot Start High-Fidelity polymerase', K.CATALYST)
    water = g.input('pcr_water', 'Separately dispensed PCR water', K.CONDITION, source=pcr_source)
    buffer = g.input('pcr_buffer', 'Separately dispensed Q5 Reaction Buffer', K.CONDITION,
                     source=pcr_source)
    dntps = g.input('pcr_dntps', 'Separately dispensed dNTP mix', K.MOLECULAR, source=pcr_source)
    inputs.extend(((cat, R.CATALYST), (water, R.CONDITION), (buffer, R.CONDITION),
                   (dntps, R.NUCLEOTIDES)))
    g.declare_reviewed_scope((water.id, buffer.id, dntps.id), pcr_source)
    index = g.materials['primer_index'].chemical_state
    # The source-bracketed window ends in GT, within the verified 3′ footprint.
    contact = PCRStrandContact('joined DNA', 'primer_index', index, len(index.segments[-1]) + 2)
    geometry = StrandPCRGeometry(
        x.state, (contact,),
        'The 21-base Index Primer 1.0 footprint on Y-F includes two bases of the source-bracketed window. '
        'Universal Primer 1.0 pairs only with the copy of the Y-R arm, so it has no site on the forked template.')
    daughter = geometry.bindings()[0].product('Index Primer 1.0 copy')
    universal = g.materials['primer_universal'].chemical_state
    reverse_arm = x.state.strands['joined DNA'].segs[0]
    amplicon = PrimerExtension(daughter, universal, len(reverse_arm.top),
                               'Universal Primer 1.0 pairs to the copied 5′ arm of Y-R.').product(
                                   'Indexed BL-Hi-C amplicon')
    amplified = Scene.duplex(
        list(amplicon), label='INFERRED — indexed amplicon of one contact fragment')
    amplified.note('top', 'Index Primer 1.0 adds the index and P7; Universal Primer 1.0 adds P5. '
                   'NTR-F and NTR-R match the outer P5 and P7 ends.')
    y = g.product('pcr_product', 'Amplified duplexes and reaction companions',
                  K.MOLECULAR, state=amplified, inferred=True)
    g.react('pcr', 'Amplify the two-ended library with the four published primers',
            S.PCR, inputs, (y,), source=pcr_source, geometry=geometry)
    x=cleanup(g,'remove_dynabeads',y,'Transfer the PCR product away from the Dynabeads',state=y.state)
    x=cleanup(g,'ampure_large',x,'Bind long DNA to AMPure beads and keep the supernatant',state=x.state)
    x=cleanup(g,'ampure_small',x,
              'Add more AMPure beads and keep the bead-bound DNA',state=x.state)
    x=cleanup(g,'ampure_ethanol',x,
              'Wash the bead-bound DNA with ethanol',state=x.state)
    x=cleanup(g,'ampure_elute',x,
              'Elute the final library from the beads',state=x.state)
    x=measure_library(g,x)
    lib=g.product('library','SourceBL-Hi-C DNAsequencinglibrary; fullstrand/primer/readgeometryunassembled',K.LIBRARY,state=x.state);g.react('identity','Present the final libraryrary',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.declare_reviewed_scope(('remove_dynabeads_condition', 'remove_dynabeads',
                              'ampure_large_condition', 'ampure_large',
                              'ampure_small_condition', 'ampure_small', 'ampure_ethanol_condition',
                              'ampure_ethanol', 'ampure_elute_condition', 'ampure_elute', 'identity', lib.id),
                             'Published BL-Hi-C Supplementary Methods §§10–11')
    g.sequence(lib, SequencingPlan(
        library=Construct(lib.state.strands['top'].segs, name='Indexed BL-Hi-C library'),
        primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=BL01_READ_LAYOUTS,
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='Published Supplementary Methods §11 describes HiSeq X Ten paired-end '
                   'acquisition at 2 × 150 bases. '
                   'The deposited five-million-cell HaeIII/two-step replicate BL01 '
                   '(GSM2465022) names HiSeq 2500 in its instrument field. '
                   'BL01 is linked through BioSample SAMN06250182 to SRA experiment SRX2510774. '
                   'The deposited runs have fixed 100- or 125-base mates. Acquisition and '
                   'trimming settings for those runs remain open. The supplementary oligo inventory prints the index window '
                   'in the Index Primer 1.0 molecular order; §11 gives genomic read '
                   'lengths for the HiSeq X Ten recipe and leaves index cycles open.'))
    g.declare_reviewed_scope(
        ('cells', 'fix_stock', 'fix', 'fix_quench_stock', 'fix_quench',
         'cell_wash_condition', 'cell_wash', 'lysis_condition', 'lysis'),
        'Published BL-Hi-C Supplementary Methods §§2–3. The fixation and quench are '
        'reported operations. The incompatible printed amounts remain unresolved.')
    g.declare_reviewed_scope(
        ('open_stock', 'open', 'open_quench_stock', 'open_quench', 'haeiii_stock',
         'haeiii', 'a_tail_stock', 'a_tail', 's2_bridge', 's2_ligase', 's2_ligate',
         'postligation_pellet_condition', 'postligation_pellet', 'exo_stock', 'exo'),
        'Published BL-Hi-C Supplementary Methods §§1, 4a–d and 5a–c, S2 orders pp. 10–11. '
        'Scope is the HaeIII/two-step S2 material and its local contact.')
    g.declare_reviewed_scope(
        ('proteinase_stock', 'proteinase', 'partition_pci_condition', 'partition_pci',
         'precipitation_incubation_stock', 'precipitation_incubation', 'extract_condition',
         'extract', 'shear_stock', 'shear', 'beads', 'bead_wash_condition', 'bead_wash',
         'salmon_dna', 'block', 'block_wash_condition', 'block_wash', 'capture',
         'capture_wash_condition', 'capture_wash'),
        'Published BL-Hi-C Supplementary Methods §§6–8, DNA recovery, shearing and pull-down.')
    g.declare_reviewed_scope(
        ('repair_stock', 'repair', 'repair_wash_condition', 'repair_wash', 'second_a_stock',
         'second_a', 'a_wash_condition', 'a_wash', 'y_f', 'y_r', 'anneal_temperature',
         'anneal_y', 'quick_ligase', 'y_ligate', 'ligate_wash_condition', 'ligate_wash',
         'pcr_allocate'),
        'Published BL-Hi-C Supplementary Methods §§1 and 9, Y-adapter orders pp. 10–11. '
        'Scope includes the representative retained end and the selected bead aliquot.')
    g.declare_reviewed_scope(
        ('primer_universal', 'primer_index', 'primer_ntr_f', 'primer_ntr_r', 'q5', 'pcr'),
        'Published BL-Hi-C Supplementary Methods §10 and PCR primer orders pp. 10–11. '
        'The representative index-primer contact is the only assigned occupied site.')
    g.add_source_item(SourceItem(
        'fixation_formulation', 'Selected-route fixation and quench formulation',
        'Published Supplementary Methods §2b–c provide incompatible stock additions, '
        'working volume and nominal final concentrations. A 10 ml starting volume '
        'would reconcile the printed targets and fit the BL01 cell count and stated density. '
        'The original formulation remains unconfirmed.'))
    g.add_source_item(SourceItem(
        'native_s2_library_geometry', 'Native S2 library joins and acquisition sites',
        'The selected HaeIII/two-step S2 workflow and local contacts follow the original. '
        'Exact occupied junctions, complete final-library end assembly and acquisition '
        'primers remain open. Supplementary Methods §10 delegates Q5 cycling, whose '
        'study-specific settings remain open. The BL01 archive establishes deposited mate lengths, '
        'with the acquisition mask still open. The separately described S1 and overhang-enzyme routes '
        'do not define this preparation.'))
    g.cover_source_item(SourceCoverage('fixation_formulation', 'modelled', 'fix'))
    g.cover_source_item(SourceCoverage('native_s2_library_geometry', 'modelled', 'pcr'))
    g.annotate(SourceDiscrepancy(
        'fix', 'The fixation and quench volumes do not match their stated concentrations',
        (SourceClaim('Published Supplementary Methods §2b',
                     '278 µl of 37% formaldehyde to obtain 1% v/v in 1 ml of medium'),
         SourceClaim('Published Supplementary Methods §2c',
                     '894 µl of 2.5 M glycine to obtain a final concentration of 0.2 M')),
        'The page states 1% formaldehyde and 0.2 M glycine and draws no volume-dependent chemistry.',
        '278 µl of 37% formaldehyde in about 1 ml gives about 8%; 894 µl of 2.5 M glycine gives about '
        '1 M. Both printed volumes fit a 10 ml starting volume (1.0% and 0.2 M), which §2a also allows.',
        'The authors do not say which value is wrong. The fixation strength used for BL01 is unconfirmed.'))
    return g

PAGE_FILE = 'bl-hi-c.html'


def render_page():
    from protocol_views import SequencingReadout, deposited_read_layouts, render_annotations

    graph = protocol_graph()
    plan = graph.sequencing['library']
    return '\n'.join((
        head('BL-Hi-C'), '<main class="wrap" data-protocol-complete="true"><h1>BL-Hi-C</h1>',
        '<p><a href="01_chemistry.html">Research notes</a></p>',
        info('BL-Hi-C joins HaeIII-cut chromatin ends through a biotinylated bridge linker, captures the '
             'linker-bearing fragments and sequences both genomic partners. The page follows the '
             'standard HaeIII and two-step S2 route used for the K562 BL01 replicate. Adapter and primer '
             'sequences are printed in the supplement; genomic bases and the ligation and copy '
             'products are inferred. <a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From captured contact DNA to the sequencing library</h2>',
        '<p>The illustrated fragment retains S2 between two genomic intervals. '
        'The biotin-captured DNA is end-repaired and dA-tailed for the Y adapter. '
        'PCR with the published primers then adds the P5, index and P7 ends.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ('repair_product', 'capture_wash_kept'),
            ('second_a_product', 'repair_wash_kept'),
            ('adapter_ligated', 'a_wash_kept'),
            ('pcr_product', 'pcr_allocate_used'),
            ('ampure_elute_kept', 'remove_dynabeads_kept'),
        )),
        '<details><summary>Biotinylated S2 bridge assembly</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'ligated', stop_steps={'haeiii'})),
        '</details>',
        SequencingReadout(
            'library',
            note=('Read 1 and Read 2 report the two genomic ends of a captured contact. The analysis trims '
                  'bridge-linker sequence, aligns the mates and forms deduplicated paired-end tags. The '
                  'published recipe is HiSeq X Ten 2 × 150 bases; BL01 is archived as HiSeq 2500 runs with '
                  '100- or 125-base mates. INFERRED — standard TruSeq sequencing primers fit the printed '
                  'adapter and primer sites. The printed CGTGATGT window is one member of an index family; '
                  'index cycles are not reported.'),
            caption='INFERRED — indexed BL-Hi-C library and TruSeq sequencing primers',
            after_html=('<details><summary>Acquisition evidence</summary>' + info(plan.limitation)
                        + deposited_read_layouts(plan) + '</details>'),
        ).render(graph),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=BiotinBridge();c('InternalbiotinoccupiesactualT',(a.sequence[a.biotin_t],len(a.sequence),len(a.partner())),('T',19,19));a.scene()
    try:BiotinBridge(biotin_t=8);bad=False
    except ValueError:bad=True
    c('BiotinmarkcannotmigrateoffsourceT',bad,True)
    g=protocol_graph();c('Linkerdebrisretaineduntilphysicalextraction',g.steps['proteinase'].inputs[0].material,'exo_product')
    c('BlockerDNAhasindependentphysicalinput',g.steps['block'].inputs[1].material,'salmon_dna')
    c('PCRusesonlyallocatedbeadaliquot',g.steps['pcr'].inputs[0].material,'pcr_allocate_used')
    binding, = g.steps['pcr'].geometry.bindings()
    c('Index primer uses the full local footprint, including two printed index-window bases',
      (binding.anneal_nt, binding.site()[1]), (21, len(binding.template)))
    universal = production_amplicon(g)
    c('Universal primer contacts the copied distal Y-R arm', universal.anneal_nt, 21)
    c('Actualaliquotremainderstored',g.terminals['pcr_allocate_remainder'].disposition,Disposition.STORED)
    c('First AMPure stage retains the supernatant','keep the supernatant' in g.steps['ampure_large'].label,True)
    c('Analyticalmaterialdoesnotfeedlibrary',g.steps['identity'].inputs[0].material,'qc_retained')
    c('Reviewed graph is publishable',g.publication_problems(),[])
    c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    src=Source(sources_root()/'bl-hi-c__10.1038+s41467-017-01754-3'/'s41467-017-01754-3_supp_41467_2017_1754_MOESM1_ESM.pdf.txt','get_sources --slugs bl-hi-c__10.1038+s41467-017-01754-3')
    if have(c,src,label='publishedSIoligos'):
        text=src.path.read_text();c('SourceS2fullmodifiedstrand','CGCGATATC/iBIOdT/TATCTGACT' in text,True);c('Sourceindexwindowpreserved','/CGTGATGT/' in text,True)
    c.report()
if __name__=='__main__':selftest()
