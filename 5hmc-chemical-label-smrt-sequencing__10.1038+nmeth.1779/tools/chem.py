"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
from circular import ClosedCircle
from endprep import dA_tailed_scene, repair_and_dA_tail
from page import head, info
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,extra_inputs=()):
    stock=g.input(key+'_stock',reagent,K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CONDITION))+tuple(extra_inputs),(out,),**kw);return out

def cleanup(g,key,x,label):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',x.kind,state=x.state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

@dataclass(frozen=True)
class SelectedLabel:
    dna:str
    sites:frozenset[int]
    stage:str='5hmC'
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or not isinstance(self.sites,frozenset) or any(type(i)is not int or not 0<=i<len(self.dna) or self.dna[i]!='C' for i in self.sites):raise ValueError('explicit DNA and selected 5hmC-bearing cytosines required; not all genomic C')
        if self.stage not in STAGES:raise ValueError('source chemical class required')
    def glycosylate(self):
        if self.stage!='5hmC':raise ValueError('selected native5hmC class needed')
        return replace(self,stage='N3-glucosyl5hmC')
    def click(self):
        if self.stage!='N3-glucosyl5hmC':raise ValueError('azido-glucose required for click')
        return replace(self,stage=CLICKED)

    def reduce(self):
        if self.stage!='biotin-S-S-label':raise ValueError('DTT release requires source disulfide tag')
        return replace(self,stage='HS-label-remnant')
STAGES={'5hmC','N3-glucosyl5hmC','biotin-S-S-label','HS-label-remnant'}
CLICKED='biotin-S-S-label'
SOURCE='Associated manuscriptNIHMS465877/PMC3646335 Methods68–84/94 and publishedSupplementMOESM18 Fig1/Table3; DOI10.1038/nmeth.1779. Travers 2010 Fig. 2A and text for the directly cited genomic A-tailing route.'

PAGE_FILE = '5hmc-smrt.html'

GENOMIC_PARTS = (
    Segment('Unassigned upstream insert', 'X' * 8, placeholder=True),
    Segment('Reported mm9 chr1 context upstream of the called cytosine', 'AAAA'),
    Segment('Reported 5hmC site at mm9 chr1:13,194,033 (−)', 'C',
            note='Supplementary Table 2 reports the native 5hmC site. The selected '
                 'library retains the cytosine’s covalent thiol-label remnant.'),
    Segment('Reported mm9 chr1 context downstream of the called cytosine', 'GCCC'),
    Segment('Unassigned downstream insert', 'X' * 8, placeholder=True),
)

def marked_insert(mark, drawing=None):
    if drawing is None:
        drawing = Scene.duplex(GENOMIC_PARTS, label='Selected mESC genomic interval')
    drawing.mark('top', GENOMIC_PARTS[2].name, mark)
    return drawing


def protocol_graph():
    g=ProtocolGraph('5hmC chemical-label SMRT sequencing',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','SourcemESC E14Tg2A genomicDNA;5hmCsites/occupancy not instantiated',K.MOLECULAR,primary=True)
    x=op(g,'sonicate',x,'Source sonication100–500bp',S.FRAGMENTATION, state=marked_insert('Native 5hmC'))
    gt=g.input('label_gt','Actual genomic-labeling betaGT2uM contribution',K.CATALYST)
    sugar=g.input('label_sugar','Actual genomic-labeling UDP6N3Glc100uM contribution',K.MOLECULAR)
    x=op(g,'label',x,'Source200µgDNA/UDP6N3Glc100µM/betaGT2µM37°C1h',S.CHEMICAL_CONVERSION,reagent='Source50mMHEPESpH7.9/25mMMgCl2',product='SelectedN3-glucosyl5hmCDNA plus unreactedDNA/enzyme/cofactor remnants',state=marked_insert('Azido-glucose on 5hmC'),extra_inputs=((gt,R.CATALYST),(sugar,R.STRUCTURAL)))
    x=cleanup(g,'label_clean',x,'SourceBioRadMicroBioSpin6 desalting')
    linker=g.input('click_linker','Actual source DBCOdisulfidebiotin150uM contribution',K.MOLECULAR)
    x=op(g,'click',x,'Source150µM DBCOdisulfidebiotin37°C2h',S.CHEMICAL_CONVERSION,reagent='Source37C2h incubation after actual click-reagent addition',product='Sourcebiotin-S-S-N3-5gmC DNA classes plus freeclickreagent/unreactedDNA; no baseconversion',state=marked_insert('Biotin on a disulfide linker'),extra_inputs=((linker,R.STRUCTURAL),))
    x=cleanup(g,'click_clean',x,'SourceQiagennucleotideremoval purification')
    beads=g.input('beads','Source100µlMyOneStreptavidinC1beads/B&W0.01%Tween20',K.SELECTION);bound=g.product('bound','Sourcebead-associated labeledDNA plus unquantified nonspecific companions',K.MOLECULAR,state=marked_insert('Biotin captured by streptavidin'));flow=g.product('flowthrough','Source separated captureflowthrough/washes',K.WASTE)
    g.react('capture','SourcebiotinDNA binding and washing',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,flow));g.discard(flow,'Actual removed binding/wash fraction; no perfect specificity asserted.')
    reductant=g.input('dtt_reductant','Actual source DTT50mM in100ul release solution',K.MOLECULAR)
    y=op(g,'dtt',bound,'Source50mMDTT100µl25°C2hgentlerotation',S.CHEMICAL_CONVERSION,reagent='Source25C2hgentlerotation release programme',product='ReleasedHS-N3-5gmCDNA plus beads with residualbiotin/linker products and DTT/reactionremnants; no physical separation yet',state=marked_insert('DNA-bound thiol remnant'),extra_inputs=((reductant,R.STRUCTURAL),))
    stock=g.input('magnet','Source magneticsegregation',K.CONDITION);x=g.product('released','SourcecollectedDNA solution retainsHS-labeladduct; no restoration to native5hmC',K.MOLECULAR,state=y.state);beadrest=g.product('retained_beads','Source magnet-separatedbeads/biotin-linkerremnants and possible retainedDNA',K.WASTE)
    g.react('magnet_collect','Sourcecollect releasedDNA supernatant',S.CLEANUP,((y,R.TEMPLATE),(stock,R.CONDITION)),(x,beadrest));g.discard(beadrest,'Actual magnetic bead separation; recovery incomplete/unspecified.')
    x=cleanup(g,'desalt',x,'SourceBioRadMicroBioSpin6 removesDTT')
    x=cleanup(g,'minelute',x,'SourceQiagenMinElutePCRpurification/EBelution')
    g.declare_reviewed_scope(
        ('genomic', 'sonicate', 'sonicate_stock',
         'label_gt', 'label_sugar', 'label_stock', 'label',
         'label_clean_condition', 'label_clean', 'click_linker', 'click_stock', 'click',
         'click_clean_condition', 'click_clean', 'beads', 'capture',
         'dtt_reductant', 'dtt_stock', 'dtt', 'magnet', 'magnet_collect',
         'desalt_condition', 'desalt', 'minelute_condition', 'minelute'),
        'Associated PMC3646335 Methods, mESC labeling, affinity enrichment and DTT release. '
        'Delegated bead wash details and manufacturer revisions remain open.')
    blunt = marked_insert('DNA-bound thiol remnant', Scene.duplex(GENOMIC_PARTS, label='Representative labeled mESC insert', mod5='P'))
    blunt.strands['top'].mod5 = 'P'
    polish = g.input('end_polishing_enzyme', 'Travers genomic end-polishing preparation',
                     K.CATALYST)
    x = op(g, 'polish', x, 'Polish fragment ends and phosphorylate the 5′ ends',
           S.END_REPAIR, reagent='Historical end-polishing conditions',
           product='Representative blunt fragment class with 5′ phosphates and retained label',
           state=blunt,
           extra_inputs=((polish, R.CATALYST),))
    catalyst = g.input('tailing_enzyme', 'Historical A-tailing polymerase', K.CATALYST)
    dATP = g.input('tailing_datp', 'A-tailing nucleotide', K.MOLECULAR)
    x = op(g, 'tail', x, 'Add a single 3′ dA at each fragment end', S.TAILING,
           reagent='Historical A-tailing conditions',
           product='Representative dA-tailed genomic fragments with retained label',
           state=marked_insert('DNA-bound thiol remnant', dA_tailed_scene(repair_and_dA_tail(Construct(GENOMIC_PARTS)))),
           extra_inputs=((catalyst, R.CATALYST), (dATP, R.STRUCTURAL)))
    adapter_tip = Scene()
    adapter_tip.strand('conditional genomic hairpin end', [
        Segment('hairpin body', '[hairpin]', placeholder=True),
        Segment('inferred dT', 'T', inferred=True),
    ], label='INFERRED — Travers genomic route, hairpin 3′ end only')
    ready = deepcopy(x.state)
    body, d_t = adapter_tip.strands['conditional genomic hairpin end'].segs
    contacts = []
    for substrate in ('top', 'bottom'):
        tail = ready.strands[substrate].segs[-1]
        donor_strand = f'hairpin at {substrate} strand end'
        ready.anneal(donor_strand, (body, d_t), to=substrate, pair=(d_t.name, tail.name),
                     unpaired=(body.name,), label='INFERRED complementary genomic hairpin end')
        donor = ready.ligation_end(donor_strand, d_t.name, kind='cohesive', polarity='3-prime',
                                   owner='adapter')
        recipient = next(end for end in ready.overhangs
                         if end.owner == 'substrate' and end.strand == substrate)
        contacts.append((donor, recipient))
    geometry = AdapterLigationGeometry.known(
        'cohesive', ready, contact_pairs=tuple(contacts),
        statement='The cited Travers genomic route shows both hairpins capping the A-tailed '
                  'duplex. Each candidate 3′ dT complements an opposite retained 3′ dA. '
                  'Full hairpin bodies and the native seals remain unassigned.')
    ligation_source = 'Associated PMC3646335 Methods line 84; cited Travers et al. 2010 Fig. 2A, genomic route'
    adapters = g.input('hairpin_adapters', 'Historical genomic SMRTbell hairpin adapters',
                       K.ADAPTER, state=adapter_tip, inferred=True, source=ligation_source)
    ligase = g.input('smrtbell_ligase', 'Historical ligation enzyme preparation', K.CATALYST)
    backbone = []
    for arm, strand in enumerate(('top', 'bottom'), start=1):
        backbone.extend(x.state.strands[strand].segs)
        backbone.extend((role(f'Hairpin {arm} body, historical order unassigned'),
                         replace(d_t, name=f'Hairpin {arm} terminal dT')))
    path = Construct(backbone, name='Representative genomic SMRTbell template')
    closed = ClosedCircle(path, path.segments[-1].name, path.segments[0].name)
    library = g.product('smrtbell_product', 'Covalently closed genomic SMRTbell class '
                        'with two hairpins and the retained insert label', K.LIBRARY,
                        state=closed)
    g.react('smrtbell', 'Ligate hairpins to both ends of a tailed fragment', S.LIGATION,
            ((x, R.TEMPLATE), (adapters, R.STRUCTURAL), (ligase, R.CATALYST)),
            (library,), geometry=geometry, source=ligation_source)
    g.declare_reviewed_scope((
        'polish', 'end_polishing_enzyme', 'polish_stock', 'tail', 'tailing_enzyme',
        'tailing_datp', 'tail_stock', 'smrtbell', adapters.id, ligase.id,
    ), ligation_source + '; operation and reagent roles only, exact historical stocks remain open.')
    purified = cleanup(g, 'smrtbell_purification', library,
                       'Purify the ligated library by the cited genomic route')
    loading_reference = 'PacBio Template Preparation and Sequencing guide, p. 4, later loading comparator'
    primer = g.input('run_primer', 'SMRTbell sequencing primer; historical order unassigned',
                     K.OLIGO, inferred=True, source=loading_reference)
    primed = g.product('primed_smrtbell', 'Conditional primer-bound closed library', K.MOLECULAR,
                       state=closed, inferred=True)
    g.react('anneal_run_primer', 'INFERRED — anneal sequencing primer before polymerase loading',
            S.HYBRIDIZATION, ((purified,R.TEMPLATE),(primer,R.STRUCTURAL)), (primed,),
            source=loading_reference)
    enzyme = g.input('run_polymerase', 'Sequencing polymerase; historical variant unassigned',
                     K.MOLECULAR, inferred=True, source=loading_reference)
    loaded = g.product('loaded_smrtbell', 'Conditional polymerase-bound closed library',
                       K.LIBRARY,state=closed,inferred=True)
    g.react('bind_run_polymerase', 'INFERRED — bind polymerase to the primed template',
            S.BINDING, ((primed,R.TEMPLATE),(enzyme,R.STRUCTURAL)), (loaded,),source=loading_reference)
    g.declare_reviewed_scope((primer.id, 'anneal_run_primer', enzyme.id, 'bind_run_polymerase'),
                             loading_reference)
    run_source = 'Associated PMC3646335 Methods line 84, genomic SMRTbell small-insert acquisition'
    device = g.input('pacbio_rs', 'PacBio RS, small-insert acquisition',
                     K.CONDITION, source=run_source)
    submitted = g.product('submitted_smrtbell', 'Genomic SMRTbell class at instrument submission',
                          K.LIBRARY, state=loaded.state)
    g.react('submit_smrtbell', 'Submit the genomic SMRTbell library to the PacBio RS',
            S.GENERIC, ((loaded, R.TEMPLATE), (device, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((device.id, 'submit_smrtbell', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Polymerase read',),
        read_uses={'Polymerase read': 'Map polymerase interpulse durations to the genomic reference'},
        limitation='Published small-insert PacBio RS acquisition records polymerase kinetics. '
                   'No fixed read length, historical primer docking position or exact hairpin '
                   'geometry is established for this genomic library.'))
    g.add_source_item(SourceItem(
        'pending', 'Historical genomic hairpin sequences and PacBio RS run preparation',
        'The cited Travers 2010 route establishes staging and topology. Study-specific '
        'reagents, full junction geometry and the purification method remain open.'))
    return g

def render_page():
    import seqprimers as sp

    graph = protocol_graph()
    start = graph.materials['sonicate_product'].state
    route = Workflow(MolecularState('Selected sonicated mESC duplex', tuple(start.rows())), track_graph=False)
    for key, title, caption in (
        ('label_product', 'β-glucosyltransferase adds azido-glucose to 5hmC',
         'The modification stays at the same cytosine in the native insert.'),
        ('click_product', 'Click labeling adds a cleavable biotin tag',
         'The disulfide separates the affinity handle from the part retained on DNA.'),
        ('bound', 'Streptavidin beads retain the biotin-tagged DNA',
         'The selected fraction contains the native duplex with the attached label.'),
        ('released', 'Reduction releases DNA with the thiol-bearing reporter',
         'The biotin-bearing fragment stays with the beads. The genomic cytosine retains the covalent remnant.'),
        ('polish_product', 'INFERRED — the retained DNA receives blunt phosphorylated ends',
         'The cited genomic route supports this end geometry.'),
        ('tail_product', 'INFERRED — the duplex gains 3′ dA at both ends',
         'Opposite dA overhangs prepare the two ends for the historical hairpins.'),
        ('smrtbell_product', 'INFERRED — both hairpins close the genomic SMRTbell',
         'The closed backbone carries both dA/dT contacts and the two native insert strands.'),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title, note=caption)
    title = '5hmC chemical-label SMRT sequencing'
    return '\n'.join((
        head(title), '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_hmc_smrt.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.ReadContent('Polymerase read', 'Variable',
                           'Base calls and interval times during repeated passes around the SMRTbell',
                           'Used to compute sequence and timing summaries'),
            sp.ReadContent('Strand-grouped subreads', 'Insert length',
                           'Separate forward and reverse insert passes to compare timing at equivalent positions',
                           'Supports strand-specific 5hmC calls'),
        ), 'The PacBio RS records one polymerase trace. Sequence and timing are analyzed separately.'),
        info('Figure 3 reports consistent pausing on reverse-strand passes at the selected site. '
             'The corresponding forward-strand passes lack that pause. The study calls this '
             'site hemi-hydroxymethylated. Supplementary Table 2 reports AAAACGCCC '
             'around the mm9 chr1 call at 13,194,033 (−).'),
        '<h2>Prepare the enriched native insert and close the SMRTbell</h2>',
        info('The exemplar uses the reported native insert context. The inferred dA/dT contact '
             'comes from the cited genomic A-tailing workflow. Full hairpins and primer docking '
             'remain open.'),
        workflow_panel(route),
        '<details><summary>Full enrichment, hairpin ligation and loading</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_smrtbell')),
        '</details>',
        '</main></body></html>',
    ))


def selftest():
    from checks import Check
    c=Check();native=SelectedLabel('AACGCC',frozenset({2,5}));tag=native.glycosylate().click()
    c('chemical labeling retains actual DNA bases and selected site identity',(tag.dna,tag.sites),(native.dna,native.sites))
    c('unlabelled cytosine is not automatically marked',4 in tag.sites,False)
    try:native.click();bad=False
    except ValueError:bad=True
    c('click cannot precede azidoglucose installation',bad,True)
    try:SelectedLabel('AACGCC',frozenset({1}));bad=False
    except ValueError:bad=True
    c('modification cannot be installed on declared adenine',bad,True)
    c('source-limited graph remains unpublishable',bool(protocol_graph().publication_problems()),True)
    released=tag.reduce();c('DTT leaves a DNA-bound thiol-linker remnant',released.stage,'HS-label-remnant')
    c('DTT leaves all nucleotide positions intact',released.dna,native.dna)
    try:native.reduce();bad=False
    except ValueError:bad=True
    c('no reduction-release from native or non-disulfide class',bad,True)
    g=protocol_graph()
    c('Labeling consumes actual source betaGT catalyst',g.steps['label'].inputs[2].material,'label_gt')
    c('DTT release consumes physical reducing reagent before magnetic separation',g.steps['dtt'].inputs[2].material,'dtt_reductant')
    c('Genomic historical SMRTbell scope remains uncovered','pending' in g.source_coverage,False)
    c('beads are physically removed after chemicalreduction',g.steps['magnet_collect'].inputs[0].material,'dtt_product')
    circle = g.materials['smrtbell_product'].state.linear.segments
    c('Each genomic strand retains its dA and each historical hairpin retains a compatible dT',
      tuple(part.top for part in circle if part.name.endswith(('dA', 'dT'))),
      ('A', 'T', 'A', 'T'))
    c.report()
if __name__=='__main__':selftest()
