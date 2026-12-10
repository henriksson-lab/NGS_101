"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,complement_segments,feature,revcomp
import illumina
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,DetailView
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PCRPrimer

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    inputs=((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION))
    g.react(key,label,kind,inputs,(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out


def source_adapter(which=1):
    if which not in (1,2):raise ValueError('Published FigureS2 adapter1 or adapter2 required')
    body=illumina.TRUSEQ_READ1 if which==1 else illumina.INDEX1_PRIMER
    sc=Scene()
    if which==1:
        sc.strand('top',[Segment('known arm',body),Segment('random cohesive end','NN',placeholder=True)],mod5='OH',mod3='OH')
        sc.anneal('bottom',[Segment('paired arm',revcomp(body))],to='top',pair=('paired arm','known arm'),mod5='OH',mod3='OH')
        sc.ligation_end('top','random cohesive end',kind='cohesive',polarity='3-prime',owner='adapter')
    else:
        sc.strand('top',[Segment('known arm',body)],mod5='OH',mod3='OH')
        sc.anneal('bottom',[Segment('paired arm',revcomp(body)),Segment('random cohesive end','NN',placeholder=True)],to='top',pair=('paired arm','known arm'),mod5='OH',mod3='OH')
        sc.ligation_end('bottom','random cohesive end',kind='cohesive',polarity='3-prime',owner='adapter')
    return sc

def source_pcr_primer(which=1):
    if which not in (1,2):raise ValueError('Published FigureS2 primer1 or primer2 required')
    sc=Scene()
    if which==1:sc.strand('primer',[Segment('FigureS2 primer1',illumina.TRUSEQ_P5_FULL)])
    else:sc.strand('primer',[Segment('source P7',illumina.P7),Segment('unassigned sample index','[index]',placeholder=True,feature=feature('dlo.sample','sample_index','unknown',note='FigureS2 index window; width and selected member unassigned')),Segment('FigureS2 exact tail',illumina.TRUSEQ_READ2[:-1],note='Source printed primer2 ends GATC; no extra terminal T imported from canonical arm')])
    return sc

def index_pcr(g,key,x,label,reagent):
    stock=g.input(key+'_supplies','Actual source PCR inventory; packaging/count/recipe unassembled',K.MOLECULAR)
    f=g.product(key+'_f','Published FigS2 primer1 whole ordering',K.OLIGO,state=source_pcr_primer(1))
    r=g.product(key+'_r','Published FigS2 primer2 fixed flanks and unassigned index window',K.OLIGO,state=source_pcr_primer(2))
    cat=g.product(key+'_enzyme',reagent,K.CATALYST)
    nts=g.product(key+'_nts','Source PCR nucleotide substrates; actual identities/doses unreviewed',K.MOLECULAR)
    buffer=g.product(key+'_buffer','Source PCR buffer components; actual composition unreviewed',K.CONDITION)
    g.react(key+'_inventory','Bookkeeping of actual PCR supplies; no prepared master mix asserted',S.GENERIC,((stock,R.STRUCTURAL),),(f,r,cat,nts,buffer),changes_molecule=False)
    forward_body = f.state.strands['primer'].segs[0]
    contact_core = x.state.segments[1:-1]
    library_view = Scene.duplex(
        [
            Segment('Figure S2 primer 1-derived arm', forward_body.top, inferred=True),
            *(replace(part, name='Copied '+part.name, inferred=True) for part in contact_core),
        ],
        label='INFERRED — primer 1-derived arm and linker in a representative amplicon',
    )
    library_view.note('top', 'The native first-copy path through both ends and the selected index remain open.')
    y = g.product(key + '_product', 'Source PCR products and co-present reaction remnants',
                  K.MOLECULAR, state=library_view, inferred=True)
    left_arm=source_adapter(1).strands['top'].segs[0].top
    primer2_tail=r.state.strands['primer'].segs[-1].top
    forward = PCRPrimer('Figure S2 primer 1', f.state.strands['primer'].segs[0].top,
                        len(left_arm))
    reverse = PCRPrimer('Figure S2 primer 2 annealing arm', primer2_tail, len(primer2_tail))
    geometry = PCRGeometry.unavailable(
        x.state, reason='The actual incoming junction and first-copy strand arrangement remain unresolved.')
    g.react(key,label,S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),
                           (cat,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION)),
            (y,),geometry=geometry)
    # Neither local contact establishes a sealed copy path across both ends.
    for strand, primer, label in (
        ('bottom', forward, 'primer 1 / adapter 1'),
        ('top', reverse, 'primer 2 / adapter 2'),
    ):
        local = PCRGeometry.single_contact(
            x.state, primer, strand=strand,
            statement='Figure S2 gives this local primer–adapter pairing. The native '
                      'sealed template path and first-copy traversal remain unresolved.',
        )
        g.annotate(DetailView(key, 'INFERRED — Figure S2 ' + label + ' contact',
                              local.statement + ' This is an independent local contact on the '
                              'reference carried by this PCR input.', state=local.rows()))
    return y

SOURCE='Lin et al. 2018, DOI 10.1038/s41588-018-0111-2, published Supplementary Figures 2–3 and Tables 1–2, plus published Figure 2 and article excerpts.'
DEPOSITED_LENGTHS = (
    ('SRR5005048', 125),
    ('SRR5005049', 125),
    ('SRR5005050', 125),
    ('SRR5005051', 150),
)
HALVES={'A':'GATAGCTCAAGAACTCCGAC','B':'CTTAGCTCAAGAACTCCGAC'}
def half_linker(which='A'):
    from chemdraw import revcomp
    if which not in HALVES:raise ValueError('sourceK562HindIII linkerAorBrequired')
    body=HALVES[which];sc=Scene();sc.strand('top',[Segment('half linker',body)],mod5='P')
    sc.anneal('bottom',[Segment('HindIII cohesive end','AGCT'),Segment('half complementary body',revcomp(body))],to='top',pair=('half complementary body','half linker'),mod5='P')
    sc.ligation_end('bottom','HindIII cohesive end',kind='cohesive',polarity='5-prime',owner='adapter');return sc
@dataclass(frozen=True)
class ContactTagClass:
    left: str
    right: str
    def __post_init__(self):
        if self.left not in HALVES or self.right not in HALVES:raise ValueError('Explicitsourcehalflinkerpairrequired')
    @property
    def linker_top(self):
        from chemdraw import revcomp
        return revcomp(HALVES[self.left])+HALVES[self.right]
    @property
    def heterotypic(self):return self.left!=self.right
    @property
    def genomic_tag_lengths(self):return (20,20)

def mmei_contact_tag():
    """The selected A/A molecule drawn in Supplementary Figure S2a."""
    parts = (
        Segment('left genomic interval', 'N' * 14, placeholder=True),
        Segment('left HindIII boundary', 'AGCT'),
        Segment('left A half-linker', revcomp(HALVES['A'])),
        Segment('right A half-linker', HALVES['A']),
        Segment('right HindIII boundary', 'AGCT'),
        Segment('right genomic interval', 'N' * 14, placeholder=True),
    )
    sc = Scene()
    sc.strand('top', [*parts, Segment('right 3′ overhang', 'NN', placeholder=True)],
              label='Figure S2a A/A tag', mod5='P', mod3='OH')
    sc.anneal('bottom', [*complement_segments(parts),
                         Segment('left 3′ overhang', 'NN', placeholder=True)],
              to='top', pair=("left A half-linker'", 'left A half-linker'),
              label='Figure S2a A/A tag', mod5='P', mod3='OH')
    sc.junction('top','left A half-linker','right A half-linker','half-linker junction')
    return sc


def pcr_footprint_reference(tag, adapter_one, adapter_two):
    """Use the retained Figure S2 A/A tag in the paired-interval reference."""
    source_regions = tag.strands['top'].segs
    left = tag.strands['bottom'].segs[-1]
    return Construct([
        Segment('PE adapter 1 footprint', adapter_one.strands['top'].segs[0].top,
                inferred=True),
        Segment('left genomic 3′ overhang complement', revcomp(left.top), placeholder=True),
        *source_regions,
        Segment('PE adapter 2 footprint', adapter_two.strands['top'].segs[0].top,
                inferred=True),
    ],name='Inferred local pairing reference for an adapter-ligated Figure S2 contact')


def single_seal_adapter_reference(tag, adapter_one, adapter_two):
    """Keep the possible bonds and unsealed strands separate as drawn in Fig. S2."""
    left = adapter_one.strands['top'].segs
    right = adapter_two.strands['bottom'].segs
    tag_top = tag.strands['top'].segs
    tag_bottom = tag.strands['bottom'].segs
    view = Scene()
    view.strand('left adapter and tag top', [*left, *tag_top],
                label='INFERRED — left adapter 3′ OH joined to the tag 5′ P')
    view.anneal('right adapter and tag bottom', [*right, *tag_bottom],
                to='left adapter and tag top',
                pair=("left A half-linker'", 'left A half-linker'),
                label='INFERRED — right adapter 3′ OH joined to the tag 5′ P')
    view.anneal('left adapter opposite arm', adapter_one.strands['bottom'].segs,
                to='left adapter and tag top', pair=('paired arm', 'known arm'),
                label='Opposite arm has a 5′ hydroxyl at the unsealed join', mod5='OH')
    view.anneal('right adapter opposite arm', adapter_two.strands['top'].segs,
                to='right adapter and tag bottom', pair=('known arm', 'paired arm'),
                label='Opposite arm has a 5′ hydroxyl at the unsealed join', mod5='OH')
    view.junction('left adapter and tag top', left[-1].name, tag_top[0].name,
                  'Conditional 3′ OH to 5′ phosphate seal')
    view.junction('right adapter and tag bottom', right[-1].name, tag_bottom[0].name,
                  'Conditional 3′ OH to 5′ phosphate seal')
    return view


def protocol_graph():
    g=ProtocolGraph('DLOHiC — selectedK562HindIII publishedSIroute',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','SourceK562cells;notTHP1/BglIIorin-situMseIbranch',K.MOLECULAR,primary=True)
    fix_supplies=g.input('fix_supplies','Actual source double-crosslinking reagent inventory; packaging and doses unassigned',K.MOLECULAR)
    egs=g.product('fix_egs','Source EGS crosslinking reagent',K.MOLECULAR)
    fa=g.product('fix_fa','Source formaldehyde crosslinking reagent',K.MOLECULAR)
    g.react('fix_inventory','Bookkeeping of source EGS/formaldehyde contributions; not a master mix factory',S.GENERIC,((fix_supplies,R.STRUCTURAL),),(egs,fa),changes_molecule=False)
    fix_environment=g.input('fix_environment','Actual main crosslinking/lysis conditions unreviewed; selected SI establishes operations',K.CONDITION)
    fixed = g.product('double_fixed', 'Double-crosslinked chromatin with cellular and reagent companions',
                      K.MOLECULAR)
    fix_source = 'Published DLO Hi-C Supplementary Figure 3a'
    g.react('double_crosslink', 'Crosslink chromatin with EGS and formaldehyde', S.CROSS_LINKING,
            ((cells,R.TEMPLATE),(egs,R.STRUCTURAL),(fa,R.STRUCTURAL),(fix_environment,R.CONDITION)),
            (fixed,), source=fix_source,
            reason='The figure specifies both fixatives. Their dosing, timing and ordering remain open.')
    x = g.product('fix_product', 'Crosslinked chromatin preparation entering simultaneous digestion and ligation',
                  K.MOLECULAR)
    g.react('fix', 'Unresolved preparation of crosslinked chromatin for digestion', S.MAGIC,
            ((fixed,R.TEMPLATE),), (x,), source=fix_source,
            reason='The supplement establishes upstream fixation and the subsequent chromatin digestion. '
                   'Any intervening lysis, washes and recovered fractions require the full Methods.')
    tops = []
    pnk = g.input('half_linker_pnk', 'T4 polynucleotide kinase', K.CATALYST)
    anneal_conditions = g.input('half_linker_anneal_conditions',
                                '95 °C for 5 min, then cool to 25 °C at 5 °C/min', K.CONDITION)
    for which in ('A', 'B'):
        key = which.lower()
        phosphorylated = []
        raw_strands = []
        for side, sequence in (('top', HALVES[which]), ('bottom', 'AGCT' + revcomp(HALVES[which]))):
            raw_scene = Scene()
            raw_scene.strand('oligo', [Segment(f'Half-linker {which} {side}', sequence)])
            raw_strands.append(g.input(f'linker_{key}_{side}', f'Ordered half-linker {which} {side} oligo',
                                       K.OLIGO, state=raw_scene))
            phosphorylated_scene = Scene()
            phosphorylated_scene.strand('oligo', [Segment(f'Half-linker {which} {side}', sequence)], mod5='p')
            phosphorylated.append(g.product(f'linker_{key}_{side}_p', f'Phosphorylated {which} {side} oligo',
                                             K.OLIGO, state=phosphorylated_scene))
        g.react(f'phosphorylate_{key}', f'Phosphorylate the half-linker {which} oligo pair',
                S.PHOSPHORYLATION, ((raw_strands[0], R.TEMPLATE), (raw_strands[1], R.TEMPLATE), (pnk, R.CATALYST)),
                tuple(phosphorylated))
        h = g.product(f'half_{key}', f'Annealed phosphorylated half-linker {which}',
                      K.MOLECULAR, state=half_linker(which))
        g.react(f'anneal_{key}', f'Anneal the phosphorylated half-linker {which} oligos',
                S.HYBRIDIZATION,
                ((phosphorylated[0], R.TEMPLATE), (phosphorylated[1], R.STRUCTURAL),
                 (anneal_conditions, R.CONDITION)), (h,))
        tops.append(h)
    linker_source = ('Published DLO Hi-C Supplementary Figures 2a and 3a–c and '
                     'GSM2386378 Extraction protocol')
    hindiii = g.input('hindiii', 'HindIII restriction enzyme', K.CATALYST, source=linker_source)
    t7 = g.input('half_linker_ligase', 'T7 DNA ligase for half-linker attachment',
                 K.CATALYST, source=linker_source)
    tubes = tuple(g.product(f'chromatin_{label.lower()}', f'Chromatin allocated to linker {label}',
                            K.MOLECULAR, state=x.state) for label in ('A', 'B'))
    g.react('allocate_half_linkers', 'Divide the chromatin between the two half-linker tubes',
            S.SPLIT, ((x, R.TEMPLATE),), tubes, changes_molecule=False, source=linker_source)
    linked_tubes = []
    for label, substrate, linker in zip(('A', 'B'), tubes, tops):
        key = label.lower()
        linked = g.product(f'half_linked_{key}',
                           f'Tube {label} chromatin and its independent ligation companions',
                           K.MOLECULAR)
        g.react(f'digest_half_ligate_{key}',
                f'Generate and ligate genomic ends with half-linker {label}',
                S.MAGIC, ((substrate, R.TEMPLATE), (linker, R.STRUCTURAL),
                          (hindiii, R.CATALYST), (t7, R.CATALYST)), (linked,),
                source=linker_source,
                reason='The source reports simultaneous digestion and ligation in this tube. '
                       'Exact occupied products and unligated material remain open.')
        linked_tubes.append(linked)
    pellet_source = 'Published DLO Hi-C, proof-of-concept description adjacent to Figure 1'
    pellets = []
    for label, linked in zip(('a', 'b'), linked_tubes):
        pellets.append(cleanup(g, 'spin_' + label, linked,
                               f'Collect tube {label.upper()} chromatin by centrifugation'))
    mixed = g.product('pellet', 'Combined resuspended linker-bearing chromatin pellets', K.MOLECULAR)
    g.react('combine_pellets', 'Resuspend and combine the two recovered chromatin pellets', S.POOL,
            tuple((pellet, R.TEMPLATE) for pellet in pellets), (mixed,),
            changes_molecule=False, source=pellet_source)
    g.declare_reviewed_scope(('spin_a', 'spin_a_condition', 'spin_b', 'spin_b_condition',
                              'combine_pellets'), pellet_source)
    g.declare_reviewed_scope(('cells', 'fix_egs', 'fix_fa', 'double_crosslink',
                              hindiii.id, t7.id, 'allocate_half_linkers',
                              'digest_half_ligate_a', 'digest_half_ligate_b'),
                             linker_source)
    g.declare_reviewed_scope(('fix_supplies', 'fix_inventory', 'fix_environment', 'fix'),
                             'Published Supplementary Figure 3a and Table 2, fixation and lysis boundary.')
    g.declare_reviewed_scope(('half_linker_pnk', 'half_linker_anneal_conditions', 'linker_a_top',
                              'linker_a_bottom', 'linker_b_top', 'linker_b_bottom', 'phosphorylate_a',
                              'phosphorylate_b', 'anneal_a', 'anneal_b'), 'Published Supplementary Table 1.')
    matrix = g.input('ligation_gel', 'Gel matrix for the in-gel proximity ligation', K.CONDITION)
    embedded = g.product('embedded_contact_chromatin', 'Retained linker-bearing chromatin in gel',
                         K.MOLECULAR, state=mixed.state)
    g.react('embed_contact_chromatin', 'Place retained linker-bearing chromatin in the ligation gel',
            S.GENERIC, ((mixed, R.TEMPLATE), (matrix, R.CONDITION)), (embedded,),
            changes_molecule=False, source='Published Supplementary Figure 3c–d')
    x=op(g,'proximity',embedded,'Sourcein-gelT4DNAligaseproximityligation',S.PROXIMITY_LIGATION,reagent='SourceT4DNAligase;genomicintermolecularproductsnotpredicted',product='Sourcecontact-junctionclassesAA/AB/BA/BBplusunjoinedDNA/linkers/proteinsandreagents',catalyst=True)
    g.declare_reviewed_scope(('ligation_gel', 'embed_contact_chromatin', 'proximity', 'proximity_stock'),
                             'Published Supplementary Figure 3c–d')
    x = op(g, 'reverse_crosslink', x, 'Reverse crosslinks before DNA purification',
           S.DEPROTEINIZATION, reagent='Crosslink-reversal conditions; exact recipe unresolved',
           product='Contact DNA with released protein, cellular material and residual reagents')
    x=cleanup(g,'dna_purification',x,'SourceTable2DNApurificationafterreversecrosslinking')
    tag = mmei_contact_tag()
    x=op(g,'mmei',x,'SourceMmeIdigestionreleasesapproximately80bpcontacttags',S.DIGESTION,reagent='SourceMmeI;FigS2two-base3primegenomiccohesiveends',catalyst=True,state=tag,product='Selected20bpgenomic+40bplinkercore+20bpgenomiccontactclassesplusothercleavedDNA/remnants/undigestedmaterial')
    x=cleanup(g,'page',x,'SourceFigS3nativePAGErecoveryofapproximately80bpcontactDNA;notperfectpurity',state=tag)
    adapter_stock=g.input('sequencing_adapter_inventory','Actual published FigureS2 PE-adapter inventory; packaging/amounts unassigned',K.MOLECULAR)
    adapters=[g.product('sequencing_adapter_'+str(i),'Published FigureS2 PE-adapter '+str(i)+' with 3prime NN cohesive end and 5prime OH',K.ADAPTER,state=source_adapter(i)) for i in (1,2)]
    g.react('sequencing_adapter_components','Bookkeeping of source adapter inventory; not a new annealing recipe or fresh dose',S.GENERIC,((adapter_stock,R.STRUCTURAL),),adapters,changes_molecule=False)
    library_source = 'Published DLO Hi-C article, Library construction, excerpt associated with Figure 2'
    cat = g.input('adapter_ligase', 'T4 DNA ligase for sequencing adapter ligation',
                  K.CATALYST, source=library_source)
    seal_reference = single_seal_adapter_reference(x.state, adapters[0].state, adapters[1].state)
    y = g.product('adapter_product', 'Adapter-ligated contact DNA population',
                  K.MOLECULAR,
                  state=pcr_footprint_reference(x.state, adapters[0].state, adapters[1].state),
                  chemical_state=seal_reference, inferred=True)
    g.react('adapter_ligate','SourceNN3primecohesivesequencingadapterligation',S.LIGATION,((x,R.TEMPLATE),(adapters[0],R.STRUCTURAL),(adapters[1],R.STRUCTURAL),(cat,R.CATALYST)),(y,),geometry=AdapterLigationGeometry('known','cohesive',(x.state,adapters[0].state,adapters[1].state),'Figure S2 shows compatible 3′ two-base stagger classes for the selected tag and adapter stocks. Genomic overhang identities, actual matching adapter family members, and sealed junctions remain open.'))
    g.annotate(DetailView(
        'adapter_ligate', 'INFERRED — individual adapter seals allowed by the Figure S2 ends',
        'For a matching two-base adapter member, the adapter 3′ hydroxyl can join to the tag '
        '5′ phosphate on each end. The opposing adapter 5′ hydroxyl leaves an unsealed '
        'junction in this reference before repair. The study does not establish native occupancy.',
        state=seal_reference))
    g.declare_reviewed_scope(
        (adapter_stock.id, 'sequencing_adapter_components', 'adapter_ligate'),
        'Published Supplementary Figure 2b, two-base degenerate adapter-end class and intended ligation')
    g.declare_reviewed_scope(
        ('mmei', 'mmei_stock'),
        'Published Supplementary Figure 3e, MmeI release of the contact fragment')
    ad_clean = cleanup(g, 'library_adapter_cleanup', y, 'Recover adapter-ligated DNA with AMPure XP',
                       state=y.state)
    repaired = op(g, 'precr', ad_clean, 'Repair the recovered adapter-ligated DNA with PreCR',
                  S.END_REPAIR, reagent='NEB PreCR Repair Mix; exact lot unassigned',
                  catalyst=True, state=ad_clean.state)
    x=index_pcr(g,'pcr',repaired,'Amplify the repaired preparation for fewer than 13 cycles',
                'Study PCR stock formulation unassigned')
    g.declare_reviewed_scope(('adapter_ligase', 'library_adapter_cleanup_condition', 'library_adapter_cleanup',
                              'precr_stock', 'precr', 'pcr_supplies', 'pcr_inventory', 'pcr'), library_source)
    g.declare_reviewed_scope(('reverse_crosslink_stock', 'reverse_crosslink', 'dna_purification_condition',
                              'dna_purification', 'page_condition', 'page'),
                             'Published Supplementary Table 2 and Figure 3, reverse crosslinking, DNA purification and PAGE selection.')
    qc_source = 'Published DLO Hi-C Figure 2b and Supplementary Table 6'
    retained = g.product('early_qc_retained', 'Production library retained for sequencing', K.LIBRARY,
                         state=x.state)
    aliquot = g.product('early_qc_aliquot', 'Final-library material allocated to restriction QC', K.MOLECULAR,
                        state=x.state)
    g.react('early_qc', 'Allocate final-library material to the separate restriction assay',
            S.SPLIT, ((x, R.TEMPLATE),), (retained, aliquot), changes_molecule=False, source=qc_source)
    restriction = g.input('early_qc_enzyme', 'ClaI and HindIII for the separate restriction QC',
                          K.CATALYST, source=qc_source)
    assay = g.product('early_qc_assay', 'Restriction-digested final-library QC material', K.QC)
    g.react('early_qc_digest', 'Restriction-digest the final-library QC aliquot',
            S.DIGESTION, ((aliquot, R.TEMPLATE), (restriction, R.CATALYST)), (assay,),
            source=qc_source)
    g.mark_terminal(Terminal(assay.id, Disposition.QC,
                             'Analytical material; the digested aliquot stays outside sequencing.'))
    g.declare_reviewed_scope(('early_qc', restriction.id, 'early_qc_digest'), qc_source)
    acquisition_source = 'Author-deposited K562 GSM2386378 and matched SRA experiment SRX2336880.'
    sequencer = g.input('hiseq2000', 'Illumina HiSeq 2000', K.CONDITION,
                        source=acquisition_source)
    x = g.product('submitted_library', 'Selected K562 DLO Hi-C library at acquisition',
                  K.LIBRARY, state=retained.state)
    g.react('submit', 'Submit the retained K562 library for sequencing',
            S.GENERIC, ((retained, R.TEMPLATE), (sequencer, R.CONDITION)), (x,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((sequencer.id, 'submit', x.id), acquisition_source)
    g.sequence(x, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=tuple(
            DepositedReadLayout(run, (('Read 1', length), ('Read 2', length)),
                                f'https://www.ncbi.nlm.nih.gov/sra/{run}')
            for run, length in DEPOSITED_LENGTHS
        ),
        read_uses={'Read 1': 'Track the linker class and map its flanking genomic tags in the reported analysis.',
                   'Read 2': 'The archive includes the mate. The reported follow-up analysis uses Read 1.'},
        limitation='SRX2336880 archives three pairs of 125-base mates and one run with '
                   '150-base mates. SRR5005051 has the spot count reported for the original '
                   'K562-HindIII library in the follow-up analysis that used Read 1. '
                   'The physical primer landing and index acquisition remain open.',
    ))
    g.add_source_item(SourceItem(
        'native_dlo_library_geometry', 'Native DLO Hi-C library geometry and acquisition',
        'Published Supplementary Figure 2 identifies the study adapter and PCR primer orders. '
        'Published article excerpts resolve the separate pellet recoveries, PreCR handoff and QC enzymes. '
        'The complete defining Methods remain uninspected. The matched K562 record '
        'establishes deposited mate lengths and instrument. Complete sealed products, '
        'occupied primer contacts, physical cycling and technical index acquisition remain open.'))
    return g

PAGE_FILE = 'dlo-hi-c.html'


def render_page():
    import html
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page, deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'DLO Hi-C K562 HindIII library'
    start = graph.materials['page_kept']
    retained = Workflow(MolecularState('Recovered A/A MmeI contact fragment',
                                       tuple(start.state.rows())), track_graph=False)
    adapter_product = graph.materials['adapter_product']
    retained.react('Attach the compatible sequencing adapters',
                   adapter_product.chemical_state.rows(),
                   name='Attach the compatible sequencing adapters',
                   note='Figure S2 supports a conditional seal on one strand at each end. '
                        'The other two joins remain open in that reference.')
    copied = graph.materials['pcr_product']
    retained.react('Recover the contact in the amplified library', copied.state.rows(),
                   name='Recover the contact in the amplified library',
                   note='The representative amplicon retains the linker and both genomic '
                        'intervals. The complete native repair and PCR contacts remain open.')
    parts = [
        head(title),
        '<main class="wrap"><h1>' + html.escape(title) + '</h1>',
        '<p><a href="01_dlo_hi_c.html">Research notes</a></p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
    ]
    for endpoint, plan in graph.sequencing.items():
        parts.extend((
            '<h2 id="sequencing-readout">Sequencing readout</h2>',
            '<p>The K562 archive provides paired reads. Three runs contain 125 bases per '
            'mate, and a fourth contains 150. The published follow-up uses Read 1 to classify '
            'the linker and map its two genomic tags as a contact.</p>',
            info('The complete occupied adapter and primer paths remain open. '
                 'The diagram follows the retained Figure S2 A/A contact tag.'),
            '<h2>From the recovered contact fragments to the sequencing library</h2>',
            workflow_panel(retained),
            '<details><summary>Mate assignments, trimming and archive evidence</summary>',
            read_spec_table((
                read_spec('Read 1', None, plan.read_uses['Read 1'], 'include'),
                read_spec('Read 2', None, plan.read_uses['Read 2'], 'undetermined'),
            ), plan.limitation),
            deposited_read_layouts(plan),
            '</details>',
            '<details><summary>Full K562 HindIII contact-library preparation</summary>',
            workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>',
            '<details><summary>Separate ClaI and HindIII library quality control</summary>',
            workflow_panel(workflow_from_protocol_graph(graph, 'early_qc_assay',
                                                        stop_steps={'early_qc'}), reference=True),
            '</details>',
        ))
    parts.extend((
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '</main>',
    ))
    return assemble_page(graph, parts, collapse_detail_views=True)


def selftest():
    from checks import Check
    from chemdraw import revcomp
    c=Check();g=protocol_graph();classes=[ContactTagClass(a,b) for a in HALVES for b in HALVES]
    c('sourcefourlinkerclassesretained',len(classes),4)
    c('heterotypicQCclassificationdoesnotrewriteDNA',sum(x.heterotypic for x in classes),2)
    c('selectedcontactcorederivesfromtwoactualhalves',ContactTagClass('A','B').linker_top,revcomp(HALVES['A'])+HALVES['B'])
    c('allselectedcoresremain40bp',{len(x.linker_top) for x in classes},{40})
    c('sourcehalvesbothphosphorylated',tuple(x.mod5 for x in half_linker().strands.values()),('P','P'))
    c('Each source tube receives one prepared half-linker',
      tuple(tuple(port.material for port in g.steps[step].inputs if port.role == R.STRUCTURAL)
            for step in ('digest_half_ligate_a', 'digest_half_ligate_b')),
      (('half_a',), ('half_b',)))
    c('Both source tubes contribute their separately recovered pellets',
      (tuple(g.steps['spin_' + key].inputs[0].material for key in ('a', 'b')),
       tuple(port.material for port in g.steps['combine_pellets'].inputs)),
      (('half_linked_a', 'half_linked_b'), ('spin_a_kept', 'spin_b_kept')))
    c('The sequencing library PCR uses the repaired, recovered adapter-ligated DNA',
      (g.steps['precr'].inputs[0].material, g.steps['pcr'].inputs[0].material),
      ('library_adapter_cleanup_kept', 'precr_product'))
    c('MmeIremaindersreachphysicalPAGE',g.steps['page'].inputs[0].material,'mmei_product')
    c('restrictionQCnotsequencingsubstrate',g.terminals['early_qc_assay'].disposition,Disposition.QC)
    c('Both actual adapters derive from same source inventory',g.producer_of('sequencing_adapter_1').id==g.producer_of('sequencing_adapter_2').id=='sequencing_adapter_components',True)
    c('Both source adapter classes consumed in ligation',{'sequencing_adapter_1','sequencing_adapter_2'} <= {z.material for z in g.steps['adapter_ligate'].inputs},True)
    c('Exact FigureS2 primer1 fixture',source_pcr_primer(1).strands['primer'].segs[0].top,'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT')
    c('Exact FigureS2 primer2 tail fixture',source_pcr_primer(2).strands['primer'].segs[-1].top,'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC')
    c('PCR consumes same-inventory nucleotide class','pcr_nts' in {z.material for z in g.steps['pcr'].inputs},True)
    c('Adapter1 source whole top including random3primeNN', ''.join(x.top for x in source_adapter(1).strands['top'].segs),'ACACTCTTTCCCTACACGACGCTCTTCCGATCTNN')
    c('Adapter2 source whole top ordering', ''.join(x.top for x in source_adapter(2).strands['top'].segs),'GATCGGAAGAGCACACGTCTGAACTCCAGTCAC')
    c('Crosslinkers are molecular source inventory products',g.materials['fix_egs'].kind==K.MOLECULAR and g.producer_of('fix_fa').id=='fix_inventory',True)
    c('gatedmainandgeometrypreventpromotion',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
