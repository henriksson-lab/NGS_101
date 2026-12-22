"""Source-local Gel-seq separation and independent Nextera XT preparations."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel, complement_segments
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem
from protocol_model import role
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_views import render_annotations
from page import head,info
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def unknown(label):return Construct([Segment(label,'[unassembled]',placeholder=True)])
def cleanup(g,key,x,label,procedure,state=None, *, kind=K.MOLECULAR):
    sel=g.input(key+'_selection',procedure,K.SELECTION)
    kept=g.product(key+'_kept',label,kind,state=state)
    waste=g.product(key+'_waste','Physically separated '+key+' rejects',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste))
    g.discard(waste,'Source-described physical separation; purity and quantitative recovery are not assumed')
    return kept

def aliquot(g,key,x,label):
    chosen=g.product(key+'_chosen',label,K.MOLECULAR)
    rest=g.product(key+'_remainder','Untransferred '+key+' material',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(chosen,rest))
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source aliquot remainder fate is not specified in the inspected section; no disposal inferred'))
    return chosen

def render_page():
    g=protocol_graph()
    start = g.materials['lysate']
    route = Workflow(MolecularState('Cell lysate with genomic DNA and RNA', tuple(start.state.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('mixed', 'Copy RNA alongside the original genomic DNA',
         'Reverse transcription yields RNA/cDNA hybrids. The represented random primer adds the SMART handle.'),
        ('cdna_gel', 'Separate the hybrids from genomic DNA',
         'Collect the RNA/cDNA fraction at the high-density interface. The genomic fraction has a separate library route.'),
        ('cdna_purified_kept', 'Amplify and recover cDNA',
         'INFERRED — PCR Primer II A pairs with the switch-derived SMART tract, then with the copied random-primer handle.'),
        ('transcript_xt_tagged', 'Tag both ends of a cDNA fragment',
         'A selected Nextera XT pair contributes distinct S5 and S7 handles at opposite ends.'),
        ('transcript_xt_extended', 'Fill the tagged DNA ends',
         'The inferred duplex presents the terminal tracts for the two index primer families.'),
        ('transcript_xt_indexed', 'Copy the library with two sample indexes',
         'The inferred PCR product carries one symbolic N7XX and one S5XX member.'),
    ):
        output = g.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    plan = g.sequencing['transcript_loaded']
    readout = '\n'.join([
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(g.materials['transcript_loaded'].state.rows(),
              caption='INFERRED — transcript-derived Nextera XT library submitted for sequencing'),
        read_spec_table((
            read_spec('Read 1', 'At least 50', 'Read the genomic or cDNA insert in the corresponding library.', 'include'),
            read_spec('Index 1 (i7)', plan.read_lengths['Index 1 (i7)'], 'N7XX sample index.', 'demultiplex'),
            read_spec('Index 2 (i5)', plan.read_lengths['Index 2 (i5)'], 'S5XX sample index.', 'demultiplex'),
        ), 'The supplement reports MiSeq v3 and both index reads. Exact cycles beyond the Read 1 minimum, '
           'any additional read, and selected index members remain open. The Nextera XT terminal pair '
           'and the PCR Primer II A sequence are inferred from vendor documents.'),
        '</section>'])
    return '\n'.join([head(TITLE),'<main class="wrap" data-protocol-complete="true"><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="'+NOTE+'">Research notes</a></p>',
        '<p>The gel separates genomic DNA from RNA/cDNA hybrids. Each fraction yields a separate '
        'Nextera XT library. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<h2>From the RNA/cDNA fraction to the transcript library</h2>',
        workflow_panel(route),
        '<details><summary>Independent genomic DNA library</summary>',
        panel(g.materials['genomic_loaded'].state.rows(),
              caption='INFERRED — retained genomic DNA library with its own index pair'),
        workflow_panel(workflow_from_protocol_graph(g, 'genomic_loaded')),
        '</details>',
        readout,
        '<details><summary>Full transcript-derived library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'transcript_loaded')),
        '</details>',
        '<details><summary>SMART primer contacts and Nextera XT sources</summary>',
        info(LIMIT),
        info(f'<a href="{XT_URL}">Nextera XT Rev. E guide</a> · <a href="{ESI}">Published supporting information</a>'),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW), '</details></main>'])

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('The protocol graph is publishable', g.publication_problems(), [])
    c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    c('The random-primed copy continues from reverse transcription into the hybrid gel fraction',
      g.materials['cdna_gel'].state.strands['population'].segs,
      g.materials['mixed'].state.strands['local cDNA'].segs)
    p=sources_root()/Path(__file__).resolve().parents[1].name/SOURCE_FILE
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for seq in TRANSCRIBED:c('Original transcription '+seq,seq.upper() in source,True)
    else:c.skip('Source transcription','External original unavailable')
    c('RT keeps the post-lysis master-mix inhibitor as a distinct contribution',
      {port.material: port.role for port in g.steps['rt'].inputs}['rt_rnase_inhibitor'], R.STRUCTURAL)
    source_checks(c,g)
    c.report()
import rt
from illumina import P5, P7
from nextera import ME, S5, S7
TITLE='Gel-seq — pre-separation RT and independent genomic/cDNA branches'
NOTE='01_gel_seq.html'
SOURCE='Published LabChip2017 VOR DOI10.1039/c7lc00430c; institutional qt4120h56x.pdf pp2620–2624'
LIMIT = ('The two fractions generate independent libraries. The RT diagram shows an '
         'inferred random-primed, template-switched cDNA. The PCR Primer II A sequence is the '
         'standard Clontech order (manual PT3656-1); SMART-Seq v4 Figure 2 places the same tract in '
         'the CDS primer and switch oligo. The switch oligo beyond that tract, the primer 5′ block '
         'and the selected indexes remain unprinted. '
         'The selected Nextera XT adapter pair and indexing contacts are inferred from the named kit and Illumina adapter table. '
         'CDS-primed cDNAs share the same SMART ends and the same amplification route.')
ESI = 'https://www.rsc.org/suppdata/c7/lc/c7lc00430c/c7lc00430c1.pdf'
XT_URL = 'https://manualzilla.com/doc/5986296/nextera-xt-dna-library-preparation-guide-part---support'
XT_SOURCE = 'Illumina Nextera XT DNA Library Preparation Guide 15031942 Rev. E, January 2015, pp. 8–16'
XT_OLIGO_SOURCE = ('Illumina Adapter Sequences 1000000002694 v01, February 2016, p. 12, '
                   'Nextera transposase adapters and index PCR primers')
XT_TARGETS = ('xt_atm', 'xt_atm_inventory', 'xt_transposase', 'xt_loaded_adapters', 'xt_buffer', 'xt_tagged',
              'xt_tagment', 'xt_neutralizer', 'xt_neutralized', 'xt_quench',
              'xt_i7', 'xt_i5', 'xt_mix', 'xt_initial_extension', 'xt_extended', 'xt_indexed', 'xt_pcr',
              'xt_cleanup_selection', 'xt_cleanup_kept', 'xt_cleanup_waste', 'xt_cleanup')
SOURCE_FILE='qt4120h56x.pdf.txt'
RANDOM_PRIMER=rt.SMART_HANDLE+'AC'+'N'*6
TRANSCRIBED=(RANDOM_PRIMER,)


def random_primer_segments():
    return [Segment('Source SMART priming handle', RANDOM_PRIMER[:-6]),
            Segment('Random priming hexamer', 'N' * 6, placeholder=True)]

PRIMER_IIA_SOURCE = ('Clontech Super SMART PCR cDNA Synthesis Kit manual PT3656-1 (PR762285), '
                     '§II List of Components, 5′ PCR Primer II A; SMART-Seq v4 manual 012516, Figure 2')


def switched_cdna_end():
    """3′ end added by template switching; only the shared SMART tract is printed."""
    return (Segment('Non-templated bases and switch-oligo-specific junction', 'XXX',
                    placeholder=True, inferred=True),
            Segment('Copied SMART tract of the switch oligo', revcomp(rt.SMART_HANDLE),
                    inferred=True))


def primer_iia():
    """Standard Clontech PCR Primer II A, drawn from the vendor's printed order."""
    return Construct([Segment('PCR Primer II A', rt.SMART_HANDLE, inferred=True)],
                     name='Inferred SMART-Seq v4 PCR Primer II A')


def nextera_xt_library(g, branch, material):
    prefix = branch + '_'
    atm = g.input(prefix + 'xt_atm', 'Prepared Amplicon Tagment Mix (ATM)', K.MOLECULAR)
    transposase = g.product(prefix + 'xt_transposase', 'ATM: Nextera XT transposase component', K.CATALYST)
    adapters = g.product(prefix + 'xt_loaded_adapters', 'ATM: transposome-loaded adapter arms', K.ADAPTER)
    g.react(prefix + 'xt_atm_inventory', 'Track the catalyst and loaded arms in the same ATM stock',
            S.GENERIC, ((atm, R.TEMPLATE),), (transposase, adapters), changes_molecule=False)
    tagment_buffer = g.input(prefix + 'xt_buffer', 'TD tagmentation buffer', K.CONDITION)
    left = (Segment('Nextera S5 handle', S5, inferred=True),
            Segment('S5-side mosaic end', ME, 'me', inferred=True))
    right = (Segment('Nextera S7 handle', S7, inferred=True),
             Segment('S7-side mosaic end', ME, 'me', inferred=True))
    insert_class = 'genomic DNA' if branch == 'genomic' else 'transcript-derived cDNA'
    interior = Segment(f'Variable {insert_class} insert', 'XXXXXXXX', placeholder=True)
    tagged_state = Scene()
    tagged_state.strand('S5-side transfer', (*left, role('Connected fragment interior')),
                        label='INFERRED — transferred S5-side adapter window')
    tagged_state.strand('S7-side transfer', (*right, role('Connected opposite fragment interior')),
                        label='INFERRED — transferred S7-side adapter window')
    tagged_state.note('S5-side transfer', 'The selected product has different terminal handles. '
                                          'Pre-extension duplex gaps are outside these local windows.')
    tagged = g.product(prefix + 'xt_tagged', f'Tagmented {branch} DNA', K.MOLECULAR, state=tagged_state)
    scale = 'half-volume reactions specified' if branch == 'transcript' else 'half-volume option reported'
    g.react(prefix + 'xt_tagment', f'INFERRED — selected end pair in the {branch} DNA ({scale})', S.TAGMENTATION,
            ((material, R.TEMPLATE), (transposase, R.CATALYST), (adapters, R.STRUCTURAL),
             (tagment_buffer, R.CONDITION)), (tagged,), source=XT_SOURCE + '; ' + XT_OLIGO_SOURCE)
    stop = g.input(prefix + 'xt_neutralizer', 'NT Neutralize Tagment Buffer', K.CONDITION)
    neutralized = g.product(prefix + 'xt_neutralized', f'Neutralized {branch} fragments',
                            K.MOLECULAR, state=tagged_state)
    g.react(prefix + 'xt_quench', 'Neutralize transposome activity before PCR', S.QUENCHING,
            ((tagged, R.TEMPLATE), (stop, R.CONDITION)), (neutralized,), changes_molecule=False)
    index_primers = []
    for key, family, role_name, outer, handle in (
        ('i7', 'N7XX', 'Index 1', P7, S7), ('i5', 'S5XX', 'Index 2', P5, S5),
    ):
        index = Segment(f'{role_name} member', 'N' * 8, placeholder=True,
                        feature=feature('gel_seq.' + branch + '.' + key, 'sample_index', 'unknown'))
        primer = Construct((Segment(f'{family} outer arm', outer, inferred=True), index,
                            Segment(f'{family} contact tract', handle, inferred=True)),
                           name=f'Inferred {family} family structure')
        index_primers.append(g.input(prefix + 'xt_' + key, f'Nextera XT {family} {role_name}',
                                     K.OLIGO, state=primer, inferred=True,
                                     source=XT_SOURCE + '; ' + XT_OLIGO_SOURCE))
    i7, i5 = index_primers
    mix = g.input(prefix + 'xt_mix', 'Nextera PCR Master Mix', K.CATALYST)
    extension_supplies = ((mix, R.CATALYST), (i7, R.STRUCTURAL), (i5, R.STRUCTURAL))
    retained_supplies = tuple(
        (g.product(stock.id + '_retained', stock.label + ' carried in the same PCR mix',
                   stock.kind, state=stock.state), role)
        for stock, role in extension_supplies
    )
    orientation = (*neutralized.state.strands['S5-side transfer'].segs[:2], interior,
                   *complement_segments(neutralized.state.strands['S7-side transfer'].segs[:2]))
    extended = g.product(prefix + 'xt_extended', f'{branch.capitalize()} library after initial extension',
                         K.MOLECULAR, state=Scene.duplex(orientation, label='Inferred filled DNA'), inferred=True)
    g.react(prefix + 'xt_initial_extension', 'INFERRED — fill the selected adapter-ended fragment in the PCR mix',
            S.EXTENSION, ((neutralized, R.TEMPLATE), *extension_supplies),
            (extended, *(stock for stock, _ in retained_supplies)), source=XT_SOURCE)
    working_i7, working_i5 = (stock for stock, _ in retained_supplies[1:])
    geometry = StrandPCRGeometry(
        extended.state, (PCRStrandContact('top', working_i7.id, working_i7.state, len(S7)),
                         PCRStrandContact('bottom', working_i5.id, working_i5.state, len(S5))),
        'The canonical Nextera XT primer tracts face into the selected filled fragment. '
        'Individual loaded index members and the distribution of fragments remain unassigned.',
    )
    regional_library = Scene.duplex((
        *working_i5.state.segments[:2], *extended.state.strands['top'].segs,
        *complement_segments(working_i7.state.segments[:2]),
    ), label='INFERRED — selected indexed library with symbolic index members')
    indexed = g.product(prefix + 'xt_indexed', f'Dual-indexed {branch} PCR library', K.LIBRARY,
                        state=regional_library, inferred=True)
    g.react(prefix + 'xt_pcr', 'INFERRED — selected indexed product after 12 cycles in the same PCR mix',
            S.PCR, ((extended, R.TEMPLATE), *retained_supplies), (indexed,),
            geometry=geometry, source=XT_SOURCE + '; ' + XT_OLIGO_SOURCE)
    return cleanup(g, prefix + 'xt_cleanup', indexed, f'Cleaned {branch} Nextera XT library',
                   'Post-PCR AMPure XP cleanup in Rev. E; branch-specific bead volumes unassigned',
                   state=indexed.state, kind=K.LIBRARY)


@dataclass(frozen=True)
class GelFraction:
    population:str
    position:str
    def __post_init__(self):
        expected={'genomic DNA':'low-density loading boundary','RNA/cDNA hybrids':'high-density interface'}
        if self.population not in expected or self.position!=expected[self.population]:raise ValueError('Only the two source-described retention populations/positions are represented')
    def scene(self, *, primed_cdna=None):
        sc = Scene()
        top = Segment('Selected paired interval', 'X' * 12, placeholder=True,
                      note='Schematic span; actual sequence and length are unassigned.')
        if self.population == 'RNA/cDNA hybrids':
            handle, random_hexamer, copied, *switched_end = primed_cdna
            partner = complement_segments((random_hexamer, copied))
            sc.strand('population', [handle, random_hexamer, copied, *switched_end],
                      label='INFERRED — random-primed cDNA in the recovered hybrid fraction')
            sc.anneal('paired strand', partner, to='population',
                      pair=(partner[0].name, copied.name),
                      label='RNA paired to the representative first-strand cDNA')
            sc.note('population', 'The source SMART-tagged hexamer contributes the 5′ DNA handle. '
                    'This representative retains its pairing to RNA. Its 3′ end carries the '
                    'inferred template-switch copy of the shared SMART tract.')
        else:
            sc.strand('population', [top], label='Genomic DNA at the ' + self.position)
            partner, = complement_segments([top])
            sc.anneal('paired strand', [partner], to='population',
                      pair=(partner.name, top.name), label='Genomic DNA complement')
        sc.note('population', 'Source-described enrichment. Exact termini, strand occupancy, '
                'purity and recovery remain unassigned.')
        return sc
G=GelFraction('genomic DNA','low-density loading boundary')
C=GelFraction('RNA/cDNA hybrids','high-density interface')

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells=g.input('cells','100–1000 intact cells in source diluted SMART-Seqv4 lysis buffer',K.BIOLOGICAL,primary=True)
    lys=g.input('lysis','SMART-Seqv4 lysis/RNase inhibitor;72°C3min',K.CONDITION)
    genomic_pair = Segment('Independent genomic DNA interval', 'N' * 12, placeholder=True)
    genomic_partner, = complement_segments((genomic_pair,))
    lysate_view = Scene.duplex((genomic_pair,), label='Genomic DNA in the cell lysate')
    lysate_view.strand('cellular RNA', (role('cellular RNA population'),))
    lysate=g.product('lysate','Coexisting genomic DNA and cellular RNA after lysis',K.MOLECULAR,
                     state=lysate_view)
    g.react('lyse','Lyse cells while limiting genomic DNA shearing',S.GENERIC,((cells,R.TEMPLATE),(lys,R.CONDITION)),(lysate,),changes_molecule=False,reason='Physical cell lysis; no purification or DNA amplification is inferred')
    primer = g.input('rt_primers', '3′ SMART-Seq CDS Primer II A', K.OLIGO)
    random_primer = g.input('random_rt_primer', 'Source random hexamer with SMART handle',
                            K.OLIGO, state=Construct(random_primer_segments()))
    rt_scene = Scene()
    primed_cdna = (*random_primer_segments(),
                   Segment('Unknown copied transcript', 'N' * 12, placeholder=True,
                           inferred=True),
                   *switched_cdna_end())
    rt_scene.strand('local cDNA', primed_cdna,
                    label='INFERRED — cDNA from the random-primed subpopulation')
    rna_partner = complement_segments(primed_cdna[1:3])
    rt_scene.anneal('template RNA', rna_partner, to='local cDNA',
                    pair=(rna_partner[0].name, primed_cdna[2].name),
                    label='RNA paired to the representative first-strand cDNA')
    rt_scene.note('local cDNA', 'INFERRED — a cDNA that reaches the RNA 5′ end switches to the '
                  'SMART-Seq v4 Oligonucleotide and copies its shared SMART tract.')
    rt_scene.strand('genomic DNA', (genomic_pair,), label='Genomic DNA retained in the same lysate')
    rt_scene.anneal('genomic DNA partner', (genomic_partner,), to='genomic DNA',
                    pair=(genomic_partner.name, genomic_pair.name))
    rt_scene.note('genomic DNA', 'The genomic duplex accompanies the RNA-derived products until gel separation.')
    tso=g.input('tso','Source SMART-Seqv4 oligos; polymers unassembled',K.OLIGO)
    enzyme=g.input('reverse_transcriptase','SMARTScribe; first-strand synthesis at 42 °C for 90 min',
                   K.CATALYST)
    rt_source = 'Published Gel-seq Experimental section, qt4120h56x PDF lines 423–436'
    first_strand_buffer = g.input('first_strand_buffer', 'Ultra Low First-Strand Buffer',
                                  K.CONDITION, source=rt_source)
    rt_rnase_inhibitor = g.input('rt_rnase_inhibitor', 'RNase inhibitor in the post-lysis RT master mix',
                                 K.MOLECULAR, source=rt_source)
    mixed=g.product('mixed','Genomic DNA and RNA/cDNA hybrid populations before separation',K.MOLECULAR,state=rt_scene)
    g.react('rt', 'INFERRED — local cDNA interval after reverse transcription',
            S.REVERSE_TRANSCRIPTION, ((lysate,R.TEMPLATE),(primer,R.STRUCTURAL),
             (random_primer,R.STRUCTURAL),(tso,R.STRUCTURAL),(enzyme,R.CATALYST),
             (first_strand_buffer,R.CONDITION),(rt_rnase_inhibitor,R.STRUCTURAL)), (mixed,),
            source=rt_source, reason='The source also uses CDS priming and template switching. The diagram does '
                   'not assign all cDNA structures; genomic DNA remains in the sample.')
    g.declare_reviewed_scope((first_strand_buffer.id, rt_rnase_inhibitor.id), rt_source)
    stop = g.input('rt_stop_condition', '70 °C heat inactivation for 10 minutes',
                   K.CONDITION, source=SOURCE)
    stopped = g.product('rt_heat_stopped', 'Heat-treated whole RT mixture', K.MOLECULAR,
                        state=mixed.state)
    g.react('rt_stop', 'Heat-inactivate reverse transcription', S.THERMAL_TREATMENT,
            ((mixed, R.TEMPLATE), (stop, R.CONDITION)), (stopped,), source=SOURCE)
    dye = g.input('gel_loading_dye', '2 µL of 6× DNA Gel Loading Dye', K.CONDITION, source=SOURCE)
    loaded = g.product('gel_loaded_reaction', 'Whole stopped reaction mixed with loading dye',
                       K.MOLECULAR, state=stopped.state)
    g.react('prepare_gel_loading', 'Mix the whole stopped reaction with loading dye',
            S.GENERIC, ((stopped, R.TEMPLATE), (dye, R.CONDITION)), (loaded,),
            changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope((stop.id, 'rt_stop', dye.id, 'prepare_gel_loading'), SOURCE)
    gel=g.input('gel_device','Source4%T/3%C low-density and30%T/5%C high-density polyacrylamide layers;210V30min',K.SELECTION)
    gdna=g.product('gdna_gel','Excised genomic-DNA-containing gel region',K.MOLECULAR,state=G.scene(),chemical_state=G)
    cdna=g.product('cdna_gel','Separate excised RNA/cDNA-hybrid gel region',K.MOLECULAR,
                   state=C.scene(primed_cdna=mixed.state.strands['local cDNA'].segs),chemical_state=C)
    rejected=g.product('gel_reject','Uncollected gel/buffer regions',K.WASTE)
    g.react('separate','Electrophorese then excise two spatially distinct source fractions',S.SELECTION,((loaded,R.TEMPLATE),(gel,R.SELECTION)),(gdna,cdna,rejected));g.discard(rejected,'Physical gel-region collection boundary; retained fractions are not assumed pure')
    recovered={}
    for key,x,volume in (('genomic',gdna,40),('transcript',cdna,80)):
        soak=g.input(key+'_soak',str(volume)+'µl water;crush/soak37°C8–12h',K.CONDITION)
        soluble=g.product(key+'_soaked','Eluted '+key+' nucleic acids mixed with gel fragments',K.MOLECULAR,state=x.state)
        g.react(key+'_elution','Diffuse nucleic acids out of excised/crushed gel',S.EXTRACTION,((x,R.TEMPLATE),(soak,R.CONDITION)),(soluble,))
        recovered[key]=cleanup(g,key+'_filter',soluble,'Gel-filtered '+key+' fraction','8µm mesh filter;2600RCF5min',state=soluble.state)
    protease=g.input('protease','Qiagen protease0.9AU/ml;50°C15min then70°C15min',K.CATALYST)
    gdna_view = Scene.duplex([Segment('Variable genomic duplex interval', 'N', placeholder=True)],
                             label='Genomic duplex interval before Nextera XT')
    gdna_view.note('top', 'Native termini and the total DNA length are unassigned.')
    deproteinized=g.product('deproteinized','Genomic DNA plus proteolysis products; nucleosomes depleted, not physically purified by protease',
                            K.MOLECULAR, state=gdna_view)
    g.react('deproteinize','Proteolyse genomic fraction before NexteraXT',S.DEPROTEINIZATION,((recovered['genomic'],R.TEMPLATE),(protease,R.CATALYST)),(deproteinized,))
    gcon=g.product('gdna_concentrated','5µl concentrated genomic fraction, including nonvolatile proteolysis products',
                   K.MOLECULAR, state=deproteinized.state)
    water=g.product('genomic_water','Evaporated water fraction',K.WASTE)
    vacuum=g.input('vacuum','Source vacufuge; do not equate concentration with DNA purification',K.CONDITION)
    g.react('genomic_concentration', 'Concentrate genomic stock to the 5 µL target',
            S.CLEANUP, ((deproteinized, R.TEMPLATE), (vacuum, R.CONDITION)), (gcon, water))
    g.discard(water, 'Water physically evaporated; proteins and reaction products remain.')
    tcon=g.product('cdna_concentrated','10µl concentrated RNA/cDNA fraction',K.MOLECULAR,
                   state=recovered['transcript'].state)
    twater=g.product('transcript_water','Evaporated transcript-fraction water',K.WASTE)
    g.react('transcript_concentration', 'Concentrate RNA/cDNA stock to the 10 µL target',
            S.CLEANUP, ((recovered['transcript'], R.TEMPLATE), (vacuum, R.CONDITION)), (tcon, twater))
    g.discard(twater, 'Only water removal claimed.')
    adjustment_water = g.input('volume_adjustment_water', 'Nuclease-free water for undersized fractions',
                               K.CONDITION, source=SOURCE)
    adjusted = {}
    for branch, sample in (('genomic', gcon), ('transcript', tcon)):
        step_id = branch + '_volume_adjustment'
        ready = g.product(branch + '_adjusted', 'Recovered fraction at the target library input volume',
                          K.MOLECULAR, state=sample.state)
        g.react(step_id, 'Restore the target volume with water where required', S.GENERIC,
                ((sample, R.TEMPLATE), (adjustment_water, R.CONDITION)), (ready,),
                changes_molecule=False, source=SOURCE)
        g.declare_reviewed_scope((step_id,), SOURCE)
        adjusted[branch] = ready
    g.declare_reviewed_scope((adjustment_water.id,), SOURCE)
    gcon, tcon = adjusted['genomic'], adjusted['transcript']
    single=g.input('pcr_primer','SMART-Seq v4 PCR Primer II A, 5′-blocked; 0.5 µL of 12 µM stock',
                   K.OLIGO, state=primer_iia(), inferred=True,
                   source='Gel-seq Experimental section; ' + PRIMER_IIA_SOURCE)
    # Standard Clontech Primer II A sequence drawn from a vendor manual; the SMART-Seq v4
    # lot and its 5′ block chemistry (manual 012516, Appendix) are not printed.
    stock = g.input('pcr_mix', '12.5 µL of prepared 2× KAPA SYBR Fast qPCR master mix',
                    K.MOLECULAR, source=SOURCE)
    poly = g.product('pcr_polymerase', 'Polymerase supplied by the KAPA master mix', K.CATALYST)
    dntps = g.product('pcr_nucleotides', 'Nucleotides from the same master mix', K.MOLECULAR)
    dye = g.product('pcr_dye', 'SYBR dye from the same master mix', K.MOLECULAR)
    mix_buffer = g.product('pcr_buffer', 'Buffer contribution from the master mix', K.CONDITION)
    g.react('pcr_mix_inventory', 'Track the constituents of the one prepared master mix',
            S.GENERIC, ((stock, R.TEMPLATE),), (poly, dntps, dye, mix_buffer),
            changes_molecule=False)
    water = g.input('qpcr_water', '2 µL nuclease-free water for qPCR', K.CONDITION, source=SOURCE)
    represented_original = tcon.state.strands['population']
    amplified_view = Scene.duplex(
        list(represented_original.segs),
        label='INFERRED — productive daughter retaining the SMART-tagged random-primer interval')
    amplified_view.note('top', 'INFERRED — the copied duplex is flanked by the shared SMART tract: '
                               'the printed random-primer handle at one end and the switch-oligo copy at the other.')
    amplified_view.strand("possible carried original cDNA", represented_original.segs,
                          label="Possible original first strand; pairing and recovery remain open")
    amplified_view.strand("possible carried RNA", tcon.state.strands['paired strand'].segs,
                          label="Possible retained RNA; occupancy after PCR remains open")
    amplified=g.product('amplified_cdna','Amplified cDNA plus unassigned original RNA and reaction-material fractions',
                        K.MOLECULAR, state=amplified_view)
    monitor = g.input('qpcr_monitoring',
                      'BioRad thermocycler with SYBR monitoring and cycle choice based on the input and amplification curve',
                      K.CONDITION, source=SOURCE)
    cdna_program = g.input(
        'cdna_qpcr_program', '95 °C for 3 min, then 20–30 cycles of 98 °C for 10 s, '
        '65 °C for 30 s and 72 °C for 3 min',
        K.CONDITION, source='Published Gel-seq Experimental section, qt4120h56x PDF lines 490–497',
    )
    qpcr_source = 'Published Gel-seq Experimental section, qt4120h56x PDF lines 490–497'
    qpcr_mix = g.product('assembled_cdna_qpcr',
                         '10 µL of recovered RNA/cDNA in the assembled 25 µL qPCR mixture',
                         K.MOLECULAR, state=tcon.state, source=qpcr_source)
    reaction_components = ((single,R.STRUCTURAL),(poly,R.CATALYST),(dntps,R.NUCLEOTIDES),
                           (dye,R.STRUCTURAL),(mix_buffer,R.CONDITION))
    carried_components = tuple(
        (g.product('carried_' + reagent.id, reagent.label + ' in the qPCR mixture',
                   reagent.kind, state=reagent.state, chemical_state=reagent.chemical_state), role)
        for reagent, role in reaction_components
    )
    g.react('assemble_cdna_qpcr', 'Combine 10 µL of recovered RNA/cDNA with primer, master mix and water in a 25 µL reaction',
            S.GENERIC, ((tcon,R.TEMPLATE), *reaction_components, (water,R.CONDITION)),
            (qpcr_mix, *(reagent for reagent, _ in carried_components)),
            changes_molecule=False, source=qpcr_source)
    g.declare_reviewed_scope(('assemble_cdna_qpcr',), qpcr_source)
    g.react('cdna_pcr', 'Amplify the switched cDNA with PCR Primer II A', S.PCR,
            ((qpcr_mix,R.TEMPLATE), *carried_components, (monitor,R.CONDITION),
             (cdna_program,R.CONDITION)), (amplified,),
        geometry=StrandPCRGeometry(
            qpcr_mix.state,
            (PCRStrandContact('population', carried_components[0][0].id, primer_iia(),
                              len(rt.SMART_HANDLE)),),
            'INFERRED — PCR Primer II A pairs with the SMART tract copied from the switch oligo '
            'at the 3′ end of the representative first-strand cDNA. SMART-Seq v4 Figure 2 '
            'shows this shared tract in the CDS primer, the switch oligo and the PCR primer. '
            'The second contact forms on the complementary copy of the 5′ SMART handle.',
            symmetric_species=True))
    g.annotate(DetailView(
        'cdna_pcr', 'SYBR cycle selection on the production reaction',
        'The Experimental section selects the cycle endpoint from starting input and curve shape. '
        'The reaction consumes the 10 µL recovered RNA/cDNA preparation. Its amplified cDNA '
        'then goes to the AMPure cleanup.',
        state=amplified.state))
    copied = Construct(amplified.state.strands['top'].segs,
                       name='Represented SMART-tagged PCR daughter interval')
    daughter_contacts = PCRGeometry.symmetric(
        copied, PCRPrimer('PCR Primer II A', rt.SMART_HANDLE, len(rt.SMART_HANDLE)),
        statement='INFERRED — after the first copy, PCR Primer II A pairs at both ends of the '
                  'SMART-flanked daughter duplex: over the switch-derived tract on one strand '
                  'and over the copied random-primer handle on the other.')
    g.annotate(DetailView(amplified.id, 'INFERRED — PCR Primer II A at both ends of the copied cDNA',
                          daughter_contacts.statement, state=daughter_contacts.rows()))
    retained_copy = amplified.state.strands['top']
    recovered_cdna = Scene.duplex(
        retained_copy.segs,
        label='INFERRED — selected SMART-handle cDNA recovered for Nextera XT',
    )
    recovered_cdna.note('top', 'The selected duplex carries the SMART-tagged interval. '
                               'Recovery of other PCR and RNA material is unresolved.')
    cleanup_source = 'Cited SMART-Seq v4 manual §V.C, steps 2–11'
    bound = cleanup(g, 'cdna_bead_capture', amplified, 'Retain amplified cDNA on AMPure XP',
                    'SMART-Seq v4 AMPure XP capture; exact scaled allocations unassigned',
                    state=amplified.state)
    washed = cleanup(g, 'cdna_bead_wash', bound, 'Wash the retained cDNA on its beads',
                     'Two 80% ethanol washes and residual ethanol removal',
                     state=bound.state)
    clean = cleanup(g, 'cdna_purified', washed, 'Elute the selected cDNA for Nextera XT',
                    'SMART-Seq v4 kit Elution Buffer; exact scaled volume unassigned',
                    state=recovered_cdna)
    g.declare_reviewed_scope(('cdna_bead_capture_selection', 'cdna_bead_capture',
                              'cdna_bead_wash_selection', 'cdna_bead_wash'), cleanup_source)
    run_source = "Published Gel-seq ESI, sequencing and sample indexing"
    instrument = g.input('miseq_v3', 'Illumina MiSeq, Reagent Kit v3',
                         K.CONDITION, source=run_source)
    g.declare_reviewed_scope((instrument.id,), run_source)
    for branch, material in (('genomic', gcon), ('transcript', clean)):
        prepared = nextera_xt_library(g, branch, material)
        g.declare_reviewed_scope((branch + '_' + target for target in XT_TARGETS), XT_SOURCE)
        loaded = g.product(branch + '_loaded', f'{branch.capitalize()} library supplied to MiSeq',
                           K.LIBRARY, state=prepared.state, chemical_state=prepared.chemical_state)
        submit = branch + '_load_miseq'
        g.react(submit, 'Submit this recovered library for sequencing',
                S.GENERIC, ((prepared, R.TEMPLATE), (instrument, R.CONDITION)),
                (loaded,), changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((submit, loaded.id), run_source)
        g.sequence(loaded, SequencingPlan(acquired_roles=('Read 1', 'Index 1 (i7)', 'Index 2 (i5)'),
            read_lengths={'Index 1 (i7)': 8, 'Index 2 (i5)': 8},
            read_uses={'Read 1': f'Read the retained {branch} insert.',
                       'Index 1 (i7)': f'Identify the {branch} library with its N7XX member.',
                       'Index 2 (i5)': f'Identify the {branch} library with its S5XX member.'},
            limitation='Supplemental sequencing methods report MiSeq v3, at least 50 '
                       'Read 1 cycles and two 8-cycle index reads. The lower bound describes Read 1. The actual Read 1 count, '
                       'additional read layout and primer/index identities remain open.'))

    g.declare_reviewed_scope(REVIEWED + (
        'random_rt_primer', 'pcr_mix_inventory', 'qpcr_water', monitor.id, cdna_program.id
    ), SOURCE)
    g.add_source_item(SourceItem(
        'native_smart_amplification',
        'Primer II A and first-copy geometry on the actual gel-recovered hybrid',
        'Gel-seq Experimental section and the cited SMART-Seq v4 procedure. '
        'The period manual, Figure 2 and §V.C, gives shared primer-site architecture. '
        'The later author protocol (JoVE e57315, Materials and §6) names SMART-Seq v4 '
        'catalogue 634888 for its own procedure; the 2017 reagent lot and Primer II A order remain open. '
        'The defining Experimental section independently identifies the SMART-tagged random '
        'primer order. It retains the actual RNA/cDNA fraction as the amplification input. '
        'The kit manual alone does not establish which copied termini are occupied in that mixed preparation. '
        'The institutional version of record supplies the Experimental section. The inspected '
        'published ESI sequencing section and Table S1 support the MiSeq plan. The exact cited '
        'Nextera XT 15031942 Rev. E applies after SMART cDNA amplification and cleanup, '
        'and leaves the earlier Primer II A contact unresolved.'))
    g.cover_source_item(SourceCoverage(
        'native_smart_amplification', 'modelled', 'cdna_pcr',
        'The Clontech vendor manual PT3656-1 prints PCR Primer II A; SMART-Seq v4 Figure 2 '
        'places its shared tract in the CDS primer and switch oligo. Under the standard '
        'vendor-chemistry rule the unmodified kit primer is drawn as inferred, and its '
        'first contact is on the switched 3′ end of the representative cDNA.'))
    return g.require_publishable()


def source_checks(c,g):
    c('The stopped reaction goes through loading preparation before fractionation',
      (g.steps['rt_stop'].inputs[0].material, g.steps['prepare_gel_loading'].inputs[0].material,
       g.steps['separate'].inputs[0].material), ('mixed', 'rt_heat_stopped', 'gel_loaded_reaction'))
    c('Distinct genomic and transcript fractions survive selection',tuple(g.steps['separate'].outputs),('gdna_gel','cdna_gel','gel_reject'))
    c('Proteolysis is restricted to genomic branch',g.steps['deproteinize'].inputs[0].material,'genomic_filter_kept')
    for branch in ('genomic', 'transcript'):
        extension = g.steps[branch + '_xt_initial_extension']
        pcr = g.steps[branch + '_xt_pcr']
        c(f'{branch} index PCR follows extension in the same reagent mix',
          extension.outputs, tuple(port.material for port in pcr.inputs))
    c('Random hexamer is priming sequence, not a declared UMI',len(RANDOM_PRIMER)-len(rt.SMART_HANDLE+'AC'),6)

REVIEWED=('cells', 'lysis', 'lysate', 'rt_primers', 'tso', 'reverse_transcriptase', 'mixed', 'gel_device', 'gdna_gel', 'cdna_gel', 'gel_reject', 'genomic_soak', 'genomic_soaked', 'genomic_filter_selection', 'genomic_filter_kept', 'genomic_filter_waste', 'transcript_soak', 'transcript_soaked', 'transcript_filter_selection', 'transcript_filter_kept', 'transcript_filter_waste', 'protease', 'deproteinized', 'vacuum', 'gdna_concentrated', 'genomic_water', 'cdna_concentrated', 'transcript_water', 'pcr_primer', 'pcr_mix', 'amplified_cdna', 'cdna_purified_selection', 'cdna_purified_kept', 'cdna_purified_waste', 'lyse', 'rt', 'separate', 'genomic_elution', 'genomic_filter', 'transcript_elution', 'transcript_filter', 'deproteinize', 'genomic_concentration', 'transcript_concentration', 'cdna_pcr', 'cdna_purified')
