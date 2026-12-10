"""Source-owned private partial scEdU preparation; no complete validation claim."""
TITLE='scEdU-seq selected single-pulse RPE-1 route'
AUTHORITY='Published PMC11239516 main54/150–188; reporting summary and peer-review administrative headers inspected; three-original cap closed. Supplementary Tables 2 and 3 supply selected adapter and PCR orderings.'
INITIAL='Source RPE-1 cells for single15min10uM EdU pulse; other labeling/recovery and FUCCI enrichment branches separate'
CELL_INPUT=True
READOUT = ('The Methods report 100 cycles per mate on NextSeq 500 or 2000, with cell '
           'index and UMI on Read 1 and sample index on Read 2. Read processing '
           'describes mapped pairs and tracks sample and sequencing indexes separately. '
           'Both deposited mates of the matched single-pulse NextSeq 500 run SRR21016688 '
           'have a variable mean length of 150.58 bases. That differs from the Methods '
           'cycle statement. The physical mask and sample-index placement remain open.')
DEFERRED='Full Table 2 adapter assembly, actual Table 3 index assignments, historical EdUClick kit/copper formulation, streptavidin workup and full T7 adapter/PCR geometry not assembled. Main176 lists PNK reaction buffer twice while saying both enzymes and main54 names PNK: exact formulation unresolved.'
RP1 = 'AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA'
RPI1 = 'CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
TABLE2_RP1_FOOTPRINT = 'GAGTTCTACAGTCCGA'
OLIGOS={
 'Published RP1': {'segments': lambda: [Segment('RP1', RP1)], 'chemistry': {'polymer': 'DNA'}},
 'Published RPI1 example': {'segments': lambda: rpi1_segments(), 'chemistry': {'polymer': 'DNA'}},
 'Source Klenow reconstitution primer':{'segments':lambda:[Segment('source adapter primer','ATGCCGGTAATACGACTCAC')],'chemistry':{'polymer':'DNA'}},
 'Source random-hexamer RT primer':{'segments':lambda:[Segment('source RT fixed arm','G'+revcomp(TRUSEQ_SMALL_RNA_RA3)),Segment('random priming hexamer','N'*6,placeholder=True,note='Random priming, not a source-assigned UMI')],'chemistry':{'polymer':'DNA'}}}

from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp,
                      complement_segments, workflow_from_protocol_graph, workflow_panel)
from illumina import P7, TRUSEQ_SMALL_RNA_RA3
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role


def rpi1_segments():
    prefix, barcode, tail = RPI1[:len(P7)], RPI1[len(P7):len(P7) + 6], RPI1[len(P7) + 6:]
    if prefix != P7:
        raise ValueError('RPI1 must begin with the published P7 prefix')
    return [
        Segment('RPI1 P7 prefix', prefix),
        Segment('RPI1 sample index example', barcode, feature=feature('scedu.sample', 'sample_index', 'fixed')),
        Segment('RPI1 terminal body', tail),
    ]

def cell_identifier_window():
    return (
        Segment('Common RP1-derived region', TABLE2_RP1_FOOTPRINT),
        Segment('Pre-barcode linker', 'CGATC'),
        Segment('Molecular UMI', 'N' * 3, placeholder=True,
                feature=feature('scedu.umi', 'umi', 'random')),
        Segment('Cell index', 'N' * 9, placeholder=True,
                feature=feature('scedu.cell', 'cell_barcode', 'whitelist',
                                whitelist='Supplementary Table 2 top oligos')),
    )

def scene(label):
    item=OLIGOS.get(label)
    if item is None:return None
    sc=Scene();sc.strand('oligo',item['segments'](),mod5=item.get('mod5',''),mod3=item.get('mod3',''));return sc

def chemistry(label):return OLIGOS.get(label,{}).get('chemistry')
def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('unassembled geometry','[source geometry unassembled]',placeholder=True)]);return sc

def t7_local_join(tailed):
    ready = deepcopy(tailed)
    genomic_parts = ready.strands['top'].segs
    a_tail = genomic_parts[-1]
    t_tip = Segment('adapter 3′ dT', 'T')
    ready.anneal('T7 adapter tip', [t_tip], to='top', pair=(t_tip.name, a_tail.name),
                 label='Local tip of the source T7 adapter')
    recipient = next(end for end in ready.overhangs
                     if end.owner == 'substrate' and end.strand == 'top')
    donor = ready.ligation_end('T7 adapter tip', t_tip.name, kind='cohesive',
                               polarity='3-prime', owner='adapter')
    geometry = AdapterLigationGeometry.known(
        'cohesive', ready, contact_pairs=((donor, recipient),),
        statement='The selected T7 adapter tip pairs with the retained top-strand dA used in '
                  'the local ligation product. The opposite end remains outside that seal, '
                  'and complete adapter and ligation-population details are unassigned.')
    product = Scene()
    arm = Segment('T7 adapter arm', '[T7 adapter arm]', placeholder=True, inferred=True)
    product.strand('joined DNA', [*genomic_parts, arm], label='INFERRED local ligation product')
    product.junction('joined DNA', a_tail.name, arm.name, 'DNA 3′ hydroxyl to adapter 5′ end')
    return geometry, product


TABLE2_BOTTOM_WINDOW = 'GATCGTCGGACTGTAGAACTCCCTATAGTGAGTCGTATTACCGGCGAGCTT'
KLENOW_FOOTPRINT = 18


def reconstitution_geometry():
    """The printed bottom adapter supports only the primer's terminal contact."""
    primer, = OLIGOS['Source Klenow reconstitution primer']['segments']()
    footprint = revcomp(primer.top[-KLENOW_FOOTPRINT:])
    start = TABLE2_BOTTOM_WINDOW.index(footprint)
    end = start + len(footprint)
    template = Construct([
        Segment('Adapter sequence copied after extension', TABLE2_BOTTOM_WINDOW[:start]),
        Segment('Terminal primer contact', footprint),
        Segment('Remaining adapter strand', TABLE2_BOTTOM_WINDOW[end:]),
    ], name='Conditional released bottom-adapter interval')
    return PrimerExtension(template, Construct([primer]), KLENOW_FOOTPRINT,
                           'Supplementary Table 2 bottom adapter supports an 18-base 3′ contact. '
                           'The two 5′ primer bases are outside this exact match.')


def reconstituted_window(geometry):
    template = geometry.template.segments
    primer = geometry.primer.segments[0]
    head = Segment('Unpaired primer 5′ end', primer.top[:-geometry.anneal_nt])
    footprint = Segment('Paired primer bases', primer.top[-geometry.anneal_nt:])
    copied = Segment('Copied toward adapter interior', revcomp(template[0].top), inferred=True)
    local = Scene()
    local.strand('released adapter window', template, label='Conditional released strand interval')
    local.anneal('new DNA copy', [head, footprint, copied], to='released adapter window',
                 pair=(footprint.name, template[1].name), unpaired=(head.name,),
                 label='INFERRED — locally reconstituted DNA before transcription')
    return local


PAGE_FILE = 'scedu-seq.html'


def render_page():
    from page import head, info
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    states = graph.materials
    plan = graph.sequencing['library']
    library_rows = states['library'].state.rows()
    route = Workflow(MolecularState('Recovered nonbiotin complementary strand',
                                    tuple(states['complement_strand'].state.rows())),
                     track_graph=False)
    route.react('Reconstitute the adapter-bearing DNA duplex',
                states['reconstitute_product'].state.rows(), name='INFERRED — local Klenow product',
                note='The printed Table 2 bottom strand supports the primer’s terminal 18-base match. '
                     'Two bases at the primer’s 5′ end are outside this exact match.')
    route.react('Transcribe the duplex to copy the identifiers into RNA',
                states['ivt_product'].state.rows(), name='INFERRED — adapter-bearing RNA copies',
                note='The original DNA remains in the reaction until the reported DNase treatment.')
    route.react('Recover the RNA fragment carrying the identifiers',
                states['rna_fragment_product'].state.rows(), name='INFERRED — selected adapter-bearing RNA fragment',
                note='The selected RNA interval retains the three-base UMI and nine-base cell index from the Table 2 adapter.')
    route.react('Copy the identifier-bearing RNA into cDNA',
                states['rnase_product'].state.rows(), name='Recovered cDNA',
                note='The random hexamer primes cDNA synthesis. The selected full-copy class retains both adapter-derived identifiers.')
    route.react('Amplify and recover the indexed sequencing library',
                library_rows, name='Selected library contribution from the pooled cells',
                note='RP1 and an RPIx primer supply the sequencing arms and sample-index region. '
                     'The exact native end assembly remains open.')
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p>Private preview of the nascent DNA readout from a single pulse in RPE-1 cells.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '100 (reported)', 'Nine-base cell index, three-base UMI and genomic information',
                      'extract_then_include'),
            read_spec('Read 2', '100 (reported)', 'Genomic mate. The Methods also name a sample index, with placement open.',
                      'include'),
        ), plan.limitation),
        panel(library_rows, cls='long', caption='INFERRED — selected library copies carrying the cell index, UMI and sample-index region.'),
        '<p>Mapped pairs identify recovered human genomic fragments. '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR21016688">Matched single-pulse archive run</a>. '
        'The analysis assigns '
        'molecules by cell barcode, UMI, library, strand and restriction-site position.</p>',
        info('Private schematic. Methods list PNK buffer twice while the Results name '
             'polynucleotide kinase. The intended mix remains open.'),
        '<h2>Retained molecular route</h2>',
        workflow_panel(route, cls='long'),
        '<details><summary>Full single-pulse preparation and library workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Conditional PCR contacts</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<p><a href="01_scedu-seq.html">Research notes</a></p>',
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL if CELL_INPUT else K.MOLECULAR,primary=True)
    def stock(key,label):return g.input(key,label,K.OLIGO,state=scene(label),chemical_state=chemistry(label))
    def op(key,label,kind,reagent,product,oligos=(),symmetric=False,geometry=None,state=None,inferred=False):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.LIGATION,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        ins=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,o in enumerate(oligos):ins.append((stock(key+'_oligo_'+str(i),o),R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Source-specific compound transition or molecular geometry remains unassembled in this selected model.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.LIGATION:kw['geometry']=geometry
        if kind==S.PCR:kw['geometry']=geometry or PCRGeometry.unavailable(x.state or unknown_scene(),reason='Source amplification known; whole source-specific primer landing and product geometry unassembled.',symmetric_species=symmetric)
        y=g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=inferred);g.react(key,label,kind,ins,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physically recovered source preparation; exact recovery/carryover unassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Physically separated source workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical workup, not perfect molecular exclusion.');x=y
    def split(key,label,rest_label,disposition=Disposition.UNRESOLVED):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR);r=g.product(key+'_rest',rest_label,K.QC if disposition==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,disposition,rest_label));x=y
    def external_anneal(key,primer,label,enzyme,programme,product,rt=False,*,contact=None,state=None):
        nonlocal x
        p=stock(key+'_primer',primer);c=g.input(key+'_anneal_condition',label,K.CONDITION)
        t=g.product(key+'_template','Same-tube template component after annealing; external primer tracked separately, not an isolated fraction',K.MOLECULAR,state=contact)
        retained=g.product(key+'_retained_primer','Same-tube co-retained external primer component, not a second stock addition or intramolecular geometry',K.OLIGO,state=scene(primer),chemical_state=chemistry(primer))
        g.react(key+'_anneal',label,S.THERMAL_TREATMENT,((x,R.TEMPLATE),(p,R.STRUCTURAL),(c,R.CONDITION)),(t,retained))
        e=g.input(key+'_enzyme',enzyme,K.CATALYST);y=g.product(key+'_product',product,K.MOLECULAR,state=state)
        g.react(key,programme,S.REVERSE_TRANSCRIPTION if rt else S.EXTENSION,((t,R.TEMPLATE),(retained,R.STRUCTURAL),(e,R.CATALYST)),(y,));x=y

    op('edu','Source10uM EdU15min',S.MAGIC,'Source in-cell nucleotide incorporation; replication chemistry unassembled','Source pulse-labeled cells; label occupancy and repair incorporation unassigned')
    clean('pulse_wash','Source trypsinization/PBS wash')
    op('fix','Source fixation75percent ice-cold ethanol; selected short storage -20C<=24h',S.GENERIC,'Source fixation/storage','Source fixed EdU-labeled cells; longer storage buffer branch separate')
    clean('block','Source BSA-precoated ProteinLoBind tubes/pellet600g3min;0.25percentBSA/PBS4C30min block/pellet')
    azide=g.input('azide_biotin','Source2mM azidePEG3biotin covalent labeling reagent replacingazide647',K.MOLECULAR)
    copper=g.input('click_catalyst','Source copper(I)-catalyzed EdUClick647 kit with6mMTHPTA; exact historical copper formulation unreviewed',K.CATALYST)
    click=g.product('click_product','Source covalently biotin-linked EdU-containing DNA in fixed cells; conversion yield unassigned',K.MOLECULAR)
    g.react('click','Source50ul in-situ EdUClick biotin substitution',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(azide,R.STRUCTURAL),(copper,R.CATALYST)),(click,));x=click
    clean('click_wash','Source PBSwash/resuspend0.25percentBSA/PBS10ugmlDAPI/20um mesh')
    sorter=g.input('sort_stock','Source FACS gating and oil-covered wells',K.CONDITION)
    sorted_wells=g.product('sort_product','Source selected indexed well collection',K.MOLECULAR)
    outside=g.product('sort_outside','Cells and material outside the selected wells',K.MOLECULAR)
    g.react('sort','Index-sort selected cells into individual wells',S.PARTITION,
            ((x,R.TEMPLATE),(sorter,R.CONDITION)),(sorted_wells,outside),changes_molecule=False)
    g.mark_terminal(Terminal(outside.id,Disposition.UNRESOLVED,'Fate outside the selected wells is unassigned.'))
    x=sorted_wells
    split('chosen_cell','Chosen source single-cell well','Other sorted wells/uncollected cells remain outside selected route; not implicitly discarded')
    op('lysis','Source100nllysis55C2h/80C20min',S.DEPROTEINIZATION,'Source10nlproteinaseK/10nlCutSmart/80nlwater','Source cell DNA/RNA and proteolysis products; no perfect nuclear purification')
    op('digest','Source100nlNlaIII mix37C4h/65C30min',S.DIGESTION,'Source NlaIII/declaredCutSmart formulation','Source NlaIII-cut DNA and residual substrates; exact end classes unassembled')
    insert = Segment('Unassigned genomic duplex interval', 'XXXXXXXX', placeholder=True)
    blunt = Scene.duplex([insert], label='Selected blunt end-repaired fragment')
    op('endprep', 'INFERRED — blunt ends after repair of NlaIII overhangs', S.END_REPAIR,
       'Klenow large fragment and end-repair mix, 37 °C for 30 min then 75 °C for 20 min. '
       'The Results name PNK, while Methods list PNK buffer twice.',
       'Selected end-repaired fragments and other reaction material', state=blunt, inferred=True)
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), five_prime_phosphate=None,
                                             overhang_inferred=True),
                             label='Selected dA-tailed genomic fragment')
    op('atail', 'INFERRED — opposing 3′ dA overhangs after A-tailing', S.TAILING,
       'AmpliTaq 360, dATP, KCl, PEG and BSA, 72 °C for 15 min',
       'Selected A-tailed fragments and other reaction material', state=tailed, inferred=True)
    ligation_geometry, ligated = t7_local_join(x.state)
    op('ligate','Source50nl5mM T7adapters+150nl ligasemix;4C20min16C16h65C20min',S.LIGATION,'Source T4 DNA ligase/Mg/Tris/DTT/ATP/PEG/BSA','Source T7/cellbarcode/UMI-bearing ligation classes; all physical molecules retained beforeworkup',('Source T7 promoter T-overhang adapter with cell barcode and UMI',),
       geometry=ligation_geometry,state=ligated)
    peers=g.input('other_ligated_wells','Other separately indexed and ligated wells',
                  K.MOLECULAR)
    reservoir=g.input('pool_reservoir','Mineral-oil-coated collection reservoir',
                      K.CONDITION)
    collected=g.product('pool_cells_product','Pooled aqueous reaction contents and residual mineral oil',
                        K.MOLECULAR,state=x.state)
    g.react('pool_cells','Collect the indexed wells into the oil-coated reservoir',S.POOL,
            ((x,R.TEMPLATE),(peers,R.TEMPLATE),(reservoir,R.CONDITION)),(collected,),
            changes_molecule=False)
    x=collected
    clean('oil_remove','Source separate aqueous phase from residual mineral oil by centrifugation')
    c=g.input('streptavidin','Source MyOne StreptavidinC1 beads; historicalworkup unreviewed',K.SELECTION)
    bound=g.product('edu_bound','Physical source bead-associated EdU-biotin DNA preparation; nonspecific carryover unassigned',K.MOLECULAR);unbound=g.product('edu_unbound','Source noncaptured DNA/reagents; exact fate unassigned in selected main',K.MOLECULAR)
    g.react('edu_capture','Source affinity purification of EdU-biotin DNA',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(c,R.SELECTION)),(bound,unbound));g.mark_terminal(Terminal(unbound.id,Disposition.UNRESOLVED,'No ideal perfect biotin capture or unreported discard asserted.'))
    reconstitution = reconstitution_geometry()
    released_window = Scene()
    released_window.strand('released adapter window', reconstitution.template.segments,
                           label='Conditional released bottom-adapter interval')
    heat=g.input('release_heat','Source95C denaturation',K.CONDITION);free=g.product('complement_strand','Source retrieved non-EdU complementary DNA strand preparation; not the biotinylated strand',K.MOLECULAR,state=released_window);beads=g.product('released_beads','Co-separated bead-associated EdU-biotin strands and residualDNA/reagents; exact laterfate unassigned',K.MOLECULAR)
    g.react('complement_release','Source heat release complementary strand95C; physical fraction boundary explicit',S.STRAND_SEPARATION,((bound,R.TEMPLATE),(heat,R.CONDITION)),(free,beads));g.mark_terminal(Terminal(beads.id,Disposition.UNRESOLVED,'Bound EdU strands are not silently sequenced.'));x=free
    external_anneal('reconstitute','Source Klenow reconstitution primer','INFERRED contact — anneal while cooling from 95 °C to 20 °C at 0.1 °C/s in 20 mM Tris pH 8, 1 mM MgCl₂ and 100 mM NaCl','Source0.5UKlenowlargefragment/NEBuffer2/50mMdNTP literal','Source25C45min75C20min','Source rebuilt complementary DNA duplex classes; exact ends and annealing occupancy open',
                    contact=reconstitution.rows(), state=reconstituted_window(reconstitution))
    clean('dna_clean','Source1:1 sample:AMPure/elute7ulwater')
    id_window = cell_identifier_window()
    transcript_view = Scene()
    transcript_view.strand('Selected RNA copy', [
        *(Segment(part.name, part.top.replace('T', 'U'), placeholder=part.placeholder,
                  feature=part.feature, inferred=True) for part in id_window),
        role('Transcribed genomic interval'),
    ], label='INFERRED — RNA carrying the Table 2 cell-index and UMI intervals')
    ivt_source = 'Published scEdU-seq Methods, Library amplification by in-vitro transcription and PCR'
    ivt_stock = g.input('ivt_stock', 'MEGAscript T7 enzyme', K.CATALYST, source=ivt_source)
    amplified = g.product('ivt_product', 'New RNA copies of the adapter-bearing DNA',
                          K.MOLECULAR, state=transcript_view, inferred=True)
    parental = g.product('ivt_parental_dna', 'Parental adapter-bearing duplex after IVT',
                         K.MOLECULAR, state=x.state, inferred=True)
    g.react('ivt', 'Transcribe the adapter-bearing duplex with T7 RNA polymerase',
            S.TRANSCRIPTION, ((x, R.TEMPLATE), (ivt_stock, R.CATALYST)),
            (amplified, parental), source=ivt_source)
    dnase = g.input('dnase_stock', 'Source TURBO DNase', K.CATALYST, source=ivt_source)
    digested = g.product('dnase_product', 'Amplified RNA with DNA hydrolysis products',
                         K.MOLECULAR, state=amplified.state, inferred=True)
    g.react('dnase', 'Digest the parental DNA in the IVT mixture', S.DIGESTION,
            ((parental, R.TEMPLATE), (amplified, R.STRUCTURAL), (dnase, R.CATALYST)),
            (digested,), source=ivt_source)
    x = digested
    fragment_view = Scene()
    fragment_view.strand('Selected RNA fragment', transcript_view.strands['Selected RNA copy'].segs,
                         label='INFERRED — retained fragment class with the identifier-bearing end')
    fragment_view.note('Selected RNA fragment', 'The represented class retains the full adapter-derived interval. '
                       'Other fragment ends and their retention remain open.')
    op('rna_fragment','Source aRNA94C2min inTrisacetate/KOAc/MgOAc;icecool',S.FRAGMENTATION,
       'Source fragmentation buffer','Source fragmented RNA with DNA/reagent remnants',
       state=fragment_view,inferred=True)
    op('fragment_stop','Source50mMEDTA',S.QUENCHING,'EDTA','Source quenched RNA mixture',state=x.state)
    clean('rna_clean','Source1:1RNAcleanXP/elute12ulwater')
    split('rt_aliquot','Source5ulof12ulRNA for RT','Untransferred RNA remainder; not implicitly discarded')
    external_anneal('rt','Source random-hexamer RT primer','Source0.5ul10mMdNTP/1ul20uMprimer65C5min/ice','Source0.5ulSuperscriptII/2ulFirstStrand/1ul0.1MDTT/0.5ulRNaseOUT','Source25C10min42C60min70C20min','Source cDNA/RNA hybrids plus unextended RNA/primer/reagents',rt=True)
    primer_segments = OLIGOS['Source random-hexamer RT primer']['segments']()
    conditional_cDNA = Construct([
        *primer_segments, Segment('Copied genomic RNA interval', 'X' * 24, placeholder=True),
        *complement_segments(id_window),
    ], name='Selected cDNA that retained the transcribed adapter region')
    cDNA_view = Scene()
    cDNA_view.strand('RNase-treated cDNA', conditional_cDNA.segments,
                     label='INFERRED — cDNA retaining the transcribed cell-index and UMI region')
    cDNA_view.note('RNase-treated cDNA', 'This selected class includes the complete upstream adapter-derived interval.')
    op('rnase','Source0.5ulRNaseA37C30min',S.DIGESTION,'RNaseA',
       'Source ss-cDNA and RNA fragments; digestion distinct from physical removal',state=cDNA_view,
       inferred=True)
    rp1 = Construct([Segment('RP1', RP1)], name='Published RP1')
    first = PrimerExtension(conditional_cDNA, rp1,
        len(TABLE2_RP1_FOOTPRINT), 'The RP1 terminal 16 bases pair if reverse transcription reaches '
        'the Table 2 adapter-derived sequence.')
    copied = first.product('Conditional RP1-extended DNA')
    rt_arm = primer_segments[0].top[1:]
    prefix, barcode, terminal = rpi1_segments()
    rpi_family = Construct([prefix,
        Segment('Unassigned RPIx sample index', 'N' * len(barcode.top), placeholder=True,
                feature=feature('scedu.sample', 'sample_index', 'whitelist',
                                whitelist='Supplementary Table 3 RPIx family')), terminal],
        name='Common Table 3 RPIx order with its sample index unassigned')
    second = PrimerExtension(copied, rpi_family, len(rt_arm),
        'The shared RPIx terminus pairs to the copied RT primer arm. The indexed member remains unassigned.')
    g.annotate(DetailView(x.id, 'INFERRED — RP1 contact on an adapter-reaching cDNA',
                          first.statement, state=first.rows()))
    g.annotate(DetailView(x.id, 'INFERRED — RPIx contact on the RP1 copy',
                          second.statement, state=second.rows()))
    pcr_source = ('Published Library amplification by in-vitro transcription and PCR; '
                  'NEBNext Ultra II Q5 Master Mix M0544 manufacturer product page')
    mix = g.input('pcr_stock', '25 µL NEBNext Ultra II Q5 Master Mix', K.MOLECULAR, source=pcr_source)
    enzyme = g.product('pcr_polymerase', 'Q5 polymerase in the same master mix', K.CATALYST)
    dntps = g.product('pcr_dntps', 'dNTPs in the same master mix', K.MOLECULAR)
    buffer = g.product('pcr_buffer', 'Magnesium and buffer in the same master mix', K.CONDITION)
    g.react('pcr_stock_components', 'Identify the co-present master mix components', S.GENERIC,
            ((mix, R.TEMPLATE),), (enzyme, dntps, buffer), changes_molecule=False, source=pcr_source)
    water = g.input('pcr_water', '11 µL study water addition', K.CONDITION, source=pcr_source)
    forward = g.input('pcr_oligo_0', 'Published RP1', K.OLIGO, state=rp1)
    index_primer = g.input('pcr_oligo_1', rpi_family.name, K.OLIGO, state=rpi_family)
    daughter = second.product('Conditional RPIx daughter')
    library_view = Scene.duplex(list(daughter), label='INFERRED — indexed duplex retaining the captured identifier intervals')
    amplified = g.product('pcr_product', 'Source amplified Illumina library classes', K.MOLECULAR,
                          state=library_view, inferred=True)
    g.react('pcr', 'Amplify cDNA with RP1 and the study RPIx primer', S.PCR,
            ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (index_primer, R.STRUCTURAL),
             (enzyme, R.CATALYST), (dntps, R.STRUCTURAL), (buffer, R.CONDITION), (water, R.CONDITION)),
            (amplified,), source=pcr_source, geometry=StrandPCRGeometry(
                x.state, (PCRStrandContact('RNase-treated cDNA', forward.id, rp1,
                                           len(TABLE2_RP1_FOOTPRINT)),),
                'INFERRED — the represented first strand retains the Table 2 RP1 contact. '
                'The native length distribution and study RPIx assignment remain open.'))
    g.annotate(DetailView('pcr', 'INFERRED — separate RPIx founding copy',
                          'A complete copy of the representative RP1 strand retains the shared '
                          'Table 3 arm. The actual RPIx member remains open.',
                          daughter))
    x = amplified
    clean('final_clean1','SourceAMPure sample:beads0.8:1 first cleanup')
    clean('final_clean2','SourceAMPure sample:beads0.8:1 second cleanup/elute10ulwater')
    qc_source = 'Published scEdU-seq Methods, Library amplification by in-vitro transcription and PCR.'
    retained = g.product('final_qc_retained', 'Purified production library after analytical sampling',
                         K.MOLECULAR, state=x.state)
    qubit_sample = g.product('final_qubit_sample', 'Analytical aliquot for abundance measurement',
                             K.QC, state=x.state)
    bioanalyzer_sample = g.product('final_bioanalyzer_sample', 'Analytical aliquot for quality assessment',
                                   K.QC, state=x.state)
    g.react('final_qc', 'Withdraw samples for Qubit and Bioanalyzer', S.SPLIT,
            ((x, R.TEMPLATE),), (retained, qubit_sample, bioanalyzer_sample), source=qc_source)
    for key, aliquot, apparatus, description in (
        ('qubit', qubit_sample, 'Qubit', 'Assess final library abundance'),
        ('bioanalyzer', bioanalyzer_sample, 'Bioanalyzer', 'Assess final library quality'),
    ):
        instrument = g.input('final_' + key, apparatus, K.CONDITION, source=qc_source)
        assessed = g.product('final_' + key + '_assayed', 'Analytical aliquot after the assay',
                             K.QC, state=aliquot.state)
        report = g.product('final_' + key + '_report', description, K.QC)
        g.react('measure_final_' + key, description, S.GENERIC,
                ((aliquot, R.TEMPLATE), (instrument, R.CONDITION)), (assessed, report),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(assessed.id, Disposition.QC, 'Separate analytical aliquot.'))
        g.mark_terminal(Terminal(report.id, Disposition.QC, 'Analytical result.'))
    g.declare_reviewed_scope(('final_qc', 'measure_final_qubit', 'measure_final_bioanalyzer'), qc_source)
    run_source = 'Published PMC11239516 Methods, Sequencing, line 188'
    run = g.input('nextseq_run', 'NextSeq 500 or NextSeq 2000, reported v2.5 chemistry',
                  K.CONDITION, source=run_source)
    library = g.product('library', 'Retained library at sequencing submission',
                        K.LIBRARY, state=retained.state)
    g.react('loading', 'Submit the retained library to the reported NextSeq run',
            S.GENERIC, ((retained, R.TEMPLATE), (run, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((run.id, 'loading', library.id), run_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 100, 'Read 2': 100},
        read_uses={
            'Read 1': 'Extract the reported cell index and UMI, then use the processed mate for genomic alignment.',
            'Read 2': 'Use the processed mate for genomic alignment. The Methods associate Read 2 with the sample index.',
        },
        limitation=READOUT + ' The author workflow trims both mates with Cutadapt and '
                   'maps both with BWA. Its trimming motifs leave the physical index mask unresolved.'))
    g.declare_reviewed_scope((
        'input', 'edu', 'edu_stock', 'pulse_wash', 'pulse_wash_condition', 'fix', 'fix_stock',
        'block', 'block_condition', 'azide_biotin', 'click_catalyst', 'click', 'click_wash',
        'click_wash_condition', 'sort_stock', 'sort', 'chosen_cell',
    ), 'Published scEdU-seq Methods, selected RPE-1 single-pulse treatment through index sorting')
    g.declare_reviewed_scope((
        'lysis', 'lysis_stock', 'digest', 'digest_stock', 'endprep', 'endprep_stock',
        'atail', 'atail_stock', 'ligate', 'ligate_oligo_0', 'ligate_stock', 'pool_cells',
        'pool_reservoir', 'other_ligated_wells', 'oil_remove', 'oil_remove_condition',
        'dna_clean', 'dna_clean_condition', 'edu_capture', 'streptavidin',
        'reconstitute_primer', 'reconstitute_anneal', 'reconstitute_anneal_condition',
        'reconstitute', 'reconstitute_enzyme', 'release_heat', 'complement_release',
    ), 'Published scEdU-seq Methods, library preparation and enrichment, and Supplementary Table 2')
    g.declare_reviewed_scope((
        'ivt', 'ivt_stock', 'dnase', 'dnase_stock', 'rna_fragment', 'rna_fragment_stock',
        'fragment_stop', 'fragment_stop_stock', 'rna_clean', 'rna_clean_condition',
        'rt_aliquot', 'rt_primer', 'rt_anneal', 'rt_anneal_condition', 'rt', 'rt_enzyme',
        'rnase', 'rnase_stock', 'pcr', 'pcr_stock', 'pcr_stock_components', 'pcr_water',
        'pcr_oligo_0', 'pcr_oligo_1', 'final_clean1', 'final_clean1_condition', 'final_clean2',
        'final_clean2_condition', 'final_bioanalyzer', 'final_qubit',
    ), 'Published scEdU-seq Methods, Library amplification by in-vitro transcription and PCR, and Supplementary Table 3')
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected source scope only; incomplete linked-source/whole molecular review, no accepted absence claim.'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Click precedes single-cell sorting',g.steps['click_wash'].inputs[0].material,'click_product')
    c('Click reagent structurally incorporated',[(p.material,p.role)for p in g.steps['click'].inputs if p.material=='azide_biotin'],[('azide_biotin',R.STRUCTURAL)])
    c('Complement released from captured material',g.steps['complement_release'].inputs[0].material,'edu_bound')
    c('Bead-bound EdU strand not silently sequenced',g.terminals['released_beads'].disposition,Disposition.UNRESOLVED)
    c('Reconstituted DNA precedes T7 IVT',g.steps['ivt'].inputs[0].material,'dna_clean_kept')
    c('DNase precedes RNA fragmentation',g.steps['rna_fragment'].inputs[0].material,'dnase_product')
    c('Only allocated RNA enters RT',g.steps['rt_anneal'].inputs[0].material,'rt_aliquot_used')
    c('RNA remainder explicit',g.terminals['rt_aliquot_rest'].disposition,Disposition.UNRESOLVED)
    for key in ['reconstitute','rt']:
        c(key+' uses produced external primer as STRUCTURAL',[(p.material,p.role)for p in g.steps[key].inputs if p.role in {R.STRUCTURAL,R.SELF_PRIMER}],[(key+'_retained_primer',R.STRUCTURAL)])
        c(key+' stock added once',sum(p.material==key+'_primer'for st in g.steps.values()for p in st.inputs),1)
    c('Reconstitution source primer transcription',''.join(s.top for s in scene('Source Klenow reconstitution primer').strands['oligo'].segs),'ATGCCGGTAATACGACTCAC')
    contact = reconstitution_geometry()
    c('Exact Table 2 primer match leaves two 5′ bases unpaired',
      (contact.anneal_nt, contact.primer.top()[:-contact.anneal_nt]), (18, 'AT'))
    table2 = Source(sources_root() / 'scedu-seq__10.1038+s41592-024-02308-4'
                    / 's41592-024-02308-4_supp_41592_2024_2308_MOESM4_ESM.xlsx.txt',
                    'Published Supplementary Table 2, Bottom primer sheet')
    if have(c, table2):
        source_text = table2.path.read_text()
        ordering = next(line.rsplit('	', 1)[-1] for line in source_text.splitlines()
                        if line.startswith('A1	A/T_IVT_forked_bottom_1	'))
        source_bases = ''.join(ordering.removeprefix('/5Phos/').split())
        c('Representative reconstitution window is the printed bottom order suffix',
          source_bases.endswith(TABLE2_BOTTOM_WINDOW), True)
        top_orders = [''.join(line.rsplit('\t', 1)[-1].split())
                      for line in source_text.splitlines() if '\tA/T_IVT_forked_top_' in line]
        c('The complete Table 2 top family shares the RP1 linker before the three-base UMI and nine-base index',
          (len(top_orders), {order[-33:-9] for order in top_orders}),
          (384, {TABLE2_RP1_FOOTPRINT + 'CGATCNNN'}))
    table3 = Source(table2.path.with_name('s41592-024-02308-4_supp_41592_2024_2308_MOESM5_ESM.xlsx.txt'),
                    'Published Supplementary Table 3, 48 RPI orders')
    if have(c, table3):
        source_orders = [''.join(line.rsplit('\t', 1)[-1].removeprefix('5’').split())
                         for line in table3.path.read_text().splitlines() if line.startswith('RNA PCR Primer, Index')]
        primer = g.materials['pcr_oligo_1'].state
        prefix, barcode, terminal = primer.segments
        c('The 48 printed RPI orders share the modelled prefix and terminal sequence',
          (len(source_orders), {order[:len(prefix.top)] + order[len(prefix.top) + len(barcode.top):]
                                 for order in source_orders}), (48, {prefix.top + terminal.top}))
    c('The selected library retains all three distinct identifier roles',
      {segment.feature.id for segment in g.materials['library'].state.strands['top'].segs if segment.feature},
      {'scedu.cell', 'scedu.umi', 'scedu.sample'})
    c('Recovered reconstituted window feeds IVT',
      g.materials['dna_clean_kept'].state is g.materials['reconstitute_product'].state, True)
    c('Indexed library state survives both final cleanups and QC allocation',
      g.materials['library'].state is g.materials['pcr_product'].state, True)
    c('RT full primer pattern transcription',''.join(s.top for s in scene('Source random-hexamer RT primer').strands['oligo'].segs),'GCCTTGGCACCCGAGAATTCCANNNNNN')
    c('Private partial graph remains incomplete',bool(g.publication_problems()),True)
    c('DNase consumes the parental DNA left after IVT',
      g.steps['dnase'].inputs[0].material, 'ivt_parental_dna')
    c.report()
if __name__=='__main__':selftest()
