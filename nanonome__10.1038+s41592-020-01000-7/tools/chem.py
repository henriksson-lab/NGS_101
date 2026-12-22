"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
import nanopore_library as ont
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, oligo, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan, DetailView
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state, *, kind=K.MOLECULAR, inferred=False):
    reagent = g.input(ident + '_condition', source, K.CONDITION, inferred=inferred)
    out = g.product(ident, 'recovered source preparation', kind, state=state, inferred=inferred)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    from page import table
    from protocol_views import sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    g = protocol_graph()
    endpoint = 'flow_cell_library'
    plan = g.sequencing[endpoint]
    states = g.materials
    nuclei = states['nuclei_pellet']
    retained = Workflow(MolecularState('Recovered nuclei before accessibility marking',
                                      tuple(nuclei.state.scene().rows())),
                        track_graph=False)
    retained.react('Mark accessible GpCs in intact chromatin',
                   states['marked'].state.scene().rows(),
                   name='Nuclear DNA after M.CviPI marking',
                   note='M.CviPI adds 5mC at accessible GpCs. Endogenous CpG marks can '
                        'overlap the added signal at GCG.')
    retained.react('Recover and fragment the marked genomic DNA',
                   states['shear_product'].state.scene().rows(),
                   name='Selected fragmented genomic duplex',
                   note='The native base and modification signals remain on the DNA.')
    retained.react('Prepare the ends of the native fragment',
                   states['end_prep_product'].state.scene().rows(),
                   name='Representative DNA duplex with opposed 3′ dA ends')
    retained.react('Attach the leader and its associated motor',
                   states['ligated'].state.scene().rows(),
                   name='Leader-associated DNA retained for sequencing',
                   note='The exact receiving strand and the sealed adapter junction remain unassigned.')
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p class="research-notes"><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             '<p>A single native DNA strand supplies the base sequence and '
             'the current signal used to call 5mC. HCG marks report endogenous '
             'CpG methylation and marks at GCH report accessible GpCs. '
             'At GCG, either origin is possible. The study excludes those '
             'cytosines from interpretation while they remain present on the DNA.</p>',
             read_spec_table((read_spec('Read 1', 'variable',
                                        'Native genomic sequence and strand-associated methylation '
                                        'signal', 'include'),),
                             'The two GM12878 archive examples each store one read per spot. '
                             'The 10 kb shearing target describes the input preparation.'),
             panel(states[endpoint].state.scene().rows(), cls='long',
                   caption='Native duplex with a representative GCG context and an associated leader'),
             info('Private incomplete model. ' + CAVEAT),
             '<h2>From the selected genomic fragment to the nanopore library</h2>',
             workflow_panel(retained, cls='long'),
             '<details><summary>Modification interpretation and sequencing settings</summary>',
             table(('Signal in the nanopore strand', 'Interpretation'), (
                 ('CpG 5mC outside GCG', 'Endogenous CpG methylation.'),
                 ('GpC 5mC outside GCG', 'Introduced methylation marks accessible DNA.'),
                 ('GCG 5mC', 'Either origin is possible. Exclude these sites from origin assignment.'),
             )),
             table(('Matched GM12878 deposit', 'Archive library label', 'Instrument',
                    'Mean deposited read length'), (
                 ('SRR8552583', 'GM12878_nanoNOMe_1', 'GridION', '7,355 bases'),
                 ('SRR11919529', 'GM12878_nanoNOMe_9', 'PromethION', '9,984 bases'),
             )),
             sequencing_limitation(plan), '</details>',
             '<details><summary>Source-defined GpC labeling and GCG ambiguity</summary>',
             workflow_panel(workflow_from_protocol_graph(g, 'marked', stop_steps={'nuclei_pellet_step'})),
             '</details>',
             '<details><summary>Conditional same-kit leader contact</summary>',
             panel(amx_ligation_end(states['end_cleanup'].state).rows(), cls='long',
                   caption='INFERRED — the ONT AMX 1D example supports a local dA/dT contact'),
             info('The contact uses the end-prepared DNA and the manufacturer’s same-kit example. '
                  'The actual study adapter order and occupied junction remain unresolved.'),
             '</details>',
             '<details><summary>Full native DNA preparation</summary>',
             workflow_panel(workflow_from_protocol_graph(g, endpoint)),
             '</details></main>']
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Actual adapter stock consumed once',g._consumers['leader_motor'],['adapter_components'])
    c('Motor is produced from the same stock, not another source input',g._producer['motor_component'],'adapter_components')
    c('Historical kit/source applicability stays uncovered','historical_kit' in g.source_coverage,False)
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())

    x=MethylatedDNA('AGCGCA',frozenset({2}),frozenset({2,4}))
    c('GCG physicalmark has overlapping possible origins',x.physical_5mc,frozenset({2,4}))
    c('GCG provenance remains ambiguous',x.context_class(2),'ambiguous GCG')
    c('GpC outsideCpG supplies distinct accessibility context',x.context_class(4),'GCH accessibility context')
    c('Marking does not convert genomicC intoT',x.sequence,'AGCGCA')
    c('Loaded flowcell material feeds sequencing', set(g.sequencing), {'flow_cell_library'})
    c('The selected library aliquot feeds the loading operation',
      tuple(step.id for step in g.consumers_of('loaded_library')), ('load_flow_cell',))
    c('Cleaned but untransferred library is outside acquisition',
      g.terminals['library_remainder'].disposition, Disposition.UNRESOLVED)
    c.report()

def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role)),(product,),**kw)
    return product

PAGE_FILE='nano-nome.html'
TITLE='nanoNOMe'
NOTES='01_nano-nome.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-020-01000-7">Lee et al.2020</a>; associated manuscript PMC7704922 main71 and Methods139–145; published SI Figure1/call-interpretation scope.'
CAVEAT = (
    'Selected approximately 10 kb SQK-LSK108 route. The end-preparation view shows an '
    'inferred phosphorylated, dA-tailed duplex. Native and introduced 5mC share the same '
    'chemical identity, and the source excludes GCG from provenance assignment. '
    'The local dA/dT contact is inferred from a same-kit Oxford Nanopore adaptor example. Full adapter geometry, study kit revision and final-version applicability remain open.'
)
ACQUISITION = (
    "The Methods report native reads on FLO-MIN106 or PRO-002 flow cells, "
    "with runs up to 72 hours and data collected by MinKNOW 1.14. "
    "The combined GM12878 dataset spans 12 MinION and 3 PromethION flow cells. "
    "Its 14 kb read N50 describes that dataset. The selected approximately 10 kb "
    "shearing target is a preparation setting and native read lengths vary. GM12878 "
    "samples 8 and 9 used a separate 20 kb preparation with short-fragment removal."
)
@dataclass(frozen=True)
class MethylatedDNA:
    sequence:str
    native_cpg:frozenset[int]=frozenset()
    exogenous_gpc:frozenset[int]=frozenset()
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT'):raise ValueError('explicit source-independent DNA substrate required')
        for values,context in ((self.native_cpg,'cpg'),(self.exogenous_gpc,'gpc')):
            if not isinstance(values,frozenset) or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='C' or (context=='cpg' and (i+1>=len(self.sequence) or self.sequence[i+1]!='G')) or (context=='gpc' and (i==0 or self.sequence[i-1]!='G')) for i in values):raise ValueError('selected5mC requires an actual cytosine in the declared context')
    @property
    def physical_5mc(self):return self.native_cpg|self.exogenous_gpc
    def context_class(self,i):
        if type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='C':raise ValueError('actual cytosine position required')
        if i==0 or i+1==len(self.sequence):return 'incomplete context'
        left,right=self.sequence[i-1],self.sequence[i+1]
        if left=='G' and right=='G':return 'ambiguous GCG'
        if left=='G':return 'GCH accessibility context'
        if right=='G':return 'HCG endogenous context'
        return 'other context'


NATIVE_LIGATION_SOURCE = "Lee et al. PMC7704922, Nanopore sequencing Methods"
AMX_CONTACT_SOURCE = "Oxford Nanopore US11085078B2, SQK-LSK108 AMX 1D dT-overhang example."


def amx_ligation_end(recovered_dna):
    view = recovered_dna.scene()
    tip = Segment("AMX 3′ dT", "T", inferred=True)
    # INFERRED SQK-LSK108 AMX top strand: AATGT start + 22-nt arm from ONT's Dorado LSK109
    # template (class b, ref/concepts/ont_adapter_disclosure.md); motor/leader not published.
    lead = ont.adapter_top_segments(ont.ligation_adapter("SQK-LSK108"), prefix="AMX", dT=False)
    view.anneal("leader", (*lead, tip),
                to="top", pair=(tip.name, "top 3-prime dA"),
                unpaired=tuple(seg.name for seg in lead), mod5=ont.MOTOR_NOT_PUBLISHED,
                label="INFERRED — regional AMX 1D leader end")
    view.ligation_end("leader", tip.name, kind="cohesive", polarity="3-prime", owner="adapter")
    view.note("leader", "AMX 1D reference is compatible with genomic dA; study stock occupancy is unresolved.")
    return view

@dataclass(frozen=True)
class NOMePopulation:
    stage:str
    def rows(self):
        return self.scene().rows()

    def scene(self):
        if self.stage not in {'nuclei','methylated','proteolyzed','aqueous','purified','sheared','end_prepared','library'}:raise ValueError('unsupported nanoNOMe state')
        sc=Scene()
        mark_scope = ('native endogenous methylation' if self.stage=='nuclei' else
                      'native CpG and introduced GpC methylation')
        genomic = [role('genomic DNA with '+mark_scope+'; positions unassigned')]
        if self.stage in {'nuclei', 'methylated'}:
            # Results and Figure 1b explicitly identify GCG as the overlapping motif.
            upstream = Segment('Unknown genomic flank before GCG', 'XXXX', placeholder=True)
            downstream = Segment('Unknown genomic flank after GCG', 'XXXX', placeholder=True)
            mark = ('Native 5mC may already occupy this cytosine.'
                    if self.stage == 'nuclei' else
                    'After labeling, 5mC can be native, introduced, or both. An unmarked site may remain.')
            center = Segment('Cytosine shared by GpC and CpG', 'C', note=mark)
            parts = (upstream, Segment('GpC-side G', 'G'), center,
                     Segment('CpG-side G', 'G'), downstream)
            opposite = complement_segments(parts)
            sc.strand('genomic', parts, label='Representative source-defined GCG context')
            sc.anneal('opposite', opposite, to='genomic',
                      pair=(opposite[2].name, center.name),
                      label='Opposite genomic strand; modification state unassigned')
            sc.note('genomic', 'GCG stays present on the physical library molecule. '
                               'Only provenance assignment is excluded in downstream analysis.')
        elif self.stage in {'purified', 'sheared', 'end_prepared', 'library'}:
            insert = Construct([
                Segment('Unassigned genomic flank', 'XXXX', placeholder=True),
                Segment('Representative overlapping GCG motif', 'GCG', inferred=True,
                        note=mark_scope + '; individual 5mC occupancy remains unassigned'),
                Segment('Opposite unassigned genomic flank', 'XXXX', placeholder=True),
            ])
            if self.stage == 'end_prepared':
                sc = dA_tailed_scene(EndPreparedDuplex(insert, overhang_inferred=True),
                                     label='Representative genomic duplex with opposed 3′ dA')
            elif self.stage == 'library':
                sc = Scene.duplex(insert.segments, label='Internal genomic duplex window')
                leader = role("Leader DNA region, sequence and view offset unassigned")
                sc.strand("leader", (leader,), label="Separate view of the associated leader DNA")
                sc.note("leader", "The selected library retains the genomic region. The leader and motor "
                                  "are associated, while the actual receiving strand and seals remain open.")
            else:
                sc = Scene.duplex(insert.segments, label='Representative retained genomic duplex')
        else:
            sc.strand('genomic', genomic, label='genomic DNA, no C-to-T base conversion')
        if self.stage == 'proteolyzed':
            companions = 'protein digestion products and possible other RNA/DNA'
        elif self.stage == 'aqueous':
            companions = 'aqueous extraction solutes and possible carryover'
        elif self.stage in {'purified', 'sheared',  'end_prepared', 'library'}:
            companions = 'possible residual carryover and subsequent reaction companions'
        else:
            companions = 'source nuclear proteins/RNA and other material'
        sc.strand('other', [role(companions)], label='other physical material')
        if self.stage=='library':sc.strand('motor',[role('source motor protein associated with the adaptor-linkedDNA; no covalent protein-DNA topology assigned')],label='motor-associated component, not a separate unligatedDNA adaptor')
        return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    cells=g.input('cells','source individual cell-line preparation; cell lines not physically pooled',K.MOLECULAR,state=NOMePopulation('nuclei'),primary=True)
    current=op(g,'nuclei_lysis','Source trypsinized cells/0.25%NP40 resuspensionbuffer5minonice',S.EXTRACTION,cells,cells.state,'source100mMTris/100mMNaCl/30mMMgCl2 andNP40; nuclei isolation, not chromatin fixation')
    current=cleanup(g,'nuclei_pellet','Source500g5min4C nuclear recovery',current,current.state)
    enzyme=g.input('mcvi','source200UM.CviPI per500000nuclei/500µl',K.CATALYST)
    sam_source = 'Associated author manuscript PMC7704922, Nucleosome footprinting Methods'
    sam=g.input('sam','Initial SAM contribution in the marking reaction',
                K.MOLECULAR,state=molecule('methyl donor',(role('SAM methyl donor; product molecules unassembled'),)))
    marking_buffer = g.input('marking_buffer', 'M.CviPI reaction buffer with sucrose',
                             K.CONDITION, source=sam_source)
    intermediate=g.product('initial_marking_mixture','Nuclei, enzyme and donor after initial marking',
                           K.MOLECULAR,state=NOMePopulation('methylated'))
    g.react('gpc_mark','Begin M.CviPI marking in the nuclear preparation',
            S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(enzyme,R.CATALYST),
                                   (sam,R.STRUCTURAL),(marking_buffer,R.CONDITION)),
            (intermediate,), source=sam_source)
    fresh_sam = g.input('sam_replenishment', 'Fresh SAM contribution at the reported midpoint',
                        K.MOLECULAR, source=sam_source)
    marking_interval = g.input('marking_interval', 'Continued incubation in the original reaction mixture',
                               K.CONDITION, source=sam_source)
    marked=g.product('marked','Source nuclear preparation at the end of marking',
                     K.MOLECULAR,state=NOMePopulation('methylated'))
    g.react('continue_marking','Replenish SAM in the same tube and continue marking',
            S.CHEMICAL_CONVERSION,((intermediate,R.TEMPLATE),(fresh_sam,R.STRUCTURAL),
                                   (marking_interval,R.CONDITION)),
            (marked,), source=sam_source)
    g.declare_reviewed_scope(('marking_buffer', 'sam_replenishment', 'marking_interval', 'continue_marking'), sam_source)
    current=op(g,'stop','Source equal-volumeTris/600mMNaCl/1%SDS/10mMEDTA stop solution',S.QUENCHING,marked,marked.state,'source stop solution; no physical removal at quench')
    current=op(g,'proteinase','Source proteinaseK55C over2h; peptide remnants retained until extraction',S.DEPROTEINIZATION,current,NOMePopulation('proteolyzed'),'sourceProteinaseK',K.CATALYST,R.CATALYST)
    current = cleanup(g, 'organic', 'Recover the DNA-containing aqueous fraction after phenol:chloroform extraction',
                      current, NOMePopulation('aqueous'))
    current = cleanup(g, 'ethanol', 'Recover genomic DNA by ethanol precipitation',
                      current, NOMePopulation('purified'))
    current = op(g, 'shear_first', 'Centrifuge the DNA through the G-tube for the first pass',
                 S.FRAGMENTATION, current, NOMePopulation('sheared'),
                 'Covaris G-tube; 2–3 µg genomic DNA at 5,000 × g for 1 minute')
    current = op(g, 'shear', 'Invert the same G-tube and centrifuge for the second pass',
                 S.FRAGMENTATION, current, NOMePopulation('sheared'),
                 'Inverted G-tube at 5,000 × g for 1 minute; approximate 10 kb final target')

    end_guide = 'NEBNext Ultra II E7546 v1, 2019, doi:10.17504/protocols.io.4nngvde'
    end_mix=g.input('end_prep_stock','One prepared NEBNext Ultra II end-preparation reaction mix',K.MOLECULAR)
    enzyme_mix=g.product('end_enzyme_component','End Prep Enzyme Mix component',K.CATALYST)
    end_buffer=g.product('end_buffer_component','End Prep Reaction Buffer component',K.CONDITION)
    g.react('end_prep_mix_components','Identify the enzyme and buffer in the same reaction mix',S.GENERIC,
            ((end_mix,R.TEMPLATE),),(enzyme_mix,end_buffer),changes_molecule=False,source=end_guide)
    tailed = g.product('end_prep_product', 'End-repaired genomic duplexes with 3′ dA tails',
                       K.MOLECULAR, state=NOMePopulation('end_prepared'),
                       inferred=True, source=end_guide)
    g.react('end_prep', 'INFERRED — repair and dA-tail DNA in one Ultra II reaction',
            S.END_REPAIR, ((current, R.TEMPLATE), (enzyme_mix, R.CATALYST),
                           (end_buffer, R.CONDITION)), (tailed,), source=end_guide)
    current=tailed
    current=cleanup(g,'end_cleanup','Source1xAMPureXP after end preparation',current,current.state)
    geometry = reported_adapter_end(
        'Conditional SQK-LSK108 AMX leader end', kind='cohesive', polarity='3-prime',
        terminal_sequence='T', inferred=True, substrate_scenes=(current.state.scene(),),
        statement=AMX_CONTACT_SOURCE + ' This checks the compatible local dA/dT pair. '
                  'Study stock structure, occupied strand and covalent seals remain open.')
    donor_scene = geometry.scenes[0]
    stock=g.input('leader_motor','Actual source LSK-SQK108 adaptor supply:leaderDNA and associated motorprotein; molecular packaging/occupancy unassembled',K.MOLECULAR)
    donor=g.product('leader_adapter','DNA component of same actual source adaptor supply; whole polymer unassembled',K.ADAPTER,state=donor_scene, source=NATIVE_LIGATION_SOURCE)
    motor=g.product('motor_component','Motor-protein component of same actual adaptor supply; not a nucleotide strand or fresh independent motor addition',K.MOLECULAR)
    g.react('adapter_components','Expose DNA and protein components of one actual supplied adaptor stock',S.GENERIC,((stock,R.TEMPLATE),),(donor,motor),changes_molecule=False,reason='Source explicitly describes leader DNA and motor proteins in supplied sequencing adaptors. Inventory views of the same stock, not a separation or independently prepared protein dose.')
    ligation_mix = g.input('ligation_master_mix', 'NEB Blunt/TA Ligase Master Mix',
                           K.MOLECULAR, source=NATIVE_LIGATION_SOURCE)
    ligase = g.product('ligase', 'Ligase in the NEB Blunt/TA master mix', K.CATALYST)
    ligation_solution = g.product('ligation_solution', 'Reaction medium supplied by the same master mix',
                                  K.CONDITION)
    g.react('ligation_mix_components', 'Identify the contributors of the single master mix',
            S.GENERIC, ((ligation_mix, R.TEMPLATE),), (ligase, ligation_solution),
            changes_molecule=False, source=NATIVE_LIGATION_SOURCE)
    g.declare_reviewed_scope((ligation_mix.id, 'ligation_mix_components'), NATIVE_LIGATION_SOURCE)
    library=g.product('ligated','source leader/motor adaptor-ligated methylated DNA',
                      K.LIBRARY,state=NOMePopulation('library'), inferred=True, source=NATIVE_LIGATION_SOURCE)
    g.react('ligate','Ligate the named leader adapter to the recovered genomic DNA',
            S.LIGATION,((current,R.TEMPLATE),(donor,R.STRUCTURAL),(motor,R.STRUCTURAL),
                        (ligase,R.CATALYST),(ligation_solution,R.CONDITION)),(library,),geometry=geometry,source=NATIVE_LIGATION_SOURCE)
    g.annotate(DetailView(
        'ligate', 'INFERRED — kit-family AMX 1D end reference',
        AMX_CONTACT_SOURCE + ' Applicability to the study leader stock remains open.',
        state=amx_ligation_end(current.state)))
    bead_bound = cleanup(g, 'library_bind', 'Bind ligated DNA to 0.4× AMPure XP beads',
                         library, library.state, kind=K.LIBRARY)
    abb_washed = cleanup(g, 'library_wash', 'INFERRED — wash retained beads with kit ABB',
                         bead_bound, bead_bound.state, kind=K.LIBRARY, inferred=True)
    cleaned = cleanup(g, 'library', 'INFERRED — collect the kit-buffer eluate for loading',
                      abb_washed, abb_washed.state, kind=K.LIBRARY, inferred=True)
    loading_source = 'Associated author manuscript PMC7704922, Nanopore sequencing Methods'
    loaded = g.product('loaded_library', 'More than 400 ng of adapter-ligated DNA for one flow cell',
                       K.LIBRARY, state=cleaned.state, source=loading_source)
    remainder = g.product('library_remainder', 'Library stock outside the selected loading',
                          K.LIBRARY, state=cleaned.state)
    g.react('allocate_loading', 'Allocate more than 400 ng of adapter-ligated DNA for one flow cell',
            S.SPLIT, ((cleaned, R.TEMPLATE),), (loaded, remainder),
            changes_molecule=False, source=loading_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred library amount and subsequent fate are unassigned.'))
    flow_cell = g.input('nanopore_flow_cell', 'Reported FLO-MIN106 or PRO-002 flow cell',
                        K.CONDITION, source=loading_source)
    acquisition = g.input('minion_gridion_promethion', 'MinION Mk1b, GridION or PromethION; acquisition by MinKNOW v1.14',
                          K.CONDITION, source=loading_source)
    running = g.product('flow_cell_library', 'Native loaded library on one reported flow-cell type',
                        K.LIBRARY, state=loaded.state, source=loading_source)
    g.react('load_flow_cell', 'Load the allocated native library onto the flow cell',
            S.GENERIC, ((loaded, R.TEMPLATE), (flow_cell, R.CONDITION), (acquisition, R.CONDITION)), (running,),
            changes_molecule=False, source=loading_source)
    g.sequence(running, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Basecall the current signal with Guppy 3.0.3 in high-accuracy mode, '
                   'align to hg38 with NGMLR 0.2.8 and call CpG and GpC methylation with '
                   'nanopolish 0.11.1. Exclude ambiguous GCG cytosines from provenance assignment.'},
        limitation=ACQUISITION + ' The source loaded greater than 400 ng per flow cell. '
                   'The nominal shearing target describes the input DNA. Nanopore read lengths vary. '
                   'Supplementary Table 5 assigns three PromethION flow cells to GM12878 and '
                   'identifies the other tabulated flow cells as MinION. The study-wide Methods '
                   'also list GridION. GEO GSM4712207 links SRR8552583 and SRR11919529 '
                   'to GM12878. The SRA records report GridION and PromethION respectively, with '
                   'one variable-length read per spot in each. The latter experiment description '
                   'also names FLO-MIN106 even though its instrument field is PromethION. '
                   'Its exact flow-cell assignment and the correspondence of individual loads '
                   'to the illustrated fragment-size route remain open. The archive confirms '
                   'the kit family. Full leader adapter orders and the study kit revision remain unresolved.'))
    g.declare_reviewed_scope(('loaded_library', flow_cell.id, acquisition.id, 'load_flow_cell', running.id), loading_source)
    # Literal associated-main operational scope; no graph-enumerated coverage.
    g.declare_reviewed_scope(('cells','nuclei_lysis_stock','nuclei_lysis','nuclei_pellet_condition','nuclei_pellet_step','mcvi','sam','gpc_mark','stop_stock','stop','proteinase_stock','proteinase','organic_condition','organic_step','ethanol_condition','ethanol_step','shear_first_stock','shear_first','shear_stock','shear','end_prep_stock','end_prep_mix_components','end_prep','end_cleanup_condition','end_cleanup_step','leader_motor','adapter_components','ligase','ligate','library_bind_condition','library_bind_step','library_bind','allocate_loading'),g.authority)
    g.declare_reviewed_scope(
        ('library_wash_condition', 'library_wash_step', 'library_wash',
         'library_condition', 'library_step', 'library'),
        'ONT SQK-LSK108 1D Lambda Control CDE_9001_v108_revV_18Oct2016, p. 4, '
        'kit-family workup comparator; study genomic protocol revision open')
    g.add_source_item(SourceItem(
        'historical_kit', 'Historical genomic SQK-LSK108 guide and applicability',
        'The associated Methods name genomic ligation SQK-LSK108 and the Ultra II end-prep module. '
        'The period ONT lambda-control and PCR-barcoding documents describe different workflows. '
        'The native genomic guide GDE_9002_v108_revT_18Oct2016 is a retrieval candidate documented '
        'in other native studies, including doi:10.1128/genomea.00321-18. Its original and applicability '
        'to this run remain open.'))
    g.add_source_item(SourceItem(
        'native_leader_contacts', 'Occupied native leader and adapter junction',
        'The associated Methods name a supplied leader DNA and motor. The source-qualified '
        'ligation view shows compatible end geometry with the native leader sequence, '
        'occupied junction, and final publication comparison still open.'))
    return g
