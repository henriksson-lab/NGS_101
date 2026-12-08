"""Protocol-owned source-limited model; no finished-publication marker."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, iupac_complement,
                      oligo, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SourceCoverage, SequencingPlan
from pcr import PCRGeometry
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import seqprimers as sp

    graph = protocol_graph()
    plan = graph.sequencing['library_output']
    states = graph.materials
    recovered = states['desalt']
    route = Workflow(MolecularState(recovered.label, tuple(recovered.state.rows())), track_graph=False)
    for key, action, note in (
        ('telp_tailed_output', 'Tail the enriched strand for TELP',
         'The graph retains the local poly(C) tract supported by the cited anchor.'),
        ('telp_output_product', 'Copy the enriched strand and install adapter functions',
         'The source records one on-bead MightyAmp extension. Its order relative to ligation remains unresolved.'),
        ('library_output', 'Amplify and submit the retained library',
         'The copied strand carries the C-to-T signal and a 3′ tail footprint.'),
    ):
        material = states[key]
        route.react(action, material.state.rows(), name=material.label, note=note)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="' + NOTES + '">Research notes</a></p>',
        info('Private preview of wild-type-designated mESC replicate 1.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The enriched output is single-end. Read 1 supplies genomic C-to-T '
        'calls after a terminal 3′ poly(C) tract is trimmed. The AI adduct remains '
        'on the original DNA. A copied base produces the T call. The AI-treated '
        'input provides the enrichment control and the pre-AI input is a separate baseline.</p>',
        panel(states['library_output'].state.rows(),
              caption='INFERRED — library interval carrying the 3′ read-through tail footprint'),
        info('The enriched output archive SRR1812042 lists one deposited read file. '
             'The associated Methods print 400 mM DBCO and the final Methods unit remains open.'),
        '<h2>Prepare the enriched strand for sequencing</h2>',
        workflow_panel(route),
        '<details><summary>Read assignments, 3′ trimming and archive settings</summary>',
        sp.read_spec_table((sp.read_spec('Read 1', None,
                                        'Genomic sequence with 5fC-derived C-to-T calls', 'include'),),
                           plan.limitation),
        '</details>',
        '<details><summary>Full genome-wide capture library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_output')), '</details>',
        '<details><summary>Separate pre-AI input library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_preai', stop_steps={'preai_split'})),
        '</details>',
        '<details><summary>Separate AI-treated input library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_ai', stop_steps={'ai_control'})),
        '</details>',
        '<details><summary>Cited TELP anchor reference</summary>',
        panel(telp_anchor_contact().rows(),
              caption='Cited TELP contact on the tail carried into the study’s on-bead extension'),
        '</details>', '</main>',
    ))


def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    ports=[(x,R.TEMPLATE),(reagent,reagent_role)]
    if reagent_role==R.STRUCTURAL and kind==S.CHEMICAL_CONVERSION:
        cond=g.input(key+'_conditions',label+'; sourceconditions, notextramoleculardose',K.CONDITION);ports.append((cond,R.CONDITION))
    g.react(key,label,kind,ports,(product,),**kw)
    return product


def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))



PAGE_FILE='fc-cet.html'
TITLE='fC-CET'
NOTES='01_fc-cet.html'
SOURCE='AssociatedmanuscriptNIHMS714853 mainMethods93–131/Fig1e; publishedNature21September2015updateonlyauthoraffiliations; DOI10.1038/nmeth.3569.'
@dataclass(frozen=True)
class CyclizedDNA:
    reference:str
    sites:frozenset[int]
    stage:str='native'
    def __post_init__(self):
        if not self.reference or set(self.reference)-set('ACGT') or any(type(i)is not int or not 0<=i<len(self.reference) or self.reference[i]!='C' for i in self.sites) or self.stage not in {'native','ai','biotin','released'}:raise ValueError('actualC-origin5fCpositions and sourcechemicalstage required')
    def advance(self,stage):
        if (self.stage,stage) not in {('native','ai'),('ai','biotin'),('biotin','released')}:raise ValueError('selectedsourcechemicalorderrequired')
        return CyclizedDNA(self.reference,self.sites,stage)
    @property
    def modifications(self):return {i:{'native':'5fC','ai':'cyclized5fC-AI','biotin':'cyclized5fC-AI-clickeddisulfidebiotin','released':'cyclized5fC-AI-linkerremnant afterS-Sreduction'}[self.stage] for i in self.sites}
    def selected_first_copy(self):
        if self.stage=='native':raise ValueError('selectedmismatchcopyrequiresexplicitcyclizedsubstrate')
        return ''.join('A' if i in self.sites else {'A':'T','C':'G','G':'C','T':'A'}[b] for i,b in reversed(list(enumerate(self.reference))))

TELP_SOURCE = ('Peng et al., TELP, doi:10.1093/nar/gku818, Materials and Methods '
               'and Figure 1. fC-CET Methods ref. 23 delegates library construction to TELP.')
ANCHOR_G_COUNT = 9
WT1_RUNS = {
    'preai': ('GSM1615112', 'SRR1812043'),
    'ai': ('GSM1615110', 'SRR1812041'),
    'output': ('GSM1615111', 'SRR1812042'),
}



def telp_anchor_contact():
    view = Scene()
    tail = Segment('fixed poly(C) interval', 'C' * ANCHOR_G_COUNT)
    anchor_base = 'H'
    genomic_last = Segment('compatible terminal genomic base', iupac_complement(anchor_base),
                           placeholder=True,
                           note='D is A, G or T at the genomic side of this conditional junction.')
    anchor = Segment('TELP anchor G tract', 'G' * ANCHOR_G_COUNT)
    anchor_end = Segment('TELP anchor 3′ H', anchor_base, placeholder=True,
                         note='H is A, C or T. An occupied pair must be complementary.')
    view.strand('template', [role('genomic DNA'), genomic_last, tail,
                             role('remaining variable 3′ tail')],
                label='Selected anchor-compatible TELP template')
    view.anneal('anchor', [anchor, anchor_end], 'template', (anchor.name, tail.name),
                label='TELP anchor with its genomic-side 3′ pairing constraint')
    view.note('anchor', 'The original TELP method uses a biotin-labeled anchor. '
                        'The historical fC-CET stock and actual genomic partner remain unassigned.')
    return view


def telp_tail(g, branch, current):
    # The published primer footprint is a nine-G run. It identifies a matching
    # tail interval on the selected extension-competent class, not total tail length.
    tail_region = Segment('poly(C) interval paired by TELP anchor', 'C' * ANCHOR_G_COUNT)
    tail_state = mixture(
        ('Selected TELP-tailed source strand',
         (role('fC-CET source DNA'), tail_region, role('remaining variable 3′ tail'))),
        ('Other contents', (role('background molecules and reaction supplies'),)))
    polymerase = g.input('telp_tdt_' + branch, 'TELP terminal deoxynucleotidyl transferase',
                         K.CATALYST, source=TELP_SOURCE)
    nucleotide = g.input('telp_dctp_' + branch, 'TELP dCTP tail substrate',
                         K.MOLECULAR, source=TELP_SOURCE)
    tailed = g.product('telp_tailed_' + branch, 'Source DNA bearing the TELP poly(C) tail',
                       K.MOLECULAR, state=tail_state)
    step = 'telp_tail_' + branch
    g.react(step, 'Add a 3′ poly(C) tail for TELP anchoring', S.TAILING,
            ((current, R.TEMPLATE), (polymerase, R.CATALYST), (nucleotide, R.NUCLEOTIDES)),
            (tailed,), source=TELP_SOURCE)
    g.declare_reviewed_scope((polymerase.id, nucleotide.id, step), TELP_SOURCE)
    return tailed, tail_region


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    dna=g.input('dna','Source mESC biological material from the study’s wild-type-designated cohort',K.BIOLOGICAL,state=pop('sourcegenomicDNAwithnative5fC/othermodifiedcytosines'),primary=True)
    pk=g.input('extract_pk','ActualsourceproteinaseK',K.CATALYST);sds=g.input('extract_sds','ActualsourceSDS extractionreagent',K.MOLECULAR)
    x = g.product('extract_product', 'Lysate with DNA and cellular digestion products',
                  K.MOLECULAR, state=pop('DNA, RNA and proteolytic remnants before extraction'))
    g.react('extract', 'Digest cellular proteins with proteinase K in SDS',
            S.DEPROTEINIZATION, ((dna, R.TEMPLATE), (pk, R.CATALYST), (sds, R.STRUCTURAL)),
            (x,))
    x = cleanup(g, 'organic', 'Extract DNA into the aqueous phase with phenol/chloroform', x, x.state)
    x = cleanup(g, 'extract_precipitate', 'Recover extracted DNA by ethanol precipitation', x, x.state)
    x=op(g,'fragment','SourceNEBdsDNAFragmentaseapproximately100–400bp',S.FRAGMENTATION,x,x.state,'sourceFragmentase',K.CATALYST,R.CATALYST)
    preai=g.product('preai','SourcepreAIinputcomparisonDNA',K.MOLECULAR,state=x.state);target=g.product('label_input','SourceDNAallocatedtolabel/capture',K.MOLECULAR,state=x.state)
    g.react('preai_split','SourceparallelpreAI/input-labelling allocation; physicalstock/replicatemappingunassembled',S.MAGIC,((x,R.TEMPLATE),),(preai,target),reason='Sourcecomparisons and2biologicalreplicatesknown; notproof ofa singlecommon-tubephysicalsplit oramounts.')
    target=op(g,'ai','SourceAI suspension100mMMESpH6,37C24h850rpm',S.CHEMICAL_CONVERSION,target,pop('cyclized5fC-AIadduct-bearingDNA andunlabelled/backgroundmolecules'),'ActualAI5-(2-azidoethyl)-1,3-indandione molecularcontributor; templateadductnotDNA-T',K.MOLECULAR,R.STRUCTURAL)
    target=cleanup(g,'ai_cleanup','SourcegenomicDNAQIAquickPCRpurification',target,target.state)
    ai_input=g.product('ai_input','SourceAIinputcomparison; exactsamplingpointrelativeclickunreviewed',K.MOLECULAR,state=pop('AI-inputsourceDNA; exactbiotinconjugationstateunassigned'))
    capture_input=g.product('click_input','SourceAI-labeledDNAforbiotinconjugation',K.MOLECULAR,state=target.state)
    cond=g.input('ai_input_allocation','SourceAIinputversuspulldownpreparations; exactsamplingtimingunreviewed',K.CONDITION)
    g.react('ai_control','SourceAIinputcomparisonallocation',S.MAGIC,((target,R.TEMPLATE),(cond,R.CONDITION)),(ai_input,capture_input),reason='SourceAIcontrolidentityknown; precisephysicalclicksamplingtimingunassembled, no same-stateassertion.')
    x=op(g,'click','SourceDBCO-S-S-PEG3-biotinA112-10,mainprints400mM37C2h; unitnotnormalized',S.CHEMICAL_CONVERSION,capture_input,pop('cyclized5fC-AI-clickedS-SbiotinDNA plusunreactedspecies/reagents'),'ActualDBCO-S-S-PEG3-biotin molecularcontributor; main400mM finalversionapplicabilityunreviewed',K.MOLECULAR,R.STRUCTURAL)
    x=cleanup(g,'click_cleanup','SourceQIAquickPCRpurificationafterclick',x,x.state)
    beads=g.input('beads','SourceMyOneStreptavidinC1',K.SELECTION)
    bound=g.product('bound','SourcecapturedDNAduplex/strandcomplexes',K.MOLECULAR,state=x.state);other=g.product('unbound','Companionunboundcapturematerial',K.MOLECULAR,state=pop('unboundDNA/reagents; exactdisposalunreviewed'))
    g.react('capture','Sourcebiotin-DNAcaptureB&WpH7.5plus0.1%Tween20',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Noquantitativecapture/disposalinferred.'))
    x = cleanup(g, 'capture_wash', 'Wash captured DNA five times with binding-and-wash buffer '
                'containing 0.1% Tween-20', bound, bound.state)
    x = cleanup(g, 'capture_ssc_wash', 'Wash captured DNA with 50 μL of 1× SSC at pH 7.0',
                x, x.state)
    naoh = g.input('alkali_stock', 'Fresh 0.15 M NaOH at room temperature for ten minutes',
                   K.CONDITION)
    tagged_state = pop('bead-associated biotin-tagged 5fC-AI DNA strand class; exact ends unresolved')
    tagged = g.product('alkali_tagged', 'Bead-bound tagged DNA after denaturation',
                       K.MOLECULAR, state=tagged_state)
    opposite = g.product('alkali_opposite', 'Dissociated DNA and soluble companions',
                         K.MOLECULAR, state=pop('dissociated opposite strands and other soluble material'))
    g.react('alkali', 'Alkaline-denature the captured DNA on the beads', S.STRAND_SEPARATION,
            ((x, R.TEMPLATE), (naoh, R.CONDITION)), (tagged, opposite))
    capture_source = "Xia et al., associated manuscript Methods, AI-mediated enrichment of 5fC-containing DNA"
    wash_scope = []
    x = tagged
    for key, label, buffer, companions in (
        ('strand_wash', 'Wash away dissociated strands in NaOH',
         '0.1 M sodium hydroxide', ((opposite, R.TEMPLATE),)),
        ('strand_binding_buffer_wash', 'Wash the tagged strands with binding-and-wash buffer',
         '1× binding-and-wash buffer', ()),
        ('strand_te_wash', 'Wash the tagged strands with TE before DTT release',
         '1× TE buffer', ()),
    ):
        wash = g.input(key + '_condition', buffer, K.CONDITION, source=capture_source)
        retained = g.product(key, 'Retained bead-bound tagged DNA',
                             K.MOLECULAR, state=tagged_state)
        waste = g.product(key + '_waste', 'Removed wash fraction', K.WASTE)
        g.react(key + '_step', label, S.CLEANUP,
                ((x, R.TEMPLATE), *companions, (wash, R.CONDITION)),
                (retained, waste), source=capture_source)
        g.discard(waste, 'Removed during washing. Exact carryover remains open.')
        wash_scope.extend((key + '_condition', key + '_step'))
        x = retained
    g.declare_reviewed_scope(wash_scope, capture_source)
    released_dna = ('released DNA', (role('genomic ssDNA bearing the 5fC-AI-SH adduct'),))
    bead_material = ('bead-associated material',
                     (role('streptavidin beads with biotin-side linker fragments and possible unreleased DNA'),))
    background = ('other material', (role('reagents and possible carryover'),))
    x=op(g,'dtt','Reduce the linker disulfide without removing the 5fC-AI adduct',
         S.CHEMICAL_CONVERSION,x,mixture(released_dna, bead_material, background),
         'Source DTT, 50 mM at 37°C for 2 h',K.MOLECULAR,R.STRUCTURAL)
    condition=g.input('release_condition','Source supernatant collection after DTT',K.CONDITION)
    released=g.product('released','Collected supernatant enriched for 5fC-AI-SH DNA',
                       K.MOLECULAR,state=mixture(released_dna, background))
    residual=g.product('bead_residual','Residual bead fraction after collection',
                       K.MOLECULAR,state=mixture(bead_material))
    g.react('collect','SourcephysicallycollectDTTsupernatant',S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(released,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Sourceultimatebeaddisposalunassigned.'))
    output=cleanup(g,'desalt','SourceMicroBioSpinP6removesDTTfromcollectedsupernatant',released,released.state)
    for branch,current in (('preai',preai),('ai',ai_input),('output',output)):
        current, tail = telp_tail(g, branch, current)
        finish_source = 'Published fC-CET library preparation Methods, PMC4626315 lines 127–131'
        stock=g.input('telp_supplies_'+branch,'Remaining source TELP/MightyAmp adaptation supplies; stock packaging and internal order unassigned',K.MOLECULAR)
        mighty=g.product('mighty_'+branch,'ActualcopresentMightyAmp primer-extensioncatalyst',K.CATALYST);oligos=g.product('telp_oligos_'+branch,'ActualsourceTELP primer/adaptor functionalinventory; exactwholebodies/species unreviewed',K.OLIGO);other=g.product('telp_other_'+branch,'OtheractualsourceTELP supplies includingextensionnucleotidefunctions; identities/doses unassembled',K.MOLECULAR)
        g.react('telp_components_'+branch,'ActualTELPsupplycomponents, notnew independentdoses orpremixclaim',S.GENERIC,((stock,R.TEMPLATE),),(mighty,oligos,other),changes_molecule=False)
        extended_state = deepcopy(current.state)
        extended_state.strand(
            'MightyAmp product', [role('DNA copy with regional adapter contribution')],
            label='Source-reported extension product; register and topology unassigned',
        )
        installed=g.product('telp_'+branch+'_product','Sourceadaptor-installed/copy-containingpreparation; occupiedstrands/ligatedjunctions/internalorderunassembled',K.MOLECULAR,state=extended_state)
        g.react('telp_'+branch,'SourceTELPcontinuationwithoneMightyAmpon-beadextensionbeforePCR; internalgeometryunassembled',S.MAGIC,((current,R.TEMPLATE),(mighty,R.CATALYST),(oligos,R.STRUCTURAL),(other,R.STRUCTURAL)),(installed,),reason='The source specifies one on-bead MightyAmp extension before indexed PCR. The relative order of this extension and ligation, exact primer bodies and bead/recovery operations are not assigned.');current=installed
        f=g.input('forward_'+branch,'SourceNEBindexedPCRprimer,wholepolymer/memberunreviewed',K.OLIGO);r=g.input('reverse_'+branch,'SourceNEBpairedPCRprimer,wholepolymerunreviewed',K.OLIGO)
        mix=g.input('pcr_mix_'+branch,'ActualsourceNEBNext2xPCRMasterMix',K.MOLECULAR)
        cat=g.product('enzyme_'+branch,'CopresentactualNEBNextmixpolymerase',K.CATALYST);nt=g.product('nt_'+branch,'CopresentactualNEBNextmixnucleotidecomponent',K.MOLECULAR);buf=g.product('pcr_buffer_'+branch,'CopresentactualNEBNextmixbuffer',K.CONDITION)
        g.react('pcr_components_'+branch,'OneactualsourcePCRmixcomponents, noextrafreshstockadditions',S.GENERIC,((mix,R.TEMPLATE),),(cat,nt,buf),changes_molecule=False)
        region = Scene.duplex([
            Segment('Copied genomic interval', 'N' * 12, placeholder=True),
            tail,
            Segment('Open distal tail and library region', 'N' * 8, placeholder=True),
        ], label='INFERRED — selected PCR duplex with the TELP tail interval')
        region.note('top', 'The published data processing trims 3′ poly(C) from '
                           'sequencing reads. The exact length of the tail, end junction, '
                           'and original molecules remaining in this preparation are open.')
        lib=g.product('amp_'+branch, 'Amplified regional library and possible original templates',
                      K.MOLECULAR, state=region, inferred=True)
        g.react('pcr_'+branch,'SourceNEBNextindexedPCRafterTELPadaptation',S.PCR,((current,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),(nt,R.NUCLEOTIDES),(buf,R.CONDITION)),(lib,),geometry=PCRGeometry.unavailable(current.state,reason='The actual incoming preparation has undergone TELP adapter installation and the study-specific MightyAmp extension. The linked TELP protocol alone cannot assign this modified precursor’s occupied primer contacts or which end is created on a first PCR daughter.'))
        g.declare_reviewed_scope(
            tuple(prefix + branch for prefix in (
                'telp_supplies_', 'telp_components_', 'telp_', 'forward_', 'reverse_',
                'pcr_mix_', 'pcr_components_', 'pcr_')),
            finish_source + '; reagent classes and declared adapters only. Historical orders remain open.')
        qa = g.product('bioanalyzer_'+branch, 'Agilent 2100 Bioanalyzer aliquot',
                       K.QC, state=lib.state, source=finish_source)
        retained = g.product('checked_'+branch, 'Library stock outside the analytical allocation',
                             K.LIBRARY, state=lib.state)
        g.react('qa_'+branch, 'Separate the Bioanalyzer aliquot from retained library stock',
                S.SPLIT, ((lib, R.TEMPLATE),), (qa, retained),
                changes_molecule=False, source=finish_source)
        analyzer = g.input('bioanalyzer_instrument_'+branch, 'Agilent 2100 Bioanalyzer',
                           K.CONDITION, source=finish_source)
        analyzed = g.product('bioanalyzer_measured_'+branch, 'Assayed library QC aliquot',
                             K.QC, state=qa.state)
        assay = 'measure_library_'+branch
        g.react(assay, 'Assess the library aliquot on the Bioanalyzer', S.GENERIC,
                ((qa,R.TEMPLATE),(analyzer,R.CONDITION)), (analyzed,),
                changes_molecule=False, source=finish_source)
        g.mark_terminal(Terminal(analyzed.id, Disposition.QC, 'Analytical material outside sequencing.'))
        sequencer = g.input('hiseq_'+branch, 'Illumina HiSeq 2500',
                            K.CONDITION, source=finish_source)
        loaded = g.product('library_'+branch, 'Library at HiSeq 2500 submission',
                           K.LIBRARY, state=retained.state, source=finish_source)
        g.react('load_'+branch, 'Submit the checked library to HiSeq 2500',
                S.GENERIC, ((retained, R.TEMPLATE), (sequencer, R.CONDITION)), (loaded,),
                changes_molecule=False, source=finish_source)
        g.declare_reviewed_scope(('qa_'+branch, analyzer.id, assay, sequencer.id,
                                  'load_'+branch, loaded.id), finish_source)
        sample, run = WT1_RUNS[branch]
        g.sequence(loaded, SequencingPlan(acquired_roles=('Read 1',), read_uses={'Read 1': 'include'},
            limitation=f'Wild-type-designated mESC replicate 1 links {sample} to {run}, '
                       'single-end on HiSeq 2500 with 151 mean deposited bases per spot. '
            'The published data processing trims 3′ poly(C) before alignment. '
                       'Instrument cycle allocation and occupied primer geometry remain open.'))
    g.declare_reviewed_scope(('dna','extract_pk','extract_sds','extract','organic_condition','organic_step','extract_precipitate_condition','extract_precipitate_step','fragment_stock','fragment','preai_split','ai_stock','ai_conditions','ai','ai_cleanup_condition','ai_cleanup_step','ai_input_allocation','ai_control','click_stock','click_conditions','click','click_cleanup_condition','click_cleanup_step','beads','capture','capture_wash_condition','capture_wash_step','capture_ssc_wash_condition','capture_ssc_wash_step','alkali_stock','alkali','dtt_stock','dtt_conditions','dtt','release_condition','collect','desalt_condition','desalt_step'),SOURCE+'; literal selectedextraction/adduct/capture/release targets only. TELP/fullsourceobligation notcovered.')
    g.add_source_item(SourceItem('telp_original', 'Peng et al. TELP tail and anchor footprint',
                                 TELP_SOURCE))
    g.cover_source_item(SourceCoverage('telp_original', 'modelled', 'telp_tail_output'))
    g.add_source_item(SourceItem(
        'unresolved_telp_assembly', 'Study-specific TELP finishing order and historical primer geometry',
        'The cited TELP method establishes a compatible tail and anchor footprint. The defining '
        'fC-CET Methods name one on-bead MightyAmp extension before indexed NEBNext PCR. '
        'The relative placement of ligation, occupied primers, actual adapter and index orders, '
        'and instrument cycles remain open.'))
    return g

def selftest():
    from checks import Check
    c=Check();x=CyclizedDNA('ACGT',frozenset({1}));r=x.advance('ai').advance('biotin').advance('released');g=protocol_graph()
    c('DTTreleasepreservesAIadductandlinkerremnant','5fC-AI-linkerremnant' in r.modifications[1],True)
    c('PhysicalmodifiedtemplateisnotconvertedtoT',r.reference,'ACGT')
    c('SelectedfirstcopyopposesadductwithA',r.selected_first_copy(),'ACAT')
    c('Sourcecomparisonsremainseparateacquisitions',set(g.sequencing),{'library_preai','library_ai','library_output'})
    c('Physicalcollectionfollowssulfidereduction',g.steps['collect'].inputs[0].material,'dtt_product')
    c('NaOHdoesnotitselfdiscardorcleavebiotin',g.steps['alkali'].outputs,('alkali_tagged', 'alkali_opposite'))
    c('SourceAI is physicalmolecularcontributor',g.materials['ai_stock'].kind,K.MOLECULAR)
    c('PCR consumes sameactualmixnucleotides',g.steps['pcr_output'].inputs[4].material,'nt_output')
    c('ActualBioanalyzer analyticalfractionretained',g.terminals['bioanalyzer_measured_output'].disposition,Disposition.QC)
    c('The retained library enters HiSeq submission after the analytical split',
      g._consumers['checked_output'], ['load_output'])
    c('The selected TELP anchor interval survives through the library submission',
      g.materials['library_output'].state.strands['top'].segs[1],
      g.materials['telp_tailed_output'].state.strands['s0'].segs[1])
    c('The enriched output and the two inputs use separate matched archive runs',
      tuple((run in g.sequencing['library_' + branch].limitation)
            for branch, (sample, run) in WT1_RUNS.items()), (True, True, True))
    c('Geometrylimitsremainexplicit',bool(g.publication_problems()))
    c('Privatepreviewhasnofinishedmarker','data-protocol-complete=' not in render_page())
    c.report()
