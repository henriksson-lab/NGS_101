"""DASH selected duplex break and source-owned downstream RNA-seq library processing."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Row, Scene, Segment, Workflow, complement_segments
from protocol_graph import (DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, SourceItem, SequencingPlan, Terminal, Disposition)
from pcr import PCRGeometry
from protocol_handoff import declare_input_origin
SOURCE='Gu et al.2016 DOI10.1186/s13059-016-0904-5; published PMC4778327 Fig1, Methods191–211; published Additionalfile1 guide table'
GUIDE='ATTTTCAGTGTATTGCTTTG'
TREATED_ARCHIVE = DepositedReadLayout('SRR3147476', (('Read 1', 100), ('Read 2', 100)),
                                       'https://www.ncbi.nlm.nih.gov/sra/SRR3147476')
CONTROL_ARCHIVE = DepositedReadLayout('SRR3147477', (('Read 1', 134), ('Read 2', 134)),
                                       'https://www.ncbi.nlm.nih.gov/sra/SRR3147477')

@dataclass(frozen=True)
class Fragment:
    dna: str
    outer_sites: frozenset[str]
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or not isinstance(self.outer_sites,frozenset) or self.outer_sites-{'left','right'}:raise ValueError('explicit DNA and immutable declared outer-adapter sites required')
    @property
    def paired_adapter_eligible(self):return self.outer_sites==frozenset({'left','right'})

@dataclass(frozen=True)
class SelectedCas9Break:
    fragment: Fragment
    recognition20: str
    pam_start: int
    def __post_init__(self):
        if len(self.recognition20)!=20 or set(self.recognition20)-set('ACGT'):raise ValueError('explicit20base source recognition domain required')
        if type(self.pam_start) is not int or not 20<=self.pam_start<=len(self.fragment.dna)-3:raise ValueError('in-range PAM following complete recognition domain required')
        if self.fragment.dna[self.pam_start-20:self.pam_start]!=self.recognition20 or self.fragment.dna[self.pam_start+1:self.pam_start+3]!='GG':raise ValueError('this selected exact-match NGG path does not represent mismatched/non-NGG cleavage')
    @property
    def cut_position(self):return self.pam_start-3
    def products(self):
        i=self.cut_position;f=self.fragment
        return Fragment(f.dna[:i],f.outer_sites&{'left'}),Fragment(f.dna[i:],f.outer_sites&{'right'})

@dataclass(frozen=True)
class LibraryPopulation:
    forms: tuple[str, ...]

    def rows(self):
        rows = []
        for form in self.forms:
            if rows:
                rows.append(Row())
            form_kind = form.removeprefix('Possible retained class: ')
            indexed = form_kind == INDEXED_FORM
            left = Segment('Indexed outer arm' if indexed else 'Original outer adapter',
                           'N' * 5, placeholder=True)
            right = Segment('Opposite indexed outer arm' if indexed else 'Opposite original outer adapter',
                            'N' * 5, placeholder=True)
            body = Segment('cDNA duplex body', 'N' * 12, placeholder=True,
                           note='Schematic widths. Native adapter strands and cut termini are unassigned.')
            parts = (body,)
            if form_kind != CUT_FORMS[1]:
                parts = (left, *parts)
            if form_kind != CUT_FORMS[0]:
                parts = (*parts, right)
            scene = Scene()
            scene.strand('top', parts, label=form)
            scene.anneal('bottom', complement_segments((body,)), to='top',
                         pair=(body.name + "'", body.name))
            rows.extend(scene.rows())
        return rows


TAGGED_FORM = 'Original duplex with partial adapters on both sides'
CUT_FORMS = ('Cut duplex retaining one original outer adapter (left fragment)',
             'Cut duplex retaining one original outer adapter (right fragment)')
INDEXED_FORM = 'Successful dual-index PCR product class; complete ends unresolved'



def kapa_reamp_contacts():
    """Reference contacts on opposite strands of a two-ended indexed molecule."""
    p5 = Segment("P5 regional contact window", "XXXXXXXX", placeholder=True)
    p7 = Segment("P7 regional contact window", "XXXXXXXX", placeholder=True)
    insert = Segment("Indexed library interior", "NNNNNNNNNNNN", placeholder=True)
    view = Scene.duplex((p5, insert, p7), label="INFERRED — retained two-ended library class")
    p7_primer, = complement_segments((p7,))
    view.anneal("P5 primer function", (p5,), to="bottom", pair=(p5.name, p5.name + "'"))
    view.anneal("P7 primer function", (p7_primer,), to="top", pair=(p7_primer.name, p7.name))
    return view

def protocol_graph():
    g=ProtocolGraph('DASH — published RNA-seq depletion branch',authority=SOURCE,representation='published_instance')
    dna=g.input('tagmented_cdna','Source HeLa NuGEN-amplified, Nextera-partial-adapter cDNA',K.MOLECULAR,
                primary=True,state=LibraryPopulation((TAGGED_FORM,)))
    cas9=g.input('cas9','Source recombinant SpCas9 protein before guide assembly',K.MOLECULAR)
    guides=g.input('guide_pool','Source54 mitochondrial-rRNA sgRNAs; full RNA-start/scaffold composition unassembled',K.OLIGO)
    buffer=g.input('rnp_buffer','Source Cas9 buffer; RNP assembly37°C10min',K.CONDITION)
    rnp=g.product('rnp','Source assembled Cas9/sgRNA RNP population',K.CATALYST)
    g.react('assemble_rnp','Source RNP assembly; no guide-pool stoichiometry inferred from one selected target',S.BINDING,((cas9,R.TEMPLATE),(guides,R.STRUCTURAL),(buffer,R.CONDITION)),(rnp,))
    digest=g.product('digest','Source37°C2h digestion mixture: cut and uncut DNA plus RNP; both cut fragments retained',K.MOLECULAR, state=LibraryPopulation((TAGGED_FORM, *CUT_FORMS)),chemical_state={'DNA_fate':'no physical discard at cleavage','adapter_relation':'each selected cut product retains one original outer site','other_products':'unassigned'})
    g.react('cut','Cas9 treatment of adapter-bearing library DNA; no total depletion/off-target prediction',S.DIGESTION,((dna,R.TEMPLATE),(rnp,R.CATALYST)),(digest,))
    pk=g.input('proteinase','Source ProteinaseK1µl,37°C15min',K.CATALYST)
    proteolyzed=g.product('proteolyzed','DNA and proteolysis products remain in reaction; no automatic protein-fragment disposal',K.MOLECULAR,state=digest.state)
    g.react('proteolyze','Source rRNA-library Cas9 workup branch',S.DEPROTEINIZATION,((digest,R.TEMPLATE),(pk,R.CATALYST)),(proteolyzed,))
    def clean(key,x,label,procedure,*,state=None):
        reagent=g.input(key+'_reagent',procedure,K.SELECTION)
        keep=g.product(key+'_kept',label,K.MOLECULAR,state=x.state if state is None else state)
        waste=g.product(key+'_waste','Physical '+key+' rejection fractions; exact molecular recovery unquantified',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(reagent,R.SELECTION)),(keep,waste));g.discard(waste,'Actual physical separation, without assuming complete species-specific removal');return keep
    extracted=clean('organic_extract',proteolyzed,'Recovered aqueous DNA mixture','Three phenol/chloroform/isoamyl extractions then one chloroform extraction')
    recovered=clean('ethanol_recovery',extracted,'Source precipitated/resuspended DNA','Source sodiumacetate/linearacrylamide/ethanol;4°C45min pellet and70%ethanol wash')
    f=g.input('index_forward','Source dual-index forward primer; exact historical polymer/index member unreviewed',K.OLIGO)
    r=g.input('index_reverse','Source dual-index reverse primer; exact historical polymer/index member unreviewed',K.OLIGO)
    kapa=g.input('kapa','Source KAPA library-amplification chemistry',K.CATALYST)
    index_cycles = g.input('index_cycles', '10–12 cycles of dual-index PCR', K.CONDITION,
                           chemical_state={'cycles': (10, 12)},
                           source='Published PMC4778327, Methods, High-throughput sequencing')
    g.declare_reviewed_scope((index_cycles.id,), 'Published PMC4778327, Methods, High-throughput sequencing')
    amplified = g.product('index_pcr_product', 'Indexed products and remaining input DNA',
                          K.MOLECULAR, state=LibraryPopulation((INDEXED_FORM, *recovered.state.forms)))
    g.react('index_pcr', 'Source dual-index amplification of surviving eligible DNA', S.PCR,
            ((recovered,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(kapa,R.CATALYST),(index_cycles,R.CONDITION)),
            (amplified,), geometry=PCRGeometry.unavailable(
                recovered.state, reason='The incoming pool includes a two-adapter class and cut '
                'fragments with only one original outer adapter. Actual adapter strand geometry '
                'and occupied dual-index primer sites are unresolved.'))
    selected = clean('size_selection', amplified, 'Source 360–540 bp DNA fraction',
                     'BluePippin 360–540 bp size selection',
                     state=LibraryPopulation(tuple('Possible retained class: ' + form
                                                   for form in amplified.state.forms)))
    purified=clean('dna_cleanup',selected,'Source Zymo-cleaned DNA','DNA Clean and Concentrator-5')
    reamp_mix = g.input('q_pcr_kapa', 'Fresh source KAPA Library Amplification Kit addition', K.CATALYST)
    reamp_forward = g.input('q_pcr_forward', 'Reamplification primer for the forward end; identity open', K.OLIGO)
    reamp_reverse = g.input('q_pcr_reverse', 'Reamplification primer for the reverse end; identity open', K.OLIGO)
    reamplified = g.product('q_pcr_product','DNA after qPCR-guided library amplification',
                            K.MOLECULAR,state=purified.state)
    g.react('q_pcr', 'Reamplify size-selected DNA under qPCR monitoring', S.PCR,
            ((purified,R.TEMPLATE),(reamp_forward,R.STRUCTURAL),(reamp_reverse,R.STRUCTURAL),
             (reamp_mix,R.CATALYST)),(reamplified,),
            geometry=PCRGeometry.unavailable(
                purified.state, reason='The size-selected input can contain indexed products and '
                'other retained DNA. Exact reamplification primer identities, contacts and '
                'individual product boundaries are unresolved.'))
    g.annotate(DetailView(
        'q_pcr', 'INFERRED — KAPA P5/P7 amplification-primer reference',
        'The KAPA KR0408 v5.14 guide places its included primer mix at P5 and P7 ends. '
        'The reference shows those contacts on the two-ended class retained through BluePippin '
        'and Zymo purification. The DASH paper does not identify a kit code or ordered primers, '
        'so the depicted windows have symbolic bases and lengths.',
        kapa_reamp_contacts(),
    ))
    other=g.input('other_libraries','Other source separately prepared, quantified libraries for sequencing pool',K.LIBRARY)
    pooled=g.product('pooled_library','Pooled source DASH/control libraries; mixing ratios and residual material unassigned',K.LIBRARY,
                     state=reamplified.state)
    g.react('pool', 'Pool reamplified libraries', S.POOL,
            ((reamplified, R.TEMPLATE), (other, R.TEMPLATE)), (pooled,))
    qc = g.product('pool_qc', 'Pooled DNA allocated to ddPCR quantification', K.QC)
    run_source = 'Published PMC4778327 High-throughput sequencing, line 211; HeLa library route'
    retained = g.product('retained_pool', 'Pooled library retained for sequencing', K.LIBRARY,
                         state=pooled.state)
    g.react('allocate_pool_qc', 'Allocate pooled library for ddPCR and sequencing', S.SPLIT,
            ((pooled, R.TEMPLATE),), (qc, retained), changes_molecule=False, source=run_source)
    assay = g.input('ddpcr_library_kit', 'Bio-Rad ddPCR Library Quantification Kit',
                   K.CONDITION, source=run_source)
    measured = g.product('ddpcr_concentration', 'Analytical estimate of library concentration',
                         K.CONDITION)
    spent = g.product('ddpcr_spent', 'Analyzed ddPCR material', K.QC)
    g.react('measure_pool_qc', 'Measure library concentration from the separate ddPCR aliquot',
            S.GENERIC, ((qc, R.TEMPLATE), (assay, R.CONDITION)), (spent, measured),
            changes_molecule=False, source=run_source)
    g.mark_terminal(Terminal(spent.id, Disposition.QC, 'Analytical ddPCR material.'))
    device = g.input('hiseq_4000', 'Illumina HiSeq 4000', K.CONDITION, source=run_source)
    loading = g.product('sequencing_pool', 'Pooled library submitted for paired acquisition',
                        K.LIBRARY, state=retained.state)
    g.react('submit_pool', 'Submit the quantified HeLa library pool to the HiSeq 4000',
            S.GENERIC, ((retained, R.TEMPLATE), (measured, R.CONDITION), (device, R.CONDITION)),
            (loading,), changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((assay.id, 'measure_pool_qc', device.id, 'submit_pool'), run_source)
    g.sequence(loading, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 135, 'Read 2': 135},
        deposited_reads=(TREATED_ARCHIVE,),
        limitation='HiSeq 4000 paired-end sequencing. Exact run-primer contacts and index acquisition remain unresolved.',
    ))
    g.declare_reviewed_scope(['tagmented_cdna','cas9','guide_pool','rnp_buffer','assemble_rnp','cut','proteinase','proteolyze','organic_extract_reagent','organic_extract','ethanol_recovery_reagent','ethanol_recovery','index_forward','index_reverse','kapa','index_pcr','size_selection_reagent','size_selection','dna_cleanup_reagent','dna_cleanup','q_pcr_kapa','q_pcr_forward','q_pcr_reverse','q_pcr','other_libraries','pool','pooled_library','allocate_pool_qc','pool_qc','sequencing_pool'],SOURCE)
    declare_input_origin(g,'tagmented_cdna',protocol='ovation-rna-seq-v2__10.1093+nar+gkr547',page='ovation-rna-seq-v2.html',
        stage='Ovation v2 amplified cDNA after a separately described Nextera partial-adapter preparation',
        source='Published PMC4778327, Preparation of cDNA from HeLa RNA and CSF samples, text191 (HeLa input).',
        limitation='The source explicitly names NuGEN Ovation v2 for amplification, then applies a Nextera preparation before DASH. The linked Ovation product alone is not the final DASH substrate. Historical kit revision, Nextera implementation, complete polymers and adapter ends remain unassembled; this reference imports no molecular state.')
    g.add_source_item(SourceItem('unreviewed_full_input_geometry','Exact NuGEN/Nextera input, full guide RNA transcription and historical index/primer/read geometry','Published Methods191/197/211 and directly cited originals'))
    return g

PAGE_FILE = 'dash.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    terminal = next(iter(graph.sequencing))
    plan = graph.sequencing[terminal]
    start = graph.materials['tagmented_cdna']
    retained = Workflow(MolecularState(
        'Partially adapted HeLa cDNA library', tuple(start.state.rows())), track_graph=False)
    for key, action, caption in (
        ('digest', 'Cut target cDNA molecules between their outer adapter regions',
         'Each cut fragment keeps one original outer adapter. The intact class still has both. '
         'Cleavage leaves both cut fragments in the mixture.'),
        ('index_pcr_product', 'Amplify the recovered two-ended DNA',
         'A molecule with both outer sites can become an indexed library product. '
         'The individual cut fragments have only one original site each.'),
        (terminal, 'Size-select, reamplify and pool the libraries',
         'The sequenced pool can contain the selected indexed class and carryover. '
         'The exact native adapter sequences and their occupancies remain open.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return "\n".join((
        head('DASH HeLa library after depletion'), '<main class="wrap"><h1>DASH HeLa library after depletion</h1>',
        '<p><a href="01_dash.html">Research notes</a></p>',
        '<p>DASH depletes targeted sequences from an already prepared cDNA library. '
        'The selected HeLa experiment targets mitochondrial ribosomal RNA-derived cDNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', plan.read_lengths['Read 1'], 'One end of a retained cDNA insert', 'include'),
            read_spec('Read 2', plan.read_lengths['Read 2'], 'Opposite end of the same cDNA insert', 'include'),
        ), 'Published paired-end setting on HiSeq 4000.'),
        '<p>The HiSeq 2500 archive stores two 100-base mates for the selected treated HeLa '
        'run and two 134-base mates for the untreated control. The publication describes paired '
        '135-base acquisition on HiSeq 4000. The analysis compares mapped cDNA across the libraries. '
        'The exact primer landing and index acquisition remain open.</p>',
        '<h2>From the partially adapted cDNA to the sequenced library pool</h2>',
        workflow_panel(retained),
        '<details><summary>Library cleanup, amplification and concentration measurements</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal, stop_steps={'ethanol_recovery'})),
        '</details>',
        '<details><summary>Matched HeLa stored read lengths</summary>',
        deposited_read_layouts(plan),
        f'<p>The <a href="{CONTROL_ARCHIVE.source_url}">untreated control {CONTROL_ARCHIVE.accession}</a> '
        'stores two fixed 134-base reads.</p></details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();dna='ACGA'+GUIDE+'AGG'+'TCGA';original=Fragment(dna,frozenset({'left','right'}));cut=SelectedCas9Break(original,GUIDE,24);a,b=cut.products()
    c('selected cut lies3bases before PAM',cut.cut_position,21)
    c('both physical DNA products preserve complete sequence',a.dna+b.dna,original.dna)
    c('cut cannot create two original outer sites on either product',(original.paired_adapter_eligible,a.paired_adapter_eligible,b.paired_adapter_eligible),(True,False,False))
    try:SelectedCas9Break(Fragment(dna[:25]+'AA'+dna[27:],original.outer_sites),GUIDE,24);bad=False
    except ValueError:bad=True
    c('nonNGG is outside selected exact-match source relation',bad,True)
    graph = protocol_graph()
    index_template = graph.steps['index_pcr'].geometry.template
    c('Index PCR carries the recovered cut and uncut classes',
      index_template is graph.materials['ethanol_recovery_kept'].state, True)
    q_template = graph.steps['q_pcr'].geometry.template
    c('Reamplification carries the size-selected library classes from cleanup',
      q_template is graph.materials['dna_cleanup_kept'].state, True)
    source=Source(sources_root()/'dash__10.1186+s13059-016-0904-5'/'s13059-016-0904-5_supp_13059_2016_904_MOESM1_ESM.pdf.txt','published guide table')
    if have(c,source,label='original recognition-domain transcription'):c('selected guide sequence printed in source',GUIDE in source.path.read_text(),True)
    c.report()
if __name__=='__main__':selftest()
