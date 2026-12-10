"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, revcomp, MolecularState, Workflow, workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role

PAGE_FILE = 'term-seq.html'

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    if state is None:
        state = x.state
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    if kind==S.PCR:
        kwargs['geometry']=PCRGeometry.unavailable(
            x.state,
            reason='The selected native single-stranded cDNA carries the RT-primer-derived 5′ end and the '
                   'second ligated adapter at 3′. Table S9 remains inaccessible, so exact PCR footprints are unassigned.')
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)]
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PROXIMITY_LIGATION,S.REVERSE_TRANSCRIPTION,S.PCR} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    if kind==S.REVERSE_TRANSCRIPTION:
        primer=g.input(key+'_primer','SourceRTprimer;exacthistoricalgeometryunassembled',K.OLIGO,state=scene(key+'_primer','[source RT primer]'));inputs.append((primer,R.STRUCTURAL))
    if kind==S.LIGATION:
        adapter_state = scene('Stage-specific adapter stock', '[Table S9 oligo and ends unassigned]')
        adapter = g.input(key+'_adapter', 'Source adapter for this substrate; Table S9 order remains open',
                          K.ADAPTER, state=adapter_state)
        inputs.append((adapter,R.STRUCTURAL))
        kwargs['geometry'] = AdapterLigationGeometry.unavailable(
            'The selected template has the source-reported 3′ ligation role. The stage-specific '
            'adapter ends and occupied junction remain unresolved.', x.state, adapter.state)
    if kind==S.PCR:
        for arm in ('f','r'):
            primer=g.input(key+'_primer_'+arm,'Source PCR primer family; exact oligo/endpoint unassembled',K.OLIGO,state=scene(key+'_primer_'+arm,'[source primer body/index geometry unassembled]'));inputs.append((primer,R.STRUCTURAL))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC,state=x.state)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR,state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='Published Science352aad9822 first-party finalPDF, originaltitle/DOI/datechecked, Methods1531–1668; associatedAMPMC5756622 Methods124–146 selectedcomparisononly. TableS9 originalgated.'
@dataclass(frozen=True)
class TaggedEnd:
    rna:str
    adapter:str
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or not self.adapter or set(self.adapter)-set('ACGT'):raise ValueError('ExplicitRNAandDNAadapterrequired')
    def selected_first_copy(self,primer):
        # Caller supplies actual primer; only selected RNA extension upstream of adapter binding.
        if not primer or set(primer)-set('ACGT') or not primer.endswith(revcomp(self.adapter)):raise ValueError('ExplicitprimerfullycomplementarytoselectedDNAadapterregisterrequired')
        return primer+revcomp(self.rna.replace('U','T'))
    def selected_rna_fragment(self,start):
        if type(start)is not int or not 0<=start<len(self.rna):raise ValueError('Explicitretained3endfragmentrequired')
        return (self.rna[:start],TaggedEnd(self.rna[start:],self.adapter))
def allocate(g,key,x,label):
    used=g.product(key+'_used','Sourceallocatedfraction',K.MOLECULAR,state=x.state);rest=g.product(key+'_remainder','Sourceunallocatedremainder;fateunassigned',K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No source storage/discardinstructionassumed.'));return used

def native_rna_scene(*, adapted=False, fragmented=False):
    sc = Scene()
    parts = [role('3′ terminal RNA fragment' if fragmented else 'RNA from B. subtilis str. 168')]
    if adapted:
        parts.append(role('first DNA adapter'))
    sc.strand('RNA', parts, label='Selected RNA strand')
    if adapted:
        sc.junction('RNA', parts[0].name, parts[1].name, 'Original RNA 3′ end')
    return sc


def native_cdna_scene(*, adapter_ligated=False, amplified=False) -> Scene:
    """Track a successful B. subtilis library molecule with unassigned bases."""
    sc = Scene()
    parts = [
        role("RT primer-derived DNA", inferred=True),
        role("RNA-derived cDNA; insert bases variable", inferred=True),
    ]
    if adapter_ligated:
        parts.append(role("distinct second DNA adapter", inferred=True))
    if amplified:
        duplex = [Segment(part.name, 'N' * 8, placeholder=True, inferred=True) for part in parts]
        sc = Scene.duplex(duplex, label='INFERRED selected amplified duplex')
    else:
        sc.strand("cdna", parts, label="selected single-stranded cDNA")
    if adapter_ligated and not amplified:
        sc.junction("cdna", parts[1].name, parts[2].name, "cDNA 3′ adapter ligation")
    sc.strand("other", [
        role("co-carried unextended, unligated or fragmented material; fractions unassigned")
    ], label="other material may remain")
    return sc


def graph_for_kit(kit='Ribo-ZeroMRZB12424'):
    if kit not in {'Ribo-ZeroMRZB12424','MICROBExpressAM1905'}:raise ValueError('Actualsourcekitbranchrequired')
    g=ProtocolGraph('Term-seq — final2016mainMethods/'+kit,authority=SOURCE,representation='published_instance')
    x=g.input('bacterial_pellet','Selected frozen Bacillus subtilis 168 laboratory pellet',K.MOLECULAR,primary=True)
    x=op(g,'extract',x,'SourceFastprep/FastRNAPROblueRNAextraction',reagent='Source116025050kit;historicalinternalsunreviewed')
    x=qc_split(g,'rna_qc',x,'SourceQubitRNA/Tapestationanalyticalaliquots')
    x=op(g,'dnase',x,'SourceTURBODNasetreatment',S.DIGESTION,reagent='TURBODNaseAM2238',catalyst=True,product='RNAplusdigestedDNAandenzymaticremnantsuntilactualcleanup',
         state=native_rna_scene())
    x=op(g,'first_ligation',x,'SourceRNA3endDNAadapterligation23C2.5h',S.LIGATION,reagent='SourceT4RNL1/ATP/DMSO/PEG8000;TableS9DNAadapterunreviewed',product='RNA-DNAadapterclassesplusunligatedRNA/freeDNAadapter/digestedDNA/reagentsuntilSPRI',
         state=native_rna_scene(adapted=True))
    x=clean(g,'first_spri',x,'Source2.2xSPRI,70%EtOH,elute5–10ul')
    x=op(g,'fragment',x,'SourceAmbionRNAfragmentation72C1.5min',S.FRAGMENTATION,reagent='Sourcefragmentationbuffer',product='Adapter-retaining3terminalRNAfragmentsplusotherRNAfragmentsandDNAadapter/remnants;fragmentationdoesnotdiscardunadaptedfragments',
         state=native_rna_scene(adapted=True, fragmented=True))
    x=clean(g,'fragment_spri',x,'Source2.2xSPRIelute28ul')
    x=op(g,'ribodeplete',x,'Source'+kit+'rRNAdepletion',reagent='Historicalsourcekitinternals/separationfatesunassembled',product='SourceprocessedrRNA-depletedpreparationandunresolvedcompanionfractions;nomechanism/perfectdepletionorremnantdiscardinferred',
         state=x.state)
    x=op(g,'rt',x,'SourceadapterprimedAffinityScriptRT42C45min',S.REVERSE_TRANSCRIPTION,reagent='SourceAffinityScript600559;TableS9primerunreviewed',product='cDNAplusoriginalRNA/DNAadaptertemplates,unextendedprimerandkitremnantsbeforeRNaseH')
    heat_stopped = g.product(
        'rt_heat_stopped', 'Heat-terminated RT mixture with cDNA and RNA template', K.MOLECULAR
    )
    g.react('rt_heat_stop', 'Terminate reverse transcription at 75 °C for 15 min',
            S.GENERIC, ((x, R.TEMPLATE),), (heat_stopped,), changes_molecule=False)
    x = heat_stopped
    x=op(g,'rnase_h',x,'SourceRNaseH37C30min',S.DIGESTION,reagent='SourceRNaseHM0297',catalyst=True,product='cDNAplusRNAhydrolysisproducts,DNAadaptertemplates/freeprimersandkitremnantsuntilSPRI')
    x=clean(g,'cdna_spri',x,'INFERRED selected strand — recover cDNA in 5.5 µL after 2.2× SPRI',
            state=native_cdna_scene(adapter_ligated=False))
    x=allocate(g,'cdna_allocate',x,'Source5ulof5.5ulcDNAintosecondligation')
    x=op(g,'second_ligation',x,'INFERRED selected strand — ligate the distinct second adapter to cDNA 3′ end',S.LIGATION,reagent='Source T4 RNL1, 23 °C for 4–8 h; distinct Table S9 cDNA adapter unreviewed',product='Double-adaptercDNAclassesplusoriginalDNA/freeadapters/ligationremnants',
         state=native_cdna_scene(adapter_ligated=True))
    x=clean(g,'second_spri',x,'Source1.8xSPRIelute23ul',state=x.state)
    x=allocate(g,'pcr_allocate',x,'Source22ulof23ulligatedcDNAforPCR')
    x=op(g,'pcr',x,'SourceKAPAHiFiKK2601PCR16–18cycles',S.PCR,reagent='SourceKAPAready-mix/actualTableS9primerfamiliesunreviewed',product='SourcePCRcopiesplusoriginalcDNA/DNAadapter/unextendedprimersandreagents',
         state=native_cdna_scene(adapter_ligated=True, amplified=True))
    x=clean(g,'final_spri',x,'Source0.9xSPRI')
    x=qc_split(g,'library_qc',x,'SourceQubitdsDNA/Tapestationanalyticalaliquots')
    lib=g.product('library','Selected Term-seq DNA library',K.LIBRARY,state=x.state);g.react('identity','Sourcefinalphysicallibraryidentity',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib, SequencingPlan(limitation=(
        'The published Methods list MiSeq, HiSeq 1500 and NextSeq 500 across three library '
        'methods. Table S10 has not been reviewed for the selected Term-seq sample. '
        'The primer contacts, index acquisition and cycle lengths remain unresolved.'
    )))
    g.add_source_item(SourceItem(
        'pending', 'Table S9 oligos and named historical kit originals',
        'The supplement route is gated. Historical kit mechanisms and geometry are unreviewed.'
    ))
    g.add_source_item(SourceItem(
        'run_assignment', 'Table S10 library and acquisition inventory',
        'The published Deep-sequencing Methods cite the table. The original remains unread.'
    ))
    g.declare_reviewed_scope(
        ('dnase', 'dnase_reagent', 'first_ligation', 'first_ligation_reagent',
         'first_spri', 'first_spri_condition', 'fragment', 'fragment_reagent',
         'fragment_spri', 'fragment_spri_condition', 'rt', 'rt_reagent', 'rt_heat_stop',
         'rnase_h', 'rnase_h_reagent', 'cdna_spri', 'cdna_spri_condition', 'cdna_allocate',
         'second_ligation', 'second_ligation_reagent', 'second_spri', 'second_spri_condition',
         'pcr_allocate', 'pcr', 'pcr_reagent', 'final_spri', 'final_spri_condition',
         'library_qc', 'identity', 'library'),
        'Published Dar et al., Term-seq library preparation and Deep-sequencing, read mapping, '
        'and counting. Operation and material roles only. Exact oligo provenance remains open.',
    )
    return g

def protocol_graph():return graph_for_kit()


def render_page():
    from chemdraw import workflow_from_protocol_graph
    from page import head
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['dnase_product']
    workflow = Workflow(MolecularState('Selected laboratory B. subtilis RNA',
                                      tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('first_ligation_product', 'Tag the original RNA 3′ end',
         'The first DNA adapter marks the position of the RNA end before fragmentation.'),
        ('fragment_product', 'Retain the tagged terminal fragment',
         'The fragment carrying the original 3′ junction preserves the end to be mapped.'),
        ('cdna_spri_kept', 'Copy the tagged fragment into cDNA',
         'The RT primer uses the first adapter; the library route retains cDNA after RNA hydrolysis.'),
        ('second_ligation_product', 'Tag the cDNA 3′ end with a different adapter',
         'The retained cDNA now has two adapter-derived regions.'),
        ('library', 'Recover amplified library DNA',
         'The representative duplex preserves the terminal RNA-derived interval. '
         'Its drawn spans are schematic.'),
    ):
        state = graph.materials[key]
        workflow.react(title, state.state.rows(), name=title, note=caption)

    return '\n'.join((
        head('Term-seq'), '<main class="wrap"><h1>Term-seq</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The first aligned nucleotide of a trimmed Term-seq read marks the original '
        'RNA 3′ end. This schematic represents the laboratory <i>B. subtilis</i> str. 168 '
        'library. The exact oligo orders and sample-specific acquisition remain open.</p>',
        read_spec_table((read_spec('Sequencing output', None,
                                   'Original RNA 3′ endpoint at the first mapped nucleotide', 'include'),),
                        graph.sequencing['library'].limitation),
        '<h2>From the RNA end to the library</h2>', workflow_panel(workflow),
        '<details><summary>RNA preparation, recovery and library handling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=TaggedEnd('ACGUACGU','GACT');lost,b=a.selected_rna_fragment(3)
    c('FragmentationconservesRNAand3endDNAadapter',(lost+b.rna,b.adapter),(a.rna,a.adapter))
    c('FirstcDNAextendsprimerwithoutcopyingDNAadaptertwice',b.selected_first_copy('AGTC'),'AGTCACGTA')
    g=protocol_graph();h=graph_for_kit('MICROBExpressAM1905')
    c('RNaseHactsafterRTandbeforeactualSPRI',(g.steps['rt_heat_stop'].inputs[0].material,g.steps['rnase_h'].inputs[0].material,g.steps['cdna_spri'].inputs[0].material),('rt_product','rt_heat_stopped','rnase_h_product'))
    c('LibraryPCRusesallocatedpreparation',g.steps['pcr'].inputs[0].material,'pcr_allocate_used')
    c('Unreviewedkitdoesnotinventaffinitydiscard',h.steps['ribodeplete'].kind,S.MAGIC)
    c('UnusedcDNAfateremainsunresolved',g.terminals['cdna_allocate_remainder'].disposition,Disposition.UNRESOLVED)
    c('Selected endpoint carries the same inferred duplex recovered from PCR',
      g.materials['library'].state is g.materials['pcr_product'].state, True)
    c('Knownoperationsdonotpromoteincompletelibrary',bool(g.publication_problems()),True)
    src=Source(sources_root()/'term-seq__10.1126+science.aad9822'/'source_pdf_9a78b21ecf9cf7bedd9a.pdf.txt','get_sources --slugs term-seq__10.1126+science.aad9822')
    if have(c,src,label='publishedfinalMethods'):
        t=src.path.read_text();c('PublishedfinaldefinesdistinctRNAandcDNAadapterligations','cDNA-specific ligation adapter' in t and '3′ end–specific ligation' in t,True)
    c.report()
if __name__=='__main__':selftest()
