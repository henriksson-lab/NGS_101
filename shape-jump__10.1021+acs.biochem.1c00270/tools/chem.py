"""Protocol-owned source-qualified incomplete molecular graph."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from pcr import PCRGeometry
from protocol_graph import Terminal,Disposition

def clean(g,key,x,label):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered preparation; exact carryover unquantified',K.LIBRARY if x.kind is K.LIBRARY else K.MOLECULAR,state=x.state)
    rest=g.product(key+'_rest','Actual physically separated workup fractions; no perfect molecular partition inferred',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,rest));g.discard(rest,'Actual source workup separation.');return kept

def op(g,key,x,label,kind,*,reagent='source reagents; precise geometry unassembled',catalyst=False,product=None,reason='Source operation known; internal molecular geometry and remnant fates unassembled.',molecular_reagent=False,additional=(),changes_molecule=True,state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else (K.MOLECULAR if molecular_reagent else K.CONDITION))
    out=g.product(key+'_product',product or label+'; accompanying physical reaction remnants retained',K.MOLECULAR,
                  state=x.state if not changes_molecule else state)
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else (R.STRUCTURAL if molecular_reagent else R.CONDITION)))+tuple(additional),(out,),reason=reason,changes_molecule=changes_molecule);return out

def oligo_scene(name,sequence,*,mod5='',mod3='',placeholder=False):
    sc=Scene();sc.strand(name,[Segment(name,sequence,placeholder=placeholder)],mod5=mod5,mod3=mod3);return sc

def first_pcr_product(body):
    """Draw the adapter-tailed product class described for the first PCR."""
    scene = Scene.duplex([
        Segment('First Illumina primer-derived end', 'XXXX...XXXX', placeholder=True),
        body,
        Segment('Opposite Illumina primer-derived end', 'XXXX...XXXX', placeholder=True),
    ], label='Selected first-stage amplicon with primer-derived ends')
    scene.strand('other', [Segment('Other reaction species', '[templates and PCR companions]', placeholder=True)])
    return scene

SOURCE = ('Christy et al., Biochemistry 60, 1971–1982 (2021), DOI 10.1021/acs.biochem.1c00270. '
          'Published Methods: In Vitro RNA Transcript Synthesis and Folding, JuMP, '
          'and Sequencing and Data Analysis.')
P546_P5B_TRACT = 'GGGGAAACUU'
P546_ARCHIVE = 'https://www.ncbi.nlm.nih.gov/sra/SRR13290897'
P546_STORED_READS = (('144.35', '24.23'), ('148.92', '1.43'))
@dataclass(frozen=True)
class ProbedRNA:
    sequence:str
    crosslinks:tuple=()
    monoadducts:frozenset[int]=frozenset()
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU'):raise ValueError('explicit native RNA required')
        for pair in self.crosslinks:
            if not isinstance(pair,tuple) or len(pair)!=2 or any(type(i)is not int or not 0<=i<len(self.sequence) for i in pair) or pair[0]>=pair[1]:raise ValueError('crosslinks connect two distinct ordered RNA2OH sites')
        if any(type(i)is not int or not 0<=i<len(self.sequence) for i in self.monoadducts):raise ValueError('monoadduct positions outside RNA')
    def selected_copy(self,path):
        # Caller supplies a conditional template path; no exact crosslink->deletion
        # endpoints, enzyme specificity or non-templated additions are predicted.
        if not path or any(type(i)is not int or not 0<=i<len(self.sequence) for i in path) or any(a<=b for a,b in zip(path,path[1:])):raise ValueError('explicit unique3to5template-coordinate path required')
        return ''.join({'A':'T','C':'G','G':'C','U':'A'}[self.sequence[i]] for i in path)

def graph_for_control(control='tbia',target='rnase_p'):
    if control not in {'tbia','ia','none'} or target not in {'rnase_p','p546','mbox','vs','groupii'}:raise ValueError('source target/control branch required')
    g=ProtocolGraph('SHAPE-JuMP — '+target+'/'+control,authority=SOURCE,representation='published_instance')
    x=g.input('template','Source synthetic PCR-generated DNA with5prime/3prime structure cassettes; exact sequence depends on the cited cassette design',K.MOLECULAR,primary=True)
    ntp=g.input('transcription_ntp','Actual2.5mM each NTP molecular contribution',K.MOLECULAR)
    tx_buffer=g.input('transcription_buffer','Actual40mMTris8/25mMMgCl2/2.5mMspermidine/.01percentTriton/10mMDTT buffer contribution; stock packaging unassembled',K.CONDITION)
    x=op(g,'transcribe',x,'Source T7 in-vitro transcription37°C4h',S.TRANSCRIPTION,catalyst=True,reagent='Actual source T7RNApolymerase catalyst',additional=((ntp,R.STRUCTURAL),(tx_buffer,R.CONDITION)),product='RNA transcripts plus original DNA template and transcription reagents')
    x=op(g,'dnase',x,'Source TURBO DNase treatment after transcription',S.DIGESTION,catalyst=True,reagent='source TURBO DNase',product='RNA plus DNA digestion products/enzymes; no physical removal before cleanup')
    x=clean(g,'rna_cleanup',x,'Source RNACleanXP purification/exchange into0.5xTE')
    x=op(g,'refold',x,'Source95°C1min,ice5min,37°C30min in target-specific foldingbuffer',S.THERMAL_TREATMENT,reagent='source target-specific HEPES/NaCl orKCl/Mg conditions, no universal fold predicted')
    rna_window = (Segment('P546 P5b RNA tract, Fig. 6A', P546_P5B_TRACT)
                  if target == 'p546' else Segment('Selected target RNA interval', 'X' * 10, placeholder=True))
    rna_parts = (Segment('Upstream RNA and cassette', 'XXXX', placeholder=True),
                 rna_window, Segment('Downstream RNA and cassette', 'XXXX', placeholder=True))
    rna_view = Scene()
    rna_view.strand('parental RNA', rna_parts, label='Selected RNA with the represented internal tract')
    selected=g.product('probe_5pmol','Actual5pmol foldedRNA input for selected chemical-control reaction',
                       K.MOLECULAR,state=rna_view)
    rest=g.product('folded_stock','Untransferred foldedRNA, if any; quantity and nextuse unassembled',K.MOLECULAR)
    g.react('probe_allocation','Source5pmol RNA allocation; no common-stock pooling of controls',S.SPLIT,((x,R.TEMPLATE),),(selected,rest))
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No source-unsupported amount or later fate assigned.'))
    x=selected
    probe_environment=g.input('probe_environment','Source37C15minTBIA or30minIA/DMSO, selected separately',K.CONDITION)
    x=op(g,'probe',x,'Source '+('TBIA37°C15min' if control=='tbia' else 'IA37°C30min' if control=='ia' else 'DMSO/no-reagent37°C30min')+';RNA5pmol/reagent10:1vol:vol',S.CHEMICAL_CONVERSION if control!='none' else S.GENERIC,reagent='source TBIA or IA40mM stock inDMSO' if control!='none' else 'source neatDMSO',molecular_reagent=True,additional=((probe_environment,R.CONDITION),),changes_molecule=control!='none',product=({'tbia':'TBIA-treated RNA population: selected2OH bridges, monoadducts and unreactedRNA plus reagent remnants','ia':'IA-treated RNA population: monoadducts and unreactedRNA plus reagent remnants; no TBIA bridge installed','none':'DMSO/no-reagent RNA control: no probe adduct installed; originalRNA and buffer retained'}[control]+'; background cDNA deletions remain possible and do not prove an RNA crosslink'),state=rna_view)
    x=clean(g,'desalt',x,'Source G50 spin-column desalting')
    primer=g.input('rt_primer','Actual10pmol3prime-structure-cassette primer; original sequence not yet assembled',K.OLIGO)
    primed=g.product('primed_rna','Source RNA/primer annealing mixture; full duplex/occupancy unassembled',
                     K.MOLECULAR,state=x.state)
    anneal_condition=g.input('primer_anneal_conditions','Actual95C1min thenice before RT components',K.CONDITION)
    carried_primer = g.product('carried_rt_primer', 'Cassette primer component of the already primed RNA preparation',
                               K.OLIGO)
    g.react('primer_anneal', 'Anneal the source cassette primer to the selected RNA',
            S.HYBRIDIZATION, ((x,R.TEMPLATE),(primer,R.STRUCTURAL),(anneal_condition,R.CONDITION)),
            (primed, carried_primer))
    x=primed
    rt_nt=g.input('rt_nt','Actual200uM dNTP contribution for RT-C8',K.MOLECULAR)
    rt_buffer=g.input('rt_buffer','Actual20mMTris8.8/10mM(NH4)2SO4/10mMKCl/2mMMgCl2/.1percentTriton RT buffer; source packaging unassembled',K.CONDITION)
    rt=g.input('rt_c8','Source engineered RT-C8,65°C4h; source Mg2+ conditions, not RT521K/Mn2+ screening variant',K.CATALYST)
    rt_view = Scene()
    body = replace(rna_window, name='Copied RNA interval',
                   top=revcomp(rna_window.top) if not rna_window.placeholder else rna_window.top,
                   inferred=True)
    rt_view.strand('parental RNA', x.state.strands['parental RNA'].segs,
                   label='Original RNA remains in the reaction')
    rt_view.strand('new cDNA', (body,), label='INFERRED — P5b interval on one representative first copy'
                   if target == 'p546' else 'Selected cDNA interval')
    y=g.product('copy','RNA templates with intact nucleotide inventory plus '+('conditional crosslink-jump/background-deletion cDNA' if control=='tbia' else 'control cDNA with possible background deletions/mutations')+' and reaction remnants',K.MOLECULAR,state=rt_view)
    g.react('rt_jump','Source RT-C8 reverse transcription of '+('TBIA-treated RNA; selected crosslink-jump and background copying classes' if control=='tbia' else control+' control RNA; background deletion/mutation copying class'),S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(rt,R.CATALYST),(carried_primer,R.STRUCTURAL),(rt_nt,R.NUCLEOTIDES),(rt_buffer,R.CONDITION)),(y,))
    x=clean(g,'post_rt',y,'Source post-RT G50 desalting; no RNA destruction imported from separate Marathon screen')
    for stage,cycles in ((1,25),(2,10)):
        if stage==2:x=op(g,'dilute',x,'Source dilute firstPCR to0.5ng/µl',S.GENERIC,reagent='source dilution conditions',changes_molecule=False)
        used=g.product('pcr'+str(stage)+'_aliquot','Source'+('12µl of50µlRTreaction' if stage==1 else '1ng dilutedfirstPCRproduct')+' assignedtoPCR',K.MOLECULAR,state=x.state)
        remaining=g.product('pcr'+str(stage)+'_remaining','Source unallocated reaction preparation; exactlaterfateunassembled',K.MOLECULAR,state=x.state)
        g.react('allocate'+str(stage),'Source aliquot PCRinput; preserve physicalremainder',S.SPLIT,((x,R.TEMPLATE),),(used,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Actual unallocatedsource preparation retained; not assumedconsumed/discarded.'));x=used
        f=g.input('pcr'+str(stage)+'_f','Source'+str(stage)+' forward primer'+(' withIllumina adapter' if stage==1 else ' adapter-binding primer; study order unassigned'),K.OLIGO)
        r=g.input('pcr'+str(stage)+'_r','Source'+str(stage)+' reverse primer'+(' withIllumina adapter' if stage==1 else ' adapter-binding primer; study order unassigned'),K.OLIGO)
        nts=g.input('pcr'+str(stage)+'_nt','Actual PCR nucleotide functional class; composition/dose unreviewed, no RT or dUTP recipe inherited',K.MOLECULAR)
        buffer=g.input('pcr'+str(stage)+'_buffer','Actual PCR buffer functional class; composition/packaging unreviewed',K.CONDITION)
        cat=g.input('q5_'+str(stage),'Source Q5HotStartDNApolymerase',K.CATALYST)
        if stage == 1:
            pcr_state = first_pcr_product(x.state.strands['new cDNA'].segs[0])
        else:
            body = x.state.strands['top'].segs[1]
            pcr_state = Scene.duplex([
                Segment('Unassigned library arm A', 'XXXX...XXXX', placeholder=True),
                body,
                Segment('Unassigned library arm B', 'XXXX...XXXX', placeholder=True),
            ], label='Selected indexed amplicon class')
            pcr_state.strand('other', [Segment('Other reaction species',
                '[templates and PCR companions]', placeholder=True)])
        amp=g.product('pcr'+str(stage)+'_mix','Amplified cDNA population plus original templates and PCR remnants',
                      K.LIBRARY if stage==2 else K.MOLECULAR, state=pcr_state)
        g.react('pcr'+str(stage),'Source'+str(cycles)+'cyclePCR'+('12µl of50µl RTreaction into50µlPCR' if stage==1 else ' with TruSeq barcoding; index placement unresolved'),S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),(nts,R.NUCLEOTIDES),(buffer,R.CONDITION)),(amp,),geometry=PCRGeometry.unavailable(x.state,reason='Study-specific cassette, primer and index geometry remains unresolved. The cited two-step approach does not by itself assign the study’s index-bearing primer.'))
        g.declare_reviewed_scope((f.id, r.id, nts.id, buffer.id),
                                 'Christy et al., published JuMP Methods, pp. 1978–1979. '
                                 'Functional PCR contributions; exact orders and buffer '
                                 'composition remain open.')
        x=clean(g,'pcr'+str(stage)+'_clean',amp,'Source1:1Ampure cleanup removes'+(' excessprimers' if stage==1 else ' shortproducts'))
    acquisition_source = 'Christy et al., published Sequencing and Data Analysis, p. 1979'
    device = g.input('miseq', 'Illumina MiSeq, kit length selected by RNA target', K.CONDITION,
                     source=acquisition_source)
    submitted = g.product('submitted_library', 'Recovered indexed DNA at MiSeq submission',
                          K.LIBRARY, state=x.state)
    g.react('submit_library', 'Submit the recovered indexed DNA for sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (device, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((device.id, 'submit_library', submitted.id), acquisition_source)
    if target == 'p546' and control == 'tbia':
        g.sequence(submitted, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
            limitation='The P546 run SRR13290897 lists paired MiSeq reads with variable stored lengths. '
                       'The Methods describe a 300-nt kit for P546. The exact instrument cycle mask, '
                       'sample index and sequencing-primer positions remain open.'))
    else:
        g.sequence(submitted, SequencingPlan(acquisition='unspecified',
            limitation='The Methods report a 300-nt MiSeq kit for P546, M-Box and VS, a '
                       '500-nt kit for RNase P and a 600-nt kit for the group II intron. '
                       'Acquired roles, cycles, and primer layout remain open for this branch.'))
    g.declare_reviewed_scope((
        'template', 'transcribe', 'transcribe_reagent', ntp.id, tx_buffer.id, 'dnase', 'dnase_reagent',
        'rna_cleanup', 'rna_cleanup_condition', 'refold', 'refold_reagent', 'probe_allocation',
        'probe', 'probe_reagent', probe_environment.id, 'desalt', 'desalt_condition', primer.id,
        anneal_condition.id, 'primer_anneal', rt_nt.id, rt_buffer.id, rt.id, 'rt_jump', 'post_rt',
        'post_rt_condition', 'dilute', 'dilute_reagent', 'allocate1', 'allocate2', 'pcr1', 'pcr2',
        'q5_1', 'q5_2', 'pcr1_clean', 'pcr1_clean_condition', 'pcr2_clean', 'pcr2_clean_condition',
    ), SOURCE + ' Named operations and reagent roles only.')
    g.add_source_item(SourceItem(
        'pending', 'Cited cassette and library sequences, native primer contacts and read cycles',
        'The published Methods refer cassette design to reference 5 and library PCR '
        'to reference 52. Published Table S1 reports structure-model RMSD values. '
        'The cited Small RNA Workflow (Smola et al., Table 1) defines standard '
        'two-stage adapter and six-base barcode roles. The selected RNA cassette, '
        'actual primer orders and occupied PCR sites remain open.',
    ))
    return g

def protocol_graph():
    return graph_for_control(target='p546')

PAGE_FILE = 'shape-jump.html'


def retained_route(graph):
    start = graph.materials['probe_5pmol']
    workflow = Workflow(MolecularState('Folded Tetrahymena P546 intron-domain RNA',
                                        tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('probe_product', 'Probe the folded RNA',
         'TBIA can link proximal riboses. The displayed nucleotide interval comes from '
         'the published P5b structure. Crosslink positions and occupancy remain open.'),
        ('copy', 'Copy the probed RNA',
         'The cDNA can contain a deletion when reverse transcription bypasses an interval. '
         'The original RNA keeps that interval. The shown P5b tract is a retained region of a representative copy.'),
        ('pcr1_clean_kept', 'Copy the retained cDNA and add adapter-derived ends',
         'The first PCR supplies the two primer-derived ends used in the next reaction.'),
        ('submitted_library', 'Recover the indexed library',
         'The second PCR adds sample barcoding. Both PCR rounds carry the selected '
         'copied interval. The exact adapter and index orders remain open.'),
    ):
        output = graph.materials[key]
        workflow.react(title, output.state.rows(), name=title, note=caption)
    return workflow_panel(workflow)


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    endpoint = 'submitted_library'
    plan = graph.sequencing[endpoint]
    return '\n'.join((
        head('SHAPE-JuMP'), '<main class="wrap"><h1>SHAPE-JuMP</h1>',
        '<p><a href="01_shape_jump.html">Research notes</a></p>',
        '<p>The Tetrahymena P546 assay uses cDNA deletions to study RNA structure. '
        'Background copying can also produce deletions in the control libraries.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(read_spec(role, 'Unassigned',
                                       'cDNA sequence aligned to the RNA reference for deletion calling',
                                       'include') for role in plan.acquired_roles), plan.limitation),
        '<p>The analysis calls internal deletions from trimmed, aligned cDNA sequence. '
        'The TruSeq barcode identifies the sample. The matched archive stores both mates '
        'with variable lengths and leaves the index acquisition setting open.</p>',
        '<h2>From the probed RNA to the indexed cDNA library</h2>', retained_route(graph),
        '<details><summary>Full P546 preparation</summary>',
        info(SOURCE), workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>',
        '<details><summary>Matched P546 sequencing archive</summary>',
        f'<p><a href="{P546_ARCHIVE}">TBIA-treated P546 replicate 1</a> stores reads '
        f'with means of {P546_STORED_READS[0][0]} and {P546_STORED_READS[1][0]} bases. '
        'The acquisition settings remain open.</p></details>',
        '</main>',
    ))


def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check,Source,have
    from storage import sources_root
    c=Check();r=ProbedRNA('ACGUAC',((1,4),));copy=r.selected_copy((5,4,1,0))
    c('selected jumped DNA omits caller-supplied interval only',copy,'GTGT')
    c('RT jump does not physically delete interveningRNA',r.sequence,'ACGUAC')
    c('physical2OHcrosslink survives copiedDNA observation',r.crosslinks,((1,4),))
    c('background control can yield same explicitly selected deletion',ProbedRNA('ACGUAC').selected_copy((5,4,1,0)),copy)
    try:r.selected_copy((5,1,4));bad=False
    except ValueError:bad=True
    c('copying path cannot reverse or duplicate template traversal',bad,True)
    g=protocol_graph()
    c('Actual NTPs are not hidden in T7 catalyst',g.materials['transcription_ntp'].kind,K.MOLECULAR)
    c('RT consumes already primed preparation with no fresh primer addition',tuple(p.material for p in g.steps['rt_jump'].inputs),('primed_rna','rt_c8','carried_rt_primer','rt_nt','rt_buffer'))
    c('Probe enters selected5pmol RNA preparation',g.steps['probe'].inputs[0].material,'probe_5pmol')
    c('No-reagent control does not claim covalent transformation',graph_for_control('none').steps['probe'].changes_molecule,False)
    c('PCR dilution does not claim new covalent DNA',g.steps['dilute'].changes_molecule,False)
    c('all three actual chemical controls remain incomplete',all(graph_for_control(b).publication_problems() for b in ('tbia','ia','none')),True)
    p=Source(sources_root()/'shape-jump__10.1021+acs.biochem.1c00270'/'acs.biochem.1c00270_PMC8256721.xml.txt','get_sources --slugs shape-jump__10.1021+acs.biochem.1c00270;associatedAMMethods136')
    if have(c,p,label='selectedsource operation guard'):c('source prints4h RT-C8 rather than borrowedMarathon hydrolysis','at 65 °C for 4 h' in p.path.read_text(),True)
    template = g.materials['probe_5pmol'].state.strands['parental RNA'].segs[1]
    copy = g.materials['copy'].state.strands['new cDNA'].segs[0]
    c('P5b copy persists through both PCR stages and library submission',
      (copy.top, [g.materials[key].state.strands['top'].segs[1] for key in
                  ('pcr1_mix', 'pcr2_mix', 'submitted_library')]),
      (revcomp(template.top), [copy] * 3))
    structural = Source(p.path.parent / 'pdb-1GID.fasta', 'Original PDB 1GID reference FASTA')
    if have(c, structural):
        header, *sequence = structural.path.read_text().splitlines()
        c('Published P5b window occurs once in the matched structural reference',
          (header.startswith('>1GID_1|'), ''.join(sequence).count(template.top)), (True, 1))
    archive = Source(p.path.parent / 'sra-SRX9719891-full.xml', 'Official P546 TBIA replicate SRA XML')
    if have(c, archive):
        record = ET.parse(archive.path)
        reads = record.findall(".//RUN[@accession='SRR13290897']/Statistics/Read")
        c('Matched P546 archive has variable paired reads on MiSeq',
          (record.findtext('.//EXPERIMENT/TITLE'), record.findtext('.//INSTRUMENT_MODEL'),
           tuple((read.get('average'), read.get('stdev')) for read in reads)),
          ('SHAPE-JuMP of P546 Treated with TBIA', 'Illumina MiSeq', P546_STORED_READS))
    c.report()
if __name__=='__main__':selftest()
