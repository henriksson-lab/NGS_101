"""Source-local MAESTRO capture model, deliberately incomplete and private."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from page import head
from illumina import TRUSEQ_READ1,TRUSEQ_READ2
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
from pcr import PCRGeometry
SOURCE='PMC9089460 author manuscript Methods163–205; final published article not read. Probe Sequences File first438SNV row. No whole duplex-adapter recipe inherited.'
PROBE='CACATCCGGCGTTCGGCCGA'
CONVERSION_PRIMERS=(TRUSEQ_READ1[1:21],TRUSEQ_READ2[8:28])
def probe_scene():
 s=Scene();s.strand('first438SNVpanelprobe',[Segment('source probe body',PROBE)]);return s
def selected_probe_binding(probe,target,inferred=True):
 """Exact supplied-strand pairing only; never predicts capture or mismatch selectivity."""
 if not probe or set(probe+target)-set('ACGT') or len(probe)!=len(target):raise ValueError('Explicit equal-length DNA strands required')
 s=Scene();a=Segment('supplied probe',probe,inferred=inferred);b=Segment('supplied target',target,inferred=inferred);s.strand('probe',[a]);s.anneal('target',[b],to='probe',pair=('supplied target','supplied probe'));return s

def operation(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete molecular geometry unassembled',*,state=None):
 stock=g.input(key+'_stock',reagent,K.CONDITION);y=g.product(key+'_product',label+'; full mixture, offproducts and reagent remnants unassembled',K.MOLECULAR,state=state)
 kw={'reason':'Actual operation source-supported; full molecular inventory and geometry not assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CONDITION)),(y,),**kw);return y

def captured_insert():
    return (
        Segment('Unknown genomic flank at the left adapter', 'XXXX', placeholder=True),
        Segment('Selected 438-SNV probe-complementary window', revcomp(PROBE), inferred=True),
        Segment('Unknown genomic flank at the right adapter', 'XXXXXXXX', placeholder=True),
    )


def library_with_identifiers():
    # Fig. 1A bounds the barcodes to the adapters at the ends. Their lengths,
    # sequences and positions within each adapter remain open.
    def adapter(side):
        return Segment(f'{side.title()} identifier-bearing adapter', 'XXXX', placeholder=True,
                       feature=feature(f'maestro.{side}.duplex_umi', 'umi', 'unknown',
                                       note='Schematic adapter region; exact UMI position and width are open.'))

    return Scene.duplex((adapter('left'), *captured_insert(), adapter('right')),
                        label='INFERRED — library candidate for the selected human probe')


def pcr(g,key,x,cycles):
 p=g.input(key+'_primer1','Source postcapture forward amplification primer; exactidentity/sequence/landing unassigned',K.OLIGO);p2=g.input(key+'_primer2','Source postcapture reverse amplification primer; exactidentity/sequence/landing unassigned',K.OLIGO);e=g.input(key+'_enzyme','Source PCR catalyst and conditions; exact reagent formulation unreviewed',K.CATALYST);y=g.product(key+'_product','New amplified DNA plus original template, probes, primers and reaction remnants',K.MOLECULAR,
        state=Scene.duplex(x.state.strands['selected library strand'].segs,
                           label='INFERRED — amplified selected duplex with inherited identifiers'))
 g.react(key,f'Source postcapture PCR {cycles} cycles',S.PCR,((x,R.TEMPLATE),(p,R.STRUCTURAL),(p2,R.STRUCTURAL),(e,R.CATALYST)),(y,),geometry=PCRGeometry.unavailable(x.state,
        reason='The retained capture fraction enters PCR. The study names the custom IDT duplex-UMI adaptor stock, '
               'but its whole orders and occupied contacts cannot be assigned from the capture reagent name.'));return y

def capture(g,key,x,round_number):
 probe_source = 'Associated PMC9089460, MAESTRO capture; Probe Sequences File, first 438-SNV row'
 probe_state = probe_scene()
 probe = g.input(key + '_probes', 'Biotinylated 438-SNV panel; one reported probe body shown',
                 K.OLIGO, state=probe_state, source=probe_source)
 r=g.input(key+'_reagents','Source xGen Hybridization and Wash kit/UniversalBlockers/Cot1; '+('1ug library,0.75pmol/ul probes' if round_number==1 else 'second capture: half volumes Cot1/blockers/probes'),K.SELECTION)
 hybridization = Scene()
 target = x.state.strands['top'].segs
 site = next(part for part in target if part.name == 'Selected 438-SNV probe-complementary window')
 hybridization.strand('selected library strand', target,
                      label='INFERRED — intended complementary target strand')
 member = probe_state.strands['first438SNVpanelprobe']
 hybridization.anneal('panel member', member.segs, to='selected library strand',
                      pair=(member.segs[0].name, site.name),
                      label='438-SNV capture probe body; biotin position unassigned')
 y = g.product(key + '_hybridized', 'Probe-library hybrids, unbound library and free probes/blockers',
               K.MOLECULAR, state=hybridization)
 g.react(key+'_hybridize','95C30s;65→50C decrease1C/48min;50C≥4h,total16h',S.HYBRIDIZATION,((x,R.TEMPLATE),(probe,R.STRUCTURAL),(r,R.SELECTION)),(y,),source=probe_source)
 kept=g.product(key+'_retained','Source capture-retained preparation; capture chemistry/geometry and recovery unassembled',K.MOLECULAR,
                state=y.state);waste=g.product(key+'_wash','Physical unbound/wash fractions; not computationally filtered reads',K.WASTE)
 g.react(key+'_wash_step','Source hybrid capture and heated washes50C,lid55C',S.AFFINITY_CAPTURE,((y,R.TEMPLATE),(r,R.SELECTION)),(kept,waste));g.discard(waste,'Physical source capture wash fractions; no perfect mutant/wildtype partition.');return kept

def prepare_hapmap_stock(g, cell_line, assay_kit):
 key = cell_line.lower()
 genomic = g.input(key + '_genomic', cell_line + ' genomic DNA', K.MOLECULAR, primary=True)
 sheared = operation(g, key + '_shear', genomic,
                     'Covaris E220/LE220 shearing to 150 bp fragments', S.FRAGMENTATION)
 stock = g.product(key + '_stock', 'Retained sheared ' + cell_line + ' DNA', K.MOLECULAR)
 sample = g.product(key + '_qc_sample', cell_line + ' analytical aliquot', K.QC)
 g.react(key + '_qc_split', 'Reserve a separate sample for quantification', S.SPLIT,
         ((sheared, R.TEMPLATE),), (stock, sample))
 measured = g.product(key + '_qc_measured', cell_line + ' PicoGreen assay material', K.QC)
 g.react(key + '_quantify', 'Measure DNA with Quant-iT PicoGreen on the Hamilton STAR', S.GENERIC,
         ((sample, R.TEMPLATE), (assay_kit, R.CONDITION)), (measured,), changes_molecule=False)
 g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical material.'))
 aliquot = g.product(key + '_spike_input', cell_line + ' contribution to the selected dilution', K.MOLECULAR)
 remainder = g.product(key + '_stock_remainder', cell_line + ' stock outside the selected dilution', K.MOLECULAR)
 g.react(key + '_allocate', 'Allocate DNA for one dilution; amount unassigned', S.SPLIT,
         ((stock, R.TEMPLATE),), (aliquot, remainder))
 g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'Stock outside the selected preparation.'))
 return aliquot

def protocol_graph():
 g=ProtocolGraph('MAESTRO — version-qualified sheared gDNA capture',authority=SOURCE,representation='published_instance')
 assay_kit = g.input('picogreen_kit', 'Quant-iT PicoGreen dsDNA Assay Kit', K.CONDITION)
 background = prepare_hapmap_stock(g, 'NA19238', assay_kit)
 spike = prepare_hapmap_stock(g, 'NA12878', assay_kit)
 retained = g.product('hapmap_mixture', 'Representative nonzero HapMap dilution; ratio unassigned', K.MOLECULAR)
 g.react('make_hapmap_dilution', 'Spike quantified sheared NA12878 DNA into sheared NA19238 DNA',
         S.POOL, ((background, R.TEMPLATE), (spike, R.TEMPLATE)), (retained,), changes_molecule=False)
 used=g.product('library_input','Source20ng DNA library-construction allocation',K.MOLECULAR,
                state=Scene.duplex(captured_insert(), label='INFERRED — sheared DNA insert with intended target window'));rest=g.product('dna_remainder','Unused genomic DNA; mass and fate unassigned',K.MOLECULAR);g.react('allocate','Actual20ng library input allocation',S.SPLIT,((retained,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No silently consumed whole input.'))
 x=operation(g,'library',used,'KAPA HyperPrep with custom IDT dual-index duplexUMI adapters; full kit/adapter geometry unassembled',
             state=library_with_identifiers())
 # The direct route assumes sufficient library stock. Optional stock preparation
 # is a separate source route and has no assigned instance in this graph.
 capture_input=g.product('capture_input','1 µg of prepared library for the first capture',K.MOLECULAR,
                         state=x.state)
 library_remainder=g.product('library_remainder','Any remaining prepared library stock; amount unassigned',K.MOLECULAR,
                              state=x.state)
 g.react('allocate_capture','Allocate 1 µg from sufficient prepared library stock',S.SPLIT,((x,R.TEMPLATE),),(capture_input,library_remainder))
 g.mark_terminal(Terminal(library_remainder.id,Disposition.UNRESOLVED,'Any remaining stock is outside the selected capture.'))
 x=capture_input
 x=capture(g,'capture1',x,1);x=pcr(g,'pcr1',x,16);x=capture(g,'capture2',x,2);x=pcr(g,'pcr2',x,16)
 lib=g.product('final','Source final captured library; complete molecular geometry unassembled',K.LIBRARY,state=x.state);qc=g.product('final_qc','Source final quantification assay aliquot; fraction unassigned',K.QC,state=x.state);g.react('final_quantification','Final captured product quantified',S.SPLIT,((x,R.TEMPLATE),),(lib,qc));g.mark_terminal(Terminal(qc.id,Disposition.QC,'Quantification measurement separate from retained library.'))
 other=g.input('other_libraries','Independent source sequencing-pool libraries; identities/amounts unassigned',K.LIBRARY,primary=True);pool=g.product('pool','Source pooled final libraries',K.LIBRARY,state=lib.state);g.react('pooling','Source final libraries pooled for sequencing',S.POOL,((lib,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
 sequencing_source = 'Associated author manuscript PMC9089460, MAESTRO hybrid capture'
 sequencers = g.input('reported_hiseq', 'HiSeq 2500 or HiSeq X, assignment open',
                      K.CONDITION, source=sequencing_source)
 submitted = g.product('submitted_pool', 'Pooled MAESTRO libraries at instrument submission',
                       K.LIBRARY, state=pool.state)
 g.react('submit_pool', 'Submit the final library pool for paired-end sequencing', S.GENERIC,
         ((pool, R.TEMPLATE), (sequencers, R.CONDITION)), (submitted,),
         changes_molecule=False, source=sequencing_source)
 g.declare_reviewed_scope((sequencers.id, 'submit_pool', submitted.id), sequencing_source)
 g.sequence(submitted, SequencingPlan(
     acquired_roles=('Read 1', 'Read 2'),
     limitation='The associated manuscript reports 101 bases per end on HiSeq 2500 or '
                '151 bases per end on HiSeq X. The run assignment, actual primer sites '
                'and separate index acquisition details remain unassigned.',
 ))
 for prefix in ('na12878', 'na19238'):
  g.declare_reviewed_scope(
      (prefix + '_' + item for item in ('allocate', 'genomic', 'qc_split', 'quantify',
                                         'shear', 'shear_stock')),
      'PMC9089460 author manuscript line 171, genomic DNA dilution.')
 g.declare_reviewed_scope(
     ('allocate', 'make_hapmap_dilution', 'library', 'library_stock', 'picogreen_kit'),
     'PMC9089460 author manuscript line 171, stated kit and synthetic adapter class.')
 for round_number in (1, 2):
  key = 'capture' + str(round_number)
  g.declare_reviewed_scope(
      (key + '_hybridize', key + '_probes', key + '_reagents', key + '_wash_step',
       'pcr' + str(round_number)),
      'PMC9089460 author manuscript line 183 and original Probe Sequences File, first 438-SNV row.')
 g.declare_reviewed_scope(
     ('allocate_capture', 'final_quantification', 'other_libraries', 'pooling'),
     'PMC9089460 author manuscript line 183, named library aliquot and processing.')
 g.add_source_item(SourceItem(
     'pending', 'Final published methods, historical KAPA/IDT adapter and cited capture specifications',
     'Associated manuscript supplies the selected route. The published data availability identifies '
     'DUOS-000135 as controlled access. Native library geometry and exact read assignment remain open.'))
 return g

def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();s=selected_probe_binding('ACGT','ACGT');c('Exact supplied probe pairing builds',bool(s),True)
 try:selected_probe_binding('AAAA','AAAA');bad=False
 except ValueError:bad=True
 c('Mismatched supplied pairing rejected',bad,True)
 g=protocol_graph();c('Two captures preserve physical wash fractions',all(k in g.terminals for k in ('capture1_wash','capture2_wash')),True);c('PostcapturePCR consumes recovered capture only',g.steps['pcr1'].inputs[0].material,'capture1_retained');c('SecondPCR cycles remain MAESTRO16','16 cycles' in g.steps['pcr2'].label,True);c('No implicit source support for complete output',bool(g.publication_problems()),True)
 first = g.materials['library_product'].state.strands['top'].segs
 for key in ('capture1_retained', 'capture2_retained'):
  selected = g.materials[key].state.strands['selected library strand'].segs
  c('Probe selection preserves the target and both UMI-bearing ends in ' + key, selected, first)
 c('The submitted member preserves both UMI-bearing ends in its copied duplex',
   g.materials['submitted_pool'].state.strands['top'].segs, first)
 src=Source(sources_root()/'maestro__10.1038+s41551-022-00855-9'/'s41551-022-00855-9_PMC9089460.xml.txt','get_sources --slugs maestro__10.1038+s41551-022-00855-9; author manuscript Methods')
 if have(c,src,label='SourceAM'):
  t=src.path.read_text();c('Both whole conversion assay primers verified',all(p in t for p in CONVERSION_PRIMERS),True);c('Whole fluorophore/quencher probe retained in source','/5HEX/-CAACAAACATGCCATCTCCTTCTCCTGA-/ZEN//3IaBkFQ/' in t,True)
 src=Source(sources_root()/'maestro__10.1038+s41551-022-00855-9'/'s41551-022-00855-9_supp_NIHMS1775951-supplement-Probe_Sequences_File.xlsx.txt','Probe Sequences File first438SNV row')
 if have(c,src,label='SourceProbeWorkbook'):c('Whole source probe/coordinate row verified','1\t2329646\t2329666\t2329660\tA\tG\t'+PROBE+'\t+' in src.path.read_text(),True)
 c.report()
PAGE_FILE = 'maestro.html'


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['library_input']
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('capture_input', 'Add custom dual-index duplex UMI adapters',
         'Figure 1A locates the strand-identifying barcodes within the end adapters. Whole adapter structures remain open.'),
        ('capture1_retained', 'Retain the library strand paired to its capture probe',
         'The printed 438-SNV probe is paired to the inferred complementary human insert window. Its biotin position and occupied sites remain open.'),
        ('pcr1_product', 'Copy the selected primer-bearing library',
         'The amplified copy preserves the selected genomic interval and the adapter identifier regions. Primer sites remain open.'),
        ('capture2_retained', 'Select the corresponding target window again',
         'The second capture retains the same target class for another amplification. Selection is shown for one complementary strand.'),
        ('submitted_pool', 'Carry the amplified selected duplex into the sequencing pool',
         'Independent library stocks are pooled after the second PCR. The diagram follows the selected library member.'),
    ):
        output = graph.materials[key]
        workflow.react(title, output.state.rows(), name=title, note=note)
    reads = read_spec_table((
        read_spec('Read 1', '101 or 151', 'One end of the captured human genomic insert. '
                  'Reads are grouped by molecule and strand for duplex consensus.', 'include'),
        read_spec('Read 2', '101 or 151', 'The opposite end of the same captured library fragment.', 'include'),
    ), note='The associated author manuscript reports paired-end sequencing on HiSeq 2500 (101 bases) '
            'or HiSeq X (151 bases). Assignment to the selected library remains open.')
    return '\n'.join((
        head('MAESTRO'), '<main class="wrap"><h1>MAESTRO</h1>',
        '<p>The selected human HapMap library uses two rounds of probe capture and amplification '
        'to retain fragments carrying tracked positions.</p>',
        '<h2>Sequencing readout</h2>',
        reads,
        '<p>Duplex UMIs let the analysis identify copies of each original strand. Their positions in '
        'the reads and the instrument’s acquisition of the sample indexes remain open. '
        'The reported archive DUOS-000135 is controlled access.</p>',
        '<h2>From the selected sheared DNA interval to the duplex library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full human HapMap capture preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_pool')),
        '</details>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '</main>',
    ))


if __name__=='__main__':selftest()
