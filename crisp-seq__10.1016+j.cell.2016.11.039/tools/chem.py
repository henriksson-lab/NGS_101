"""Source-local bounded partial model; no inherited kit recipe or finished library claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import Construct,Scene,Segment,feature,revcomp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from pcr import PCRGeometry
from page import head
PAGE_FILE='chem.html'

def unknown(label):return Construct([Segment(label,'[unassembled]',placeholder=True)])
def cleanup(g,key,x,label,procedure,state=None):
    sel=g.input(key+'_selection',procedure,K.SELECTION)
    kept=g.product(key+'_kept',label,K.MOLECULAR,state=state)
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

def limit(g):
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    g.add_source_item(SourceItem('unassembled_source','Remaining source library/input chemistry and full strand/read assembly',LIMIT))
    return g

def render_page():
    from seqprimers import read_spec, read_spec_table

    title = 'CRISP-seq — single-cell sequencing readout'
    return '\n'.join((
        head(title), '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="' + NOTE + '">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Guide-identifier library</h3>',
        read_spec_table((
            read_spec('Sequencing output', 'unassigned',
                      'Plate barcode, 7-base cell barcode, 8-base random molecular tag '
                      'and 8-base unique guide identifier.', 'extract'),
        ), 'The published processing section reports these fields for UGI-seq. Plate and '
           'cell barcodes locate the sample and cell. The molecular tag groups reads from '
           'a captured molecule. The UGI is looked up against a separately measured guide '
           'assignment. Acquired read roles and cycle positions remain open.'),
        '<h3>Gene-expression profiles</h3>',
        '<p>The MARS-seq library supplies transcript counts by cell. GEO GSE90486 is the '
        'single-cell dataset. GSE90487 is the independent indel dataset.</p>',
        '</main>',
    ))

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Unassembled source and endpoint remain unpublished',g.publishable,False)
    c('Private preview has no completion marker','data-protocol-complete=' in render_page(),False)
    c('Unreviewed geometry does not assert source absence','[adapter overhang not reported]' in render_page(),False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/SOURCE_FILE
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for seq in TRANSCRIBED:c('Original transcription '+seq,seq.upper() in source,True)
    else:c.skip('Source transcription','External original unavailable')
    source_checks(c,g)
    c.report()
import illumina as il
from adapter_ligation import AdapterLigationGeometry
def unreviewed_ligation_geometry(reason):
    sc=Scene()
    sc.strand('unassembled end',[Segment('source geometry not assembled','[unreviewed molecular geometry]',placeholder=True)],label='Local reading/assembly boundary')
    sc.note('unassembled end',reason+' This is not a claim that the original source fails to report an end.')
    return AdapterLigationGeometry('unavailable','unavailable',(sc,),reason)

TITLE='CRISP-seq — unfragmented UGI aRNA enrichment branch'
NOTE='01_crisp_seq.html'
SOURCE='Published Cell167:1883–1896.e1–e7 DOI10.1016/j.cell.2016.11.039; institutionalCELL2016.pdf STARMethods pp e2–e4'
LIMIT='Source-specific UGI library differs from post-WTA Perturb-seq dial-out. Historical MARS-seq front end, RNA end preparation/ligation enzyme and final PCR/read geometry remain unassembled. Earlier cell7/RMT8/UGI8 roles do not assign the new forward-primer N5 window a UMI function.'
SOURCE_FILE='CELL2016.pdf.txt'
ADAPTER='ATGATCAAGCGACCACCGAG'
RT=revcomp(ADAPTER)
FWD_BODY='CTACACGACGCTCTTCCGATCT'
FWD_BINDING='TCCCCGCGTCGACGGATC'
REV=il.P7+il.TRUSEQ_READ2
TRANSCRIBED=(ADAPTER,RT,FWD_BODY+'N'*5+'XXXX'+FWD_BINDING,REV)
ENDPOINTS=('ugi_library','fragmented')

def adapter_reagent():
    sc=Scene();sc.strand('adapter',[Segment('UGI ligation adaptor',ADAPTER)],mod5='phosphate',mod3='C3 nonnucleotide spacer')
    return sc

def adapter_scene():
    sc=adapter_reagent()
    sc.anneal('rt',[Segment('source secondRT primer',RT)],to='adapter',pair=('source secondRT primer','UGI ligation adaptor'))
    return sc

def forward():return Construct([Segment('source partialRead1 handle',FWD_BODY),Segment('random5 window','N'*5,placeholder=True,note='Source random bases; function unassigned, not declared a new UMI'),
    Segment('plate barcode','N'*4,'idx',placeholder=True,feature=feature('crisp.plate','sample_index','unknown')),
    Segment('UGI-enrichment binding arm',FWD_BINDING)])

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    arna=g.input('arna','Source pooled MARS-seq T7-amplified RNA after DNaseI and1.2×SPRI; cell/UMI identity introduced upstream',K.MOLECULAR,primary=True)
    gene=g.product('gene_fraction','Half of source aRNA for MARS-seq transcriptome library',K.MOLECULAR)
    ugi=g.product('ugi_fraction','10–12% of source aRNA for UGI enrichment, UNfragmented',K.MOLECULAR)
    rest=g.product('arna_remainder','Unallocated source aRNA',K.MOLECULAR)
    g.react('aliquot_branches','Take separate aRNA fractions for two physically distinct libraries',S.SPLIT,((arna,R.TEMPLATE),),(gene,ugi,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source proportions leave unassigned remainder; not presumed discarded'))
    condition=g.input('fragmentation','Historical MARS-seq RNA-fragmentation reaction; exact conditions unassembled',K.CONDITION)
    fragmented=g.product('fragmented','Fragmented gene-expression aRNA',K.MOLECULAR)
    g.react('gene_fragmentation','Fragment transcriptome branch only',S.FRAGMENTATION,((gene,R.TEMPLATE),(condition,R.CONDITION)),(fragmented,))
    g.mark_terminal(Terminal(fragmented.id,Disposition.UNRESOLVED,'Remaining MARS-seq ligation/RT/PCR/run geometry unassembled; fragmentation is not applied to UGI branch'))
    adapter=g.input('adapter','Source5primephosphate/3primeC3 UGI ligation adaptor',K.OLIGO,state=adapter_reagent())
    ligase=g.input('ligase','Source MARS-seq ligation reagent identity/conditions unreviewed',K.CATALYST)
    ligated_view = Scene()
    ligated_view.strand(
        'candidate ligated aRNA',
        [Segment('Source aRNA', '[unassembled]', placeholder=True),
         Segment('retained UGI adaptor', ADAPTER, inferred=True)],
        mod3='C3 nonnucleotide spacer',
        label='INFERRED — adapter-bearing UGI RNA; native junction open',
    )
    joined=g.product('ligated','UGI aRNA adapter-ligation reaction with free/off-product fractions',
                     K.MOLECULAR,state=ligated_view,inferred=True)
    g.react('ligation','Ligate source UGI adaptor to unfragmented aRNA',S.LIGATION,((ugi,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(joined,),geometry=unreviewed_ligation_geometry('Source donor5phosphate and3C3 spacer known; original aRNA end chemistry and historical MARS ligation recipe not inspected.'))
    clean=cleanup(g,'ligation_cleanup',joined,'Cleaned UGI ligation material','Same physical ligation cleanup as source MARS-seq; detailed conditions deferred',state=joined.state)
    rtprimer=g.input('rtprimer','Printed secondRT UGI primer',K.OLIGO,state=Construct([Segment('secondRT UGI primer',RT)]))
    enzyme=g.input('reverse_transcriptase','Source MARS-seq reverse transcription reagent, exact member unreviewed',K.CATALYST)
    cdna=g.product('ugi_cdna','UGI cDNA plus residual RNA/reaction products',K.MOLECULAR,
                   state=unknown('UGI cDNA precursor; strand and end assembly unresolved'))
    g.react('second_rt','Reverse transcribe UGI material with source-specific primer',S.REVERSE_TRANSCRIPTION,((clean,R.TEMPLATE),(rtprimer,R.STRUCTURAL),(enzyme,R.CATALYST)),(cdna,))
    f=g.input('forward','Printed barcoded forward primer with random5 and plate4 fields',K.OLIGO,state=forward())
    r=g.input('reverse','Printed P7_Rd2 reverse primer',K.OLIGO,state=Construct([Segment('P7_Rd2 primer',REV)]))
    poly=g.input('pcr_mix','Source MARS-seq PCR reagents/program, exact recipe unreviewed',K.CATALYST)
    pcr=g.product('ugi_pcr','Intermediate UGI PCR material after10cycles and plate-barcode introduction',K.MOLECULAR)
    g.react('plate_pcr','Source intermediate10cycle enrichment/pool-barcodePCR',S.PCR,((cdna,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(poly,R.CATALYST)),(pcr,),geometry=PCRGeometry.unavailable(cdna.state,reason='Primer sequences known, but full original MARS-derived opposite strand/end assembly and source intermediate workup remain unassigned.'))
    final_forward = g.input('final_forward', 'Forward primer for the delegated final MARS-seq PCR',
                            K.OLIGO)
    final_reverse = g.input('final_reverse', 'Reverse primer for the delegated final MARS-seq PCR',
                            K.OLIGO)
    final_mix = g.input('final_mix', 'Catalytic contribution of the final MARS-seq PCR mix', K.CATALYST)
    library = g.product('ugi_library', 'UGI sequencing library after final enrichment PCR', K.LIBRARY)
    g.react('final_pcr', 'Complete the UGI library in the separate final PCR',
            S.PCR, ((pcr, R.TEMPLATE), (final_forward, R.STRUCTURAL),
                    (final_reverse, R.STRUCTURAL), (final_mix, R.CATALYST)), (library,),
            geometry=PCRGeometry.unavailable(
                pcr.state, reason='The defining Methods delegate the final reaction to MARS-seq. '
                                  'Exact native primer orders and product geometry remain open.'))
    g.sequence(library, SequencingPlan(
        acquisition='unspecified',
        limitation='The published Methods report NextSeq 500 after library pooling. '
                   'The UGI acquisition layout, cycles and primer sites remain open.'))
    g.declare_reviewed_scope(('final_forward', 'final_reverse', 'final_mix', 'final_pcr', 'ugi_library'),
                             'Published Cell STAR Methods, CRISP-seq library preparation and Sequencing.')
    return limit(g)

def source_checks(c,g):
    c('UGI PCR branch is not fragmented before ligation',g.steps['ligation'].inputs[0].material,'ugi_fraction')
    c('Gene-expression branch is physically separate',g.steps['gene_fragmentation'].inputs[0].material,'gene_fraction')
    c('RT primer is computed full adaptor complement',RT,'CTCGGTGGTCGCTTGATCAT')
    c('Consumed ligation reagent has one strand with source end modifications',tuple((x.mod5,x.mod3) for x in g.materials['adapter'].state.strands.values()),(('phosphate','C3 nonnucleotide spacer'),))
    c('Plate barcode structured independently of source random5 window',forward().get('plate barcode').feature.role,'sample_index')

REVIEWED=('arna', 'gene_fraction', 'ugi_fraction', 'arna_remainder', 'fragmentation', 'fragmented', 'adapter', 'ligase', 'ligated', 'ligation_cleanup_selection', 'ligation_cleanup_kept', 'ligation_cleanup_waste', 'rtprimer', 'reverse_transcriptase', 'ugi_cdna', 'forward', 'reverse', 'pcr_mix', 'ugi_pcr', 'aliquot_branches', 'gene_fragmentation', 'ligation', 'ligation_cleanup', 'second_rt', 'plate_pcr')
