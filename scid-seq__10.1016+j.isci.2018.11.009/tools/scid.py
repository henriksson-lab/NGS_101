"""scID-seq post-sort protein reporter branch; no bulk RNA/ChIP recipe reuse."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, duplex_rows, feature, panel, protocol_graph_panels, revcomp
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRPrimer
from page import head, info
PAGE_FILE='scid.html'
SOURCE='https://doi.org/10.1016/j.isci.2018.11.009; published Transparent Methods antibody/library sections and TableS1'
FORWARD=il.TRUSEQ_READ1[-19:]
REVERSE='TCGCTTATCTGTTGACTGAT'
FW_LONG=il.P5+il.TRUSEQ_READ1[4:]
ACTIN_BARCODE='GTATCGTCGT'
UMI_NT=15

# ID-seq Supplementary Data 3, Production_barcode_template, FLD0001.
# Its Actin barcode and both PCR1 footprints match the scID-seq source.
# The predecessor-based placement and exemplar spacer remain inferred.
ACTIN_PCR1_TRACT = [
    Segment("Forward primer footprint", FORWARD, inferred=True),
    Segment("ID-seq FLD0001 spacer", "A", inferred=True),
    Segment("UMI", "N" * UMI_NT, placeholder=True,
            feature=feature("scid.umi", "umi", "random")),
    Segment("Actin barcode 1", ACTIN_BARCODE, inferred=True,
            feature=feature("scid.antibody", "feature_barcode", "fixed")),
    Segment("Reverse primer footprint", revcomp(REVERSE), inferred=True),
]
ACTIN_REPORTER_VIEW = Construct([
    Segment("Upstream region of released tag", "[upstream reporter]", placeholder=True),
    *ACTIN_PCR1_TRACT,
], name="Actin reporter PCR1 exemplar")
ACTIN_PREAMP_VIEW = Construct(ACTIN_PCR1_TRACT, name="Actin PCR1 amplicon exemplar")
PCR1 = PCRGeometry.exact(
    ACTIN_REPORTER_VIEW, PCRPrimer("Forward", FORWARD, len(FORWARD)),
    PCRPrimer("Reverse", REVERSE, len(REVERSE)),
    statement="The scID-seq primers land inward on the matching inherited ID-seq "
              "FLD0001 reporter tract. The Actin order is an inferred exemplar.")
# Transparent Methods: "The barcoding occurred with the same sequences used in ID-seq."
# Published ID-seq Supplementary Data 3 (MOESM6), well_barcode and plate_barcode_adapter
# sheets. The two illustrative wells use the first two ordered well primers and the
# plate uses the first ordered plate adapter; the study's actual well/plate
# assignments are not printed, so these members are representative (INFERRED).
ID_SEQ_SD3 = "ID-seq Supplementary Data 3 (doi:10.1038/s41467-018-04761-0), well_barcode and plate_barcode_adapter"
PLATE_FIXED_ARM = il.TRUSEQ_READ2[:-1]
WELL_PRIMER_ARM = PLATE_FIXED_ARM[-19:]
WELL_PRIMERS = {  # ordered primer, 5'->3', verbatim from the well_barcode sheet
    'a': ('ID-seq_well_barcode_151', 'GACGTGTGCTCTTCCGATCACGCGACTCTTCGCTTATCTGTTGACTGAT'),
    'b': ('ID-seq_well_barcode_152', 'GACGTGTGCTCTTCCGATCATGTCGTAGATCGCTTATCTGTTGACTGAT'),
}
PLATE_ADAPTER = ('ID-seq_plate_barcode_25',
                 'CAAGCAGAAGACGGCATACGAGATATCAGTGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC')


def well_primer_barcode(key):
    name, seq = WELL_PRIMERS[key]
    if not (seq.startswith(WELL_PRIMER_ARM) and seq.endswith(REVERSE)):
        raise ValueError(f'{name} lacks the shared well-primer arms')
    return seq[len(WELL_PRIMER_ARM):-len(REVERSE)]


def well_feature():
    return feature('scid.cell.well', 'cell_barcode', 'combinatorial', group='scid.cell', part='well')


def plate_feature():
    return feature('scid.cell.plate', 'cell_barcode', 'combinatorial', group='scid.cell', part='plate')


def well_primer(key):
    name, _ = WELL_PRIMERS[key]
    return Construct([Segment('Fixed well-primer 5′ arm', WELL_PRIMER_ARM, inferred=True),
                      Segment(f'{name} well barcode', well_primer_barcode(key), 'cbc',
                              inferred=True, feature=well_feature()),
                      Segment('Fixed well-primer 3′ arm', REVERSE, inferred=True)], name=name)


def well_view(key):
    name, _ = WELL_PRIMERS[key]
    return Construct([*ACTIN_PCR1_TRACT,
                      Segment(f'{name} well barcode', revcomp(well_primer_barcode(key)), 'cbc',
                              inferred=True, feature=well_feature()),
                      Segment('PCR2-derived plate-primer site', revcomp(WELL_PRIMER_ARM), inferred=True)],
                     name=f'Well-barcoded Actin PCR2 exemplar ({name})')


def pcr2_geometry(key):
    return PCRGeometry.exact(
        ACTIN_PREAMP_VIEW, PCRPrimer('Forward', FORWARD, len(FORWARD)),
        PCRPrimer(WELL_PRIMERS[key][0], well_primer(key).top(), len(REVERSE), inferred=True),
        statement='The local PCR2 reuses the forward primer. The scID-seq Methods use the ID-seq '
                  'well primers, which share the PCR1 reverse footprint; this illustrative well '
                  'uses one ordered member (INFERRED representative).')


_plate_seq = PLATE_ADAPTER[1]
if not (_plate_seq.startswith(il.P7) and _plate_seq.endswith(PLATE_FIXED_ARM)):
    raise ValueError('plate adapter lacks the P7 and fixed TruSeq Read 2 arms')
PLATE_INDEX_BASES = _plate_seq[len(il.P7):-len(PLATE_FIXED_ARM)]
PLATE_INDEX = Segment(f'{PLATE_ADAPTER[0]} plate index', PLATE_INDEX_BASES, 'cbc',
                      inferred=True, feature=plate_feature())
ACTIN_WELL_VIEW = well_view('a')
PLATE_PRIMER = Construct([
    Segment('P7 arm', il.P7, inferred=True),
    PLATE_INDEX,
    Segment('Fixed arm of the plate reverse primer', PLATE_FIXED_ARM, inferred=True),
], name=PLATE_ADAPTER[0])
PCR3 = PCRGeometry.exact(
    ACTIN_WELL_VIEW, PCRPrimer('Fw_long', FW_LONG, len(FORWARD)),
    PCRPrimer(PLATE_ADAPTER[0], PLATE_PRIMER.top(), len(WELL_PRIMER_ARM), inferred=True),
    statement='The pooled PCR2 product carries the fixed plate-primer site. The plate reverse '
              'primer is one ordered ID-seq member, shown as a representative (INFERRED).')
ACTIN_PLATE_VIEW = Construct([
    Segment('Forward extension from Fw_long', FW_LONG[:-len(FORWARD)], inferred=True),
    *ACTIN_WELL_VIEW,
    Segment('Plate reverse-primer extension', revcomp(PLATE_FIXED_ARM[:-len(WELL_PRIMER_ARM)]),
            inferred=True),
    Segment(f'{PLATE_ADAPTER[0]} plate index', revcomp(PLATE_INDEX_BASES), 'cbc',
            inferred=True, feature=plate_feature()),
    Segment('P7 reverse complement', revcomp(il.P7), inferred=True),
], name='Inferred plate-barcoded Actin amplicon exemplar')
if (PCR3.forward_hit.strand, PCR3.reverse_hit.strand) != ('bottom', 'top'):
    raise ValueError('The exemplar PCR3 primer footprints must face inward')
if ACTIN_PLATE_VIEW.top() != (
        FW_LONG + ACTIN_WELL_VIEW.top()[PCR3.forward_hit.end:PCR3.reverse_hit.start]
        + revcomp(PLATE_PRIMER.top())):
    raise ValueError('The exemplar PCR3 amplicon must retain both primer tails and the intervening tract')



def identity_components():
    sc=Scene()
    sc.strand('antibody',[Segment('Actin barcode1',ACTIN_BARCODE,feature=feature('scid.antibody','feature_barcode','fixed'))],label='source identity fragment')
    sc.strand('umi',[Segment('UMI','N'*UMI_NT,placeholder=True,feature=feature('scid.umi','umi','random'))],label='source UMI width')
    sc.strand('well',[well_view('a').segments[-2]],label='representative ID-seq well barcode (FLD0151)')
    sc.strand('plate',[ACTIN_PLATE_VIEW.segments[-2]],label='representative ID-seq plate index (adapter 25)')
    sc.note('antibody','Separate identity components; not a complete reporter or final library')
    return sc

def cleanup(g,key,template,label,kind=K.MOLECULAR):
    r=g.input(key+'_column','QIAquick PCR Purification Kit',K.SELECTION)
    out=g.product(key+'_kept',label,kind,state=template.state);w=g.product(key+'_waste','Unretained '+key+' material',K.WASTE)
    g.react(key,key.replace('_',' '),S.CLEANUP,((template,R.TEMPLATE),(r,R.SELECTION)),(out,w))
    g.discard(w,'Removed during column purification.');return out

def well_branch(g,key,forward,reverse,enzyme,nts,buffer,release):
    # Two symbolic input classes expose the actual plate pooling operation. No
    # experimental well IDs, barcode bases or study-specific cells are invented.
    cell=g.input(key+'_cell','Fixed, immunostained sorted single cell: illustrative well '+key,K.BIOLOGICAL,primary=True)
    release_conditions=g.input(key+'_release_conditions','7 µl Vapor-lock over the release buffer',K.CONDITION)
    released=g.product(key+'_released','DTT-released antibody DNA with co-present cellular material in well '+key,K.MOLECULAR,state=ACTIN_REPORTER_VIEW,inferred=True)
    g.react(key+'_release','Release antibody DNA tags by breaking the disulfide linkage',S.CHEMICAL_CONVERSION,
        ((cell,R.TEMPLATE),(release,R.STRUCTURAL),(release_conditions,R.CONDITION)),(released,))
    pre=g.product(key+'_preamplified','Un-cell-barcoded preamplified reporters in '+key,K.MOLECULAR,state=ACTIN_PREAMP_VIEW,inferred=True)
    carried_enzyme = g.product(key + '_carried_polymerase',
                               'Polymerase contribution carried from this well’s PCR1',
                               K.CATALYST)
    carried_nt = g.product(key + '_carried_dntps',
                           'Remaining PCR1 nucleotides in this well', K.MOLECULAR)
    g.react(key+'_preamp','INFERRED reporter placement — PCR1 preamplifies before well barcoding',S.PCR,
        ((released,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION)),(pre, carried_enzyme, carried_nt),geometry=PCR1)
    wellprimer = g.input(
        key + '_well_primer', WELL_PRIMERS[key][0] + ' well primer (representative ID-seq order)',
        K.OLIGO, state=well_primer(key), inferred=True, source=ID_SEQ_SD3)
    tagged = g.product(key + '_barcoded', 'Well-barcoded antibody reporters in well ' + key,
                       K.MOLECULAR, state=well_view(key), inferred=True)
    well_mix=g.input(key+'_well_mix','1 µl Herculase buffer with 0.2 µM forward and 0.2 µM well primer; 5 cycles',K.CONDITION)
    g.react(key+'_well_pcr','INFERRED reporter placement — PCR2 adds the well barcode',S.PCR,
        ((pre,R.TEMPLATE),(forward,R.STRUCTURAL),(wellprimer,R.STRUCTURAL),(carried_enzyme,R.CATALYST),(carried_nt,R.STRUCTURAL),(well_mix,R.CONDITION)),(tagged,),geometry=pcr2_geometry(key),reason='The forward and well primers arrive in the 1 µl PCR2 buffer/primer addition; polymerase and dNTPs are carried over from PCR1.')
    return tagged

def protocol_graph():
    g=ProtocolGraph('scID-seq — post-sort plate barcoding',authority=SOURCE,representation='illustrative_example',example_description='Two invented symbolic well classes illustrate the published per-well procedure and per-plate pooling. They are not experimental cells, barcode values or a reconstruction of occupied wells in a96well plate.')
    fw=g.input('forward','Forward amplification primer',K.OLIGO,state=Construct([Segment('forward',FORWARD)]))
    rv=g.input('reverse','Reverse amplification primer',K.OLIGO,state=Construct([Segment('reverse',REVERSE)]))
    enzyme=g.input('herculase','Herculase II Fusion DNA polymerase',K.CATALYST)
    nts=g.input('dntp','dNTPs',K.MOLECULAR)
    buffer=g.input('pcr1_buffer','4 µl per-well PCR1 mix: Herculase II, dNTPs, 5× Herculase buffer, 0.1 µM primers; 15 cycles',K.CONDITION)
    release=g.input('release_buffer','Release buffer with DTT (1 µl per well: 10 mM DTT, 15 mM Tris pH 8.8)',K.MOLECULAR)
    a=well_branch(g,'a',fw,rv,enzyme,nts,buffer,release);b=well_branch(g,'b',fw,rv,enzyme,nts,buffer,release)
    pooled=g.product('pooled','Pooled per-plate well-barcoded reporters',K.MOLECULAR,
                     state=ACTIN_WELL_VIEW, inferred=True)
    g.react('plate_pool','Pool well-specific products per plate',S.POOL,((a,R.TEMPLATE),(b,R.TEMPLATE)),(pooled,))
    aqueous = g.product('aqueous_pool', 'Pooled DNA after Vapor-lock removal', K.MOLECULAR,
                        state=pooled.state, inferred=True)
    oil = g.product('removed_vapor_lock', 'Removed Vapor-lock fraction', K.WASTE)
    g.react('remove_vapor_lock', 'Remove Vapor-lock from the pooled material', S.CLEANUP,
            ((pooled, R.TEMPLATE),), (aqueous, oil), changes_molecule=False)
    g.discard(oil, 'Separated from the pooled DNA before column purification.')
    clean=cleanup(g,'plate_cleanup',aqueous,'QIAquick-purified pooled DNA')
    exo=g.input('exonuclease','ExonucleaseI',K.CATALYST)
    treated=g.product('exo_treated','Pooled DNA after free-primer digestion',K.MOLECULAR,
                      state=clean.state,inferred=True)
    g.react('exo','Digest remaining primers with EXO1',S.DIGESTION,((clean,R.TEMPLATE),(exo,R.CATALYST)),(treated,))
    reclean=cleanup(g,'post_exo_cleanup',treated,'Repurified pooled DNA')
    long=g.input('fw_long','Fw_long primer',K.OLIGO,state=Construct([Segment('Fw_long',FW_LONG)]))
    plate = g.input('plate_reverse', PLATE_ADAPTER[0] + ' plate reverse primer (representative ID-seq order)',
                    K.OLIGO, state=PLATE_PRIMER, inferred=True, source=ID_SEQ_SD3)
    amplified = g.product('plate_amplified', 'Plate-barcoded library products', K.MOLECULAR,
                          state=ACTIN_PLATE_VIEW, inferred=True)
    final_enzyme=g.input('plate_enzyme','PCR3 polymerase (not named in the scID-seq PCR3 recipe)',K.CATALYST)
    final_nt=g.input('plate_nt','PCR3 dNTPs (dose not printed)',K.MOLECULAR)
    final_buffer=g.input('plate_buffer','20 µl PCR3 with 0.1 µM plate barcoding primers; 5 cycles (buffer not named)',K.CONDITION)
    g.react('plate_pcr','INFERRED exemplar — add plate identity by PCR',S.PCR,
        ((reclean,R.TEMPLATE),(long,R.STRUCTURAL),(plate,R.STRUCTURAL),(final_enzyme,R.CATALYST),(final_nt,R.STRUCTURAL),(final_buffer,R.CONDITION)),(amplified,),
        geometry=PCR3)
    lib=cleanup(g,'final_cleanup',amplified,'Purified scID protein-reporting library (expected ~185 bp)',K.LIBRARY)
    qc=g.product('final_qc','Analytical material for agarose or BioAnalyzer',K.QC)
    retained=g.product('retained_library','Library retained after analytic selection',K.LIBRARY,
                       state=lib.state,inferred=True)
    g.react('select_qc','Reserve source library-characterization material',S.SPLIT,((lib,R.TEMPLATE),),(qc,retained),changes_molecule=False)
    g.mark_terminal(Terminal(qc.id,Disposition.QC,'The expected 185 bp product is checked by gel or BioAnalyzer.'))
    loading=g.product('loading_aliquot','Sequencing loading aliquot',K.LIBRARY,
                      state=retained.state,inferred=True)
    remainder=g.product('library_remainder','Untransferred library stock',K.LIBRARY,
                        state=retained.state,inferred=True)
    g.react('select_loading','Select library contribution for sequencing',S.SPLIT,((retained,R.TEMPLATE),),(loading,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'No whole-stock loading or returned QC material is assumed.'))
    g.sequence(loading,SequencingPlan(acquisition='unspecified',
        limitation='The source states NextSeq 500 and bcl2fastq and describes antibody, UMI and well-anchor analysis; it does not print read lengths, the plate-index read or sequencing primers.'))
    g.declare_reviewed_scope(('dntp','pcr1_buffer','a_release_conditions','b_release_conditions','a_well_mix','b_well_mix','plate_enzyme','plate_nt','plate_buffer','select_qc','final_qc','select_loading','loading_aliquot','library_remainder','forward','reverse','herculase','release_buffer',
        'a_cell','a_released','a_release','a_preamplified','a_preamp','a_well_primer','a_barcoded','a_well_pcr',
        'b_cell','b_released','b_release','b_preamplified','b_preamp','b_well_primer','b_barcoded','b_well_pcr',
        'pooled','plate_pool','remove_vapor_lock','aqueous_pool','removed_vapor_lock','plate_cleanup_column','plate_cleanup_kept','plate_cleanup_waste','plate_cleanup',
        'exonuclease','exo_treated','exo','post_exo_cleanup_column','post_exo_cleanup_kept','post_exo_cleanup_waste','post_exo_cleanup',
        'fw_long','plate_reverse','plate_amplified','plate_pcr','final_cleanup_column','final_cleanup_kept','final_cleanup_waste','final_cleanup'),SOURCE)
    return g.require_publishable()

def render_page():
    from protocol_views import assemble_page, OligoEntry, OligoSection
    graph = protocol_graph()
    library = graph.materials["loading_aliquot"].state
    orders = OligoSection("Source amplification primer orders", (
        OligoEntry("Forward", (Segment("Forward", FORWARD),)),
        OligoEntry("Reverse", (Segment("Reverse", REVERSE),)),
        OligoEntry("Fw_long", (Segment("Fw_long", FW_LONG),)),
    ))
    readout = sp.read_spec_table([
        sp.read_spec("Sequencing output", "not printed",
                     "NextSeq 500 antibody DNA reporters. Processing identifies the antibody, "
                     "15-base UMI and well anchor.", "extract"),
    ], "The predecessor workbook reports physical 10-base well and six-base plate "
       "identifier regions. Those widths do not assign instrument cycles, loaded "
       "sequencing primers or chosen study indexes.")
    return assemble_page(graph, (
        head("scID-seq — single-cell protein reporters"),
        '<div class="wrap" data-protocol-complete="true"><h1>scID-seq</h1>',
        '<p class="research-notes"><a href="01_scid_seq.html">Research notes</a></p>',
        info('<a href="https://doi.org/10.1016/j.isci.2018.11.009">Published scID-seq article, Transparent Methods and Table S1</a>'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Sequenced antibody DNA reporters estimate antibody signal for each '
        'sorted epidermal cell. The UMI groups repeated copies of one reporter.</p>',
        readout,
        panel(duplex_rows(library, label="Actin reporter exemplar"), cls="long",
              caption="Inferred Actin reporter library. The antibody barcode and "
                      "UMI come from the reporter. The well barcode and plate identifier "
                      "together assign the cell; the shown well and plate members are representative ID-seq orders. "
                      "The source does not print instrument read directions."),
        '<h2>How the reads are built</h2>',
        '<p>Release exposes the reporter DNA from the antibody. The first PCR '
        'copies the reporter tract, the second adds a well barcode, and the plate '
        'PCR adds the plate identifier after pooling. The Actin order follows the '
        'matching ID-seq FLD0001 tract as an inference. The two illustrative wells use the first two '
        'ordered ID-seq well primers and the plate uses ID-seq plate adapter 25.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("a_barcoded", "a_cell"),
                        ("plate_amplified", "post_exo_cleanup_kept")),
        ),
        '<details><summary>Oligo orders and identity reference</summary>', orders,
        panel(identity_components().rows(), caption="Source antibody and UMI identity components "
              "and representative ID-seq well/plate members. The study does not print which members each cell received."),
        '</details>',
        '<details><summary>Stock and fragment checks</summary>',
        info("PCR2 uses carried enzyme and nucleotides with the added buffer/primer mix. "
             "The PCR3 recipe does not name its polymerase or buffer. "
             "The source checks an expected 185-bp library by agarose or BioAnalyzer."),
        '</details></div>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph();c('Protein-only scID output',len(g.sequencing),1)
    c('Preamplification precedes well barcoding',g.steps['a_well_pcr'].inputs[0].material,'a_preamplified')
    c('Pool occurs only after well barcoding',[p.material for p in g.steps['plate_pool'].inputs],['a_barcoded','b_barcoded'])
    from storage import sources_root
    folder=sources_root()/Path(__file__).resolve().parents[1].name
    p=folder/'j.isci.2018.11.009_supp_mmc1.pdf.txt'
    if p.exists():
        text=''.join(p.read_text().split())
        for seq in (FORWARD,REVERSE,FW_LONG):c('Transparent Methods transcription '+seq,seq in text)
    else:c.skip('Primer transcription','External Transparent Methods unavailable')
    p=folder/'j.isci.2018.11.009_supp_mmc2.xlsx.txt'
    if p.exists():c('TableS1 Actin barcode1 mapping',ACTIN_BARCODE+'\t1\t1\tActin' in p.read_text())
    else:c.skip('Antibody barcode transcription','External TableS1 unavailable')
    sd3=sources_root()/'id-seq__10.1038+s41467-018-04761-0'/'s41467-018-04761-0_supp_41467_2018_4761_MOESM6_ESM.xlsx.txt'
    if sd3.exists():
        text=sd3.read_text()
        for name,seq in (*WELL_PRIMERS.values(),PLATE_ADAPTER):
            c('ID-seq Supplementary Data 3 transcription '+name,f'{name}\t' in text and f'\t{seq}\t' in text,True)
    else:c.skip('ID-seq well/plate transcription','External ID-seq Supplementary Data 3 unavailable')
    c('symbolic wells are explicitly illustrative',g.representation,'illustrative_example')
    c('source DTT is molecular, not only a condition',any(p.material=='release_buffer' and p.role is R.STRUCTURAL for p in g.steps['a_release'].inputs),True)
    for key in ('a', 'b'):
        inherited = {key + '_carried_polymerase', key + '_carried_dntps'}
        downstream = {p.material for p in g.steps[key + '_well_pcr'].inputs}
        c(f'PCR2 in well {key} uses its own carried PCR1 supply',
          inherited <= set(g.steps[key + '_preamp'].outputs) & downstream, True)
        c(f'PCR2 in well {key} consumes the representative PCR1 product',
          g.steps[key + '_well_pcr'].geometry.template is
          g.materials[g.steps[key + '_well_pcr'].inputs[0].material].state, True)
    c('post-purification PCR3 does not presume enzyme carryover',any(p.material=='herculase' for p in g.steps['plate_pcr'].inputs),False)
    c('final assay material terminates analytically',g.terminals['final_qc'].disposition,Disposition.QC)
    c('untransferred stock survives sequencing',g.terminals['library_remainder'].disposition,Disposition.UNRESOLVED)
    c.report(exit_on_fail=True)
