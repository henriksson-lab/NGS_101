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
PCR2_FORWARD = PCRGeometry.regional(
    ACTIN_PREAMP_VIEW, PCRPrimer("Forward", FORWARD, len(FORWARD)),
    reverse_pool="ID-seq well-barcode reverse primer set",
    reverse_region="Reverse primer footprint",
    statement="The local PCR2 protocol reuses the forward primer. The cited ID-seq "
              "well primers share the PCR1 reverse footprint and carry different 5′ tails; "
              "the study does not identify a specific well primer in this example.")


# Published ID-seq Supplementary Data 3, ordered sequences and component columns
# in well_barcode and plate_barcode_adapter. Only the common arms are fixed here.
PLATE_FIXED_ARM = il.TRUSEQ_READ2[:-1]
WELL_PRIMER_ARM = PLATE_FIXED_ARM[-19:]
WELL_BARCODE = Segment('Unassigned 10-base well barcode', 'N' * 10, placeholder=True,
                       inferred=True, feature=feature('scid.cell.well', 'cell_barcode',
                       'combinatorial', group='scid.cell', part='well'))
WELL_TAIL = Segment('PCR2-derived plate-primer site', revcomp(WELL_PRIMER_ARM), inferred=True)
ACTIN_WELL_VIEW = Construct([*ACTIN_PCR1_TRACT, WELL_BARCODE, WELL_TAIL],
                            name='Well-barcoded Actin PCR2 exemplar')
PLATE_INDEX = Segment('Unassigned 6-base plate index', 'N' * 6, placeholder=True,
                       inferred=True, feature=feature('scid.cell.plate', 'cell_barcode',
                       'combinatorial', group='scid.cell', part='plate'))
PLATE_PRIMER = Construct([
    Segment('P7 arm', il.P7, inferred=True),
    PLATE_INDEX,
    Segment('Fixed arm of the plate reverse primer', PLATE_FIXED_ARM, inferred=True),
], name='Plate-primer family pattern')
PCR3 = PCRGeometry.exact(
    ACTIN_WELL_VIEW, PCRPrimer('Fw_long', FW_LONG, len(FORWARD)),
    PCRPrimer('Plate reverse primer family', PLATE_PRIMER.top(), len(WELL_PRIMER_ARM),
              inferred=True),
    statement='The selected PCR2 exemplar carries the shared fixed plate-primer '
              'site. Paired footprints are computed while the well and plate '
              'members and occupancy are unassigned.')
ACTIN_PLATE_VIEW = Construct([
    Segment('Forward extension from Fw_long', FW_LONG[:-len(FORWARD)], inferred=True),
    *ACTIN_WELL_VIEW,
    Segment('Plate reverse-primer extension', revcomp(PLATE_FIXED_ARM[:-len(WELL_PRIMER_ARM)]),
            inferred=True),
    PLATE_INDEX,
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
    sc.strand('well',[WELL_BARCODE],label='placement/length unassigned')
    sc.strand('plate',[PLATE_INDEX],label='placement/length unassigned')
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
    cell=g.input(key+'_cell','Source-fixed immunostained single cells: symbolic well class '+key,K.BIOLOGICAL,primary=True)
    release_conditions=g.input(key+'_release_conditions','Source7uLVaporlock over releasebuffer; molecular sideproducts unassembled',K.CONDITION)
    released=g.product(key+'_released','DTT-released antibody DNA with copresent cellular/protein material unassembled in '+key,K.MOLECULAR,state=ACTIN_REPORTER_VIEW,inferred=True)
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
        key + '_well_primer', 'Well-specific member unassigned; common reverse primer pattern',
        K.OLIGO, state=Construct([Segment('Fixed well-primer 5′ arm', WELL_PRIMER_ARM, inferred=True),
                                  WELL_BARCODE, Segment('Fixed well-primer 3′ arm', REVERSE)],
                                 name='Well-primer family pattern'), inferred=True)
    tagged = g.product(key + '_barcoded', 'Well-barcoded antibody reporters in ' + key,
                       K.MOLECULAR, state=ACTIN_WELL_VIEW, inferred=True)
    well_mix=g.input(key+'_well_mix','ActualsourcePCR2addition:1uL Herculasebuffer/forward/reversewellprimer mix; enzyme/dNTP carryover fromPCR1',K.CONDITION)
    g.react(key+'_well_pcr','INFERRED reporter placement — PCR2 adds the well barcode',S.PCR,
        ((pre,R.TEMPLATE),(forward,R.STRUCTURAL),(wellprimer,R.STRUCTURAL),(carried_enzyme,R.CATALYST),(carried_nt,R.STRUCTURAL),(well_mix,R.CONDITION)),(tagged,),geometry=PCR2_FORWARD,reason='Forward/wellprimer ports are componentviews of the actual1uLfreshPCR2buffer/primeraddition; enzyme/dNTPs refer to carriedPCR1inventory, not fresh extra reagent doses.')
    return tagged

def protocol_graph():
    g=ProtocolGraph('scID-seq — post-sort plate barcoding',authority=SOURCE,representation='illustrative_example',example_description='Two invented symbolic well classes illustrate the published per-well procedure and per-plate pooling. They are not experimental cells, barcode values or a reconstruction of occupied wells in a96well plate.')
    fw=g.input('forward','Source forward amplification primer',K.OLIGO,state=Construct([Segment('forward',FORWARD)]))
    rv=g.input('reverse','Source reverse amplification primer',K.OLIGO,state=Construct([Segment('reverse',REVERSE)]))
    enzyme=g.input('herculase','Actual HerculaseII Fusion polymerase supply for sourcePCR1; reused catalytic view inPCR2, not a fresh addition',K.CATALYST)
    nts=g.input('dntp','Actual separately supplied dNTP inventory in4uLperwellPCR1mix; PCR2carryover',K.MOLECULAR)
    buffer=g.input('pcr1_buffer','Source5xHerculasebuffer component of4uLperwellPCR1mix',K.CONDITION)
    release=g.input('release_buffer','Actual source1uL perwell releasebuffer:10mMDTT in15mMTris,pH8.8',K.MOLECULAR)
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
    long=g.input('fw_long','Source Fw_long primer',K.OLIGO,state=Construct([Segment('Fw_long',FW_LONG)]))
    plate = g.input('plate_reverse', 'Plate reverse primer family; selected index unassigned',
                    K.OLIGO, state=PLATE_PRIMER, inferred=True)
    amplified = g.product('plate_amplified', 'Plate-barcoded library products', K.MOLECULAR,
                          state=ACTIN_PLATE_VIEW, inferred=True)
    final_enzyme=g.input('plate_enzyme','FreshPCR3polymerase supply; identity/formulation unassigned in selected20uL source recipe',K.CATALYST)
    final_nt=g.input('plate_nt','RequiredPCR3nucleotide supply; packaging/dose unassigned',K.MOLECULAR)
    final_buffer=g.input('plate_buffer','PCR3buffer supply; formulation/packaging unassigned',K.CONDITION)
    g.react('plate_pcr','INFERRED exemplar — add plate identity by PCR',S.PCR,
        ((reclean,R.TEMPLATE),(long,R.STRUCTURAL),(plate,R.STRUCTURAL),(final_enzyme,R.CATALYST),(final_nt,R.STRUCTURAL),(final_buffer,R.CONDITION)),(amplified,),
        geometry=PCR3)
    lib=cleanup(g,'final_cleanup',amplified,'Purified scID protein-reporting library (source expected~185bp)',K.LIBRARY)
    qc=g.product('final_qc','Analytical material for sourceagarose/BioAnalyzer; amounts unassigned',K.QC)
    retained=g.product('retained_library','Library retained after analytic selection',K.LIBRARY,
                       state=lib.state,inferred=True)
    g.react('select_qc','Reserve source library-characterization material',S.SPLIT,((lib,R.TEMPLATE),),(qc,retained),changes_molecule=False)
    g.mark_terminal(Terminal(qc.id,Disposition.QC,'Expected185bp checked by sourcegel/BioAnalyzer; assaysetup/aliquot amounts outside this preparation model.'))
    loading=g.product('loading_aliquot','Selected sequencing loading aliquot; volume unassigned',K.LIBRARY,
                      state=retained.state,inferred=True)
    remainder=g.product('library_remainder','Untransferred library stock; amount unassigned',K.LIBRARY,
                        state=retained.state,inferred=True)
    g.react('select_loading','Select library contribution for sequencing',S.SPLIT,((retained,R.TEMPLATE),),(loading,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'No whole-stock loading or returned QC material is assumed.'))
    g.sequence(loading,SequencingPlan(acquisition='unspecified',
        limitation='NextSeq500 and bcl2fastq stated; antibody/UMI/well anchor analysis described. Read lengths, plate index placement and full priming geometry remain unassigned.'))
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
        sp.read_spec("Sequencing output", "unassigned",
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
                      "together assign the cell. Exact instrument read directions remain open."),
        '<h2>How the reads are built</h2>',
        '<p>Release exposes the reporter DNA from the antibody. The first PCR '
        'copies the reporter tract, the second adds a well barcode, and the plate '
        'PCR adds the plate identifier after pooling. The Actin order follows the '
        'matching ID-seq FLD0001 tract as an inference. The well classes are symbolic.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("a_barcoded", "a_cell"),
                        ("plate_amplified", "post_exo_cleanup_kept")),
        ),
        '<details><summary>Oligo orders and identity reference</summary>', orders,
        panel(identity_components().rows(), caption="Source antibody and UMI identity components "
              "and distinct well/plate regions. Individual study members remain open."),
        '</details>',
        '<details><summary>Stock and fragment checks</summary>',
        info("PCR2 uses carried enzyme and nucleotides with the added buffer/primer mix. "
             "Fresh PCR3 reaction supplies remain partly unassigned in the inspected recipe. "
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
