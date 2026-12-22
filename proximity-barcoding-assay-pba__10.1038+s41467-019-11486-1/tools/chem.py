"""Published PBA route and inferred Illumina library for the serum exosome deposit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,DepositedReadLayout,Terminal,Disposition,SourceCoverage
from chemdraw import Construct,Scene,Segment,feature,complement_segments,revcomp,MolecularState,Workflow,workflow_panel
from protocol_model import role,closed_circle
from dataclasses import replace
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from circular import CircularizationGeometry
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
import seqprimers as sp
TITLE='Proximity barcoding assay: selected exosome route'
AUTHORITY='PublishedPMC6710248 mainMethods163–187/Fig1; publishedSI MOESM1 Note1/Table1 originalp11. Two selected originals; no full linked-source or absence audit.'
# Source Ab1 whole ordering is authoritative; exact feature boundaries are declared separately.
AB1='AAGCGTGTGATTCCTAGTAATGAACAATGG'+'N'*8+'TGCTATTATGATGTCTCAGGT'
PADLOCK='GCTATTATGATGTCTCAGGU'+'N'*15+'AGAUCGGAAGAGCGTCGTGTAGGGAAAGAGTGTCTAGTGCTGGATGATCGTCC'
TEMPLATE='CTGAGACATCATAATAGCGGACGATCATCCAGCACT'
BLOCK='CTAGTGCTGGATGATCGTCC'+'U'*5
UNIVERSAL_1='ACACTCTTTCCCTACACGAC'

# Supplementary Table 1 unstarred orders and Figshare 14808791 header pair.
UNIVERSAL_2_ARM = "GCGTGTGATTCCTAGTAATG"
UNIVERSAL_2 = TRUSEQ_READ2 + UNIVERSAL_2_ARM
D506, D703 = "TAATCTTA", "AATGAGCG"
D506_ORDER = P5 + D506 + UNIVERSAL_1
D703_ARM = "GTGACTGGAGTTCAGACGTGT"
D703_ORDER = P7 + D703 + D703_ARM
FIGSHARE = "https://figshare.com/articles/dataset/FASTQ_files/7956023"
SERUM_READS = ("Read 1", "Index 1 (i7)", "Index 2 (i5)")
SERUM_LENGTHS = dict(zip(SERUM_READS, (76, 8, 8)))
SERUM_PRIMERS = tuple(sp.TRUSEQ[key] for key in ("R1", "I1", "I2"))


def representative_amplicons(reporter):
    """Infer compatible unstarred primer use from both source orders and the deposit."""
    first = conditional_universal_contact(reporter).product("Universal primer 1 extension")
    universal2 = Construct((Segment("Read 2 arm", TRUSEQ_READ2, "r2"),
                            Segment("Reporter universal contact", UNIVERSAL_2_ARM)),
                           name="Universal primer 2")
    other = PrimerExtension(first, universal2, len(UNIVERSAL_2_ARM),
                            "The Universal primer 2 contact matches the first copied strand.")
    amp = Construct(complement_segments(other.product("Universal primer 2 extension").segments, ""),
                    name="Universal primer amplification product")
    amp = Construct(
        tuple(replace(part, name=part.name.replace("5′ / ", "").rstrip("'")) for part in amp),
        name=amp.name,
    )
    i5 = Segment("D506 i5", D506, "cbc", feature=feature("pba.i5", "sample_index", "fixed"))
    i7 = Segment("D703 i7", D703, "cbc", feature=feature("pba.i7", "sample_index", "fixed"))
    indexed = Construct((Segment("P5", P5, "p5"), i5, *amp,
                         *complement_segments((Segment("P7", P7, "p7"), i7), "")),
                        name="Inferred serum exosome sequencing library")
    return amp, indexed


def selected_index_geometry(template, forward, reverse, contacts, message):
    return PCRGeometry.exact(
        template, PCRPrimer(forward.label, forward.state.top(), anneal_nt=contacts[0]),
        PCRPrimer(reverse.label, reverse.state.top(), anneal_nt=contacts[1]),
        statement=message,
    )


def inventory(name):
    sc=Scene()
    if name=='ab1':
        # Table1 original PDFp10 underlines the eight-base proteinTag; p11 names that convention.
        fixed=AB1.split('N')[0]
        parts=[Segment('source_Ab1_common_5',fixed[:-8]),Segment('Ab1 proteinTag',fixed[-8:],feature=feature('pba.ab1.protein','feature_barcode','fixed',note='Underlined source Ab1 proteinTag; actual antibody assignment not selected')),Segment('moleculeTag','N'*8,placeholder=True,feature=feature('pba_molecule','umi','random')),Segment('common_arm',AB1.split('N')[-1])];mod5='thiol-MC6-D'
    elif name=='padlock':parts=[Segment('padlock_start',PADLOCK[:20]),Segment('complexTag','N'*15,placeholder=True,feature=feature('pba_complex','molecular_complex_barcode','random')),Segment('padlock_rest',PADLOCK[35:])];mod5='P'
    else:parts=[Segment(name,{'template':TEMPLATE,'block':BLOCK}[name],note='Five terminalUare2primeO-methylRNA'if name=='block'else'Source ligationtemplate andRCAprimer')];mod5=''
    sc.strand(name,parts,mod5=mod5);return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('exosomes','Isolated exosome stock (isolation method upstream of this page)',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,stock,product,extra=(),state=None):
        nonlocal x
        condition=g.input(key+'_stock',stock,K.CONDITION)
        ins=[(x,R.TEMPLATE),(condition,R.CONDITION),*extra];kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,ins,(y,),**kw);x=y
    def wash(key,label,*,state=None,buffer=None):
        nonlocal x
        b=g.input(key+'_buffer',buffer or label,K.CONDITION);y=g.product(key+'_kept','Retained preparation after washing (recovery not reported)',K.MOLECULAR,state=state);w=g.product(key+'_waste','Wash and cleanup fractions not retained',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Removed by the physical workup; not a perfect molecular selection.');x=y
    # Independent reagent preparation; no biological substrate defaults borrowed.
    pad=g.input('padlock','Padlock oligo carrying the 15-base random complexTag',K.OLIGO,state=inventory('padlock'),chemical_state={'five_prime':'P','literal_U_positions_1based':(20,39),'scope':'U letters retained as printed in Table 1; Table 1 does not specify the backbone chemistry at those positions'})
    t=g.input('template','Ligation template (later the RCA primer)',K.OLIGO,state=inventory('template'));lig=g.input('circle_ligase','T4 DNA ligase',K.CATALYST);circle=g.product('circle_mix','Circularized padlock with its ligation template and unligated companions',K.MOLECULAR)
    g.react('circle','Circularize the padlock on its ligation template',S.CIRCULARIZATION,((pad,R.TEMPLATE),(t,R.STRUCTURAL),(lig,R.CATALYST),(g.input('circle_atp','ATP for ligation',K.MOLECULAR),R.STRUCTURAL),(g.input('circle_buffer','1× phi29 buffer (10 mM Mg-acetate, 66 mM K-acetate, 0.1% Tween 20, 1 mM DTT), 1 mM ATP, 0.01 U/µl T4 ligase, 100 nM padlock and template; 37 °C for 30 min',K.CONDITION),R.CONDITION)),(circle,),geometry=CircularizationGeometry.known('splinted single-strand ligation',statement='The published Methods ligate the 5′-phosphorylated padlock on the supplied ligation template; Table 1 prints both whole oligos. The page does not assemble the full paired closure or claim a yield.'))
    exo=g.input('exonucleases','Exonuclease I and exonuclease III',K.CATALYST);dig=g.product('circle_enriched','Exonuclease-treated circle mixture (the Methods do not report which linear oligos or fragments survive)',K.MOLECULAR);g.react('exo','Deplete unligated padlock with exonucleases',S.DIGESTION,((circle,R.TEMPLATE),(exo,R.CATALYST),(g.input('exo_condition','0.2 U/µl Exo I and 2 U/µl Exo III; 37 °C for 30 min, then 85 °C for 20 min',K.CONDITION),R.CONDITION)),(dig,))
    adj=g.input('primer_adjustment','RCA primer (the same oligo as the ligation template), brought to 100 nM',K.OLIGO,state=inventory('template'));b=g.input('reanneal_condition','37 °C for 20 min',K.CONDITION);templ=g.product('rca_template','Circles with reannealed RCA primer',K.MOLECULAR);primer=g.product('retained_rca_primer','RCA primer present in the same tube',K.OLIGO,state=inventory('template'));g.react('reanneal','Reanneal the RCA primer to the circles',S.HYBRIDIZATION,((dig,R.TEMPLATE),(adj,R.STRUCTURAL),(b,R.CONDITION)),(templ,primer))
    phi=g.input('phi29','phi29 DNA polymerase',K.CATALYST);rca=g.product('rca_reaction','Uracil-containing RCA products with their companions',K.MOLECULAR);g.react('rca','Rolling-circle amplification with dUTP in place of dTTP',S.EXTENSION,((templ,R.TEMPLATE),(primer,R.STRUCTURAL),(phi,R.CATALYST),(g.input('rca_nts','d(A,U,G,C)TP nucleotides',K.MOLECULAR),R.STRUCTURAL),(g.input('rca_condition','0.1 U/µl phi29 with 1 mM each d(A,U,G,C)TP; 37 °C for 10 min',K.CONDITION),R.CONDITION)),(rca,))
    h=g.input('rca_heat','65 °C for 10 min',K.CONDITION);rcastock=g.product('rca_stock','Heat-terminated RCA stock',K.MOLECULAR);g.react('rca_stop','Stop RCA by heat',S.THERMAL_TREATMENT,((rca,R.TEMPLATE),(h,R.CONDITION)),(rcastock,));take=g.product('rca_selected','RCA product aliquot taken for binding',K.MOLECULAR);rem=g.product('rca_remainder','RCA stock kept back',K.MOLECULAR);g.react('rca_aliquot','Take an RCA aliquot for binding',S.SPLIT,((rcastock,R.TEMPLATE),),(take,rem));g.mark_terminal(Terminal(rem.id,Disposition.STORED,'Stored RCA stock not used in this preparation.'))
    probes=g.input('probe_pool','Pool of 40 antibody–oligo conjugates against 38 proteins',K.MOLECULAR,chemical_state={'pool_protein_identifier':feature('pba.protein','feature_barcode','unknown',note='Ab1 proteinTag position from the Table 1 underlining; Table 1 does not map tags to individual antibodies')})
    op('stain','Bind antibody–oligo conjugates to exosomes',S.BINDING,'PBA buffer with salmon sperm DNA and BSA, 20 nM each conjugate; 4 °C overnight','Exosomes with bound and free antibody–oligo conjugates',((probes,R.STRUCTURAL),))
    selected=g.product('one_ul','Stained-complex aliquot taken forward',K.MOLECULAR);left=g.product('stain_remainder','Stained stock kept back',K.MOLECULAR);g.react('stain_aliquot','Take an aliquot forward',S.SPLIT,((x,R.TEMPLATE),),(selected,left));g.mark_terminal(Terminal(left.id,Disposition.STORED,'Stock not used further in this preparation.'));x=selected
    op('dilute','Dilute the stained complexes',S.GENERIC,'1 µl complexes into 25 µl PBA buffer (as written)','Diluted complex stock')
    aliquot=g.product('capture_20ul','Diluted complexes taken to capture',K.MOLECULAR);left=g.product('dilution_remainder','Dilution kept back',K.MOLECULAR);g.react('capture_aliquot','Take an aliquot to capture',S.SPLIT,((x,R.TEMPLATE),),(aliquot,left));g.mark_terminal(Terminal(left.id,Disposition.STORED,'Untransferreddilution'));x=aliquot
    ctb=g.input('ctb_wells','Streptavidin-coated tube carrying biotinylated cholera toxin B',K.SELECTION);b=g.input('capture_condition','15 min at room temperature',K.CONDITION);y=g.product('captured','CTB-captured exosomes with bound conjugates',K.MOLECULAR);w=g.product('uncaptured','Material not captured',K.WASTE);g.react('capture','Capture exosomes on cholera toxin B',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(ctb,R.SELECTION),(b,R.CONDITION)),(y,w));g.discard(w,'Uncaptured material leaves the preparation.');x=y;wash('wash1','Wash the captured exosomes',buffer='2 × 100 µl washing buffer')
    block=g.input('block','Blocking oligo',K.OLIGO,state=inventory('block'),chemical_state={'terminal':'mUmUmUmUmU','scope':'2′-O-methyl RNA bases, not deoxyuridine'})
    bound = proximity_copy_scene(extended=False)
    op('bind_rca','Hybridize RCA products and blocking oligo to the reporters',S.HYBRIDIZATION,'25 µl RCA product at 1 nM with 500 nM blocking oligo; 37 °C for 15 min','Reporters hybridized to RCA products',((take,R.STRUCTURAL),(block,R.STRUCTURAL)),state=bound)
    wash('wash2','Wash away unbound RCA products',state=bound,buffer='2 × 100 µl washing buffer')
    # Both annealed components already belong to the washed preparation.
    ext=g.input('t4polymerase','T4 DNA polymerase',K.CATALYST)
    nts=g.input('extension_nts','dNTPs for extension',K.MOLECULAR)
    y=g.product('extended','Reporters extended across the complexTag',K.MOLECULAR,state=proximity_copy_scene(extended=True))
    g.react('extend','Extend reporters on the hybridized RCA products',S.EXTENSION,((x,R.TEMPLATE),(ext,R.CATALYST),(nts,R.STRUCTURAL),(g.input('extension_condition','1.25 U T4 DNA polymerase and 100 µM dNTPs in 25 µl buffer; room temperature for 15 min',K.CONDITION),R.CONDITION)),(y,))
    x=y
    wash('wash3', 'Wash the extended reporters before amplification', state=x.state)
    # Explicit components of each single source bulk addition, not extra additions.
    def bulk(key, label, enzyme=False, orders=None):
        stock=g.input(key+'_bulk',label,K.MOLECULAR)
        forward = Construct((Segment(orders[0][0], orders[0][1]),)) if orders else None
        reverse = Construct((Segment(orders[1][0], orders[1][1]),)) if orders else None
        f = g.product(key + '_forward', orders[0][0] if orders else "Forward primer component",
                      K.OLIGO, state=forward, inferred=orders is not None)
        r = g.product(key + '_reverse', orders[1][0] if orders else "Reverse primer component",
                      K.OLIGO, state=reverse, inferred=orders is not None)
        b=g.product(key+'_buffer','Actual buffer and co-present dNTP/dye/DMSO molecular inventory from same bulk addition; no fresh duplicate dose or unspecified recipe inferred',K.MOLECULAR)
        outs=[f,r,b];enz=ung=None
        if enzyme:
            enz = g.product(key+'_enzyme', 'Phusion component of the same PCR mix', K.CATALYST)
            ung = g.product(key+'_ung', 'Uracil-DNA glycosylase component of the same PCR mix', K.CATALYST)
            outs.extend((enz, ung))
        g.react(key+'_components','Identify the components of one added mix',S.GENERIC,((stock,R.TEMPLATE),),outs,changes_molecule=False)
        return f,r,b,enz,ung
    f,r,b,enz,ung = bulk(
        'first_mix', '30 μL Phusion/UNG PCR mix with the two reporter primers', True,
        (("Candidate Universal primer 2", UNIVERSAL_2), ("Candidate Universal primer 1", UNIVERSAL_1)),
    )
    reporter = Scene()
    reporter.strand('reporter', x.state.strands['reporter'].segs,
                    label='INFERRED — extended Ab1 reporter region', mod5='thiol-MC6-D')
    reporter.strand('RCA-derived material', [
        Segment('Uracil-containing RCA precursor and processing products',
                '[RCA-derived material after UNG]', placeholder=True),
    ], label='Separate RCA-derived material still in the PCR well')
    reporter.note('reporter', 'The copied reporter and the RCA-derived substrate remain separate '
                  'molecules. The site occupancy and extent of processing are open.')
    treated = g.product('ung_treated', 'UNG-treated preparation with extended reporters and RCA companions',
                        K.MOLECULAR, state=reporter)
    carried_forward = g.product('ung_carried_forward', 'Forward primer carried in the same well',
                                K.OLIGO, state=f.state)
    carried_reverse = g.product('ung_carried_reverse', 'Reverse primer carried in the same well',
                                K.OLIGO, state=r.state)
    carried_polymerase = g.product('ung_carried_phusion', 'Phusion carried in the same well',
                                   K.CATALYST)
    carried_mix = g.product('ung_carried_mix', 'Other amplification mix components carried in the same well',
                            K.MOLECULAR)
    g.react('ung_treatment', 'Digest uracil-containing RCA material with UNG in the assembled PCR mix',
            S.CHEMICAL_CONVERSION, ((x,R.TEMPLATE),(ung,R.CATALYST),(f,R.STRUCTURAL),
                                    (r,R.STRUCTURAL),(enz,R.CATALYST),(b,R.STRUCTURAL),
                                    (g.input('ung_condition', '37 °C for 15 min', K.CONDITION),
                                     R.CONDITION)),
            (treated,carried_forward,carried_reverse,carried_polymerase,carried_mix))
    amplified, indexed = representative_amplicons(reporter.strands['reporter'].segs)
    y = g.product('pcr_product', 'Amplified extension products in the PCR reaction',
                  K.MOLECULAR, state=amplified, chemical_state=amplified, inferred=True)
    g.react('pcr', 'Amplify the extended reporters with the two universal primers', S.PCR,
            ((treated,R.TEMPLATE),(carried_polymerase,R.CATALYST),
             (carried_forward,R.STRUCTURAL),(carried_reverse,R.STRUCTURAL),
             (carried_mix,R.STRUCTURAL),
             (g.input('pcr_program', '95 °C for 2 min, then 30 cycles of 95 °C 15 s, '
                      '60 °C 30 s and 72 °C 30 s', K.CONDITION), R.CONDITION)), (y,),
            geometry=StrandPCRGeometry(
                treated.state,
                (PCRStrandContact('reporter', carried_reverse.id, carried_reverse.state,
                                  len(UNIVERSAL_1)),),
                'INFERRED: Universal primer 1 makes the first copy from the extended reporter. '
                'Universal primer 2 binds that new copy. The unstarred orders and the observed '
                'serum read support this geometry. The Methods use different primer names.',
            ))
    x = y
    take=g.product('index_1ul','Amplification reaction aliquot taken to index PCR',K.MOLECULAR,state=x.state);left=g.product('pcr_remainder','Amplification reaction kept back',K.MOLECULAR,state=x.state);g.react('index_aliquot','Take an aliquot forward',S.SPLIT,((x,R.TEMPLATE),),(take,left));g.mark_terminal(Terminal(left.id,Disposition.STORED,'Amplification reaction not used further.'));x=take
    def retained(key):
        nonlocal x
        template=g.product(key+'_template','DNA carried in the transferred reaction',K.MOLECULAR,state=x.state)
        enz=g.product(key+'_retained_enzyme','Phusion and UNG carried over from the previous reaction',K.CATALYST)
        g.react(key+'_carryover_components','Identify components carried over in the transfer',S.GENERIC,((x,R.TEMPLATE),),(template,enz),changes_molecule=False);x=template;return enz
    enz=retained('index')
    f,r,b,_,_ = bulk(
        'index_mix', '10 μL index PCR mix with fwd-index and rev-index',
        orders=(("Candidate P5-D506", D506_ORDER), ("Candidate P7-D703", D703_ORDER)),
    )
    y = g.product('index_product', 'Indexed serum reporter and retained reaction components',
                  K.MOLECULAR, state=indexed, chemical_state=indexed, inferred=True)
    g.react('index', 'Add D506 and D703 to the reporter in the two-cycle indexing PCR', S.PCR,
            ((x, R.TEMPLATE), (enz, R.CATALYST), (f, R.STRUCTURAL),
             (r, R.STRUCTURAL), (b, R.STRUCTURAL)), (y,),
            geometry=selected_index_geometry(
                amplified, f, r, (len(UNIVERSAL_1), len(D703_ARM)),
                'Table 1 prints both index families. Their index sequences match the '
                'selected serum read headers in reverse-complement orientation.',
            ))
    x = y
    take=g.product('library_selected','Indexed PCR reaction taken for 20-fold dilution',K.MOLECULAR,state=x.state);left=g.product('index_remainder','Indexed PCR reaction kept back',K.MOLECULAR,state=x.state);g.react('library_aliquot','Take the indexed reaction forward',S.SPLIT,((x,R.TEMPLATE),),(take,left));g.mark_terminal(Terminal(left.id,Disposition.STORED,'Indexed reaction not used further.'));x=take
    enz=retained('library')
    f,r,b,_,_ = bulk(
        'library_mix', 'Fresh Phusion HF buffer, dNTPs, dye, DMSO and library primers',
        orders=(("Candidate Table 1 P5", P5), ("Candidate Table 1 P7", P7)),
    )
    y = g.product('library_pcr_product', 'Amplified indexed serum reporter',
                  K.MOLECULAR, state=indexed, chemical_state=indexed, inferred=True)
    g.react('library_pcr', 'Amplify the indexed ends in the final library PCR', S.PCR,
            ((x, R.TEMPLATE), (enz, R.CATALYST), (f, R.STRUCTURAL),
             (r, R.STRUCTURAL), (b, R.STRUCTURAL)), (y,),
            geometry=selected_index_geometry(
                indexed, f, r, (len(P5), len(P7)),
                'The unstarred platform primers match the D506 and D703 outer sequences '
                'and preserve the underlying dual indexes.',
            ))
    x = y
    # Multiple sample pooling is not expanded into fabricated other samples.
    other=g.input('other_pcr_contributions','PCR products of the other samples in the sequencing pool',K.MOLECULAR)
    pooled=g.product('pool_product','Pooled PCR products of the study samples',K.MOLECULAR,state=x.state)
    g.react('pool_boundary','Pool sample PCR products before purification',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pooled,));x=pooled
    wash('purify','Purify the pool with QIAquick',state=x.state)
    lib = g.product('library', 'Purified serum exosome reporter library', K.LIBRARY, state=indexed)
    g.react('library_identity', 'Identify the purified pooled library', S.GENERIC,
            ((x, R.TEMPLATE),), (lib,), changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        library=indexed, primers=SERUM_PRIMERS, acquired_roles=SERUM_READS,
        read_lengths=SERUM_LENGTHS, read_uses={"Read 1": "extract"},
        deposited_reads=(DepositedReadLayout("Figshare 14808791", (("Read 1", 76),), FIGSHARE),),
        limitation="Compatible standard TruSeq contacts. The matching serum file contains "
                   "one reported read and two 8-base header indexes. Exact instrument cycle masks "
                   "and the separate MiSeq run layout remain open."
    ))
    g.add_source_item(SourceItem('selected',AUTHORITY,'Exosome capture and RCA-templated copying are published; the local reporter–complexTag pairing is derived from the Table 1 oligos. The full circle, extension and read geometry are not assembled.'));return _publication_coverage(g)

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('WholepublishedAb1',AB1,'AAGCGTGTGATTCCTAGTAATGAACAATGGNNNNNNNNTGCTATTATGATGTCTCAGGT')
    c('Wholepublishedpadlock',PADLOCK,'GCTATTATGATGTCTCAGGUNNNNNNNNNNNNNNNAGAUCGGAAGAGCGTCGTGTAGGGAAAGAGTGTCTAGTGCTGGATGATCGTCC')
    c('Wholepublishedtemplate',TEMPLATE,'CTGAGACATCATAATAGCGGACGATCATCCAGCACT')
    c('WholeoriginalblockingRNA',BLOCK,'CTAGTGCTGGATGATCGTCCUUUUU')
    c('RCAconsumesproducedprimer','retained_rca_primer' in {i.material for i in g.steps['rca'].inputs if i.role in {R.STRUCTURAL,R.SELF_PRIMER}},True)
    c('RCAstockremainderexplicit',g.terminals['rca_remainder'].disposition,Disposition.STORED)
    c('Captureusesproduced20ul',g.steps['capture'].inputs[0].material,'capture_20ul')
    c('Sourcebindthenwashbeforeextension',g.steps['extend'].inputs[0].material,'wash2_kept')
    bound = g.materials['wash2_kept'].state
    extended = g.materials['extended'].state
    c('Reporter extension is a distinct typed operation', g.steps['extend'].kind, S.EXTENSION)
    c('Bound local RCA view retains template through extension',
      extended.strands['rca'].segs, bound.strands['rca'].segs)
    c('Extension retains the complete bound Ab1 prefix',
      extended.strands['reporter'].segs[:-2], bound.strands['reporter'].segs)
    template_features = [part.feature for part in bound.strands['rca'].segs if part.feature]
    c('ComplexTag keeps the template feature identity',
      [extended.strands['reporter'].segs[-2].feature], template_features)
    contact = conditional_universal_contact(g.materials['ung_treated'].state.strands['reporter'].segs)
    c('Local primer footprint is in the copied amplification region',
      contact.site()[0] >= len(contact.template)-len(contact.template.segments[-1]), True)
    c('UNG and Phusion are components of the same PCR mix',
      tuple(g.producer_of(name).id for name in ('first_mix_ung', 'first_mix_enzyme')),
      ('first_mix_components', 'first_mix_components'))
    c('Indexconsumesretainednotnewcatalyst',[(i.material,i.role)for i in g.steps['index'].inputs if i.role==R.CATALYST],[('index_retained_enzyme',R.CATALYST)])
    c('Libraryconsumesretainednotbufferasnewenzyme',[(i.material,i.role)for i in g.steps['library_pcr'].inputs if i.role==R.CATALYST],[('library_retained_enzyme',R.CATALYST)])
    c('Firstbulkprimerscontributemolecules',{i.material for i in g.steps['ung_treatment'].inputs if i.role==R.STRUCTURAL} >= {'first_mix_forward','first_mix_reverse','first_mix_buffer'},True)
    c('Indexedstockremainderexplicit',g.terminals['index_remainder'].disposition,Disposition.STORED)
    c('Source1ulindexingstockremainder',g.terminals['pcr_remainder'].disposition,Disposition.STORED)
    c('Physicalselectionnotreadfilter',g.steps['purify'].kind,S.CLEANUP)
    c('Actual pool consumes independent source contribution',g.steps['pool_boundary'].kind==S.POOL and 'other_pcr_contributions' in {i.material for i in g.steps['pool_boundary'].inputs},True)
    c('Source RCA consumes nucleotide substrates','rca_nts' in {i.material for i in g.steps['rca'].inputs},True)
    serum = g.sequencing['library']
    c('All three serum sequencing contacts map to the inferred duplex',
      sp.verify(serum.library, serum.primers, required_roles=SERUM_READS), [])
    c('Full inferred platform termini survive indexing and final PCR',
      tuple(g.materials[m].state.top() for m in ['index_product', 'library_pcr_product', 'library']),
      (serum.library.top(),) * 3)
    c('Deposited header index pair identifies the unstarred D703 and D506 orders',
      (revcomp(D703), revcomp(D506)), ('CGCTCATT', 'TAAGATTA'))
    from checks import Source,have
    from storage import sources_root
    source=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-019-11486-1_supp_41467_2019_11486_MOESM1_ESM.pdf.txt'
    if have(c,Source(source,'https://doi.org/10.1038/s41467-019-11486-1')):
        text=''.join(source.read_text().split())
        for name,seq in (('Ab1', AB1), ('padlock', PADLOCK), ('ligation template', TEMPLATE),
                         ('Universal primer 1', UNIVERSAL_1), ('Universal primer 2', UNIVERSAL_2),
                         ('P5-D506', D506_ORDER), ('P7-D703', D703_ORDER)):
            c('Original published Table1 whole '+name,seq in text,True)
        c('Original Table1 Ab1 thiol modification',('/5ThioMC6-D/'+AB1)in text,True)
        c('Original blocker retains five methyl-U residues',(BLOCK[:-5]+'mU'*5)in text,True)
    c('Source-qualified publication gate',g.publication_problems(),[]);c.report()


PAGE_FILE='pba.html'
SOURCE_TARGETS=(('Published Methods (PMC6710248 line 167), Preparation of RCA products; Supplementary Note 1 and Table 1 (p. 11) padlock and template. The Methods do not report circle yield, surviving template after exonuclease treatment or RCA repeat occupancy.', ('padlock', 'template', 'circle_ligase', 'circle_atp', 'circle_buffer', 'circle', 'exonucleases', 'exo_condition', 'exo', 'primer_adjustment', 'reanneal_condition', 'reanneal', 'phi29', 'rca_nts', 'rca_condition', 'rca', 'rca_heat', 'rca_stop', 'rca_aliquot')), ('Published Methods (PMC6710248 lines 173–179): isolated exosomes, preconjugated antibody–oligo pool, CTB capture, RCA and blocking-oligo hybridization, proximity extension and washes. Exosome isolation and conjugate manufacture are prepared inputs; the streptavidin-only starred recipe is not inherited.', ('exosomes', 'probe_pool', 'stain_stock', 'stain', 'stain_aliquot', 'dilute_stock', 'dilute', 'capture_aliquot', 'ctb_wells', 'capture_condition', 'capture', 'wash1_buffer', 'wash1', 'block', 'bind_rca_stock', 'bind_rca', 'wash2_buffer', 'wash2', 't4polymerase', 'extension_nts', 'extension_condition', 'extend', 'wash3_buffer', 'wash3')), ('Published Methods (PMC6710248 lines 183–187): one 30 µl UNG/Phusion PCR mix, 1 µl transfer to a two-cycle index PCR with carried-over enzyme, 20-fold dilution and 15-cycle PCR, pooling, QIAquick purification and sequencing. No fresh enzyme additions are invented.', ('first_mix_bulk', 'first_mix_components', 'ung_condition', 'ung_treatment', 'pcr_program', 'pcr', 'index_aliquot', 'index_carryover_components', 'index_mix_bulk', 'index_mix_components', 'index', 'library_aliquot', 'library_carryover_components', 'library_mix_bulk', 'library_mix_components', 'library_pcr', 'other_pcr_contributions', 'pool_boundary', 'purify_buffer', 'purify', 'library_identity')))

def _publication_coverage(g):
    g.cover_source_item(SourceCoverage('selected','modelled','library'))
    for source,targets in SOURCE_TARGETS:
        for target in targets:
            key='reviewed_'+target
            g.add_source_item(SourceItem(key,'Selected source scope: '+target,source))
            g.cover_source_item(SourceCoverage(key,'modelled',target))
    return g.require_publishable()

def circular_parts():
    return tuple(inventory('padlock').strands['padlock'].segs)


def rca_copy(parts):
    # Phi29 synthesis uses dUTP in place of dTTP.
    return [
        replace(part, top=part.top.replace('T', 'U'), inferred=True)
        for part in complement_segments(parts)
    ]


def proximity_copy_scene(*, extended):
    """Align the Ab1 reporter and blocker to one source-derived RCA repeat."""
    template_tail, template_tag, binding_site = rca_copy(circular_parts())
    blocker_core = Segment('blocker DNA core', BLOCK[:-5])
    blocker_tail = Segment('blocker 3′ modified tail', BLOCK[-5:],
                           note='Five terminal 2′-O-methyl U residues')
    blocker_length = len(blocker_core.top)
    blocker_site = replace(template_tail, name='RCA blocker contact',
                           top=template_tail.top[:blocker_length])
    between = replace(template_tail, name='RCA interval between blocker and complexTag',
                      top=template_tail.top[blocker_length:])
    *reporter, arm = inventory('ab1').strands['ab1'].segs
    footprint = len(binding_site.top)
    # Table 1 has one additional 5′ base in the reporter common arm. Show it
    # outside this template excerpt while retaining the whole source oligo.
    arm_flank = replace(arm, name='common arm outside RCA excerpt', top=arm.top[:-footprint])
    arm_site = replace(arm, name='paired reporter 3′ arm', top=arm.top[-footprint:])
    reporter.extend((arm_flank, arm_site))
    if extended:
        copied_tag, copied_motif = complement_segments((between, template_tag))
        reporter.extend((replace(copied_tag, name='copied complexTag', top=copied_tag.top.upper()),
                         replace(copied_motif, name='copied amplification region', inferred=True)))

    sc = Scene()
    sc.strand('rca', (blocker_site, between, template_tag, binding_site),
              label='INFERRED local RCA DNA')
    sc.anneal('blocker', (blocker_core, blocker_tail), to='rca',
              pair=(blocker_core.name, blocker_site.name),
              label='Source blocking oligo at an inferred repeat contact')
    sc.note('blocker', 'The five 3′ modified residues extend beyond this repeat excerpt.')
    sc.anneal('reporter', reporter, to='rca', pair=(arm_site.name, binding_site.name),
              label='INFERRED Ab1 copy through complexTag' if extended else 'Source Ab1 reporter',
              mod5='thiol-MC6-D')
    if extended:
        sc.mark('reporter', 'copied complexTag', 'Copied complexTag')
        sc.mark('reporter', 'copied amplification region', 'Inferred interval up to the blocker contact')
    else:
        sc.arrow('reporter', 'Copy toward RCA 5′', length=len(template_tag.top))
    return sc


def conditional_universal_contact(reporter):
    primer = Construct((Segment('Table 1 Universal primer 1', UNIVERSAL_1),),
                       name='Table 1 Universal primer 1')
    return PrimerExtension(
        Construct(reporter, name='Inferred extended Ab1 reporter'), primer, len(UNIVERSAL_1),
        'The unstarred Universal primer 1 matches the copied motif. '
        'Its inferred assignment to the first PCR is supported by the selected serum reads.',
    )


def molecular_class(kind):
    if kind=='circle':
        return list(closed_circle('INFERRED — source intended padlock circle',circular_parts(),
            closure_label='Source padlock circularization; exact occupied splint closure and yield unassembled').rows())
    sc=Scene()
    if kind=='rca':
        # Source d(A,U,G,C)TP produces uracil-containing DNA, not an RNA transcript.
        repeat=rca_copy(circular_parts())
        sc.strand('rca',[replace(x,name=x.name+' copy '+str(copy))for copy in (1,2)for x in repeat],
                  label='INFERRED RCA DNA · 2 repeats')
        return sc.rows()
    if kind=='library':
        sc.strand('library',[role('historical source indexed library end',inferred=True),
            role('reporter-derived protein / molecule / complex tag interval; whole order unassembled',inferred=True),
            role('opposite source library end',inferred=True)],label='INFERRED library class')
        return sc.rows()
    parts=list(inventory('ab1').strands['ab1'].segs)
    sc.strand('reporter',parts,mod5='thiol-MC6-D',label='Source Ab1 reporter')
    return sc.rows()


def reagent_walkthrough():
    reagent=Workflow(MolecularState('Separate source padlock and ligation template',tuple(inventory('padlock').rows()+inventory('template').rows())),track_graph=False)
    reagent.react('1R · Circularize the 5′-phosphorylated padlock',molecular_class('circle'),
        note='100 nM padlock and 100 nM template, T4 DNA ligase 0.01 U/µl, 1 mM ATP in phi29 buffer; 37°C 30 min. The padlock’s 15 random bases define complexTag. The template is a separate ligation splint and later RCA-primer order, not part of the sealed padlock backbone. Occupied closure and yield remain unassembled.')
    reagent.react('2R · Exonuclease treatment, then primer adjustment and reannealing',molecular_class('circle'),
        note='Exonucleases I and III degrade linear oligos; their fragments stay in the tube. The same oligo as the ligation template is then brought to 100 nM as RCA primer and reannealed to the circles. The Methods do not report how much template oligo survives the exonucleases, so the volume of primer added to reach 100 nM is not stated.')
    reagent.react('3R · Phi29 RCA makes a repeated uracil-containing DNA template',molecular_class('rca'),
        note='Phi29 0.1 U/µl with source d(A,U,G,C)TP at 1 mM, 37°C 10 min, then 65°C 10 min. Store at −20°C. Repeats are computed reverse complements using U for copied T positions under the source nucleotide mix; they remain DNA. A two-copy excerpt does not assign actual copy count or full molecular geometry. Allocate 25 µl at 1 nM for the binding step; keep remaining stock distinct.')
    return reagent

def render_page():
    from page import head
    from chemdraw import panel
    from protocol_views import assemble_page, SequencingReadout, WorkflowSection

    g = protocol_graph()
    reagent = reagent_walkthrough()
    materials = g.materials
    assay = Workflow(MolecularState(
        'Captured reporters associated with the prepared RCA template and blocker',
        tuple(materials['wash2_kept'].state.rows())), track_graph=False)
    for title, material in (
        ('Copy the shared complexTag onto an antibody reporter', 'extended'),
        ('Process uracil-bearing RCA companions', 'ung_treated'),
        ('Amplify the reporter interval', 'pcr_product'),
        ('Add the D506 and D703 index ends', 'index_product'),
        ('Amplify the indexed ends in the final library PCR', 'library_pcr_product'),
        ('Pool and recover the indexed reporter', 'library'),
    ):
        state = materials[material].state
        if isinstance(state, Construct):
            state = Scene.duplex(state.segments, on=state.segments[0].name, label=state.name)
        assay.react(title, state.rows())
    contact = conditional_universal_contact(materials['ung_treated'].state.strands['reporter'].segs)
    return assemble_page(g, [
        head('Proximity barcoding assay'),
        '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>Proximity barcoding assay</h1>'
        '<p>Antibody–DNA reporters on captured exosomes copy a shared DNA tag from an RCA '
        'product. This links different protein signals from the same complex.</p>'
        '<p><a href="https://doi.org/10.1038/s41467-019-11486-1">Defining article</a></p>',
        '<h2>Retained molecular route</h2>',
        '<p>The illustrated route starts from exosomes with captured antibody reporters. '
        'A shared DNA repeat supplies the copied complexTag. Uracil-DNA glycosylase '
        'acts on the uracil-containing RCA template, and PCR amplifies and indexes the reporter. Exact '
        'template occupancy and extension stops remain open.</p>',
        workflow_panel(assay, caption='Selected exosome reporter route'),
        SequencingReadout(
            'library',
            note='The selected serum exosome FASTQ from the NextSeq reports the copied '
                 'complexTag at bases 1–15, moleculeTag at 37–44 and proteinTag at 45–52. The two indexes '
                 'separate pooled samples. Ab1 illustrates the reporter class.',
            caption='Inferred serum exosome library with the unstarred D506 and D703 ends.',
        ).render(g),
        '<details><summary>Independent RCA reagent preparation</summary>',
        workflow_panel(reagent), '</details>',
        '<details><summary>Published oligo orders and conditional primer contact</summary>',
        panel(contact.rows(), caption='INFERRED — conditional primer contact. ' + contact.statement),
        *(panel(inventory(name).rows(), caption='Published ' + name + ' reagent')
          for name in ('ab1', 'padlock', 'template')),
        panel(inventory('block').rows(),
              caption='Published blocking oligo with five terminal 2′-O-methyl U residues'),
        '<p>Table 1 underlines the Ab1 proteinTag but does not say which of the 40 antibodies carries Ab1, '
        'so the drawn reporter is not tied to a specific antibody. The primer correspondence is inferred '
        'for the selected serum library.</p>',
        '</details>',
        '<details><summary>Full workflow and stock fractions</summary>',
        WorkflowSection('Selected published preparation'), '</details></main>',
    ])

if __name__=='__main__':selftest()
