"""Private aa-tRNA-seq preparation; qualitative link chemistry, not an atom map."""
from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
import re,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from protocol_model import molecule, role
from protocol_graph import DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem

PAGE_FILE = "aa-trna-seq.html"
RTA_REFERENCE = "https://nanoporetech.com/document/direct-rna-sequencing-sequence-specific-sqk-rna004/"
RTA_A = "GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC"
RTA_B = "GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCC" + "T" * 10

AUTHORITY='Published PMC12368100 Methods 220–246 and Fig. 1A/E; published Supplementary Table 2 p. 2; ONT RNA004 sequence-specific guide for the contextual RTA register.'
UNIVERSAL='CCTAAGAGCAAGAAGAAGCrCrUrGrGrN'
CHARGED='/5Phos/rGrGrCrUrUrCrUrUrCrUrUrGrCrUrCrUrUrCrCrArArCrCrUrUrGrCrCrUrUAAAAAAAAAA'
UNCHARGED='/5Phos/rGrGrCrUrUrCrUrUrCrUrUrGrCrUrCrUrUrArUrGrGrArArGrGrUrArGrGrCAAAAAAAAAA'
RAW={'universal':UNIVERSAL,'charged':CHARGED,'uncharged':UNCHARGED}
SOURCE_OLIGO_EXCEPTIONS={k+'_stock':'Published SI TableS2 biological adapter is line-wrapped with intervening table labels and a split ribonucleotide r-prefix. Original p2 rendered and inspected; local wholemodified ordering fixture reconstructs ONLY sequence lines within the named biological adapter row and checks the entire ordering. Narrow text extraction exception, no chemistry or source-absence exemption.' for k in ('charged','uncharged')}

@dataclass(frozen=True)
class Bridge:
    aminoacyl_ester: bool=True
    adapter_five: str='phosphate'
    amino_n_to_adapter_p: bool=False
    def __post_init__(self):
        if self.adapter_five not in ('phosphate','imidazolide','phosphoramidate'):
            raise ValueError('Unrepresented source adapter activation state')
        if self.amino_n_to_adapter_p != (self.adapter_five=='phosphoramidate'):
            raise ValueError('Phosphoramidate descriptor and N–P bond must agree')
        if self.amino_n_to_adapter_p and not self.aminoacyl_ester:
            raise ValueError('Selected source bridge requires a retained aminoacyl ester')
    def activate(self):
        if self.adapter_five!='phosphate':raise ValueError('Activation requires source5P precursor')
        return Bridge(self.aminoacyl_ester,'imidazolide')
    def couple(self):
        if not self.aminoacyl_ester or self.adapter_five!='imidazolide':
            raise ValueError('Selected chemical relation needs charged tRNA and activated adapter')
        return Bridge(True,'phosphoramidate',True)

def charged_product_descriptor():
    b=Bridge().activate().couple()
    return {'native_aminoacyl_ester_retained':b.aminoacyl_ester,
            'amino_n_to_adapter_p':b.amino_n_to_adapter_p,
            'amino_acid_is_nucleotide':False,
            'scope':'Selected qualitative charged capture class only; aminoacid identity,2prime/3primeesterregister, whole RNA/atom map and reaction populations unassembled'}

def rna_bases(raw):return ''.join(re.findall(r'r([ACGUN])',raw)).replace('U','T')
def adapter_scene(which):
    raw=RAW[which];s=Scene()
    if which=='universal':
        dna=raw.split('r')[0]
        parts=[Segment('source DNA universal arm',dna,note='Source DNA sugar'),
               Segment('source RNA terminal arm',rna_bases(raw),placeholder=True,note='RNA rC/rU/rG/rG/rN; T is displayed DNA alphabet for source U, terminal rN is not a UMI')]
        mod=''
    else:
        parts=[Segment('source '+which+' RNA arm',rna_bases(raw),
            note='RNA sugar; T displays source U. Whole adapter-arm marker, exact differential-code subwindow not assigned',
            feature=feature('aatrna.capture_'+which,'inline_barcode','fixed',note='Known adapter class distinguishes charged/uncharged capture; no cell/sample/UMI meaning')),
            Segment('source DNA A10 tail','A'*10,note='Deoxyadenosine tail, not RNA polyadenylation')]
        mod='P'
    s.strand('adapter',parts,mod5=mod);return s

def terminal_splint_contact():
    """Sequence-resolved interval of the Fig. 1A chemical-ligation precursor."""
    terminal_cca = Segment('tRNA terminal CCA', 'CCA', note='Native terminal RNA')
    splint_contact = Segment('Universal splint contact', rna_bases(UNIVERSAL)[1:4],
                            note='Source RNA UGG, with T as the drawing alphabet')
    scene = Scene()
    scene.strand('tRNA', (terminal_cca,), label='Aminoacylated tRNA 3′ end')
    scene.anneal('splint', (splint_contact,), to='tRNA',
                 pair=(splint_contact.name, terminal_cca.name),
                 label='Universal splint contact, internal interval', mod3='…', mod5='…')
    return scene


def _rna004_rta_views():
    """Follow a selected dA10-bearing tRNA using the documented RNA004 RTA reference."""
    source_arm, tail = adapter_scene("uncharged").strands["adapter"].segs
    insert = role("Selected tRNA and unresolved upstream junctions")
    input_state = molecule("Selected tRNA with the uncharged capture adapter", (insert, source_arm, tail))
    input_state.strands["molecule"].mod3 = "OH"
    input_state.ligation_end("molecule", tail.name, kind="splinted", polarity="3-prime",
                             owner="substrate", text="dA10 end of the printed capture adapter")

    donor = (
        Segment("RTA oligo A stem", RTA_A[:20], inferred=True),
        Segment("RTA oligo A arm", RTA_A[20:], inferred=True),
    )
    splint = (
        Segment("RTA oligo B arm", RTA_B[:-30], inferred=True),
        Segment("RTA oligo B stem", RTA_B[-30:-10], inferred=True),
        Segment("RTA oligo B dT10 splint", RTA_B[-10:], inferred=True),
    )
    reagent = Scene()
    reagent.strand("RTA donor", donor, mod5="P")
    reagent.anneal("RTA splint", splint, to="RTA donor",
                   pair=(splint[1].name, donor[0].name), unpaired=(splint[0].name,))
    reagent.ligation_end("RTA donor", donor[0].name, kind="splinted", polarity="5-prime",
                         owner="adapter", text="Phosphorylated donor in the RNA004 reference")

    product = Scene()
    product.strand("selected ligated strand", (insert, source_arm, tail, *donor),
                   label="INFERRED — RTA attached through the deoxyadenosine tail")
    product.anneal("RTA splint", splint, to="selected ligated strand",
                   pair=(splint[1].name, donor[0].name), unpaired=(splint[0].name,))
    product.junction("selected ligated strand", tail.name, donor[0].name,
                     "Capture adapter 3′ end to RTA donor 5′ end")
    return input_state, reagent, product


def render_page():
    from chemdraw import MolecularState, Workflow
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations, sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['chemical_capture_product']
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('rnl2_capture_product', 'Attach the capture adapter to the deacylated end',
         'The displayed deacylated class gains its own 3′ adapter. It shares the A10 tail '
         'design with the charged capture adapter.'),
        ('rta_ligate_product', 'INFERRED — attach RTA at the capture-adapter tail',
         'The reference RTA dT10 region pairs with the dA10 tail of the RNA-bound capture adapter.'),
        ('library', 'Recover the RLA-ligated RNA for direct sequencing',
         'The commercial motor connection remains open.'),
    ):
        output = graph.materials[key]
        workflow.react(title, output.state.rows(), name=output.label, note=caption)
    return "\n".join((
        head(graph.name), '<main class="wrap"><h1>aa-tRNA-seq</h1>',
        '<p><a href="01_aa-trna-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Sequencing output', 'variable',
                                   'Native RNA passes through the pore 3′ to 5′. '
                                   'The basecalled sequence is displayed 5′ to 3′.', 'include'),),
                        'The capture adapter identifies the charged or deacylated class. '
                        'Current and dwell-time measurements are separate signal analysis '
                        'for the retained aminoacyl bridge in the charged class.'),
        '<p>Untreated S288C yeast replicates ERR15278681–83 were deposited as native '
        'single-strand PromethION signal files. The open diagram follows the deacylated class. '
        'The full RLA–motor junction and exact read entry register remain open.</p>',
        '<h2>From the recovered tRNA population to a native RNA library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full yeast RNA and adapter preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Pore acquisition and matched yeast archive</summary>',
        sequencing_limitation(plan),
        info('ENA <a href="https://www.ebi.ac.uk/ena/browser/view/PRJEB90828">PRJEB90828</a> '
             'lists each of the three untreated S288C replicates.'),
        '</details></main>',
    ))


def adapter_descriptor(which):
    if which=='universal':blocks=[{'sugar':'DNA','bases':UNIVERSAL.split('r')[0]},{'sugar':'RNA','bases':''.join(re.findall(r'r([ACGUN])',UNIVERSAL))}]
    else:blocks=[{'sugar':'RNA','bases':''.join(re.findall(r'r([ACGUN])',RAW[which]))},{'sugar':'DNA','bases':'A'*10}]
    return {'source_modified_ordering':RAW[which],'sugar_blocks':blocks,'five_prime':'unspecified' if which=='universal' else 'P','scope':'Whole source oligo only, not occupied hybrid/product geometry'}

def protocol_graph():
    g=ProtocolGraph('aa-tRNA-seq selected biological yeast RNA branch',authority=AUTHORITY,representation='published_instance')
    x=g.input('source','Actual frozen yeast pellet; charged/deacylated RNA populations, aminoacid identities and occupied sequences unassembled',K.BIOLOGICAL,primary=True)
    def reagent(key,label,kind=K.CONDITION,role=R.CONDITION,**kw):return g.input(key,label,kind,**kw),role
    def op(key,label,kind,inputs=(),product='Source mixture includes unreacted/off-product classes; whole occupied molecules and recovery unassigned',chemical_state=None,state=None,**kw):
        nonlocal x
        y=g.product(key+'_product',product,K.MOLECULAR,chemical_state=chemical_state,state=state)
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y;return y
    def clean(key,label,extra=()):
        nonlocal x
        y=g.product(key+'_kept','Actual retained source fraction; imperfect recovery/carryover',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual excluded workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),reagent(key+'_conditions',label))+tuple(extra),(y,w));g.discard(w,'Physical source workup; not ideal molecular specificity');x=y
    def aliquot(key,label,qc=False,conditions=()):
        nonlocal x
        y=g.product(key+'_selected',label,K.QC if qc else K.MOLECULAR,state=x.state);r=g.product(key+'_remainder','Untransferred stock; amount/fate unassigned',K.MOLECULAR,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),*conditions),(y,r))
        if qc:g.mark_terminal(Terminal(y.id,Disposition.QC,label+'; assay internals unassembled'));x=r
        else:g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Untransferred stock, not implicit waste'));x=y
    # Parallel manufacture starts with source synthesized oligos; no synthetic-tRNA factory.
    u=g.input('universal_stock','Source synthesized biological universal5prime splint stock',K.OLIGO,state=adapter_scene('universal'),chemical_state=adapter_descriptor('universal'))
    c=g.input('charged_stock','Source synthesized biological charged3prime adapter5P stock',K.OLIGO,state=adapter_scene('charged'),chemical_state=adapter_descriptor('charged'))
    n=g.input('uncharged_stock','Source synthesized biological uncharged3prime adapter5P stock',K.OLIGO,state=adapter_scene('uncharged'),chemical_state=adapter_descriptor('uncharged'))
    prepared={}
    for key,m in [('universal',u),('charged',c),('uncharged',n)]:
        p=g.product(key+'_purified','Source gel-purified100uM '+key+' adapter stock; whole purification recovery unassigned',K.OLIGO,state=m.state)
        w=g.product(key+'_purification_waste','Actual rejected adapter gel/workup fractions',K.WASTE)
        g.react(key+'_purify','Source2mMstock→6percentTBU/10nmolperlane/UVshadow→crushsoak4Covernight/EtOH→100uM',S.CLEANUP,
            ((m,R.TEMPLATE),reagent(key+'_purification_conditions','Source gel/crushsoak/ethanol conditions')),(p,w));g.discard(w,'Physical adapter purification');prepared[key]=p
    act=g.product('activated_adapter_mixture','Charged adapter5prime imidazolide and copresent EDC/imidazole-derived/unreacted species; full chemistry unassembled',K.MOLECULAR,
        chemical_state={'selected_adapter_five':'imidazolide','backbone_unchanged':True,'scope':'Qualitative source activation class, no complete atom balance'})
    g.react('activate_adapter','Sourcechargedadapter+500foldEDC/imidazole25C2h',S.CHEMICAL_CONVERSION,
        ((prepared['charged'],R.TEMPLATE),reagent('edc','Source EDC activating reactant',K.MOLECULAR,R.STRUCTURAL),reagent('imidazole','Source imidazole activating reactant',K.MOLECULAR,R.STRUCTURAL),reagent('activation_conditions','Source25C2h')),(act,))
    saved=x;x=act
    clean('activation_workup','Source30ulperchlorate-saturatedcoldacetone+1mlacetone/dryice20min/4Cspin/twoacetone-etherwashes/dry→200uM10mMimidazole7')
    aliquot('activated_transfer','Actualfivefold-excess activated3prime adapter contribution');activated=x;x=saved
    # Universal splint contributes separately to chemical and later enzymatic capture.
    split=[]
    for suffix,label in [('chemical','Actualfivefold-excess universal5prime splint forchemicalcapture'),('enzymatic','Actualfresh9pmol universal5prime splint forlaterRNL2'),('remainder','Untransferred prepared universal stock, fateunassigned')]:split.append(g.product('universal_'+suffix,label,K.OLIGO,state=prepared['universal'].state))
    g.react('universal_allocations','Allocate actual two source splint contributions from preparedstock',S.SPLIT,((prepared['universal'],R.TEMPLATE),),tuple(split));g.mark_terminal(Terminal(split[2].id,Disposition.UNRESOLVED,'Saved universalstock'))
    op('extract','Acidic organic extraction before aqueous recovery',S.EXTRACTION,inputs=(reagent('acid_pci','Actual400ulacidphenol/chloroform/isoamylalcohol',K.MOLECULAR,R.STRUCTURAL),reagent('aes','Actual400ul10mMNaOAc4.5/1mMEDTA/.5percentSDS')))
    clean('aqueous','Source18,000xg10min literal40C; retain aqueousphase, intendedtemperatureunresolved')
    aliquot('aqueous_transfer','Actual100ul aqueousphase selected')
    clean('ampure_supernatant','Source.4xAMPure/RT2min/magnet RETAIN SUPERNATANT',extra=(reagent('ampure04','Actual.4xAMPure beads; excluded bead fraction',K.SELECTION,R.SELECTION),))
    aliquot('nanodrop_rna','ActualNanodropRNA analyticalaliquot; volumeunassigned',qc=True)
    aliquot('r1018_input','Source100ugRNA selected forR1018 smallRNAkit')
    r1018_source = ('Published PMC12368100 JATS line 224 and Zymo RNA Clean & '
                    'Concentrator-25 R1018 guide v2.0.7, p. 5')
    clean('r1018_flowthrough', 'INFERRED — retain the small-RNA flow-through from the first column',
          extra=(reagent('r1018_first_column', 'First Zymo-Spin column', K.SELECTION, R.SELECTION),
                 reagent('r1018_binding', 'Adjusted RNA Binding Buffer and study acetate diluent')))
    clean('r1018', 'INFERRED — bind the small RNA to a second column and recover the eluate',
          extra=(reagent('r1018_second_column', 'Second Zymo-Spin column', K.SELECTION, R.SELECTION),
                 reagent('r1018_elution', 'Study elution with 30 µL of 10 mM sodium acetate, pH 4.5')))
    g.declare_reviewed_scope(('r1018_flowthrough', 'r1018_flowthrough_conditions',
                              'r1018_first_column', 'r1018_binding', 'r1018', 'r1018_conditions',
                              'r1018_second_column', 'r1018_elution'), r1018_source)
    aliquot('smallrna_qc','SourceNanodrop smallRNA analyticalaliquot',qc=True)
    aliquot('chemical_input','Source15–50pmolsmallRNA selected')
    captured_classes = Scene()
    captured_classes.strand('charged_captured', (
        role('Aminoacyl-tRNA bearing the charged capture adapter'),),
        label='Chemically captured charged class')
    captured_classes.strand('deacylated', (
        role('Deacylated tRNA; termini unassigned'),),
        label='Co-retained deacylated class')
    op('chemical_capture', 'Preserve the aminoacyl group in an adapter bridge',
        S.CHEMICAL_CONVERSION,
        ((activated,R.STRUCTURAL),(split[0],R.STRUCTURAL),reagent('hei','SourceHEI catalyst',K.CATALYST,R.CATALYST),reagent('chemical_conditions','Source MES/Mg/HEIbuffer; actualRNAmixture')),
        product='Selected aa-tRNA retains aminoacylester and gains amino-N–adapter-P phosphoramidate bridge; uncharged/native/freeadapter/otherclasses copresent',chemical_state=charged_product_descriptor(), state=captured_classes)
    g.annotate(DetailView(
        'chemical_capture', 'Universal splint contact on the tRNA 3′ end',
        'Published Fig. 1A shows the terminal CCA paired with the universal splint RNA UGG. '
        'The neighboring N–N register is depicted with variable identities and is outside '
        'this three-base view. The whole complex and native aminoacyl ester register remain open.',
        state=terminal_splint_contact()))
    clean('tbu_selection','Source10percentTBU70–150nt/crushsoak4Covernight/EtOH/GlycoBlue/NaOAc4.5; mixed RNA classes retained',extra=(reagent('glycoblue','Source GlycoBlue physical coprecipitant/carrier',K.MOLECULAR,R.STRUCTURAL),))
    aliquot('gel_qc','SourceNanodrop selectedRNA analyticalaliquot',qc=True)
    aliquot('rnl2_input','Actual20pmol fromfirstligation stock')
    nselected=g.product('uncharged9','Actual9pmol uncharged3prime adapter contribution',K.OLIGO,state=prepared['uncharged'].state);nrest=g.product('uncharged_rest','Untransferred unchargedadapterstock',K.OLIGO)
    g.react('uncharged_allocations','Select actual9pmol frompreparedstock',S.SPLIT,((prepared['uncharged'],R.TEMPLATE),),(nselected,nrest));g.mark_terminal(Terminal(nrest.id,Disposition.UNRESOLVED,'Untransferred adapterstock'))
    rta_input_state, rta_view, rta_product = _rna004_rta_views()
    op('rnl2_capture','Join the uncharged 3′ adapter and the fresh universal 5′ adapter',S.LIGATION,
        geometry=AdapterLigationGeometry.unavailable(
            'The selected eluate from chemical capture carries the tRNA population. Table S2 '
            'specifies both fresh adapter contributions. Occupied native ends and splint registers remain open.',
            x.state, nselected.state, split[1].state),
        inputs=((nselected,R.STRUCTURAL),(split[1],R.STRUCTURAL),reagent('rnl2','Source homemadeT4RNAligase2 catalyst',K.CATALYST,R.CATALYST),reagent('rnl2_conditions','Source1xRNL2buffer/1ulRNaseinhibitor/10percentPEG8000')),
        product='Source conventional adapter capture ofdeacylatedRNA and5primeadapterjoining; chemicallycaptured aa-linkedRNA/free/unreacted/offproducts retained; full junctions unassembled',
        state=rta_input_state)
    clean('rnl2_beads','Source1.8xtRNAbeads/ice4min/discardsupernatant/180ul80percentEtOH/dry/elute13ul')
    aliquot('rnl2_qc','Source quantified adapterligatedeluate analyticalaliquot',qc=True)
    aliquot('rta_input','Actual12.5ul from13ulRNAeluate')
    rta=g.input('rta','Actual ONT RNA004 RTA; drawn strand orders are the manufacturer design reference',K.ADAPTER,state=rta_view)
    op('rta_ligate', 'INFERRED — attach RTA to the capture-adapter dA10 tail', S.LIGATION,
       geometry=AdapterLigationGeometry.known(
           "splinted", x.state, rta.state,
           statement="Both published 3′ capture adapters end in DNA A10. ONT's RNA004 "
                     "design reference supplies complementary dT10 and a paired 5′-phosphorylated "
                     "donor. The historical kit lot and full endogenous junction occupancy remain open.",
       ),
       state=rta_product,
       inputs=((rta,R.STRUCTURAL),reagent('rta_ligase','ActualT4DNAligase catalyst',K.CATALYST,R.CATALYST),reagent('rta_conditions','Actual4ulT4buffer/.5ulRNaseinhibitor')))
    clean('rta_beads','Source1.35xtRNAbeads RT cleanup/elute26ul')
    assay_source = 'Published aa-tRNA-seq Library construction, PMC12368100 JATS line 242'
    quantity = g.product('rta_quantity', 'Measured quantity of the RTA-ligated stock', K.CONDITION)
    for key, kit, result in (
        ('qubit', 'Quant-iT Qubit dsDNA HS kit', 'Measured sample quantity'),
        ('tapestation', 'Agilent TapeStation HS DNA 1000', 'Confirmed library size distribution'),
    ):
        portion = g.product(key + '_selected', 'Separate aliquot for ' + kit, K.QC, state=x.state)
        remainder = g.product(key + '_remainder', 'Untransferred RTA ligation stock',
                              K.MOLECULAR, state=x.state)
        g.react(key, 'Allocate an analytical aliquot for ' + kit, S.SPLIT,
                ((x,R.TEMPLATE),), (portion,remainder), source=assay_source)
        assay = g.input(key + '_kit', kit, K.CONDITION, source=assay_source)
        measured = g.product(key + '_measured', 'Assayed material from ' + kit,
                             K.QC, state=portion.state)
        if key == 'qubit':
            readout = quantity
        else:
            readout = g.product('rta_size_distribution', result, K.QC)
        outputs = (measured, readout)
        g.react(key + '_measure', result, S.GENERIC,
                ((portion,R.TEMPLATE),(assay,R.CONDITION)), outputs,
                source=assay_source, changes_molecule=False)
        g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical material.'))
        if key == 'tapestation':
            g.mark_terminal(Terminal(readout.id, Disposition.QC, 'Analytical size profile.'))
        x = remainder
    aliquot('rla_input','Select 50–400 fmol of the quantified RTA-ligated stock in 23 µL',
            conditions=((quantity,R.CONDITION),))
    rla_view = molecule('RNA004 RLA stock', (role('RLA strands and ends unassigned'),))
    rla=g.input('rla','Actual6ulONT RNA004 RLA; wholeadapter/geometryunassembled',K.ADAPTER,state=rla_view)
    motor_product = deepcopy(x.state)
    motor_product.note('selected ligated strand',
                       'RLA attached in the library reaction; receiving strand and contact unresolved.')
    rla_source = 'Published aa-tRNA-seq, PMC12368100 JATS line 244'
    op('rla_ligate','Attach the source RNA004 RLA at 25 °C for 30 min',S.LIGATION,
       geometry=AdapterLigationGeometry.unavailable(
           'The Methods use the cleaned RTA ligation product with RNA004 RLA stock. '
           'Their native ends and sealed junction remain open.', x.state, rla.state),
       state=motor_product,
       product='Selected motor-adapted native RNA library region with unresolved RLA contact',
       inputs=((rla,R.STRUCTURAL),
               reagent('rla_ligase','3 µL Watchmaker T4 DNA ligase, 600 U/µL',K.CATALYST,R.CATALYST),
               reagent('rla_conditions','8 µL T4 DNA ligase buffer in the reported 40 µL reaction')),
       source=rla_source)
    clean('final_cleanup', 'Recover the ligated RNA using one bead cleanup and WSB washes',
          extra=(reagent('rla_ampure', '1.8× AMPure XP SPRI beads', K.SELECTION, R.SELECTION),
                 reagent('rla_wsb', 'RNA004 WSB for the retained bead fraction')))
    g.declare_reviewed_scope(('rla_input', rla.id, 'rla_ligase', 'rla_conditions',
                              'rla_ligate', 'rla_ampure', 'rla_wsb',
                              'final_cleanup_conditions', 'final_cleanup'), rla_source)
    lib=g.product('library','Source aa-tRNA direct RNA library; exact motor junction unassigned',
                  K.LIBRARY,state=x.state)
    acquisition_source = 'Published aa-tRNA-seq Sequencing, PMC12368100 JATS line 248'
    platform = g.input('promethion', 'PromethION P2 Solo or P2 Integrated with RNA flow cell',
                       K.CONDITION, source=acquisition_source)
    g.react('load', 'Load the native RNA library on a PromethION RNA flow cell', S.GENERIC,
            ((x, R.TEMPLATE), (platform, R.CONDITION)), (lib,), changes_molecule=False,
            source=acquisition_source)
    g.declare_reviewed_scope((platform.id, 'load', lib.id), acquisition_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Nanopore strand',),
        read_uses={'Nanopore strand': 'Native RNA passes through the pore 3′ to 5′. Basecalled reads are displayed 5′ to 3′.'},
        limitation='The published Methods report PromethION P2 Solo or P2 Integrated with '
                   'MinKNOW 24.06.10. Basecalling with Dorado v0.7.2 and the RNA004 SUP '
                   'v5.0.0 model is downstream processing. The full RLA/motor junction '
                   'and exact read entry register '
                   'remain open. The amino acid bridge is not a nucleotide.',
    ))
    g.declare_reviewed_scope((
        'source', 'extract', 'acid_pci', 'aes', 'aqueous', 'aqueous_conditions',
        'aqueous_transfer', 'ampure_supernatant', 'ampure_supernatant_conditions',
        'ampure04', 'nanodrop_rna', 'r1018_input',
        'smallrna_qc', 'chemical_input',
    ), 'Published PMC12368100 JATS lines 222–224, isolation and recovery before ligation')
    g.declare_reviewed_scope((
        'universal_stock', 'charged_stock', 'uncharged_stock', 'universal_purify',
        'charged_purify', 'uncharged_purify', 'universal_purification_conditions',
        'charged_purification_conditions', 'uncharged_purification_conditions',
        'activate_adapter', 'edc', 'imidazole', 'activation_conditions',
        'activation_workup', 'activation_workup_conditions', 'activated_transfer',
        'universal_allocations', 'chemical_capture', 'hei', 'chemical_conditions',
        'tbu_selection', 'tbu_selection_conditions', 'glycoblue', 'gel_qc',
    ), 'Published PMC12368100 JATS lines 226–230 and 238; Supplementary Table 2')
    g.declare_reviewed_scope((
        'rnl2_input', 'uncharged_allocations', 'rnl2_capture', 'rnl2', 'rnl2_conditions',
        'rnl2_beads', 'rnl2_beads_conditions', 'rnl2_qc', 'rta_input', 'rta', 'rta_ligate',
        'rta_ligase', 'rta_conditions', 'rta_beads', 'rta_beads_conditions',
        'qubit', 'qubit_kit', 'qubit_measure', 'tapestation', 'tapestation_kit',
        'tapestation_measure',
    ), 'Published PMC12368100 JATS lines 236–242, enzymatic adapters, RTA and QC')
    g.add_source_item(SourceItem(
        'benchling_preparation',
        'Published Methods link the exact Benchling protocol 1vXce4Gw.',
        'The authors’ publication repository identifies the linked version as fixed to January 2025. '
        'The cited Benchling link redirects to sign-in. Its contents and the historical RLA '
        'structure and application remain open. The cached ONT RNA004 guide '
        'DRS_9195_v4_revL_29June2026 supports the RLA/WSB reagent roles. Its '
        '10-minute incubation and bead dose differ from the study’s 30-minute '
        'and 1.8× AMPure procedure; the graph applies the published study.',
    ))
    g.add_source_item(SourceItem('temperature','Publishedmainoriginalp11 literallystates18,000xg10min40C duringacidPCIextraction.','Preserve printed40C; intendedtemperatureunresolved, not silently normalizedto4C or a provenauthorerror.'))
    g.add_source_item(SourceItem('bridge_scope','Mainactivation182/Methodschemicalcapture andSIchemicalbridge: aminoacylesterretained plusamino-N–adapter-Pconnection.','Qualitative selectedclassonly; atommap/occupiedRNA/aminoacididentities/allproductsunassembled. UniversalNisstructuraldegeneracy, notUMI; internaladapterclassesnotcell/sampleidentifiers.'))
    g.cover_source_item(SourceCoverage(
        'temperature', 'modelled', 'aqueous',
        'The extraction workup records the printed temperature and its unresolved interpretation.'))
    g.cover_source_item(SourceCoverage(
        'bridge_scope', 'modelled', 'chemical_capture',
        'The selected product records the reported bridge and retains its structural limits.'))
    return g

def selftest():
    import csv
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();p=sources_root()/HERE.parent.name/'s41467-025-62545-9_supp_41467_2025_62545_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41467-025-62545-9')):
        t=p.read_text()
        for name,raw in RAW.items():
            if name=='universal':source=''.join(t.split())
            else:
                start="Charged 3' adapter" if name=='charged' else "Uncharged 3' adapter"
                end="Uncharged 3' adapter" if name=='charged' else "Gly-GCC-3'-exon probe"
                block=t.split(start,1)[1].split(end,1)[0]
                source=''.join(line.strip() for line in block.splitlines() if '/5Phos/' in line or re.fullmatch('[ACGUNr]+',line.strip()))
            c('Wholemodified biologicaladapter '+name,raw in source,True)
    c('Nativeesterretained',charged_product_descriptor()['native_aminoacyl_ester_retained'],True)
    c('NewbridgeisNtoP',charged_product_descriptor()['amino_n_to_adapter_p'],True)
    c('Aminoacidnotnucleotide',charged_product_descriptor()['amino_acid_is_nucleotide'],False)
    for name,b in [('unactivated',Bridge()),('deacylated',Bridge(False).activate())]:
        try:b.couple();rejected=False
        except ValueError:rejected=True
        c('Reject selectedchemicalcoupling '+name,rejected,True)
    c('RNAactivationdoesnotaddbase',Bridge().activate().adapter_five,'imidazolide')
    c('UniversalterminalriboseN',adapter_scene('universal').strands['adapter'].segs[-1].top,'CTGGN')
    for name in ['charged','uncharged']:c(name+' hasDNA-A-tail',adapter_scene(name).strands['adapter'].segs[-1].top,'A'*10)
    c('Distinctcapturecodes',rna_bases(CHARGED)==rna_bases(UNCHARGED),False)
    c('Chemicalcaptureusestheactivatedallocation',g.steps['chemical_capture'].inputs[1].material,'activated_transfer_selected')
    c('Freshenzymaticsplintallocation',g.steps['rnl2_capture'].inputs[2].material,'universal_enzymatic')
    c('Enzymaticcaptureafter20pmolselection',g.steps['rnl2_capture'].inputs[0].material,'rnl2_input_selected')
    c('RTAafter12point5ultransfer',g.steps['rta_ligate'].inputs[0].material,'rta_input_selected')
    c('RLAafteractualQCstock',g.steps['rla_ligate'].inputs[0].material,'rla_input_selected')
    c('DNAAssaysareQCnotlibrary',g.terminals['qubit_measured'].disposition,Disposition.QC)
    c("RTA example retains source uncharged adapter and its terminal dA tract",
      [part.top for part in g.materials["rta_ligate_product"].state.strands["selected ligated strand"].segs[1:3]],
      [rna_bases(UNCHARGED), "A" * 10])
    c("RLA stock retains the unresolved terminal boundary",
      all(part.is_role_token() for strand in g.materials["rla"].state.strands.values()
          for part in strand.segs), True)
    native_runs = Source(sources_root() / HERE.parent.name / 'filereport.tsv',
                         'https://www.ebi.ac.uk/ena/browser/view/PRJEB90828')
    if have(c, native_runs):
        with native_runs.path.open() as stream:
            observed = {row['run_accession']: (row['sample_title'], row['library_layout'],
                                                row['instrument_model'], row['submitted_format'])
                        for row in csv.DictReader(stream, delimiter='\t')
                        if row['run_accession'] in {'ERR15278681', 'ERR15278682', 'ERR15278683'}}
        c('The selected untreated yeast replicates are native single-strand PromethION records',
          observed, {f'ERR1527868{number}': (f'Untreated S288C yeast tRNA replicate {number}',
                                           'SINGLE', 'PromethION', 'OXFORDNANOPORE_NATIVE')
                     for number in (1, 2, 3)})
    c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
