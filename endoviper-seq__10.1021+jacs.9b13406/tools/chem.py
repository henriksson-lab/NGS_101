"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment,feature
from pcr import PCRGeometry
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y = self.g.product(key + '_selected', kept, K.QC if qc else K.MOLECULAR, state=self.x.state)
        r = self.g.product(key + '_remainder', rest, K.MOLECULAR, state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y

    def finish(self):
        run_source = 'Associated PMC7286354 EndoVIPER-seq Methods, line 96'
        device = self.g.input('nextseq_550', 'Illumina NextSeq 550', K.CONDITION,
                              source=run_source)
        y = self.g.product('library', 'Selected brain RNA library submitted for sequencing',
                           K.LIBRARY, state=self.x.state)
        self.g.react('library_load', 'Submit the selected brain RNA library to the NextSeq',
                     S.GENERIC, ((self.x, R.TEMPLATE), (device, R.CONDITION)), (y,),
                     changes_molecule=False, source=run_source)
        self.g.declare_reviewed_scope((device.id, 'library_load', y.id), run_source)
        self.g.sequence(y, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 150, 'Read 2': 150},
            read_uses={
                'Read 1': 'Read cDNA antisense to the input RNA in the Pico v2 reference.',
                'Read 2': 'Read in the input RNA orientation after its three-base SMART-derived start.',
            },
            limitation='Associated Methods specify NextSeq 550 and eight-base physical i5 and i7 indexes. '
                       'The instrument index cycle mask and native primer contacts remain open. '
                       'The first three bases of Read 2 are clipped during processing. '
                       'Published workbook Table S15 (10.1021/jacs.9b13406.s001) lists trimming sequences, with no '
                       'sample-specific adapter or index assignment.',
        ))
        return y

AUTHORITY='Associated AM NIHMS1587417/PMC7286354 main76/96/100, not final published equivalence. Synthetic validation76/92 and current kit recipes not imported.'
def protocol_graph():
    b=B('EndoVIPER selected human brain mRNA affinity preparation',AUTHORITY,'Source2ug human brain mRNA; biological extraction upstream outside selected scope');g=b.g
    g.add_source_item(SourceItem('library_input_wording','Associated manuscript Results52 describes approximately4ng for library preparation, whereas detailed Methods96 specifies8ng of each RNAseq/EndoVIPER replicate.','Selected model uses the detailed Methods8ng allocation; actual used value and final published wording unverified. This is an associated-manuscript notation difference, not a claimed final-publication error.'))
    fragments = molecule('Human brain RNA fragment', (role('RNA fragment; exact ends open'),))
    glyoxalated = molecule('Glyoxal-treated RNA fragment', (
        role('RNA fragment with guanosine adducts; exact positions open'),))
    b.op('fragment', 'Fragment the human brain mRNA', S.FRAGMENTATION,
         inputs=(b.cond('fragment_reagents', 'NEBNext Magnesium RNA Fragmentation Module'),),
         product='Fragmented mRNA', state=fragments)
    b.clean('fragment_precip','Source ethanol precipitation after fragmentation')
    b.op('glyoxal', 'Form reversible guanosine adducts on fragmented RNA',
         S.CHEMICAL_CONVERSION, state=glyoxalated,
         inputs=(b.stock('glyoxal_reagent', 'Glyoxal'),
                 b.cond('glyoxal_conditions', 'Source glyoxal reaction conditions')))
    b.clean('glyoxal_precip','Source ethanol precipitation after glyoxalation')
    sample = g.product('nanodrop_selected', 'RNA aliquot for NanoDrop quantification',
                       K.QC, state=b.x.state)
    stock = g.product('nanodrop_remainder', 'RNA stock retained for the four preparations',
                      K.MOLECULAR, state=b.x.state)
    g.react('nanodrop', 'Allocate a separate quantification aliquot', S.SPLIT,
            ((b.x, R.TEMPLATE),), (sample, stock), changes_molecule=False)
    instrument = g.input('nanodrop_instrument', 'Source NanoDrop spectrophotometer',
                         K.CONDITION, source=AUTHORITY)
    measurement = g.product('nanodrop_concentration', 'RNA concentration for the allocation',
                            K.CONDITION)
    assayed = g.product('nanodrop_assayed', 'RNA aliquot after NanoDrop measurement',
                        K.QC, state=sample.state)
    g.react('measure_nanodrop', 'Quantify the analytical aliquot', S.GENERIC,
            ((sample, R.TEMPLATE), (instrument, R.CONDITION)), (measurement, assayed),
            changes_molecule=False, source=AUTHORITY)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Physical analytical material.'))
    b.x = stock
    parts=[g.product(k,v,K.MOLECULAR,state=stock.state) for k,v in [('control1','Source500ng RNAseq comparator1 in30ul water, frozen at-80C for later use'),('control2','Source500ng RNAseq comparator2 in30ul water, frozen at-80C for later use'),('selected','Source500ng EndoVIPER replicate1'),('replicate2','Source500ng parallel EndoVIPER replicate2'),('remaining','Unallocated glyoxalated RNA stock; recovery and amount unassigned')]]
    g.react('allocations','Source reported500ng to each of four tubes; quantitative recovery not asserted',S.SPLIT,((b.x,R.TEMPLATE),(measurement,R.CONDITION)),tuple(parts),changes_molecule=False)
    g.declare_reviewed_scope((instrument.id, 'measure_nanodrop', 'allocations'), AUTHORITY)
    for z in parts[:2]:g.mark_terminal(Terminal(z.id,Disposition.STORED,z.label+'; actual saved stock, downstream preparation outside selected trace.'))
    for z in parts[3:]:g.mark_terminal(Terminal(z.id,Disposition.UNRESOLVED,z.label+'; downstream preparation outside selected replicate, no assumed pooling.'))
    b.x=parts[2]
    # Source buffer contains BSA; component decomposition is inventory accounting, not a physical separation.
    buf=g.input('ev_buffer','Source1x EV binding buffer with30ug/ml BSA; preparation packaging unassigned',K.MOLECULAR)
    carrier=g.product('buffer_bsa','Same binding-buffer BSA component',K.MOLECULAR);condition=g.product('buffer_conditions','Same buffer19mMTris/100mMNaCl/1mMCaCl2/15uMEDTA/150uMDTT/.025percentTriton/7percentglycerol pH7.4',K.CONDITION)
    g.react('binding_buffer_components','Copresent source buffer components, not physical fractions or extra BSA addition',S.GENERIC,((buf,R.TEMPLATE),),(carrier,condition),changes_molecule=False)
    b.op('bind', 'Bind glyoxal-treated RNA with MBP–eEndoV in calcium buffer',
         kind=S.BINDING,
         inputs=(b.stock('endov','Actual source MBP-eEndoV recognition protein100nM',K.SELECTION,R.SELECTION),
                 (carrier,R.STRUCTURAL),(condition,R.CONDITION),
                 b.cond('rnasin','Actual120U RNasin Plus protective reagent')),
         product='RNA–MBP–eEndoV complexes and unbound RNA in the same preparation')
    beadstock=g.input('bead_slurry','Source300ul anti-MBP magnetic bead slurry; allocation across replicates unassigned',K.MOLECULAR)
    washed=g.product('washed_beads','Source washed anti-MBP bead preparation',K.MOLECULAR);wash=g.product('bead_wash','Actual excluded bead-wash fraction',K.WASTE)
    g.react('wash_beads','Source extensive EV-buffer wash before binding',S.CLEANUP,((beadstock,R.TEMPLATE),b.cond('ev_wash','Source19mMTris/100mMNaCl/1mMCaCl2/7percentglycerol pH7.4')),(washed,wash));g.discard(wash,'Source prewash excluded.')
    bead=g.product('selected_beads','Selected bead allocation for represented replicate; volume unassigned',K.SELECTION);beadrest=g.product('bead_remainder','Other/unallocated washed-bead stock',K.MOLECULAR)
    g.react('bead_allocation','Bead stock selected allocation; per-replicate dose not assigned',S.SPLIT,((washed,R.TEMPLATE),),(bead,beadrest));g.mark_terminal(Terminal(beadrest.id,Disposition.UNRESOLVED,'Stock allocation for parallel sample or remainder unassembled.'))
    bound=g.product('bound','Actual source bead-associated RNA/protein mixture',K.MOLECULAR);unbound=g.product('unbound','Actual discarded capture supernatant',K.WASTE)
    g.react('capture','Source anti-MBP capture RT2h end-over-end rotation',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(bead,R.SELECTION)),(bound,unbound));g.discard(unbound,'Source explicitly discards capture supernatant; no complete specificity/yield claim.');b.x=bound
    b.clean('bound_wash','Source three500ul EV washes')
    eluate=g.product('eluate','Actual95C10min200ul EV eluate SUPERNATANT',K.MOLECULAR,state=glyoxalated);residual=g.product('residual_beads','Residual beads after collection',K.MOLECULAR)
    g.react('elute','Source0.5MTEAA pH8.6/47.5percentformamide/.01percentSDS95C10min',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('elution_buffer','Actual200ul EV elution conditions')),(eluate,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Residual bead fraction fate/remaining RNA unassigned.'));b.x=eluate
    b.clean('spin_filter','Source0.22uM microfuge spin filter removes residual beads; unit retained as printed')
    b.clean('monarch','Source Monarch RNA Cleanup, water elution')
    b.op('deprotect', 'Remove reversible glyoxal adducts from the recovered RNA',
         S.CHEMICAL_CONVERSION,
         inputs=(b.cond('deprotect_buffer', 'Source phosphate saline and DMSO deprotection mixture'),),
         state=molecule('Selected deprotected RNA', (role('RNA fragment with inosine; sequence and ends open'),)),
         product='Deprotected RNA preparation; extent of removal across the population unassigned')
    b.clean('deprotect_precip','Source ethanol precipitation and water resuspension')
    b.aliquot('bioanalyzer','Actual Bioanalyzer6000RNA Pico analytical allocation',qc=True)
    b.aliquot('kit_input','Source8ng selected enriched RNA for library preparation','Actual8ng EndoVIPER RNA','Untransferred enriched RNA stock')
    kitstock=g.input('kit_inventory','Aggregate historical PicoV2 kit supplies; actual packaging/stock counts and internal order unassigned',K.MOLECULAR)
    i5=g.product('kit_i5','Source8-base i5 sample-index oligo component; whole adapter/index body unassembled',K.OLIGO,chemical_state={'sample_index':feature('endoviper.i5','sample_index','unknown',note='Source8-base i5; value/coordinate/whole oligo unassembled')})
    i7=g.product('kit_i7','Source8-base i7 sample-index oligo component; whole adapter/index body unassembled',K.OLIGO,chemical_state={'sample_index':feature('endoviper.i7','sample_index','unknown',note='Source8-base i7; value/coordinate/whole oligo unassembled')})
    other=g.product('kit_other','Other kit molecular supplies; whole identities and internal reactions unassembled',K.MOLECULAR)
    g.react('kit_components','Inventory decomposition only; not evidence of one prepared mix or fresh duplicate supplies',S.GENERIC,((kitstock,R.TEMPLATE),),(i5,i7,other),changes_molecule=False)
    guide = 'Takara SMARTer Stranded Total RNA-Seq v2 Pico Input Mammalian guide, Fig. 1 and §V'
    detailed = 'Knutson and Heemstra 2020, Basic Protocol 3 and Figure 7 (PMC7313397); kit-reference route'
    rt = b.cat('pico_rt', 'SMARTScribe reverse transcriptase')
    random_primer = b.stock('pico_random', 'SMART Pico random hexamer primer contribution', K.OLIGO)
    tso_tail = Segment('Reference SMART template-switch GGG contact', 'GGG', inferred=True)
    tso_parts = (role('Unassigned SMART oligo body', inferred=True), tso_tail)
    tso_state = Scene()
    tso_state.strand('SMART oligo', tso_parts)
    tso = b.stock('pico_tso', 'SMART template-switching oligo contribution', K.OLIGO,
                  state=tso_state, source=detailed)
    c_track = Segment('Terminal dC tract for the selected switching event', 'CCC', inferred=True)
    first_strand = (role('Random-primer-derived region and copied RNA'), c_track)
    unswitched = Scene()
    unswitched.strand('cDNA', first_strand, label='INFERRED — local first-strand view')
    b.op('pico_cdna', 'INFERRED — reverse-transcribe the selected RNA with SMART oligo present',
         kind=S.REVERSE_TRANSCRIPTION, inputs=(random_primer, tso, rt, (other, R.STRUCTURAL)),
         state=unswitched, product='First-strand cDNA and reaction companions', source=detailed)
    occupied = Scene()
    occupied.strand('cDNA', first_strand, label='INFERRED — selected cDNA terminus')
    occupied.anneal('SMART oligo', tso_parts, to='cDNA', pair=(tso_tail.name, c_track.name))
    occupied.note('SMART oligo', 'Only the GGG/CCC contact is represented. The oligo body is unassigned.')
    b.op('pico_switch_contact', 'INFERRED — align the SMART oligo in the same RT mixture',
         kind=S.HYBRIDIZATION, inputs=(tso,), state=occupied,
         product='Local SMART oligo contact on one first-strand product', source=detailed)
    switched = Scene()
    switched.strand('cDNA', (*first_strand, role('Copied SMART adapter interval')),
                    label='INFERRED — regional template-switched cDNA')
    b.op('pico_switch', 'INFERRED — extend the same cDNA using the bound SMART oligo',
         kind=S.TEMPLATE_SWITCHING, inputs=(tso, rt), state=switched,
         product='Template-switched cDNA and remaining first-strand reaction', source=detailed)
    indexed = Scene.duplex([
        Segment('RNA-derived DNA interval', 'XXXXXXXX', placeholder=True),
        unswitched.strands['cDNA'].segs[-1],
        Segment('SMART adapter interval', 'XXXXXXXX', placeholder=True),
    ], label='INFERRED — regional indexed duplex; index coordinates outside view')
    pcr1 = b.cat('pico_pcr1_enzyme', 'SeqAmp DNA polymerase for the first PCR')
    b.op('kit', 'INFERRED — add the i5 and i7 indexes in the first kit amplification',
         kind=S.PCR, inputs=((i5, R.STRUCTURAL), (i7, R.STRUCTURAL), pcr1), state=indexed,
         geometry=PCRGeometry.unavailable(switched, reason='Actual index primer orders and contacts remain open.'),
         product='First amplification preparation with both index contributions', source=detailed)
    b.clean('pico_first_clean', 'INFERRED — purify the indexed cDNA before ZapR treatment')
    zapr = g.input('pico_zapr', 'ZapR nuclease contribution', K.CATALYST,
                   source=guide, inferred=True)
    probes = g.input('pico_r_probes', 'R-Probes recognizing ribosomal cDNA', K.MOLECULAR,
                     source=guide, inferred=True)
    b.op('pico_zapr_digest', 'INFERRED — treat the indexed mixture with the ribosomal cDNA depletion system',
         kind=S.DIGESTION, inputs=((zapr, R.CATALYST), (probes, R.STRUCTURAL)),
         product='Indexed cDNA species and cleaved rRNA-derived cDNA in the same mixture', state=indexed)
    pcr2 = b.cat('pico_pcr2_enzyme', 'SeqAmp DNA polymerase for the finishing PCR')
    primer_stock = g.input('pico_pcr2_primers', 'Kit PCR2 Primers v2 stock', K.OLIGO, source=detailed)
    components = tuple(g.product('pico_pcr2_' + end, 'PCR2 primer at the ' + end + ' end', K.OLIGO)
                       for end in ('first', 'opposite'))
    g.react('pico_pcr2_inventory', 'Show both primer roles in the PCR2 stock', S.GENERIC,
            ((primer_stock, R.TEMPLATE),), components, changes_molecule=False, source=detailed)
    b.op('pico_finishing', 'INFERRED — amplify the retained library targets', kind=S.PCR,
         inputs=(pcr2, *((primer, R.STRUCTURAL) for primer in components)), state=indexed,
         geometry=PCRGeometry.unavailable(b.x.state, reason='Both PCR2 primer footprints remain open.'),
         product='Finishing PCR mixture; indexes inherited from the first PCR', source=detailed)
    g.declare_reviewed_scope(('pico_rt', 'pico_random', 'pico_tso', 'pico_switch_contact', 'pico_switch', 'pico_pcr1_enzyme',
                              'pico_pcr2_enzyme', primer_stock.id, 'pico_pcr2_inventory'), detailed)
    b.clean('pico_final_clean', 'INFERRED — recover the library from the finishing reaction')
    g.declare_reviewed_scope(('pico_cdna', 'kit', 'pico_first_clean', 'pico_zapr', 'pico_r_probes',
                              'pico_zapr_digest', 'pico_finishing', 'pico_final_clean'), guide)
    g.declare_reviewed_scope((
        'source', 'fragment_reagents', 'fragment', 'fragment_precip_condition', 'fragment_precip',
        'glyoxal_reagent', 'glyoxal_conditions', 'glyoxal', 'glyoxal_precip_condition',
        'glyoxal_precip', 'nanodrop', 'ev_buffer', 'binding_buffer_components',
        'endov', 'rnasin', 'bind', 'bead_slurry', 'ev_wash', 'wash_beads',
        'bead_allocation', 'capture', 'bound_wash_condition', 'bound_wash',
        'elution_buffer', 'elute', 'spin_filter_condition', 'spin_filter',
        'monarch_condition', 'monarch', 'deprotect_buffer', 'deprotect',
        'deprotect_precip_condition', 'deprotect_precip', 'bioanalyzer', 'kit_input',
        'kit_inventory', 'kit_components',
    ), 'Associated PMC7286354 native EndoVIPER-seq Methods. Published Fig. S8 '
       'independently shows the RNA before and after fragmentation and enrichment.')
    g.declare_reviewed_scope(('pico_first_clean_condition', 'pico_final_clean_condition'), guide)
    g.add_source_item(SourceItem(
        'published_native_method', 'Published EndoVIPER-seq sequencing method',
        'The full ACS version of record remains inaccessible. Published Supplementary Figure S8 '
        'follows the human brain RNA into the selected fraction. Figures S9–S11 use targeted '
        'RT-PCR or Sanger controls and cannot assign the native Pico v2 primer sites.'))
    b.finish()
    return g

PAGE_FILE = 'endoviper-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'EndoVIPER-seq human brain RNA library'
    plan = graph.sequencing['library']
    workflow = workflow_from_protocol_graph(graph, 'glyoxal_product', stop_steps={'fragment'})
    for key, caption in (
        ('eluate', 'Recover inosine-enriched RNA from the affinity capture'),
        ('deprotect_product', 'Remove the glyoxal adducts from the recovered RNA'),
        ('pico_switch_product', 'INFERRED — make template-switched cDNA'),
        ('kit_product', 'INFERRED — add the i5 and i7 indexes in the first PCR'),
        ('library', 'Recover the cDNA library after ribosomal cDNA depletion and finishing PCR'),
    ):
        workflow.react(caption, graph.materials[key].state.rows())
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_endoviper-seq.html">Research notes</a></p>',
        info('EndoV affinity capture enriches inosine-containing fragments from human brain mRNA. '
             'After elution and deprotection, the recovered RNA is copied by the named Pico v2 workflow.'),
        '<h2>Sequencing readout</h2>',
        info('Paired 150-base reads support editing-site calls after alignment. In the Pico v2 '
             'reference, Read 1 is antisense to the input RNA and Read 2 is in the RNA orientation. '
             'Processing clips the first three adapter-derived bases of Read 2. '
             'The first PCR supplies the two eight-base sample indexes.'),
        info('The preview uses the associated manuscript’s 8 ng library input. Its Results '
             'describe approximately 4 ng. The published figures trace RNA enrichment and '
             'separate targeted sequencing controls. The full ACS article, historical kit '
             'oligo orders and occupied sequencing primer sites remain open.'),
        '<h2>From human brain RNA to the paired-end library</h2>',
        workflow_panel(workflow),
        '<details><summary>Affinity enrichment and library input</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'kit_input_selected')),
        '</details>',
        '<details><summary>Template switching, indexing and depletion</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library', stop_steps={'kit_input'})),
        '</details>',
        '<details><summary>Read assignments and index acquisition</summary>',
        read_spec_table(tuple(
            read_spec(read, plan.read_lengths[read], plan.read_uses[read], 'include')
            for read in plan.acquired_roles
        ), 'Mate orientation follows the named Pico v2 reference.'),
        info(plan.limitation), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Native affinity route not EndoV cleavage',g.steps['bind'].kind,S.BINDING)
    c('Capture consumes selected500ng',g.steps['bind'].inputs[0].material,'selected')
    c('Actual unbound capture fraction discarded',g.terminals['unbound'].disposition,Disposition.DISCARD)
    c('Elution supernatant retained',g.steps['spin_filter'].inputs[0].material,'eluate')
    c('Fresh library input selected after QC',g.steps['pico_cdna'].inputs[0].material,'kit_input_selected')
    c('Buffer BSA supplied as molecule',g.materials['buffer_bsa'].kind,K.MOLECULAR)
    c('BSA not fresh duplicate stock','buffer_bsa' in g.steps['binding_buffer_components'].outputs,True)
    c('Template switching uses the cDNA from the same reverse-transcription reaction',
      (g.steps['pico_switch_contact'].inputs[0].material,
       g.steps['pico_switch'].inputs[0].material),
      ('pico_cdna_product', 'pico_switch_contact_product'))
    c('Both actual kit index components consumed',tuple(i.material for i in g.steps['kit'].inputs[1:3]),('kit_i5','kit_i7'))
    c('Submission uses the recovered library',g.steps['library_load'].inputs[0].material,'pico_final_clean_kept')
    c('Both reported acquisition mates have read assignments',
      set(g.sequencing['library'].read_uses), {'Read 1', 'Read 2'})
    c('Frozen comparator actual storage fates',tuple(g.terminals[k].disposition for k in ('control1','control2')),(Disposition.STORED,Disposition.STORED))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'jacs.9b13406_PMC7286354.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1021/jacs.9b13406')):
        t=''.join(p.read_text().split());c('Actual source glyoxal deprotection','65°Cfor2hours'in t,True);c('Actual source8ng kit allocation','8ngofeachRNA-seqandEndoVIPER-seq'in t,True)
    c('Private incomplete model',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
