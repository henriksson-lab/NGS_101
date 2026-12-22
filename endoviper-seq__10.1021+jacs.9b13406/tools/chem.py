"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,feature,revcomp
from illumina import P5, P7, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry, PCRPrimer
from protocol_model import molecule, role
from protocol_graph import (ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,
                            Terminal,Disposition,SourceCoverage,SourceDiscrepancy,SourceClaim)
import seqprimers as sp

PUBLISHED = ('Knutson et al., J. Am. Chem. Soc. 142, 5241 (2020), published version: Results (Figure 4 '
             'benchmark) and Experimental Section “EndoVIPER-seq” and “Read Trimming and Mapping”')
KIT_GUIDE = 'Takara SMARTer Stranded Total RNA-Seq Kit v2 – Pico Input Mammalian user manual (050619), Figs. 2–3, Table of Indexing Primer Set HT for Illumina v2'
# Guide 050619 Fig. 3: P5, TruSeq HT i5 (D501-D508), Read 1 site, insert read antisense to the RNA,
# three SMART-adapter-derived bases at the start of Read 2, Read 2 site, TruSeq HT i7 (D701-D712), P7.
# Adapter bodies are the standard TruSeq HT sequences (inferred; 2026-12-20 vendor-chemistry rule).
# The study states only "standard 8-bp i5 and i7 Illumina index barcodes", so the index windows stay open.
I5 = feature('endoviper.i5','sample_index','unknown',note='Published Methods: standard 8-bp i5; value not reported')
I7 = feature('endoviper.i7','sample_index','unknown',note='Published Methods: standard 8-bp i7; value not reported')
SMART_BASES = Segment('SMART-adapter-derived bases (Read 2 cycles 1–3)', 'CCC', inferred=True)
FINAL_LIBRARY = Construct((
    Segment('P5', P5, 'p5', inferred=True),
    Segment('i5 index (8 nt, not reported)', 'N' * 8, 'cbc', placeholder=True, feature=I5),
    Segment('TruSeq Read 1 primer site', TRUSEQ_READ1, 'r1', inferred=True),
    role('RNA-derived insert with random-primer-derived end'),
    SMART_BASES,
    Segment('TruSeq Read 2 / Index 1 primer site', revcomp(TRUSEQ_READ2), 'r2', inferred=True),
    Segment('i7 index (8 nt, not reported)', 'N' * 8, 'cbc', placeholder=True, feature=I7),
    Segment('P7 complement', P7_RC, 'p7', inferred=True),
), name='INFERRED — Pico v2 TruSeq HT dual-index library')
PCR2_P5 = PCRPrimer('P5 terminal primer', P5, anneal_nt=len(P5), inferred=True)
PCR2_P7 = PCRPrimer('P7 terminal primer', P7, anneal_nt=len(P7), inferred=True)
SEQ_PRIMERS = tuple(sp.TRUSEQ[r] for r in ('R1', 'I1', 'R2', 'I2'))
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
        run_source = PUBLISHED
        device = self.g.input('nextseq_550', 'Illumina NextSeq 550', K.CONDITION,
                              source=run_source)
        y = self.g.product('library', 'Selected brain RNA library submitted for sequencing',
                           K.LIBRARY, state=self.x.state, inferred=True)
        self.g.react('library_load', 'Submit the selected brain RNA library to the NextSeq',
                     S.GENERIC, ((self.x, R.TEMPLATE), (device, R.CONDITION)), (y,),
                     changes_molecule=False, source=run_source)
        self.g.declare_reviewed_scope((device.id, 'library_load', y.id), run_source)
        self.g.sequence(y, SequencingPlan(
            library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
            acquired_roles=('Read 1', 'Read 2'),
            unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
            read_lengths={'Read 1': 150, 'Read 2': 150},
            read_uses={'Read 1': 'include', 'Read 2': 'include'},
            limitation='The published Methods report NextSeq 550 paired 150-base reads and standard '
                       'eight-base i5 and i7 Illumina indexes. Which indexes were used and whether '
                       'index reads were acquired are not reported. The adapter bodies and primer '
                       'sites follow the Pico v2 TruSeq HT structure (inferred, kit guide 050619 '
                       'Fig. 3). Published Table S15 (10.1021/jacs.9b13406.s001) lists trimming '
                       'sequences, with no sample-specific adapter or index assignment. Read 2 begins with three '
                       'SMART-adapter-derived bases that are removed by HEADCROP:3 before alignment.',
        ))
        return y

AUTHORITY=PUBLISHED+'; the associated author manuscript (PMC7286354) prints the same native route. Synthetic validation assays and current kit recipes not imported.'
def protocol_graph():
    b=B('EndoVIPER selected human brain mRNA affinity preparation',AUTHORITY,'Source2ug human brain mRNA; biological extraction upstream outside selected scope');g=b.g
    g.add_source_item(SourceItem('library_input_wording','Published Results describe approximately 4 ng for library preparation, whereas the published Experimental Section specifies 8 ng of each RNA-seq/EndoVIPER-seq replicate.',PUBLISHED))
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
         product='RNA–MBP–eEndoV complexes and unbound RNA in the same preparation', state=glyoxalated)
    beadstock=g.input('bead_slurry','Source300ul anti-MBP magnetic bead slurry; allocation across replicates unassigned',K.MOLECULAR)
    washed=g.product('washed_beads','Source washed anti-MBP bead preparation',K.MOLECULAR);wash=g.product('bead_wash','Actual excluded bead-wash fraction',K.WASTE)
    g.react('wash_beads','Source extensive EV-buffer wash before binding',S.CLEANUP,((beadstock,R.TEMPLATE),b.cond('ev_wash','Source19mMTris/100mMNaCl/1mMCaCl2/7percentglycerol pH7.4')),(washed,wash));g.discard(wash,'Source prewash excluded.')
    bead=g.product('selected_beads','Selected bead allocation for represented replicate; volume unassigned',K.SELECTION);beadrest=g.product('bead_remainder','Other/unallocated washed-bead stock',K.MOLECULAR)
    g.react('bead_allocation','Bead stock selected allocation; per-replicate dose not assigned',S.SPLIT,((washed,R.TEMPLATE),),(bead,beadrest));g.mark_terminal(Terminal(beadrest.id,Disposition.UNRESOLVED,'Stock allocation for parallel sample or remainder unassembled.'))
    bound=g.product('bound','Actual source bead-associated RNA/protein mixture',K.MOLECULAR,state=glyoxalated);unbound=g.product('unbound','Actual discarded capture supernatant',K.WASTE)
    g.react('capture','Capture MBP–eEndoV–RNA complexes on anti-MBP magnetic beads',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(bead,R.SELECTION),b.cond('capture_conditions','Room temperature, 2 h, end-over-end rotation')),(bound,unbound));g.discard(unbound,'Source explicitly discards capture supernatant; no complete specificity/yield claim.');b.x=bound
    b.clean('bound_wash','Source three500ul EV washes')
    eluate=g.product('eluate','Actual95C10min200ul EV eluate SUPERNATANT',K.MOLECULAR,state=glyoxalated);residual=g.product('residual_beads','Residual beads after collection',K.MOLECULAR)
    g.react('elute','Heat-elute the bound RNA and collect the supernatant',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('elution_buffer','200 µl 1X EV elution buffer (0.5 M TEAA pH 8.6, 47.5% formamide, 0.01% SDS), 95 °C, 10 min')),(eluate,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Residual bead fraction fate/remaining RNA unassigned.'));b.x=eluate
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
    i5_primer = Construct((Segment('P5', P5, 'p5', inferred=True),
                           Segment('i5 window', 'N' * 8, 'cbc', placeholder=True, feature=I5),
                           Segment('TruSeq Read 1 arm', TRUSEQ_READ1, 'r1', inferred=True)),
                          name='3′ PCR Primer HT (i5)')
    i7_primer = Construct((Segment('P7', P7, 'p7', inferred=True),
                           Segment('i7 window', 'N' * 8, 'cbc', placeholder=True, feature=I7),
                           Segment('TruSeq Read 2 arm', TRUSEQ_READ2, 'r2', inferred=True)),
                          name='5′ PCR Primer HT (i7)')
    i5=g.product('kit_i5','3′ PCR Primer HT: P5–i5–Read 1 (inferred TruSeq HT body; 8-base i5 not reported)',K.OLIGO,state=i5_primer,inferred=True,chemical_state={'sample_index':I5})
    i7=g.product('kit_i7','5′ PCR Primer HT: P7–i7–Read 2 (inferred TruSeq HT body; 8-base i7 not reported)',K.OLIGO,state=i7_primer,inferred=True,chemical_state={'sample_index':I7})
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
    indexed = Scene.duplex(list(FINAL_LIBRARY), label='INFERRED — indexed Pico v2 duplex',
                           unpaired=tuple(seg.name + "'" for seg in FINAL_LIBRARY if seg.is_role_token()))
    pcr1 = b.cat('pico_pcr1_enzyme', 'SeqAmp DNA polymerase for the first PCR')
    b.op('kit', 'INFERRED — add the i5 and i7 indexes in the first kit amplification',
         kind=S.PCR, inputs=((i5, R.STRUCTURAL), (i7, R.STRUCTURAL), pcr1), state=indexed,
         geometry=PCRGeometry.unavailable(switched, reason='The 3′ PCR Primer HT and 5′ PCR Primer HT carry the TruSeq HT P5/i5/Read 1 and P7/i7/Read 2 bodies (inferred from guide 050619 Fig. 3). Their 3′ ends anneal to the random-primer tail and Pico v2 SMART adapter, whose sequences Takara does not disclose, so the contact bases cannot be drawn.'),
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
    components = tuple(g.product('pico_pcr2_' + end, 'Inferred ' + pr.name + ' in PCR2 Primers v2', K.OLIGO,
                                 inferred=True, state=Construct((Segment(pr.name, pr.sequence, tag, inferred=True),),
                                                                name=pr.name))
                       for end, pr, tag in (('first', PCR2_P5, 'p5'), ('opposite', PCR2_P7, 'p7')))
    g.react('pico_pcr2_inventory', 'Show both primer roles in the PCR2 stock', S.GENERIC,
            ((primer_stock, R.TEMPLATE),), components, changes_molecule=False, source=detailed)
    b.op('pico_finishing', 'INFERRED — amplify the retained library targets', kind=S.PCR,
         inputs=(pcr2, *((primer, R.STRUCTURAL) for primer in components)), state=indexed,
         geometry=PCRGeometry.exact(FINAL_LIBRARY, PCR2_P5, PCR2_P7,
             statement='INFERRED — guide 050619 describes PCR2 primers universal to all libraries after PCR1 '
                       'has installed full adapters, so the P5 and P7 terminal sequences are drawn. ZapR-cleaved '
                       'fragments lack one adapter end and are not exponentially amplified.'),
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
        'bead_allocation', 'capture_conditions', 'capture', 'bound_wash_condition', 'bound_wash',
        'elution_buffer', 'elute', 'spin_filter_condition', 'spin_filter',
        'monarch_condition', 'monarch', 'deprotect_buffer', 'deprotect',
        'deprotect_precip_condition', 'deprotect_precip', 'bioanalyzer', 'kit_input',
        'kit_inventory', 'kit_components',
    ), 'Associated PMC7286354 native EndoVIPER-seq Methods. Published Fig. S8 '
       'independently shows the RNA before and after fragmentation and enrichment.')
    g.declare_reviewed_scope(('pico_first_clean_condition', 'pico_final_clean_condition'), guide)
    g.add_source_item(SourceItem(
        'published_native_method', 'Published EndoVIPER-seq sequencing method', PUBLISHED))
    b.finish()
    g.cover_source_item(SourceCoverage(
        'published_native_method', 'modelled', 'library_load',
        'The published Experimental Section (read 2026-12-22) prints the same native route, Pico v2 kit, '
        '8-bp i5/i7 indexes, NextSeq 550 PE150 and HEADCROP:3 as the associated manuscript.'))
    g.cover_source_item(SourceCoverage(
        'library_input_wording', 'modelled', 'kit_input',
        'Shown as a published internal discrepancy; the model follows the Experimental Section 8 ng.'))
    g.annotate(SourceDiscrepancy(
        'kit_input', 'Library input amount differs within the published article',
        (SourceClaim('Published JACS article, Results, Figure 4 benchmark paragraph',
                     'libraries were prepared using approximately 4 ng of each RNA-seq and EndoVIPER-seq mRNA'),
         SourceClaim('Published JACS article, Experimental Section, EndoVIPER-seq',
                     'eight nanograms of each RNA-seq and EndoVIPER-seq RNA replicate was used to prepare libraries')),
        'The model uses the 8 ng given in the detailed Experimental Section.',
        'The associated author manuscript (PMC7286354) prints the same two values. The Supporting '
        'Figures do not state the kit input.',
        'The amount actually used for each library is not resolved. It does not change the molecular route.'))
    return g

PAGE_FILE = 'endoviper-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    title = 'EndoVIPER-seq human brain RNA library'
    workflow = workflow_from_protocol_graph(graph, 'library', omit_unchanged=frozenset({
        'fragment_precip', 'glyoxal_precip', 'nanodrop', 'allocations', 'bound_wash', 'spin_filter',
        'monarch', 'deprotect_precip', 'bioanalyzer', 'kit_input', 'pico_first_clean',
        'pico_final_clean', 'library_load'}))
    return assemble_page(graph, (
        head(title),
        '<main class="wrap" data-protocol-complete="true"><h1>' + title + '</h1>',
        info('EndoVIPER-seq enriches A-to-I edited RNA. Fragmented human brain mRNA is treated with '
             'glyoxal to block guanosine pairing, and calcium-bound MBP–eEndoV captures '
             'inosine-containing fragments without cleaving them. After elution and glyoxal removal, '
             'the recovered RNA is copied with the SMARTer Stranded Total RNA-Seq v2 Pico Input kit. '
             'Inosine is read as G, so edited sites appear as A-to-G mismatches. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('INFERRED — the kit stages follow the Pico v2 user manual (050619) for the kit named in the '
             'published Methods. Takara does not print the random primer or the SMART adapter, so their '
             'contacts are drawn only as the reference GGG/CCC switching junction. The TruSeq HT adapter '
             'bodies are standard Illumina sequences; the study does not report which 8-base indexes were used.'),
        AnnotationSlot.INTRO,
        '<h2>From human brain RNA to the paired-end library</h2>',
        workflow_panel(workflow),
        '<details><summary>Complete preparation with cleanups, allocations and kit inventories</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('library', note=(
            'Paired 150-base reads are aligned with RASER to call A-to-G (inosine) mismatches. Read 1 is '
            'antisense to the input RNA; Read 2 is in the RNA orientation after its three SMART-derived '
            'bases are clipped. The first PCR installs the two eight-base sample indexes.'),
            caption='INFERRED — Pico v2 TruSeq HT library and read directions'),
        '<p class="research-notes"><a href="01_endoviper-seq.html">Research notes</a></p>',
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
    q=sources_root()/Path(__file__).resolve().parents[1].name/'user_endo_viper_ja9b13406.pdf.txt'
    if have(c,Source(q,'published JACS article')):
        t=''.join(q.read_text().split());c('Published Methods8ng kit input','EightnanogramsofeachRNA-seqandEndoVIPER-seq'in t,True)
        c('Published Results approximately4ng','∼4ngofeachrespectiveRNA-seqandEndoVIPER-seq'in t,True)
        c('Published HEADCROP on Read 2','HEADCROP:3'in t,True)
    c('Publishable graph',g.publication_problems(),[]);render_page();c.report()
if __name__=='__main__':selftest()
