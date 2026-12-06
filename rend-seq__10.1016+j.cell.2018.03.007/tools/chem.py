"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, DetailView, SourceItem, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), state=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.PCR, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.PCR:
        kwargs['geometry'] = PCRGeometry.unavailable(x.state, reason='The precipitated single-stranded cDNA circle is the precursor. Exact Table S4 primer orders and occupied contacts remain open.')
        if len(structural) < 2:
            for arm in ('f', 'r'):
                inputs.append((g.input(key + '_' + arm, 'Source PCR primer; exact identity/landing unassembled', K.OLIGO, state=scene(key + '_' + arm, '[source primer]')), R.STRUCTURAL))
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR, state=state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR, state=x.state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept

def aliquot(g,key,x,label):
    take=g.product(key+'_used',label,K.MOLECULAR);rest=g.product(key+'_rest','Physical unused remainder; no downstream assignment',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(take,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Retained outside selected path; not computationally discarded.'));return take

def finish(g,x,readout):
    lib=g.product('library','Source physical sequencing preparation; complete molecular endpoints unassembled',K.LIBRARY)
    g.react('interface','Sequencing interface',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib,SequencingPlan(limitation=readout+'; exact primer landing/cycle geometry unassembled.'))
    g.add_source_item(SourceItem(
        'pending', 'Complete oligos, endpoint geometry and linked chemistry originals',
        'Published STAR Methods, Key Resources Table and defining oligo workbook Table S4. '
        'https://pmc.ncbi.nlm.nih.gov/articles/instance/5978003/bin/NIHMS964513-supplement-Table_S4.xlsx'))
    return g

from circular import CircularizationGeometry, circularize_ssdna
SOURCE='Published final author-hosted Cell173(2018) source_pdf_cb028449b9993071a147.pdf Methods1549–1568,1966–1989; AMPMC5978003 selected sections consistent; S4 unreviewed.'
def protocol_graph_for(exonuclease=False):
    g=ProtocolGraph('Rend-seq'+(' Terminator control'if exonuclease else' baseline'),authority=SOURCE,representation='published_instance')
    x = g.input('rna', 'Extracted RNA from the documented E. coli K-12 MG1655 wild-type route',
                K.MOLECULAR, primary=True)
    if exonuclease:
        x=op(g,'terminator',x,'7.5ugtotalRNA17ulwater+2ul10xbufferA+1ulTerminator;30C60min',S.DIGESTION,reagent='Terminator5primeP-dependentexonuclease',product='Exonuclease-treated RNA plus digestedcomponents; no perfect elimination assumed')
        x=clean(g,'exo_clean',x,'Source isopropanol precipitation; no rRNAremoval for these samples')
    else:
        guide = 'MICROBExpress AM1905 Rev. C, Fig. 1 and §§II.B–D; study revision open'
        probes = g.input('rrna_probes', 'MICROBExpress rRNA capture oligonucleotide mix',
                         K.OLIGO, inferred=True, source=guide)
        hybrid = g.product('rrna_hybridized', 'RNA with probe-bound rRNA and uncaptured RNA',
                           K.MOLECULAR, inferred=True)
        g.react('rrna_anneal', 'INFERRED — anneal capture oligos to rRNA',
                S.HYBRIDIZATION, ((x, R.TEMPLATE), (probes, R.STRUCTURAL)),
                (hybrid,), source=guide)
        beads = g.input('rrna_beads', 'Prepared MICROBExpress oligo magnetic beads',
                        K.SELECTION, inferred=True, source=guide)
        depleted = g.product('rrna_kept', 'Recovered RNA in the supernatant and bead wash',
                             K.MOLECULAR, inferred=True)
        retained = g.product('rrna_beads_retained', 'Bead-bound rRNA hybrids and carryover',
                             K.MOLECULAR, inferred=True)
        g.react('rrna', 'INFERRED — capture the hybrids and recover the unbound RNA',
                S.AFFINITY_CAPTURE, ((hybrid, R.TEMPLATE), (beads, R.SELECTION)),
                (depleted, retained), source=guide)
        g.mark_terminal(Terminal(retained.id, Disposition.UNRESOLVED,
                                 'Bead-associated fraction excluded from the selected library.'))
        x = depleted
        x=clean(g,'rrna_clean',x,'Isopropanol precipitation;40ul10mMTrispH7')
    x=op(g,'preheat',x,'RNA95C2min thenice>=1min',S.THERMAL_TREATMENT,reagent='Source heating/cooling',product='Preheated/cooled physical RNA mixture; no cleavage assigned beforefragmentationbuffer')
    x = op(g, 'fragment', x, 'Fragment RNA with the source zinc reagent at 95 °C for 25 s',
           S.FRAGMENTATION, reagent='Source RNA fragmentation buffer',
           product='RNA with a mixture of original and newly cleaved ends')
    stop = g.input('fragmentation_stop', 'Source stop buffer followed by transfer to ice', K.CONDITION)
    stopped = g.product('stopped_fragments', 'Quenched RNA fragmentation mixture', K.MOLECULAR,
                        state=x.state)
    g.react('stop_fragmentation', 'Quench fragmentation before isolating the RNA',
            S.GENERIC, ((x, R.TEMPLATE), (stop, R.CONDITION)), (stopped,), changes_molecule=False)
    x = clean(g, 'precip', stopped, 'Source isopropanol precipitation')
    g.declare_reviewed_scope(
        ('rna', 'preheat', 'preheat_reagent', 'fragment', 'fragment_reagent',
         'fragmentation_stop', 'stop_fragmentation', 'precip', 'precip_condition'),
        'Published STAR Methods, Growth Conditions and Rend-seq library generation')
    x=clean(g,'short',x,'15percentTBE-ureaPAGE;physicallyexcise15–45ntRNA')
    rna = Segment('size-selected RNA', '[RNA fragment]', placeholder=True)
    linker = Segment('linker1 DNA', '[linker1]', placeholder=True)
    repaired_rna = Scene()
    repaired_rna.strand('RNA', [rna], mod3='OH',
                        label='Representative 3′-dephosphorylated RNA fragment')
    repaired_rna.ligation_end('RNA', rna.name, kind='single-strand',
                              polarity='3-prime', owner='substrate')
    x=op(g,'pnk',x,'T4 PNK removes RNA 3′ phosphate',S.DEPHOSPHORYLATION,
         reagent='Source T4 PNK; 5′ end status unassigned',state=repaired_rna)
    ends = Scene()
    ends.strand('linker1', [linker], mod5='adenylated', mod3='blocked')
    ends.ligation_end('linker1', linker.name, kind='single-strand', polarity='5-prime')
    linker_stock = Scene()
    linker_stock.strand('linker1', [linker], mod5='adenylated', mod3='blocked')
    adapter = g.input('linker1', 'Table S4 linker1, 5′ adenylated and 3′ blocked',
                      K.ADAPTER, state=linker_stock)
    ligase = g.input('ligate_reagent','Truncated T4 RNA ligase 2 K277Q',K.CATALYST)
    joined = Scene()
    joined.strand('joined RNA–DNA', [rna, linker], mod3='blocked')
    joined.junction('joined RNA–DNA', rna.name, linker.name, 'RNA 3′ to linker1 5′ bond')
    joined.strand('carryover', [Segment('companions','[unligated RNA, adapter and reaction material]',
                                       placeholder=True)])
    ligated = g.product('ligate_product','3′-adapted RNA and reaction companions',
                        K.MOLECULAR,state=joined)
    g.react('ligate','Ligate 100 pmol linker1 to 3 pmol RNA at 37 °C for 2.5 h in 25% PEG 8000',
            S.LIGATION, ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),
            geometry=AdapterLigationGeometry.known(
                'single-strand',x.state,ends,
                statement='The selected Methods specify a dephosphorylated RNA 3′ end and '
                          'a 5′-adenylated, 3′-blocked single-stranded DNA linker.'))
    x=ligated
    x=clean(g,'lig_clean',x,'10percentTBE-ureaPAGEsizeexcision')
    primer=g.input('ocj485','SourceS4RTprimerocj485;exactsequenceunreviewed',K.OLIGO,state=scene('ocj485','[source RT primer]'))
    reference_source = ('Johnson and Li, Genome-Wide Quantitation of Protein Synthesis Rates '
                        'in Bacteria, §3.3 Common Oligos and §3.6.5')
    contact = Scene()
    linker_site = Segment('Reference Linker-1 body', 'CTGTAGGCACCATCAAT', inferred=True)
    primer_site = Segment('Reference oCJ485 3′ arm', 'ATTGATGGTGCCTACAG', inferred=True)
    contact.strand('adapted RNA', [rna, linker_site], mod3='ddC')
    contact.junction('adapted RNA', rna.name, linker_site.name, 'RNA–linker bond')
    primer_order = [
        Segment('Reference oCJ485 5′ block', 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT', inferred=True),
        Segment('Internal Spacer 18', '[iSp18]', placeholder=True, inferred=True),
        Segment('Reference oCJ485 3′ block', 'CAAGCAGAAGACGGCATACGAGAT', inferred=True),
        primer_site,
    ]
    contact.anneal('ocj485 reference', primer_order, to='adapted RNA',
                   pair=(primer_site.name, linker_site.name),
                   label='Reference primer with its internal spacer and extendable 3′ hydroxyl',
                   mod5='P', mod3='OH')
    g.annotate(DetailView(
        'lig_clean_kept', 'INFERRED — sequence-backed oCJ485 reference contact',
        reference_source + ' specifies the published Linker-1 and oCJ485 orders for '
        'the authors’ ribosome-profiling workflow. The full reference primer includes '
        'the printed 5′ phosphate and internal Spacer 18. The matching 16-base local contact '
        'is a reference for the identically named Rend-seq reagents. Native Rend-seq '
        'orders and occupied geometry still require Table S4.',
        state=contact))
    body = Construct([Segment('ocj485-derived region', '[primer-derived region]', placeholder=True),
                      Segment('copied RNA region', '[cDNA; sequence unassigned]', placeholder=True)])
    first_copy = Scene()
    first_copy.strand('cDNA', list(body), mod5='P', mod3='OH',
                      label='Representative ligatable single-stranded cDNA')
    x=op(g,'rt',x,'SuperScriptIII50C45min withocj485',S.REVERSE_TRANSCRIPTION,
         reagent='SourceSuperScriptIII',structural=(primer,),state=first_copy)
    x=clean(g,'rt_clean',x,'10percentTBE-ureaPAGEcDNAsizeexcision; RNA/remnants removed onlytoextentofphysicalseparation')
    circle_geometry = CircularizationGeometry.known(
        'single-strand intramolecular ligation',
        statement='The selected single-stranded cDNA joins its own termini. '
                  'Exact junction bases and conversion extent remain open.')
    recovered_cdna = x.state.strands['cDNA']
    recovered_body = Construct(recovered_cdna.segs, name='PAGE-recovered first-strand cDNA')
    closed = circularize_ssdna(recovered_body, five_prime_phosphate=recovered_cdna.mod5 == 'P')
    interim = g.product('circle_interim', 'First-hour mixture with closed and potentially open cDNA',
                        K.MOLECULAR, state=closed)
    first_enzyme = g.input('circligase', 'First 100 U CircLigase addition', K.CATALYST)
    g.react('circle_first_hour', 'Incubate at 60 °C with the first CircLigase addition',
            S.CIRCULARIZATION, ((x, R.TEMPLATE), (first_enzyme, R.CATALYST)),
            (interim,), geometry=circle_geometry, source=SOURCE)
    supplemental_enzyme = g.input('circligase_supplement', 'Additional 100 U CircLigase after the first hour',
                                  K.CATALYST)
    x = g.product('circle_product', 'Circularized ss-cDNA plus unclosed templates and reagents',
                  K.MOLECULAR, state=closed)
    g.react('circle', 'Add CircLigase to the same tube and continue at 60 °C',
            S.CIRCULARIZATION, ((interim, R.TEMPLATE), (supplemental_enzyme, R.CATALYST)),
            (x,), geometry=circle_geometry, source=SOURCE)
    x=clean(g,'circle_clean',x,'Source inherited isopropanol cDNA precipitation beforePCR; postcircle rRNAcapture omitted forRend')
    g.declare_reviewed_scope(
        ('circligase', 'circle_first_hour', 'circligase_supplement', 'circle',
         'circle_clean_condition', 'circle_clean'), SOURCE)

    forward = g.input('pcr_o231', 'Source o231 PCR primer', K.OLIGO)
    reverse = g.input('pcr_index', 'Source indexing primer; member unassigned', K.OLIGO)
    body = Segment('Amplified cDNA interior', 'N' * 24, placeholder=True,
                   note='Schematic span. Native termini and index placement remain open.')
    duplex = Scene()
    duplex.strand('PCR product', [body], mod5='…', mod3='…', label='Representative paired PCR product region')
    duplex.anneal('opposite PCR strand', [body], to='PCR product',
                  pair=(body.name, body.name), mod5='…', mod3='…')
    x = op(g, 'pcr', x, 'Amplify precipitated cDNA with o231 and the indexing primer', S.PCR,
           reagent='Source Phusion DNA polymerase', structural=(forward, reverse), state=duplex,
           product='Amplified library mixture including independent reaction companions')
    x=clean(g,'pcr_clean',x,'8percentTBPAGEsizeexcision')
    return finish(g,x,'Published Rend HiSeq2000 orNextSeq500; runlength/primergeometry unassembled')
def protocol_graph():return protocol_graph_for()
def selftest():
    from checks import Check
    c=Check();a=protocol_graph();b=protocol_graph_for(True)
    c('Baseline rRNA processing precedes fragmentation',a.steps['preheat'].inputs[0].material,'rrna_clean_kept')
    c('Exonuclease route omits rRNAremoval','rrna'in b.steps,False)
    c('Exo route actually cleaned',b.steps['preheat'].inputs[0].material,'exo_clean_kept')
    c('15–45ntphysical selection precedesPNK',a.steps['pnk'].inputs[0].material,'short_kept')
    c('Ligated RNA physicallypurifiedbeforeRT',a.steps['rt'].inputs[0].material,'lig_clean_kept')
    c('cDNAcircle followsRT-PAGE',a.steps['circle_first_hour'].inputs[0].material,'rt_clean_kept')
    c('PCR follows inherited precipitation',a.steps['pcr'].inputs[0].material,'circle_clean_kept')
    c('No postcircle rRNA inheritance','post_circle_rrna'in a.steps,False)
    c('No inherited V.natriegens SMARTerfinish','smarter'in a.steps,False)
    c('Sourcegaps prevent publicendpoint',bool(a.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
