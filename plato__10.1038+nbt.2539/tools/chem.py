from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature,
                      workflow_from_protocol_graph, workflow_panel)
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from page import head,info
import seqprimers as sp
PAGE_FILE='chem.html'

DT_HANDLE = "GTGACTGGAGTTCAGACGTGT"
DT_TAIL = "T" * 24
TOLA_RT = "CGCTGCTTCTTCCGCAGCTTTAGC"
PRDREV = "CTCTTCAGCTTGCTTCTGAAGCTT"
ATT_B2 = "GAAGCTTGACAACTTTGTACAAGAAAGTTGGGTA"
P5_PRDREV = "AATGATACGGCGACCACCGA" + PRDREV
INDEX_P7 = "CAAGCAGAAGACGGCATACGAGAT"
READ1 = sp.custom("Read 1", "PRDREV-attB2-SP",
                  PRDREV + "GACAACTTTGTACAAGAAAGTTGG", "Published Supplementary Table 4")
TAIL_COMPATIBLE = Segment("Paired dA interval", "A" * len(DT_TAIL), inferred=True)
SOURCE_OLIGO_EXCEPTIONS = {
    'index': 'Published Table 4 prints /7 nt bar code/ between the two known INDEX '
             'arms. The text guard cannot match the prose placeholder to seven Ns. '
             'The local source check verifies the entire printed architecture.',
}


def dt_primer():
    return [Segment("Table 4 adaptor handle", DT_HANDLE), Segment("dT24", DT_TAIL)]


def first_extension_contact(template=None):
    scene = Scene()
    template = template or Construct([role("cDNA insert"), TAIL_COMPATIBLE])
    scene.strand("tailed cDNA", template.segments, label="INFERRED — tail-compatible cDNA interval")
    scene.anneal("Adaptor-(dT)24", dt_primer(), to="tailed cDNA", pair=("dT24", TAIL_COMPATIBLE.name),
                 unpaired=("Table 4 adaptor handle",))
    return scene


def represented_cdna():
    overlap = max(n for n in range(1, len(PRDREV)) if PRDREV[-n:] == ATT_B2[:n])
    extension = READ1.seq[len(PRDREV):]
    if not ATT_B2[overlap:].startswith(extension):
        raise ValueError("The Table 4 attB2 order does not support the named read-primer joint")
    return Construct([
        Segment("TolA100RT", TOLA_RT, inferred=True),
        role("unassigned spacer between TolA100RT and PRDREV"),
        Segment("PRDREV interval", PRDREV, inferred=True),
        Segment("attB2 continuation", extension, inferred=True),
        role("remaining attB2 and selected ORF interval"),
    ], name="Conditional ORF-derived cDNA")


def duplex(product):
    unknown = tuple(part.name + "'" for part in product if part.is_role_token())
    return Scene.duplex(product.segments, label=product.name, unpaired=unknown)


class Operations:
    def __init__(self,g):self.g=g
    def op(self,key,x,label,reagent=None,state=None,chemical_state=None):
        g=self.g;inputs=[(x,R.TEMPLATE)]
        if reagent:
            y=g.input(key+'_condition',reagent,K.CONDITION);inputs.append((y,R.CONDITION))
        y=g.product(key+'_out',label+'; preparation includes unremoved companion species',K.MOLECULAR,state=state,chemical_state=chemical_state)
        g.react(key,label,S.GENERIC,inputs,(y,));return y
    def join(self,key,inputs,label,state=None,chemical_state=None):
        g=self.g;y=g.product(key+'_out',label+'; reaction components remain until an explicit separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
        g.react(key,label,S.GENERIC,tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)),(y,));return y
    def clean(self,key,x,label):
        g=self.g;z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Source physically retained fraction: '+label,K.MOLECULAR,state=x.state)
        w=g.product(key+'_removed','Source physically removed fractions; exact composition/purity unassigned',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Only the source physical separation; no perfect selectivity asserted.');return y
    def split(self,key,x,label,other_label,other=Disposition.UNRESOLVED):
        g=self.g;y=g.product(key+'_production',label,K.MOLECULAR)
        z=g.product(key+'_other',other_label,K.MOLECULAR)
        g.react(key,'Source physical allocation: '+label,S.SPLIT,((x,R.TEMPLATE),),(y,z));g.terminals[z.id]=Terminal(z.id,other,other_label);return y,z
    def qc(self,key,x,label):
        g=self.g;y=g.product(key+'_production','Production preparation retained independently from analytical aliquot',K.MOLECULAR,state=x.state)
        z=g.product(key+'_assay',label,K.QC,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,z));return y,z
    def opaque(self,key,x,label):
        g=self.g;y=g.product(key+'_out',label,K.MOLECULAR)
        g.react(key,label,S.MAGIC,((x,R.TEMPLATE),),(y,),reason='Selected originals establish this operational continuation; full molecular inventory/geometry remains unassembled.');return y

def finish(g,x,readout):
    g.sequence(x, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 50}, limitation=readout,
        read_uses={'Read 1': 'Identify the displayed ORF by mapping sequence from its 3′ region.'},
    ))
    g.declare_reviewed_scope(tuple(g.materials)+tuple(g.steps),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unassembled source inputs, molecular geometry and directly linked targets',LIMIT));return g

def render_page():
    graph = protocol_graph()
    start = graph.materials['cdna_column_kept']
    plan = graph.sequencing[ENDPOINT]
    route = Workflow(MolecularState('Recovered cDNA copied from the selected ORF RNA',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('first_extension_pair', 'Tail the cDNA and pair the oligo(dT) adapter primer',
         'TdT adds dA to the DNA 3′ end. The selected interval accommodates the printed dT24 primer.'),
        ('first_extension_out', 'Copy the adaptor-primed cDNA',
         'The published adaptor supplies an interval that the indexing primer will use on a later copy.'),
        ('quantify_production', 'Recover the indexed PCR product',
         'The inferred two-ended copy retains the ORF interval and a separate seven-base sample barcode.'),
    ):
        output = graph.materials[key]
        state = output.state
        route.react(title, state.rows if isinstance(state, MolecularState) else state.rows(),
                    name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>PLATO</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec('Read 1', 50, plan.read_uses['Read 1'], 'include'),),
                           'The paper reports a custom single-end HiSeq 2000 read. Its ORF '
                           'sequence identifies the displayed protein. The seven-base sample barcode '
                           'assigns the library. The instrument index cycles remain open.'),
        '<h2>From the recovered ORF cDNA to the sequencing library</h2>',
        '<p>Affinity selection retains ribosome-associated RNA. Reverse transcription copies that '
        'RNA into the recovered cDNA shown here.</p>',
        workflow_panel(route),
        '<details><summary>Full affinity selection and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)), '</details>',
        '<details><summary>Custom primer contact on the inferred ORF library</summary>',
        sp.diagram(Construct(graph.materials[ENDPOINT].state.strands['top'].segs), (READ1,),
                   caption='INFERRED — custom Read 1 contact across the PRDREV and attB2 interval'),
        '</details></main>',
    ))

TITLE='PLATO — ribosome display to recovered-RNA sequencing'
SOURCE='Published Zhu et al.2013 nbt.2539 first-party main; published MOESM14 OnlineMethods Ribosome display/ORFeome precipitation/mRNA preparation/Analysis'
LIMIT='Private incomplete operational graph. Noncovalent ribosome/mRNA/protein association is separate from subsequently copied DNA. Selected Table 4 primer bodies are shown. Full product geometry, detailed linked ribosome-display backbone and kit revisions remain unreviewed. Source polyadenylates cDNA,not the original RNA. No ideal binding or recovery predicted.'
ENDPOINT='pool_out'
@dataclass(frozen=True)
class SampleIndexInventory:
    width:int=7
    semantic:object=feature('plato.sample','sample_index','unknown',note='Source7nt samplebarcode;actualmember/position unassembled')
@dataclass(frozen=True)
class DisplayPopulation:
    encoding_polymer:str='RNA'
    linkage:str='noncovalent ribosome association'
    released:bool=False
    def disrupt(self):
        if self.released:raise ValueError('Already released population')
        return replace(self,released=True)

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);o=Operations(g)
    x=g.input('entry_pool','Source normalized humanORFeomev5.1 entry clone super-pools; full backbone/insert inventory unassembled',K.MOLECULAR,primary=True)
    x=o.op('lr',x,'Source Gateway LR into pRD-DEST; recovered source constructs/physical bacterial workup unassembled','Gateway LR system; exact backbone version unreviewed')
    t7=g.input('t7b','Source T7B primer,Table4 available but uninspected',K.OLIGO);tol=g.input('tolak','Source TolAk primer,Table4 uninspected',K.OLIGO)
    x=o.join('template_pcr',(x,t7,tol),'Source PrimeSTAR10cycles amplifies linear stop-codon-free RD templates from18super-pools')
    x=o.clean('dna_column',x,'QIAquickPCRpurification of each source super-pool')
    x=o.op('superpool_mix',x,'Equal DNA weight source18super-pool combination; individual constituents/amounts unassembled')
    x=o.op('ivt',x,'T7Ribomax creates new RNA transcripts; original DNA/reagents retained','T7RibomaxLarge transcription kit')
    x=o.clean('rna_column',x,'RNeasyRNAproduct purification')
    x=o.op('translation',x,'RTS100E.coliHY30°C15min creates source ribosome-displayed ORFs; genotype remains RNA','7.5µgRNA/50µL withRNAseOUT',chemical_state=DisplayPopulation())
    x,rest=o.split('translation_allocate',x,'Source12.5µLtranslation aliquot into ice-coldRDselectionbuffer','Other translation preparation aliquots; later allocation unassembled')
    x=o.clean('clarify',x,'14000g5min4°C; move source supernatant to new ice-coldtube; sediment removed')
    bait=g.input('bait','Prepared blocked bait-bearing beads; source GST-LYN/GSTcontrols selected representative route, bait manufacture unassembled',K.MOLECULAR)
    x=o.join('bind',(x,bait),'Source100µLdisplayedRNA preparation binds blocked beads4°C6h')
    x=o.clean('wash',x,'Six500µLicecoldRDwashbuffer washes; retain source beads with associated population')
    x=o.op('disrupt',x,'EB20/20mMEDTA37°C10min disrupts ribosomal complexes and releases encoding RNA; beads/protein/RNA not automatically separated','50µLEB20+RNAseOUT',chemical_state=DisplayPopulation().disrupt())
    x=o.clean('recover_rna',x,'Source RNeasy purification of elutedRNA; exact bead-transfer geometry unassembled')
    x=o.op('fragment',x,'NEBNextmagnesium fragmentation94°C3min; RNA fragments are actual substrates','NEBNextMagnesiumRNAFragmentationModule')
    x=o.clean('spin50',x,'Spin-50mini-column cleanup of fragmentedRNA')
    rt=g.input('tolart','Source Table 4 TolA100RT primer',K.OLIGO,
               state=Construct([Segment('TolA100RT', TOLA_RT)]))
    cdna = represented_cdna()
    copied_view = Scene()
    copied_view.strand('cDNA', cdna.segments, label='INFERRED — the copy retains the source sequencing interval')
    x=o.join('rt',(x,rt),'SuperScriptIII copies the retained ORF RNA', state=copied_view)
    x=o.op('exoi',x,'Exonuclease I digests susceptible unused primer','ExonucleaseI', state=x.state)
    x=o.op('rnaseh',x,'RNase H digests RNA in the RNA–DNA hybrid','RNaseH', state=x.state)
    x=o.clean('cdna_column',x,'QIAquickPCRpurification retains source cDNA preparation')
    tailed = Construct([*cdna.segments, TAIL_COMPATIBLE], name='Conditional dT24-compatible cDNA')
    tailed_view = Scene()
    tailed_view.strand('tailed cDNA', tailed.segments, label=tailed.name)
    x=o.op('tail',x,'TdT polyadenylates the DNA 3′ end','InvitrogenTdTreactionkit', state=tailed_view)
    x=o.clean('tail_column',x,'QIAquickPCRpurification afterTdT')
    dt = g.input('adaptor_dt', 'Source Table 4 Adaptor-(dT)24 primer', K.OLIGO,
                 state=Construct(dt_primer()))
    paired = g.product('first_extension_pair', 'INFERRED local adaptor-primed cDNA contact',
                       K.MOLECULAR, state=MolecularState(
                           'Adaptor-primed cDNA', tuple(first_extension_contact(tailed).rows())),
                       chemical_state=tailed)
    bound_dt = g.product('bound_adaptor_dt', 'Adaptor primer retained in the primed cDNA preparation',
                         K.OLIGO, state=dt.state)
    g.react('bind_dt', 'INFERRED — Adaptor-(dT)24 pairs to the cDNA tail',
            S.HYBRIDIZATION, ((x, R.TEMPLATE), (dt, R.STRUCTURAL)), (paired, bound_dt))
    polymerase = g.input('first_extension_polymerase', 'Source Herculase II', K.CATALYST)
    dntps = g.input('first_extension_dntps', 'Source extension nucleotide pool', K.MOLECULAR)
    adaptor_copy = PrimerExtension(tailed, dt.state, len(DT_TAIL),
                                  'The adaptor primer extends on the tail-compatible cDNA.')
    first_product = adaptor_copy.product('First adaptor-initiated complementary strand')
    first_view = Scene()
    first_view.strand('selected complementary copy', first_product.segments, label=first_product.name)
    x = g.product('first_extension_out', 'First adaptor-initiated cDNA copy and its template',
                  K.MOLECULAR, state=first_view, chemical_state=first_product)
    g.react('first_extension', 'Extend the adaptor primer before adding the forward primer',
                S.EXTENSION, ((paired, R.TEMPLATE), (bound_dt, R.STRUCTURAL), (polymerase, R.CATALYST),
                              (dntps, R.STRUCTURAL)), (x,), geometry=adaptor_copy)
    f = g.input('p5_prdrev', 'Source Table 4 P5-PRDREV primer', K.OLIGO,
                state=Construct([Segment('P5-PRDREV', P5_PRDREV)]))
    p5_copy = PrimerExtension(first_product, f.state, len(PRDREV),
                              'P5-PRDREV pairs to the copied PRDREV interval.')
    unindexed = p5_copy.product('Conditional duplex carrying the ORF read interval')
    x=o.join('pcr1',(x,f),'P5-PRDREV copies the adaptor-initiated product', state=duplex(unindexed))
    x=o.clean('pcr1_column',x,'QIAquickPCRpurification of firstPCR')
    inventory = SampleIndexInventory()
    index = g.input('index', 'Source Table 4 INDEX primer family', K.OLIGO, chemical_state=inventory,
                    state=Construct([Segment('INDEX P7 arm', INDEX_P7),
                                     Segment('Sample barcode', 'N' * inventory.width, placeholder=True,
                                             feature=inventory.semantic),
                                     Segment('INDEX 3′ arm', DT_HANDLE)]))
    indexed = PrimerExtension(unindexed, index.state, len(DT_HANDLE),
                              'The INDEX primer pairs to the copied adaptor handle.').product(
                                  'Conditional indexed ORF duplex')
    x=o.join('pcr2',(x,index),'Copy with the reported seven-base INDEX primer', state=duplex(indexed))
    x=o.clean('pcr2_column',x,'QIAquickPCRpurification of secondPCR')
    x, assay = o.qc('quantify', x, 'Analytical aliquot of purified second PCR product')
    qpcr_source = 'Published PLATO Supplementary Online Methods, p. 6'
    primer_mix = g.input('quantify_primers', 'Source P5/P7_2 analytical primer mix', K.MOLECULAR)
    primers = tuple(g.product('quantify_'+arm.lower(), arm+' contribution to the same analytical mix', K.OLIGO)
                    for arm in ('P5', 'P7_2'))
    g.react('quantify_primer_inventory', 'Identify the two priming roles in the analytical stock',
            S.GENERIC, ((primer_mix, R.TEMPLATE),), primers, changes_molecule=False, source=qpcr_source)
    qpcr = g.input('quantify_supermix', 'Platinum SYBR Green qPCR SuperMix', K.CATALYST)
    result = g.product('quantify_result', 'DNA and reagents in the analytical qPCR tube', K.QC)
    concentration = g.product('quantify_concentration', 'Concentration estimate for library pooling', K.CONDITION)
    g.react('quantify_measure', 'Quantify the released analytical aliquot on the 7500 Fast',
            S.PCR, ((assay, R.TEMPLATE), *((primer, R.STRUCTURAL) for primer in primers),
                    (qpcr, R.CATALYST)), (result, concentration), source=qpcr_source,
            geometry=PCRGeometry.unavailable(assay.state, reason='Native second-PCR product '
                                             'and occupied quantification sites remain open.'))
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical material stays outside sequencing.'))
    others=g.input('other_libraries','Other source independently prepared/quantified secondPCR libraries; actual batch identities unassembled',K.MOLECULAR)
    pooled = g.product('pool_out', 'Multiplex pool of independently quantified libraries', K.LIBRARY,
                       state=x.state)
    g.react('pool', 'Combine separately quantified library contributions for sequencing', S.POOL,
            ((x, R.TEMPLATE), (others, R.TEMPLATE), (concentration, R.CONDITION)),
            (pooled,), changes_molecule=False)
    x = pooled
    return finish(g,x,'PublishedHiSeq2000,multiplexSE50,customPRDREV-attB2-SP; Table 4 confirms the primer order; native full-strand landing remains unresolved.7ntsamplebarcodes assigned computationally,not additional chemical steps.')

def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();g=protocol_graph();d=DisplayPopulation()
    c('Disruption releases RNA without relabeling genotypeDNA',(d.disrupt().encoding_polymer,d.disrupt().released),('RNA',True))
    c('Original population retained as immutable source class',d.released,False)
    c('Translation aliquot remainder has explicit unresolved fate',g.terminals['translation_allocate_other'].disposition,Disposition.UNRESOLVED)
    c('EDTA release precedes physicalRNApurification',g.steps['recover_rna'].inputs[0].material,'disrupt_out')
    c('RNaseH receives unremovedExoI reaction',g.steps['rnaseh'].inputs[0].material,'exoi_out')
    c('TdT follows physical cDNA purification',g.steps['tail'].inputs[0].material,'cdna_column_kept')
    c('Forward primer added after firstsingleextension',g.steps['pcr1'].inputs[0].material,'first_extension_out')
    library = Construct(g.materials[ENDPOINT].state.strands['top'].segs)
    hit = sp.locate(library, READ1)
    c('The custom read primer matches the conditional duplex without a free 5′ end',
      (hit.strand, hit.free5), ('top', 0))
    workbook = sources_root() / Path(__file__).resolve().parents[1].name / 'nbt.2539_41587_2013_BFnbt2539_MOESM15_ESM.xlsx.txt'
    if have(c, Source(workbook, 'https://doi.org/10.1038/nbt.2539')):
        orders = dict((parts[0].strip(), ''.join(parts[1].split()))
                      for line in workbook.read_text().splitlines()
                      if len(parts := line.split('\t', 2)) > 1)
        printed_index = orders['INDEX'].replace('5’-', '').replace('-3’', '').replace('/7ntbarcode/', 'N' * 7)
        c('Table 4 INDEX arms bracket the exact seven-base placeholder',
          g.materials['index'].state.top(), printed_index)
    c('Sequencing pool excludes analytical qPCRaliquot',g.steps['pool'].inputs[0].material,'quantify_production')
    c('Fullsourcegeometry incomplete',g.publishable,False);c.report()
