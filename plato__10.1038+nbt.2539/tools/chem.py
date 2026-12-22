from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature,
                      workflow_from_protocol_graph, workflow_panel)
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from pcr import PCRPrimer
from protocol_views import SequencingReadout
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
T7B = "ATACGAAATTAATACGACTCACTATAGGGAGACCACAACGG"
TOLAK = "CCGCACACCAGTAAGGTGTGCGGTTTCAGTTGCCGCTTTCTTTCT"
P5_QPCR = "AATGATACGGCGACCACCGA"
P7_2 = "CAAGCAGAAGACGGCATACGA"
READ1 = sp.custom("Read 1", "PRDREV-attB2-SP",
                  PRDREV + "GACAACTTTGTACAAGAAAGTTGG", "Published Supplementary Table 4")
INDEX_READ = sp.TRUSEQ["I1"]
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
    def op(self,key,x,label,reagent=None,state=None,chemical_state=None,kind=S.GENERIC,changes=True,role=R.CONDITION):
        g=self.g;inputs=[(x,R.TEMPLATE)]
        if reagent:
            mk={R.CATALYST:K.CATALYST,R.STRUCTURAL:K.MOLECULAR}.get(role,K.CONDITION)
            y=g.input(key+'_condition',reagent,mk);inputs.append((y,role))
        y=g.product(key+'_out',label+'; preparation includes unremoved companion species',K.MOLECULAR,state=state,chemical_state=chemical_state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=changes);return y
    def join(self,key,inputs,label,state=None,chemical_state=None,kind=S.GENERIC,geometry=None,catalyst=None):
        g=self.g;y=g.product(key+'_out',label+'; reaction components remain until an explicit separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
        kw={'geometry':geometry} if geometry is not None else {}
        ports=tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs))
        if catalyst:ports+=((g.input(key+'_enzyme',catalyst,K.CATALYST),R.CATALYST),)
        g.react(key,label,kind,ports,(y,),**kw);return y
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
        library=Construct(x.state.strands['top'].segs, name='Indexed PLATO ORF library'),
        primers=(READ1, INDEX_READ),
        acquired_roles=('Read 1',), read_lengths={'Read 1': 50}, limitation=readout,
        read_uses={'Read 1': 'include'},
    ))
    g.declare_reviewed_scope(tuple(g.materials)+tuple(g.steps),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unassembled source inputs, molecular geometry and directly linked targets',LIMIT))
    g.cover_source_item(SourceCoverage('unassembled', 'excluded', reason=UNASSEMBLED_REVIEW));return g

UNASSEMBLED_REVIEW = (
    'Reviewed 2026-12-21: published MOESM14 Online Methods (Plasmids; Ribosome display of human '
    'ORFeome v5.1; mRNA sample preparation and Illumina sequencing; Analysis of Illumina data) and '
    'the complete MOESM15 Table 4 "Primers for PLATO system" (T7B, TolAk, PRDREV, TolA100RT, '
    'Adaptor-(dT)24, P5-PRDREV, INDEX, P5, P7_2, PRDREV-attB2-SP, attB1, attB2). Every primer used '
    'in the template PCR, RT, library PCRs and qPCR now carries its printed sequence. The cited '
    'ribosome-display backbone (ref. 5, Amstutz et al. 2006, Cell Biology: A Laboratory Handbook, '
    '3rd ed., Vol. 1, 497-509, Elsevier book chapter) was not read and is judged outside the procedural '
    'scope (2026-12-21): it describes the plasmid from which pRD-DEST was built, so the T7B/TolAk '
    'template geometry and the spacer between the TolA100RT and PRDREV sites remain unplaced. Neither '
    'lies in the sequenced amplicon, which starts at the printed PRDREV site and ends at the INDEX primer. Kit revisions are standard commercial reagents named '
    'in the Methods. The 7-nt barcode members and instrument index cycles are not published and are '
    'shown as open.')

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
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>PLATO</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        info('PLATO displays a human ORF library on ribosomes, captures bait-bound complexes and '
             'sequences the 3′ region of each recovered ORF. The library sequences follow the published '
             'Table 4 primers. The cDNA interval between the primer sites and the dA-tail length are '
             'inferred. <a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        '<h2>From the recovered ORF cDNA to the sequencing library</h2>',
        '<p>Affinity selection retains ribosome-associated RNA. Reverse transcription copies that '
        'RNA into the recovered cDNA shown here.</p>',
        workflow_panel(route),
        '<details><summary>Full affinity selection and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)), '</details>',
        SequencingReadout(
            ENDPOINT,
            note=('The paper reports one custom 50-base single-end HiSeq 2000 read primed by '
                  'PRDREV-attB2-SP. It reads into the 3′ region of the ORF. The seven-base sample barcode '
                  'sits between the INDEX P7 arm and the adaptor handle. INFERRED — the TruSeq Index 1 '
                  'primer fits the adaptor handle. The barcode members and index cycles are not published.'),
            caption='INFERRED — indexed ORF library with the custom Read 1 primer and candidate index primer',
        ).render(graph),
        '</main>',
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
    dest=g.input('prd_dest','pRD-DEST destination vector: the ribosome-display backbone with an inserted attR1-ccdB-CMR-attR2 cassette',K.MOLECULAR)
    lr_mix=g.input('lr_condition','Gateway LR Clonase enzyme mix',K.CATALYST)
    lr_out=g.product('lr_out','pRD-ORFeome expression clones; bacterial transformation and recovery are summarized',K.MOLECULAR)
    g.react('lr','Recombine the ORFs into pRD-DEST by Gateway LR',
            S.SITE_SPECIFIC_RECOMBINATION,((x,R.TEMPLATE),(dest,R.TEMPLATE),(lr_mix,R.CATALYST)),(lr_out,));x=lr_out
    t7=g.input('t7b','Published Table 4 T7B forward primer',K.OLIGO,state=Construct([Segment('T7B',T7B)]))
    tol=g.input('tolak','Published Table 4 TolAk reverse primer',K.OLIGO,state=Construct([Segment('TolAk',TOLAK)]))
    x=o.join('template_pcr',(x,t7,tol),'Amplify linear ribosome-display templates from each super-pool',
             kind=S.PCR,geometry=PCRGeometry.unavailable(Construct([role('pRD-ORFeome super-pool template')]),
             reason='T7B and TolAk are printed in Table 4; the pRD-DEST backbone sequence between them is not '
                    'printed in the reviewed sources, so their sites are not placed on a template.'))
    x=o.clean('dna_column',x,'Purify each super-pool template (QIAquick)')
    x=o.op('superpool_mix',x,'Combine the 18 super-pool templates in equal amounts',changes=False)
    x=o.op('ivt',x,'Transcribe the templates into ORF RNA','T7 RiboMAX Large Scale RNA Production System T7 enzyme mix',kind=S.TRANSCRIPTION,role=R.CATALYST)
    x=o.clean('rna_column',x,'Purify the RNA (RNeasy)')
    x=o.op('translation',x,'Translate the RNA into stalled ribosome–mRNA–protein complexes','RTS 100 E. coli HY translation extract with ribosomes; 7.5 µg RNA per 50 µL with RNaseOUT, 30 °C, 15 min',chemical_state=DisplayPopulation(),kind=S.BINDING,role=R.STRUCTURAL)
    x,rest=o.split('translation_allocate',x,'Take one translation aliquot into selection buffer','Other translation preparation aliquots; later allocation unassembled')
    x=o.clean('clarify',x,'Clarify by centrifugation and keep the supernatant')
    bait=g.input('bait','Blocked GST-LYN bait beads (GST controls run separately); bait production summarized in the notes',K.MOLECULAR)
    x=o.join('bind',(x,bait),'Bind displayed complexes to the bait beads',kind=S.BINDING)
    x=o.clean('wash',x,'Wash the beads and keep the bound complexes')
    x=o.op('disrupt',x,'Release the encoding RNA from the ribosomal complexes with EDTA','EB20 elution buffer (20 mM EDTA) with RNaseOUT, 37 °C, 10 min',chemical_state=DisplayPopulation().disrupt(),kind=S.EXTRACTION)
    x=o.clean('recover_rna',x,'Purify the released RNA (RNeasy)')
    x=o.op('fragment',x,'Fragment the recovered RNA with magnesium','NEBNext Magnesium RNA Fragmentation Module, 94 °C, 3 min',kind=S.FRAGMENTATION)
    x=o.clean('spin50',x,'Clean up the RNA fragments (Spin-50 column)')
    rt=g.input('tolart','Source Table 4 TolA100RT primer',K.OLIGO,
               state=Construct([Segment('TolA100RT', TOLA_RT)]))
    cdna = represented_cdna()
    copied_view = Scene()
    copied_view.strand('cDNA', cdna.segments, label='INFERRED — the copy retains the source sequencing interval')
    x=o.join('rt',(x,rt),'SuperScriptIII copies the retained ORF RNA', state=copied_view, kind=S.REVERSE_TRANSCRIPTION, catalyst='SuperScript III reverse transcriptase')
    x=o.op('exoi',x,'Exonuclease I digests susceptible unused primer','ExonucleaseI', state=x.state, kind=S.DIGESTION, role=R.CATALYST)
    x=o.op('rnaseh',x,'RNase H digests RNA in the RNA–DNA hybrid','RNaseH', state=x.state, kind=S.DIGESTION, role=R.CATALYST)
    x=o.clean('cdna_column',x,'Purify the cDNA (QIAquick)')
    tailed = Construct([*cdna.segments, TAIL_COMPATIBLE], name='Conditional dT24-compatible cDNA')
    tailed_view = Scene()
    tailed_view.strand('tailed cDNA', tailed.segments, label=tailed.name)
    x=o.op('tail',x,'TdT polyadenylates the DNA 3′ end','Terminal deoxynucleotidyl transferase with dATP (Invitrogen TdT kit)', state=tailed_view, kind=S.TAILING, role=R.CATALYST)
    x=o.clean('tail_column',x,'Purify the tailed cDNA (QIAquick)')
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
    carried_dt = g.product('carried_adaptor_dt', 'Unextended Adaptor-(dT)24 left in the first-extension tube',
                           K.OLIGO, state=dt.state)
    x = g.product('first_extension_out', 'First adaptor-initiated cDNA copy and its template',
                  K.MOLECULAR, state=first_view, chemical_state=first_product)
    g.react('first_extension', 'Extend the adaptor primer before adding the forward primer',
                S.EXTENSION, ((paired, R.TEMPLATE), (bound_dt, R.STRUCTURAL), (polymerase, R.CATALYST),
                              (dntps, R.STRUCTURAL)), (x, carried_dt), geometry=adaptor_copy)
    f = g.input('p5_prdrev', 'Source Table 4 P5-PRDREV primer', K.OLIGO,
                state=Construct([Segment('P5-PRDREV', P5_PRDREV)]))
    p5_copy = PrimerExtension(first_product, f.state, len(PRDREV),
                              'P5-PRDREV pairs to the copied PRDREV interval.')
    unindexed = p5_copy.product('Conditional duplex carrying the ORF read interval')
    x=o.join('pcr1',(x,carried_dt,f),'P5-PRDREV copies the adaptor-initiated product', state=duplex(unindexed),
             kind=S.PCR, geometry=PCRGeometry.single_contact(
                 first_product, PCRPrimer('P5-PRDREV', P5_PRDREV, len(PRDREV)), strand='top',
                 statement='P5-PRDREV pairs with the copied PRDREV interval. The Adaptor-(dT)24 '
                           'reverse primer is carried over from the single-cycle first extension.'))
    x=o.clean('pcr1_column',x,'Purify the first PCR product (QIAquick)')
    inventory = SampleIndexInventory()
    index = g.input('index', 'Source Table 4 INDEX primer family', K.OLIGO, chemical_state=inventory,
                    state=Construct([Segment('INDEX P7 arm', INDEX_P7),
                                     Segment('Sample barcode', 'N' * inventory.width, placeholder=True,
                                             feature=inventory.semantic),
                                     Segment('INDEX 3′ arm', DT_HANDLE)]))
    indexed = PrimerExtension(unindexed, index.state, len(DT_HANDLE),
                              'The INDEX primer pairs to the copied adaptor handle.').product(
                                  'Conditional indexed ORF duplex')
    f2 = g.input('p5_prdrev_pcr2', 'Source Table 4 P5-PRDREV primer added to the second PCR', K.OLIGO,
                 state=Construct([Segment('P5-PRDREV', P5_PRDREV)]))
    x=o.join('pcr2',(x,f2,index),'Copy with the reported seven-base INDEX primer', state=duplex(indexed),
             kind=S.PCR, geometry=PCRGeometry.exact(
                 unindexed, PCRPrimer('P5-PRDREV', P5_PRDREV, len(PRDREV)),
                 PCRPrimer('INDEX', INDEX_P7 + 'N' * inventory.width + DT_HANDLE, len(DT_HANDLE)),
                 statement='Published Online Methods: forward P5-PRDREV and reverse INDEX on the first PCR product.'))
    x=o.clean('pcr2_column',x,'Purify the second PCR product (QIAquick)')
    x, assay = o.qc('quantify', x, 'Analytical aliquot of purified second PCR product')
    qpcr_source = 'Published PLATO Supplementary Online Methods, p. 6'
    primer_mix = g.input('quantify_primers', 'Source P5/P7_2 analytical primer mix', K.MOLECULAR)
    primers = tuple(g.product('quantify_'+arm.lower(), arm+' contribution to the same analytical mix', K.OLIGO,
                              state=Construct([Segment(arm, seq)]))
                    for arm, seq in (('P5', P5_QPCR), ('P7_2', P7_2)))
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
    c('Reviewed graph is publishable',g.publishable,True)
    c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True);c.report()
