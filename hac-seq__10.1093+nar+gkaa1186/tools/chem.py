"""Protocol-owned, source-qualified incomplete preparation graph."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem,DetailView
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from illumina import P5, P7, TRUSEQ_READ2, TRUSEQ_SMALL_RNA_RA5

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.DEPROTEINIZATION,S.DEPHOSPHORYLATION,S.PHOSPHORYLATION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g,key,x,label):
 y,a=split(g,key,x,('Retained preparation after source assay allocation; assay amount unassigned',label));g.mark_terminal(Terminal(a.id,Disposition.QC,'Separate analytical material; no implicit return to preparation.'));return y

def pcr(g, key, template, label, primers, *, reference_duplex):
 ports = []
 for index, (primer_label, state) in enumerate(primers):
  primer = g.input(f'{key}_p{index}', primer_label, K.OLIGO, state=state)
  ports.append((primer, R.STRUCTURAL))
 enzyme = g.input(key + '_enzyme', label + ' source catalyst', K.CATALYST)
 template_strand = template.state.strands['First-strand cDNA']
 mixture = deepcopy(reference_duplex)
 mixture.strand('Retained template', template_strand.segs,
                label='INFERRED — original cDNA, separate from the copied duplex')
 mixture.note('Retained template', 'Other cDNA products and free reagents remain unassigned.')
 product = g.product(key + '_product', 'New DNA copies plus original DNA/free primers/reagents',
                     K.MOLECULAR, state=mixture)
 geometry = PCRGeometry.unavailable(
     template.state,
     reason='Historical E7300 v5.0 stock orders are shown conditionally. The study kit revision, '
            'index and actual PCR binding sites remain unassigned.',
     symmetric_species=len(ports) == 1)
 g.react(key, label, S.PCR,
         ((template, R.TEMPLATE), *ports, (enzyme, R.CATALYST)),
         (product,), geometry=geometry)
 return product

def finish(g, x, group):
    acquisition_source = "Published HAC-seq PMC7969016 Methods line 85"
    instrument = g.input('nextseq_500', 'Illumina NextSeq 500', K.CONDITION, source=acquisition_source)
    lib = g.product('library', 'Recovered HAC-seq library submitted for acquisition',
                    K.LIBRARY, state=x.state, inferred=x.inferred)
    g.react('library_identity', 'Submit the recovered library to the NextSeq 500', S.GENERIC,
            ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,), changes_molecule=False,
            source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'library_identity', lib.id), acquisition_source)
    limitation = ('The published Methods specify NextSeq 500. The programmed cycles, '
                  'index acquisition and native sequencing-primer contacts remain open.')
    if group == 'HAC':
        limitation += (' The selected HAC_1 and HAC_2 deposits contain one variable-length '
                       'read per spot (mean 29.21 and 30.33 bases).')
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Compare mapped read starts with coverage one nucleotide downstream of candidate cleavage sites'},
        limitation=limitation))
    g.add_source_item(SourceItem(
        'pending', 'Native small-RNA kit components and library selection',
        'The paper names the NEBNext Small RNA Library Prep Set and its local RT exception. '
        'E7300 v5.0 supports the retained external RT primer as a kit-family comparison. '
        'The study SKU, index member, occupied PCR and sequencing contacts, and '
        'post-PCR recovery and size selection remain unassigned.'))
    return g

SOURCE='Published HAC-seq main PMC7969016 Methods65/77/81/85,Results95/103/Fig2caption107 and originalFig2p6. Source three groups not collapsed. WorkbookTableS1 opening is cleavage-ratio data, not an operational primer table; SI DOCXcaption only. Whole kit/end/read geometry unassembled.'
GROUPS=('Ctrl','HAC','DM-HAC')
# GtRNAdb hg19 gene Homo_sapiens_tRNA-Arg-CCT-4-1 (tRNAscan-SE ID chr7.trna5), the gene named
# chr7.tRNA5-ArgCCT for site tRA-ArgCCT1:32 in HAC-seq Supplementary Table S1. Gene-encoded
# body only: the 3′ CCA and other modifications are not drawn.
TRNA_GENE = 'tRNA-Arg-CCT-4-1 (chr7.trna5)'
TRNA_ARG_CCT_4_1 = 'GCCCCAGTGGCCTAATGGATAAGGCATTGGCCTCCTAAGCCAGGGATTGTGGGTTCGAGTCCCATCTGGGGTG'
M3C_POSITION = 32
TRNA_SOURCE = 'http://gtrnadb.ucsc.edu/genomes/eukaryota/Hsapi19/hg19-tRNAs.fa'
VENDOR_SR3_ADAPTER = "AGATCGGAAGAGCACACGTCT"
VENDOR_RT_PRIMER = "AGACGTGTGCTCTTCCGATCT"
VENDOR_FORWARD_ARM = TRUSEQ_SMALL_RNA_RA5.removesuffix("CGATC")
VENDOR_FORWARD = P5 + VENDOR_FORWARD_ARM
def demethylate(g,key,x,label):
 wt = g.input(key+'_alkb', 'AlkB-WT component of the total-RNA demethylation reaction',
              K.CATALYST)
 mutant = g.input(key+'_alkb_d135s', 'AlkB-D135S in the same demethylation reaction',
                  K.CATALYST)
 inhibitor = g.input(key+'_rnase_inhibitor', 'RNasin co-present in the reaction',
                     K.MOLECULAR)
 conditions = g.input(key+'_buffer', 'Source Fe(II)/2-ketoglutarate demethylation buffer',
                      K.CONDITION)
 incubation = g.input(key+'_incubation', 'Two hours at room temperature in the dark', K.CONDITION)
 treated = g.product(key+'_product', 'Treated RNA with residual modified species and reagents',
                     K.MOLECULAR, state=x.state)
 g.react(key, label,
         S.CHEMICAL_CONVERSION, ((x, R.TEMPLATE), (wt, R.CATALYST), (mutant, R.CATALYST),
                                 (inhibitor, R.STRUCTURAL), (conditions, R.CONDITION),
                                 (incubation, R.CONDITION)),
         (treated,))
 edta = g.input(key+'_edta', 'EDTA quench to 5 mM', K.CONDITION)
 stopped = g.product(key+'_stopped', 'Quenched RNA preparation before extraction',
                     K.MOLECULAR, state=treated.state)
 g.react(key+'_stop', 'Quench demethylation with EDTA', S.QUENCHING,
         ((treated, R.TEMPLATE), (edta, R.CONDITION)), (stopped,))
 return cleanup(g, key+'_phenol', stopped, 'Purify RNA by acid phenol–chloroform')

def trna_parts():
 """Representative RNA: the gene-encoded tRNA-Arg-CCT-4-1 body with its Table S1 m3C32 site."""
 rna = TRNA_ARG_CCT_4_1.replace('T', 'U')
 if rna[M3C_POSITION-1] != 'C' or rna[M3C_POSITION-4:M3C_POSITION+1] != 'GGCCU':
  raise ValueError('Table S1 site 32 must be the C of the GGNCU motif')
 return (Segment('tRNA positions 1–31', rna[:M3C_POSITION-1], inferred=True),
         Segment('m3C32', 'C', inferred=True, note='Table S1 m3C site tRA-ArgCCT1:32'),
         Segment('tRNA positions 33–73', rna[M3C_POSITION:], inferred=True))

def three_prime_fragment():
 return replace(trna_parts()[2], name='3′ cleavage fragment, positions 33–73')

def five_prime_fragment():
 return replace(trna_parts()[0], name='5′ cleavage fragment, positions 1–31')

def rna_end_classes(*, cleaved):
 s = Scene()
 s.strand('uncleaved', list(trna_parts()),
          label='INFERRED — end-repaired tRNA-Arg-CCT-4-1 without HAC cleavage', mod5='P', mod3='OH')
 if cleaved:
  s.strand('three_prime_fragment', [three_prime_fragment()],
           label='Adapter-compatible 3′ fragment', mod5='P', mod3='OH')
  s.strand('five_prime_fragment', [five_prime_fragment()],
           label='5′ fragment with a damaged 3′ end', mod5='P', mod3='damaged end')
 return s

def library_state(parts, group):
 s=Scene()
 s.strand('candidate',list(parts),mod3='NH₂',label='INFERRED — representative adapter-compatible product')
 if group != 'Ctrl':
  s.strand('blocked',[five_prime_fragment()],
           label='Separate 5′ fragment class; physical carryover unassigned',mod3='damaged end')
 return s

def ligate_library_adapter(g, x, group, parts, *, add_five_prime):
 side='5' if add_five_prime else '3'
 sequence = TRUSEQ_SMALL_RNA_RA5.replace('T', 'U') if add_five_prime else VENDOR_SR3_ADAPTER
 adapter=Segment(side+'′ kit adapter', sequence, inferred=True)
 source='NEBNext Small RNA E7300 v5.0, pp. 6 and 18; historical study kit revision open'
 donor=Scene()
 donor.strand('adapter stock',[adapter],mod5='' if add_five_prime else 'rApp',
              mod3='' if add_five_prime else 'NH₂',
              label='INFERRED — historical kit reference')
 adapter_input=g.input('kit_'+side+'_adapter',adapter.name+'; actual study order unassigned',
                       K.ADAPTER,state=donor,source=source,inferred=True)
 enzyme=g.input('kit_'+side+'_ligase',side+'′ adapter ligation enzyme mix',K.CATALYST)
 ready=Scene()
 ready.strand('adapter',[adapter],mod5='' if add_five_prime else 'rApp',
              mod3='' if add_five_prime else 'NH₂',
              label='INFERRED — historical kit reference')
 if add_five_prime:
  parts=tuple(x.state.strands['candidate'].segs)
  primer=x.state.strands['retained primer'].segs[0]
  ready=deepcopy(x.state)
  ready.strand('adapter',[adapter],label='INFERRED — historical kit reference')
  acceptor='candidate'
 else:
  ready.strand('acceptor',list(parts),label='Representative compatible RNA',
               mod5='phosphate',mod3='OH')
  acceptor='acceptor'
 adapter_end='3-prime' if add_five_prime else '5-prime'
 rna_end='5-prime' if add_five_prime else '3-prime'
 target=parts[0] if add_five_prime else parts[-1]
 ready.ligation_end('adapter',adapter.name,kind='single-strand',polarity=adapter_end)
 ready.ligation_end(acceptor,target.name,kind='single-strand',polarity=rna_end,
                    owner='substrate')
 left,right=(adapter,target) if add_five_prime else (target,adapter)
 joined_parts=(adapter,*parts) if add_five_prime else (*parts,adapter)
 joined=library_state(joined_parts,group)
 joined.junction('candidate',left.name,right.name,'Inferred RNA–adapter bond')
 if add_five_prime:
  linked_adapter = parts[-1]
  joined.junction('candidate', parts[-2].name, linked_adapter.name, 'Retained 3′ RNA–adapter bond')
  joined.anneal('retained primer',[primer],to='candidate',pair=(primer.name,linked_adapter.name),
                label='INFERRED — retained E7300 reference RT contact')
 output=g.product('kit_'+side+'_ligated','Preparation after '+side+'′ adapter ligation',
                  K.MOLECULAR,state=joined,inferred=True)
 geometry=AdapterLigationGeometry.known(
     'single-strand',ready,
     statement='Inferred local terminal roles from source Fig. 2 and the NEB kit-family order. '
               'The shown adapter is a vendor reference. The exact study stocks remain unassigned.')
 g.react('kit_'+side+'_ligate','Ligate the '+side+'′ adapter to compatible RNA ends',
         S.LIGATION,((x,R.TEMPLATE),(adapter_input,R.STRUCTURAL),(enzyme,R.CATALYST)),
         (output,),geometry=geometry,source=source)
 g.declare_reviewed_scope((adapter_input.id, enzyme.id, 'kit_'+side+'_ligate'), source)
 return output,joined_parts


def vendor_rt_contact(*, linked):
 """Historical E7300 v5.0 reference. The study kit SKU and revision are open."""
 sc=Scene()
 adaptor=Segment('3′ SR adapter',VENDOR_SR3_ADAPTER,inferred=True)
 primer=Segment('SR RT primer',VENDOR_RT_PRIMER,inferred=True)
 parts=[Segment('RNA insert','[RNA]',placeholder=True),adaptor] if linked else [adaptor]
 sc.strand('adapter',parts,label='RNA-linked adapter' if linked else 'Excess free adapter',
           mod5='' if linked else 'rApp',mod3='NH₂')
 if linked:
  sc.junction('adapter',parts[0].name,adaptor.name,'RNA–adapter bond')
 sc.anneal('primer',[primer],to='adapter',pair=(primer.name,adaptor.name),label='SR RT primer')
 return sc

def vendor_index_primer_parts(*, example=False):
 index = Segment(
     'Index Primer 1 example' if example else 'Unassigned kit-family index',
     'CGTGAT' if example else 'NNNNNN',
     placeholder=not example, inferred=True,
     feature=feature('hac.vendor_index_1' if example else 'hac.vendor_index',
                     'sample_index', 'fixed',
                     note='NEB E7300 v5.0 p. 18; actual study member unassigned.'),
 )
 return [
     Segment('P7',P7,inferred=True),
     index,
     Segment('Reverse primer arm',TRUSEQ_READ2,inferred=True),
 ]

def vendor_pcr_stocks():
 sc=Scene()
 sc.strand('SR primer',[Segment('SR primer',VENDOR_FORWARD,inferred=True)],
           label='E7300 v5.0 SR primer; terminal phosphorothioate bond')
 sc.strand('index primer',vendor_index_primer_parts(example=True),
           label='E7300 v5.0 Index Primer 1; terminal phosphorothioate bond')
 return sc


def vendor_cdna_reference(ligated_rna):
    """Conditional cDNA continuation for the kit-family comparison."""
    primer = ligated_rna.strands['retained primer'].segs[0]
    adapter, *rna, _three_prime_adapter = ligated_rna.strands['candidate'].segs
    return Construct([
        primer,
        Segment("cDNA copy of the RNA insert",
                revcomp(''.join(part.top for part in rna).replace('U', 'T')), inferred=True),
        Segment("Copy of the 5′ SR adapter", revcomp(adapter.top.replace('U', 'T')), inferred=True),
    ], name="Conditional full E7300 v5.0 first-strand cDNA")


def vendor_pcr_copy_reference(cdna):
    """Conditional DNA copies from the printed E7300 v5.0 adapter and primers."""
    forward = PrimerExtension(
        cdna,
        Construct([Segment("SR primer", VENDOR_FORWARD, inferred=True)],
                  name="Historical SR PCR primer"),
        len(VENDOR_FORWARD_ARM),
        "The SR primer's 3′ arm can bind the copied 5′ adapter if RT reaches it.")
    reverse = PrimerExtension(
        forward.product("Conditional first PCR copy"),
        Construct(vendor_index_primer_parts(),
                  name="Historical kit-family index primer with unassigned member"),
        len(VENDOR_RT_PRIMER),
        "The index primer's 3′ arm can bind the copied RT-primer region in this product.")
    return forward, reverse

def recover_end_repaired_rna(graph, repaired):
 source = ('HAC-seq Methods line 85; Zymo RNA Clean & Concentrator-5 '
           'manual v3.1.3, Total RNA Clean-up, p. 5, as a later reference.')
 column = graph.input('end_repair_column', 'Reference Zymo-Spin IC column',
                      K.SELECTION, source=source, inferred=True)
 binding = graph.input('end_repair_binding', 'Reference RNA Binding Buffer and ethanol',
                       K.CONDITION, source=source, inferred=True)
 bound = graph.product('end_repair_bound', 'Representative RNA retained on the column',
                       K.MOLECULAR, state=repaired.state, inferred=True)
 flowthrough = graph.product('end_repair_load_waste', 'Separated column load flow-through',
                             K.WASTE, inferred=True)
 graph.react('end_repair_bind', 'INFERRED — bind end-repaired RNA to the cleanup column',
             S.AFFINITY_CAPTURE, ((repaired,R.TEMPLATE),(column,R.SELECTION),
                                  (binding,R.CONDITION)), (bound,flowthrough), source=source)
 graph.discard(flowthrough, 'The reference total-RNA workup discards this flow-through.')
 washes = graph.input('end_repair_wash_buffers', 'Reference RNA Prep and Wash Buffers',
                      K.CONDITION, source=source, inferred=True)
 retained = graph.product('end_repair_washed', 'RNA retained through the column washes',
                          K.MOLECULAR, state=bound.state, inferred=True)
 wash_liquid = graph.product('end_repair_wash_waste', 'Separated prep and wash solutions',
                             K.WASTE, inferred=True)
 graph.react('end_repair_wash', 'INFERRED — wash retained end-repaired RNA',
             S.CLEANUP, ((bound,R.TEMPLATE),(washes,R.CONDITION)),
             (retained,wash_liquid), source=source)
 graph.discard(wash_liquid, 'Reference discarded wash fractions.')
 water = graph.input('end_repair_eluent', 'Reference DNase/RNase-free water',
                     K.CONDITION, source=source, inferred=True)
 recovered = graph.product('end_repair_clean_kept', 'Recovered RNA with the source end class',
                           K.MOLECULAR, state=retained.state, inferred=True)
 residue = graph.product('end_repair_column_residue', 'Used column with possible RNA carryover',
                         K.MOLECULAR, inferred=True)
 graph.react('end_repair_clean', 'INFERRED — recover end-repaired RNA in the eluate',
             S.EXTRACTION, ((retained,R.TEMPLATE),(water,R.CONDITION)),
             (recovered,residue), source=source,
             reason='The study names the kit but leaves the historical revision and exact cleanup settings open.')
 graph.mark_terminal(Terminal(residue.id,Disposition.UNRESOLVED,
                              'Used column remains outside the recovered RNA.'))
 graph.declare_reviewed_scope((
     'end_repair_column', 'end_repair_binding', 'end_repair_bind',
     'end_repair_wash_buffers', 'end_repair_wash', 'end_repair_eluent', 'end_repair_clean',
 ), source)
 return recovered


def graph_for_group(group):
 if group not in GROUPS:raise ValueError('Explicit source Ctrl/HAC/DM-HAC group required')
 g=ProtocolGraph('HAC-seq — source '+group+' library arm',authority=SOURCE,representation='published_instance')
 prep_source = 'HAC-seq published Methods, RNA isolation, PMC7969016 JATS line 65'
 initial = g.input('mcf7_total_rna', 'Independent MCF7 total RNA extracted using TRIzol',
                   K.MOLECULAR, primary=True, source=prep_source)
 selected, rest = split(g,'ribominus_input',initial,('10 µg total RNA for rRNA depletion',
                                                    'Untransferred total RNA stock'))
 g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred material from this replicate.'))
 kit = g.input('ribominus_kit', 'Thermo Fisher RiboMinus Eukaryote Kit for RNA-seq',
               K.SELECTION, source=prep_source)
 x = g.product('ribominus_rna', 'RiboMinus total RNA from this biological replicate', K.MOLECULAR)
 excluded = g.product('ribominus_excluded', 'Material outside the retained RNA fraction',
                      K.MOLECULAR)
 g.react('ribominus_deplete','Deplete rRNA before allocating the selected library branch',
         S.CLEANUP, ((selected,R.TEMPLATE),(kit,R.SELECTION)), (x,excluded), source=prep_source)
 g.mark_terminal(Terminal(excluded.id,Disposition.UNRESOLVED,
                          'The study continues with the depleted RNA; exact removed species and kit revision remain open.'))
 g.declare_reviewed_scope((initial.id,kit.id,'ribominus_input','ribominus_deplete'), prep_source)
 if group in {'Ctrl','DM-HAC'}:
  x=demethylate(g,'pre_hac_alkb',x,'Demethylate the total RNA with AlkB before fragmentation')
 used,rest=split(g,'fragment_allocation',x,('Source2ugRiboMinusRNA with/withoutpriorDM enters fragmentation','Untransferred RiboMinus/pre-DM RNA stock; recovered amount/fate unassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No perfect recovery or automatic whole-stock consumption.'))
 x=op(g,'fragment',used,'Fragment the RNA with AM8740 reagents',S.FRAGMENTATION,'AM8740 RNA fragmentation reagents, 70 °C for 10 min')
 quench_source = 'Published HAC-seq Methods, PMC7969016 JATS 85'
 stop = g.input('fragmentation_edta', '20 mM EDTA stop solution, pH 8', K.CONDITION,
                source=quench_source)
 stopped = g.product('fragmentation_stopped', 'Quenched fragmented RNA preparation',
                     K.MOLECULAR, state=x.state)
 g.react('stop_fragmentation', 'Quench fragmentation with EDTA before RNA recovery',
         S.QUENCHING, ((x,R.TEMPLATE),(stop,R.CONDITION)), (stopped,), source=quench_source)
 g.declare_reviewed_scope((stop.id, 'stop_fragmentation'), quench_source)
 x=cleanup(g,'fragment_ethanol',stopped,'Source ethanol precipitation after fragmentation')
 phosphatase_state = Scene()
 phosphatase_state.strand(
     'dephosphorylated RNA', list(trna_parts()),
     label='INFERRED — representative tRNA fragment after terminal phosphate removal',
     mod5='OH', mod3='OH')
 x=op(g,'dephosphorylate',x,'INFERRED — selected RNA fragment after Antarctic phosphatase',
      S.DEPHOSPHORYLATION,'SourceAntarcticphosphatase,fullconditionsunassembled',
      state=phosphatase_state)
 x=op(g,'rephosphorylate',x,'Source T4PNK followingmanufacturer protocol; sourceend-repaired RNA5P/3OH,exactsequence/endpopulationsunassembled',S.PHOSPHORYLATION,'SourceT4polynucleotidekinase; before chemicalcleavage,not after',state=rna_end_classes(cleaved=False))
 x=recover_end_repaired_rna(g,x)
 if group in {'HAC','DM-HAC'}:
  reacted = Scene()
  reacted.strand(
      'treated RNA', list(trna_parts()),
      label='INFERRED — hydrazine-treated tRNA; m3C32 reacts, chain still intact',
      mod5='P', mod3='OH')
  x=op(g,'hydrazine',x,'Hydrazine treatment precedes the RNA backbone cleavage',
       S.CHEMICAL_CONVERSION,'Source hydrazine and high-salt conditions',state=reacted)
  x=cleanup(g,'hydrazine_ethanol',x,'Sourceethanolprecipitationstops hydrazinereaction;RNA pellet retained')
  x=op(g,'aniline',x,'Cleavage generates a downstream fragment with a 5′ phosphate and 3′ hydroxyl',
       S.CHEMICAL_CONVERSION,
       'Source aniline cleavage conditions. Uncleaved and blocked 5′ fragment classes remain present.',
       state=rna_end_classes(cleaved=True))
  x=cleanup(g,'aniline_ethanol',x,'Sourceethanolprecipitationafteraniline,redissolveH2O; no perfect removal of blocked5primefragments')
 if group=='HAC':x=demethylate(g,'post_hac_alkb',x,'Demethylate the cleaved RNA fragments with AlkB')
 used,rest=split(g,'library_allocation',x,('100 ng recovered RNA fragments for the named NEBNext small-RNA library kit','Untransferred treated RNA stock; amount and fate unassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'The Methods assign the library allocation separately for each treated preparation.'))
 library_source = 'Published HAC-seq Methods and Figure 2A, PMC7969016 lines 85 and 107.'
 g.declare_reviewed_scope(
     ('fragment_allocation', 'fragment_stock', 'fragment', 'fragment_ethanol_condition',
      'fragment_ethanol', 'dephosphorylate_stock', 'dephosphorylate',
      'rephosphorylate_stock', 'rephosphorylate', 'library_allocation'),
     library_source + ' The paper supplies the operation order and RNA allocations. '
     'The detailed vendor primer and end populations remain open.',
 )
 if group in {'HAC', 'DM-HAC'}:
  g.declare_reviewed_scope(
      ('hydrazine_stock', 'hydrazine', 'hydrazine_ethanol_condition', 'hydrazine_ethanol',
       'aniline_stock', 'aniline', 'aniline_ethanol_condition', 'aniline_ethanol'),
      library_source + ' The paper identifies both recovery stages. Exact blocked ends remain open.',
  )
 if group == 'HAC':
  g.declare_reviewed_scope(
      ('post_hac_alkb_alkb', 'post_hac_alkb_alkb_d135s', 'post_hac_alkb_rnase_inhibitor',
       'post_hac_alkb_buffer', 'post_hac_alkb_incubation', 'post_hac_alkb', 'post_hac_alkb_edta', 'post_hac_alkb_stop',
       'post_hac_alkb_phenol_condition', 'post_hac_alkb_phenol'),
      'Published HAC-seq Methods, Demethylation and HAC-seq, PMC7969016 lines 77 and 85. '
      'This scope covers the named post-cleavage treatment and workup for the HAC group.',
  )
 template_parts=(three_prime_fragment(),) if group != 'Ctrl' else trna_parts()
 ligated3,parts=ligate_library_adapter(g,used,group,template_parts,add_five_prime=False)
 rt=g.input('kit_rt_primer','Source kit RT primer; sequence and landing unassigned',K.OLIGO)
 primed_state=deepcopy(ligated3.state)
 adapter=primed_state.strands['candidate'].segs[-1]
 primer=Segment('SR RT primer',VENDOR_RT_PRIMER,inferred=True)
 primed_state.anneal('retained primer',[primer],to='candidate',pair=(primer.name,adapter.name),
                     label='INFERRED — E7300 reference RT contact')
 primed=g.product('kit_primed','Preparation with bound RT primer on the 3′ adapter',
                  K.MOLECULAR,state=primed_state,inferred=True)
 g.react('kit_anneal','Hybridize the RT primer to the 3′ adapter',S.HYBRIDIZATION,
         ((ligated3,R.TEMPLATE),(rt,R.STRUCTURAL)),(primed,))
 g.annotate(DetailView('kit_anneal','INFERRED — E7300 v5.0 RT contact on RNA-linked adapter',
     'The historical vendor reference draws the paired RNA-linked adapter and RT primer. The study kit SKU and revision are open.',
     state=vendor_rt_contact(linked=True)))
 g.annotate(DetailView('kit_anneal','INFERRED — E7300 v5.0 RT contact on free adapter',
     'The historical vendor reaction also pairs excess free adapter, forming a duplex that is outside the intended subsequent 5′ RNA ligation.',
     state=vendor_rt_contact(linked=False)))
 ligated5,_=ligate_library_adapter(g,primed,group,parts,add_five_prime=True)
 retained_primer=g.product(
     'kit_rt_primer_retained', 'External RT primer retained from the adapter annealing step',
     K.OLIGO, inferred=True)
 rt_template=g.product(
     'kit_rt_template', 'Adapter-bearing RNA within the retained primer–template complex',
     K.MOLECULAR,state=ligated5.state,inferred=True)
 g.react('kit_rt_components','Identify the co-present RNA template and retained primer',
         S.GENERIC,((ligated5,R.TEMPLATE),),(rt_template,retained_primer),
         changes_molecule=False)
 reverse_transcriptase=g.input('kit_rt_enzyme','Historical kit reverse transcriptase',K.CATALYST)
 reference_cdna = vendor_cdna_reference(rt_template.state)
 cdna = Scene()
 cdna.strand('First-strand cDNA', list(reference_cdna),
             label='INFERRED — conditional cDNA that reaches the 5′ adapter')
 cdna.note('First-strand cDNA', 'This view shows the DNA contribution. Residual RNA and '
                               'its pairing with cDNA are unresolved.')
 copied=g.product('kit_cdna','Adapter-bearing cDNA and co-carried reaction species',
                  K.MOLECULAR,state=cdna,inferred=True)
 rt_conditions=g.input('kit_rt_conditions','60 °C for one hour (study change from the kit RT temperature)',K.CONDITION)
 g.react('kit_rt','Reverse-transcribe the adapter-bearing RNA from the retained primer',
         S.REVERSE_TRANSCRIPTION,((rt_template,R.TEMPLATE),(retained_primer,R.STRUCTURAL),
                                 (reverse_transcriptase,R.CATALYST),(rt_conditions,R.CONDITION)),(copied,))
 forward, reverse = vendor_pcr_copy_reference(reference_cdna)
 amplicon = reverse.product('Conditional E7300 kit-family amplicon')
 reference_duplex = Scene.duplex(
     list(amplicon), label='INFERRED — conditional E7300 duplex, index unassigned')
 x=pcr(g,'kit_pcr',copied,'Amplify library cDNA',
       (('INFERRED — NEBNext SR Primer for Illumina (E7300 v5.0 reference)',
         Construct([Segment('SR primer', VENDOR_FORWARD, inferred=True)], name='SR primer')),
        ('INFERRED — NEBNext index primer, study member unassigned',
         Construct(vendor_index_primer_parts(), name='Index primer'))),
       reference_duplex=reference_duplex)
 g.declare_reviewed_scope(
     ('kit_rt_primer', 'kit_anneal', 'kit_rt_components', 'kit_rt_enzyme', 'kit_rt_conditions', 'kit_rt',
      'kit_pcr_p0', 'kit_pcr_p1', 'kit_pcr_enzyme', 'kit_pcr'),
     'Published HAC-seq Methods, PMC7969016 line 85, and NEB E7300 May 2018 v5.0, '
     'sections 2–5. The study fixes the RT incubation. Kit component roles are '
     'represented conditionally, with exact study contacts and stocks still open.')
 g.annotate(DetailView('kit_pcr','INFERRED — E7300 v5.0 reference PCR stocks',
     'The 2018 manual lists an SR primer and a choice of index primers. This vendor example does not identify the study kit revision, actual index or covalent amplicon.',
     state=vendor_pcr_stocks()))
 g.annotate(DetailView('kit_pcr', 'INFERRED — SR primer on conditional first-strand cDNA',
     forward.statement + ' The exact study kit and RT extent remain unassigned.',
     state=forward.rows()))
 g.annotate(DetailView('kit_pcr', 'INFERRED — index primer on the conditional first PCR copy',
     reverse.statement + ' The index member remains unassigned.',
     state=reverse.rows()))
 reference_source = 'NEB E7300 May 2018 v5.0, pp. 10–16, sections 6A–6C, conditional kit reference.'
 column = g.input('reference_post_pcr_column', 'Reference Monarch PCR & DNA Cleanup Kit',
                  K.SELECTION, inferred=True, source=reference_source)
 eluate = g.product('reference_pcr_eluate', 'Recovered amplified DNA before sizing',
                    K.MOLECULAR, state=x.state, inferred=True)
 waste = g.product('reference_pcr_column_waste', 'Separated column flow-through and washes',
                   K.WASTE, inferred=True)
 g.react('reference_post_pcr_recovery', 'INFERRED — clean up PCR products on the reference column',
         S.CLEANUP, ((x, R.TEMPLATE), (column, R.SELECTION)), (eluate, waste),
         source=reference_source)
 g.discard(waste, 'The guide-reference cleanup removes these fractions.')
 sizing = g.product('reference_sizing_aliquot', 'Separate aliquot for Bioanalyzer sizing', K.QC)
 retained = g.product('reference_sizing_remainder', 'Amplified DNA retained for size selection',
                      K.MOLECULAR, state=eluate.state, inferred=True)
 g.react('reference_allocate_sizing', 'INFERRED — sample the recovered library for Bioanalyzer sizing',
         S.SPLIT, ((eluate, R.TEMPLATE),), (sizing, retained), source=reference_source)
 g.mark_terminal(Terminal(sizing.id, Disposition.QC, 'The reference sizing aliquot is excluded from production.'))
 reference_selection = g.input('reference_size_selection', 'Guide size selection; study procedure unassigned',
                               K.SELECTION, inferred=True, source=reference_source)
 x = g.product('reference_selected_library', 'Conditional reference amplicon if retained by size',
               K.MOLECULAR, state=reference_duplex, inferred=True)
 excluded = g.product('reference_size_excluded', 'Material outside the guide-reference selected fraction',
                      K.MOLECULAR, inferred=True)
 g.react('reference_selected_size', 'INFERRED — retain the library size fraction',
         S.SELECTION, ((retained, R.TEMPLATE), (reference_selection, R.SELECTION)), (x, excluded),
         source=reference_source, changes_molecule=False,
         reason='E7300 offers gel, Pippin Prep or bead selection; the HAC-seq choice and retained interval remain open.')
 g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                          'Outside the selected fraction; study handling remains open.'))
 g.annotate(DetailView('reference_selected_size', 'INFERRED — conditional size-selected library',
     'The depicted amplicon is the kit-family reference if it enters the selected size interval. '
     'The study product and its occupied sequencing sites remain unassigned.',
     state=x.state))
 g.declare_reviewed_scope(('reference_post_pcr_column', 'reference_post_pcr_recovery',
                           'reference_allocate_sizing', 'reference_size_selection',
                           'reference_selected_size'), reference_source)
 g = finish(g, x, group)
 g.cover_source_item(SourceCoverage(
     'pending', 'modelled', 'kit_pcr',
     reason='Reviewed 2026-12-21 under the standard-vendor-chemistry rule: the Methods name the '
            'NEBNext Small RNA Library Prep Set used per the manufacturer protocol, with a 60 °C RT. '
            'Adapters, RT primer, SR and index PCR primers, cleanup and size-selection options are '
            'drawn as inferred from NEB E7300 v5.0 (May 2018); the index member stays a placeholder '
            'and the study size-selection choice remains a guide option.'))
 return g
def protocol_graph():return graph_for_group('HAC')
def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();graphs={k:graph_for_group(k)for k in GROUPS};h=graphs['HAC'];ctrl=graphs['Ctrl'];dm=graphs['DM-HAC']
 c('SourceHAC post-DM followschemicalcleavage',list(h.steps).index('aniline')<list(h.steps).index('post_hac_alkb'),True)
 c('Sourcecontrolpre-DM precedesfragmentation',all(list(graphs[k].steps).index('pre_hac_alkb')<list(graphs[k].steps).index('fragment')for k in ('Ctrl','DM-HAC')),True)
 c('CtrlhasnoHAC andDM-HAC hasnoinventedsecondAlkB',('hydrazine'in ctrl.steps,'post_hac_alkb'in dm.steps),(False,False))
 c('Endprocessing precedesnewcleavage ends',list(h.steps).index('rephosphorylate')<list(h.steps).index('hydrazine'),True)
 c('BothactualRNAstocksremainphysical',all(k in h.terminals for k in ('fragment_allocation_1','library_allocation_1')),True)
 for group,g in graphs.items():
  expected=('kit_3_ligate','kit_anneal','kit_5_ligate','kit_rt','kit_pcr')
  c(group+' preserves kit-family stage order',tuple(k for k in g.steps if k in expected),expected)
  c(group+' RT consumes the retained external primer',g.steps['kit_rt'].inputs[1].material,
    'kit_rt_primer_retained')
  pcr_step=g.steps['kit_pcr']
  c(group+' PCR uses the cDNA precursor scene',
    pcr_step.inputs[0].material=='kit_cdna' and
    pcr_step.geometry.template is g.materials['kit_cdna'].state,True)
 c('HAC graph is publishable',h.publication_problems(),[])
 c('Representative 3′ fragment starts one base after m3C32',
   h.materials['aniline_product'].state.strands['three_prime_fragment'].segs[0].top,
   TRNA_ARG_CCT_4_1.replace('T','U')[M3C_POSITION:])
 fa=Source(sources_root()/'hac-seq__10.1093+nar+gkaa1186'/'hg19-tRNAs.fa',TRNA_SOURCE)
 if have(c,fa,label='GtRNAdb hg19 tRNA FASTA'):
  rec=fa.path.read_text().split('>')
  hit=[r for r in rec if '(tRNAscan-SE ID: chr7.trna5)' in r]
  c('GtRNAdb chr7.trna5 is tRNA-Arg-CCT-4-1 with the drawn sequence',
    [(r.split()[0], ''.join(r.splitlines()[1:])) for r in hit],
    [('Homo_sapiens_tRNA-Arg-CCT-4-1', TRNA_ARG_CCT_4_1)])
 ts1=Source(sources_root()/'hac-seq__10.1093+nar+gkaa1186'/'nar_gkaa1186_supp_gkaa1186_supplemental_files_Suppment_table_1.xlsx.txt','Published Supplementary Table S1')
 if have(c,ts1,label='Table S1'):
  c('Table S1 lists the m3C32 site on chr7.tRNA5-ArgCCT','tRA-ArgCCT1:32\tchr7.tRNA5-ArgCCT' in ts1.path.read_text(),True)
 src=Source(sources_root()/'hac-seq__10.1093+nar+gkaa1186'/'nar_gkaa1186_PMC7969016.xml.txt','PublishedMethods85/Fig2A p6/Results103')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());c('Source distinguishesblockedandcompatiblecleavageends','5′cleavedfragmentshavea3′damagedend'in t and '3′cleavedfragmentscontainthecorrect5′phosphateand3′OHgroups'in t,True)
  c('SourceRT60C1h islocalkitmodification','RNAswereincubatedat60°Cfor1h'in t,True)
 c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'hac-seq.html'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph().require_publishable()
    end = graph.materials['reference_selected_library']
    workflow = workflow_from_protocol_graph(
        graph, end.id, stop_steps={'hydrazine_ethanol'},
        omit_unchanged={'aniline_ethanol', 'post_hac_alkb_stop', 'post_hac_alkb_phenol',
                        'library_allocation', 'reference_post_pcr_recovery',
                        'reference_allocate_sizing'})
    return assemble_page(graph, (
        head('HAC-seq'), '<main class="wrap" data-protocol-complete="true"><h1>HAC-seq</h1>',
        '<p>Hydrazine and aniline cleave RNA at m3C. A small-RNA library captures the 3′ fragment, '
        'so reads start one nucleotide after the modified cytidine. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED — the representative RNA is the gene-encoded tRNA-Arg-CCT-4-1 body '
             '(GtRNAdb hg19 chr7.trna5) with its Supplementary Table S1 site m3C32; the 3′ CCA and '
             'other modifications are not drawn. The adapters, RT primer and PCR primers are '
             'standard NEBNext Small RNA chemistry drawn from NEB E7300 v5.0; the study changes only '
             'the RT temperature. The index member is unassigned.'),
        '<h2>From cleaved MCF7 RNA to the retained HAC library</h2>',
        workflow_panel(workflow),
        '<details><summary>Complete HAC preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        SequencingReadout(
            'library',
            caption='INFERRED — size-selected NEBNext small-RNA library carrying the 3′ cleavage fragment.',
            note='For a candidate at position i, the analysis compares reads starting at i+1 with all '
                 'reads covering i+1. The control establishes background read starts, and the '
                 'separately prepared DM-HAC arm tests whether prior demethylation removes the signal. '
                 'The HAC_1 and HAC_2 deposits (SRR12611936, SRR12611937) store one trimmed, '
                 'variable-length read per spot.',
            reads=(SourceRead('Read 1', 'unassigned', 'RNA fragment from its 5′ end', 'include'),)),
        '<details><summary>Deposited MCF7 HAC reads and processing</summary>',
        '<p>GEO records GSM4773229 and GSM4773230 link to SRR12611936 and SRR12611937. '
        'GEO describes adapter and quality trimming before mature tRNA alignment. '
        'The deposit statistics give stored lengths and do not identify the '
        'instrument cycle mask or what trimming preceded submission.</p>',
        '<p>The defining Methods adapt TRAC-seq’s read processing and cleavage analysis. '
        'HAC-seq defines its own comparison across three sample groups. '
        '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC8959837/">TRAC-seq analysis, steps 62–71</a>.</p>',
        '</details>',
        '<details><summary>Conditional vendor contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<p class="research-notes"><a href="01_hac_seq.html">Research notes</a></p></main>',
    ))
