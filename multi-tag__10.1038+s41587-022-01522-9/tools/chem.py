"""Meers2022 single-cell MulTI-Tag: local source-owned ordered graph."""
from dataclasses import replace
from chemdraw import Construct,Scene,Segment,complement_segments,feature,revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,InputRole as I,MaterialKind as M,StepKind as K,Terminal,Disposition,SequencingPlan
from illumina import P5, P7
from pcr import PrimerExtension, PCRStrandContact, StrandPCRGeometry
TITLE = "MulTI-Tag — single-cell sequential target barcoding"
NOTES='01_multi_tag.html'
SOURCE='<a href="https://doi.org/10.1038/s41587-022-01522-9">Meers et al., Nature Biotechnology2022</a>, published Methods107–121 and published SupplementaryTable1 (manifest-proven byte-identical cached workbook).'
SUMMARY='Sequential H3K4me2/H3K36me3/H3K27me3 conjugate transposomes mark target identity. Secondary-antibody i7 transposomes mark96wells, followed by pooled nuclei processing and ICELL8 indexed PCR.'
CAVEAT = (
    "The selected H3K27me3 target and example well and PCR stocks define one compatible "
    "product. The cited single-cell CUT&Tag method supplies the initial extension and cycling. "
    "Exact native gap completion, primer occupancy across the mixture and recovery of other "
    "molecular classes remain open."
)

TARGET=feature('target_barcode','feature_barcode','whitelist',whitelist='published target-associated P5_i5 family')
WELL=feature('i7_transposome_well','cell_barcode','whitelist',whitelist='published96 P7_i7 wells')
I5=feature('icell8_i5_primer','cell_barcode','whitelist',whitelist='published72 i5 primers')
I7=feature('icell8_i7_primer','cell_barcode','whitelist',whitelist='published72 i7 primers')
def identifier(name,f):return Segment(name,'N'*8,'cbc',placeholder=True,feature=f)
FINAL_CAPTION = "Inferred indexed H3K27me3 library for an H1 ICELL8 example"
SEQUENCING_ENDING = (
    "The HiSeq 2500 deposit and published Methods report two 25-base genomic mates. "
    "The target barcode identifies the histone mark. The well barcode and two primer "
    "barcodes identify the cell. The native sequencing primers and index cycles remain open."
)
READ_LENGTHS = {"Read 1": 25, "Read 2": 25}
READ_CONTENT = {"Read 1": "Genomic fragment, first mate",
                "Read 2": "Genomic fragment, opposite mate"}
# Supplementary Table 1 example rows. Each is one member of a printed family; the
# experiment chooses the row (target, well or nanowell), so none is universal.
TN5MEREV = "CTGTCTCTTATACACATCT"            # README: [phos]CTGTCTCTTATACACATCT
P5_I5_1 = "TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG"  # H3K27me3, TATAGCCT
P7_I7_13 = "GTCTCGTGGGCTCGGCTGTCCCTGTCCGTCTACATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG"  # first single-cell row, GTCTACAT
SCI_AD1_1 = "AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTCTCCACGC"  # i5 primer, TAGATCGC
SCI_AD2_1 = "CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGGCTGTCCCTGTCC"   # i7 primer, TCGCCTTA

P5_I5_3='TCGTCGGCAGCGTCTCCACGCCCTATCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG'
P5_I5_6='TCGTCGGCAGCGTCTCCACGCTAATCTTAGCGATCGAGGACGGCAGATGTGTATAAGAGACAG'
TARGETS=(('H3K4me2',P5_I5_3),('H3K36me3',P5_I5_6),('H3K27me3',P5_I5_1))
TARGET_PREFIX = "TCGTCGGCAGCGTCTCCACGC"
WELL_PREFIX = "GTCTCGTGGGCTCGGCTGTCCCTGTCC"


def adapter_scene(seq,*,target=False,conjugated=False):
 fixed_prefix = TARGET_PREFIX if target else WELL_PREFIX
 prefix = len(fixed_prefix)
 if not seq.startswith(fixed_prefix):
  raise ValueError("Adapter must contain its published fixed prefix")
 barcode = seq[prefix:prefix + 8]
 parts = [Segment("adapter prefix", fixed_prefix),
          Segment("barcode", barcode, "cbc", feature=TARGET if target else WELL),
          Segment("fixed bridge", seq[prefix + 8:-len(TN5MEREV)]),
          Segment("mosaic end", seq[-len(TN5MEREV):])]
 sc=Scene();sc.strand('transfer',parts,label='source target/well transfer strand',mod5='antibody–amino conjugate' if conjugated else 'amino' if target else '')
 sc.anneal('nontransfer',[Segment('Tn5MErev',TN5MEREV)],to='transfer',pair=('Tn5MErev','mosaic end'),mod5='p',label='independent source nontransfer strand')
 return sc

def population(targets=0, well=False, indexed=False):
 sc=Scene()
 for k,(label,seq) in enumerate(TARGETS[:targets]):
  transfer = adapter_scene(seq, target=True).strands["transfer"].segs
  parts = [*transfer, role(label + " genomic fragment with unassigned native gap geometry")]
  if well:parts.append(identifier(label+' i7 well barcode',WELL))
  if indexed:parts=[identifier(label+' installed microwell i5',I5),*parts,identifier(label+' installed microwell i7',I7)]
  sc.strand('target'+str(k),parts,label='independent '+label+' tagged/copy fragment population',mod5='primer-derived daughter end' if indexed else 'possible antibody–amine adapter conjugate; free-adapter contribution unassigned')
 if not targets:sc.strand('genome',[role('nuclear genomic DNA; independent target loci not covalently joined')],label='nuclear chromatin population')
 residual='possible original antibody–adapter-covalent DNA, free-adapter DNA, nontransfer strands and other nonproductive material; physical recovery unassigned' if targets else 'native nuclear protein/other material; physical recovery unassigned; no introduced adapter lineage yet'
 sc.strand('residual',[role(residual)],label='independent possible residual lineages')
 return sc

def extended_pcr_precursor():
 # Selected adapter pair, after successful copying in the initial extension.
 target=adapter_scene(P5_I5_1,target=True).strands['transfer'].segs
 well=adapter_scene(P7_I7_13).strands['transfer'].segs
 target=[replace(seg,name='target '+seg.name) for seg in target]
 well=[replace(seg,name='well '+seg.name) for seg in well]
 parts=[*target,role('genomic fragment in a selected completed molecule'),*complement_segments(well)]
 sc=Scene()
 sc.strand('selected_fragment',parts,label='Conditional completed H3K27me3 / well-adapter duplex')
 other=complement_segments(parts)
 sc.anneal('selected_complement',other,to='selected_fragment',
           pair=("target adapter prefix'", "target adapter prefix"),
           unpaired=tuple(seg.name for seg in other if seg.is_role_token()))
 sc.mark("selected_complement", "target adapter prefix'", "i5 primer footprint")
 sc.mark("selected_fragment", "well adapter prefix'", "i7 primer footprint")
 sc.strand('other',[role('other native and processed lineages; recovery and occupancy unassigned')])
 return sc

def indexing_primer(side, sequence, platform, prefix, barcode_feature):
    """Split a printed indexing stock at its verified eight-base barcode."""
    index = sequence[len(platform):-len(prefix)]
    if sequence != platform + index + prefix or len(index) != 8:
        raise ValueError(f"{side} stock must carry its full platform arm, barcode and binding prefix")
    return Construct((
        Segment(f"{side} platform arm", platform, side.lower()),
        Segment(f"ICELL8 {side} barcode", index, "cbc", feature=barcode_feature),
        Segment(f"{side} primer binding arm", prefix),
    ), name=f"Published {side} indexing-primer example")


def completed_pcr_daughter(geometry, forward_primer):
    """Compute one primer-defined daughter from the selected completed duplex."""
    _, reverse = geometry.bindings()
    sense = PrimerExtension(reverse.product("i7-initiated PCR daughter"),
                            forward_primer, len(TARGET_PREFIX),
                            "The i5 primer binds and copies the i7-initiated daughter.")
    names = (
        "P5", "ICELL8 i5 barcode", "Target-side binding arm", "Target barcode",
        "Target bridge", "Target mosaic end", "Genomic fragment",
        "Well mosaic end", "Well bridge", "Well barcode",
        "Well-side binding arm", "ICELL8 i7 barcode", "P7 complement",
    )
    return Construct(tuple(replace(part, name=name, inferred=True)
                           for part, name in zip(sense.product(), names, strict=True)),
                     name=FINAL_CAPTION)


def daughter_view(daughter):
    """Draw the retained example duplex with a variable genomic interval."""
    view = Scene()
    view.strand("selected PCR daughter", daughter.segments, label=daughter.name)
    complement = complement_segments(daughter.segments)
    view.anneal("daughter complement", complement, to="selected PCR daughter",
                pair=(complement[-1].name, daughter.segments[0].name),
                unpaired=tuple(part.name for part in complement if part.is_role_token()))
    return view


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def op(i,l,k,x,extra,state):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state)
  products=[y]
  if k is K.PARTITION:
   other=g.product(i+'_other','other physical partitions outside represented lineage; disposition unassigned',M.MOLECULAR,state=x.state);products.append(other)
  g.react(i,l,k,((x,I.TEMPLATE),*extra),products,changes_molecule=k is not K.GENERIC)
  if k is K.PARTITION:g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Other physical wells outside this example lineage; no disposal inferred.'))
  return y
 def wash(i,l,x):
  sel=inp(i+'_selection',l,M.SELECTION);y=g.product(i+'_out',l+' retained fraction',M.MOLECULAR,state=x.state);w=g.product(i+'_waste','physical removed fraction',M.WASTE)
  g.react(i,l,K.CLEANUP,((x,I.TEMPLATE),(sel,I.SELECTION)),(y,w));g.discard(w,'Source physical wash; class partition/purity unassigned.');return y
 x=g.input('nuclei','H1 nuclei for the single-cell route',M.BIOLOGICAL,state=population(),primary=True)
 beads=inp('wga_beads','biotinWGA on streptavidinT1 beads;100µl prebound to nuclei',M.SELECTION);x=op('bind_wga','Bind nuclei to WGA beads',K.BINDING,x,((beads,I.SELECTION),),x.state)
 for n,(target,seq) in enumerate(TARGETS,1):
  prefix='target'+str(n)
  oligo=inp(prefix+'_oligo','source5′aminated '+target+' P5_i5 transfer oligo',M.OLIGO,seq)
  me=inp(prefix+'_me','source5′phosphorylated Tn5MErev',M.OLIGO,Scene())
  me.state.strand('MErev',[Segment('MErev',TN5MEREV)],mod5='p')
  annealed=g.product(prefix+'_annealed','annealed '+target+' adapter',M.MOLECULAR,state=adapter_scene(seq,target=True))
  g.react(prefix+'_anneal','Anneal equimolar transfer/MErev strands',K.HYBRIDIZATION,((oligo,I.TEMPLATE),(me,I.STRUCTURAL)),(annealed,))
  antibody=inp(prefix+'_antibody',target+' antibody;Abcam amino-conjugation kit',M.CONDITION)
  conj=op(prefix+'_conjugate','Conjugate5′amino adapter to antibody; source~10:1excess',K.CHEMICAL_CONVERSION,annealed,((antibody,I.CONDITION),),adapter_scene(seq,target=True,conjugated=True))
  free=inp(prefix+'_free','independent16pmol unconjugated annealed same adapter',M.ADAPTER,adapter_scene(seq,target=True));tn=inp(prefix+'_tn5','pA–Tn5~5µM;load30–60minRT',M.CATALYST)
  bound=op(prefix+'_bind','Assemble '+target+' conjugate/free-adapter transposome and bind nuclei',K.BINDING,x,((conj,I.STRUCTURAL),(free,I.STRUCTURAL),(tn,I.CATALYST)),x.state)
  bound=wash(prefix+'_bindwash','Clear supernatant after final conjugate incubation' if n==3 else 'Three Wash300 washes before tagmentation',bound)
  if n==3:
   final_conj,final_free,final_tn=conj,free,tn;x=bound;continue
  mg=inp(prefix+'_mg','Wash30010mMMgCl2;37°C1h')
  x=op(prefix+'_tagment','Tagment '+target+' targeted chromatin',K.TAGMENTATION,bound,((conj,I.STRUCTURAL),(free,I.STRUCTURAL),(tn,I.CATALYST),(mg,I.CONDITION)),population(n))
  x=wash(prefix+'_edta','Source5mMEDTA post-tagment wash',x)
 sec=inp('secondary','species-matched secondary antibodies;1hRT',M.SELECTION);x=op('secondary_bind','Bind secondary antibodies',K.BINDING,x,((sec,I.SELECTION),),x.state);x=wash('secondary_wash','Two WashBuffer washes',x)
 well=inp('well_adapter','source P7_i7_13 example among96wells',M.ADAPTER,adapter_scene(P7_I7_13));tn=inp('well_tn5','pA–Tn5 loaded only i7adapter;32pmol/µl enzyme',M.CATALYST)
 wells=inp('well_partition','distribute equally across96 i7transposome wells');x=op('distribute','Distribute nuclei across i7barcode wells',K.GENERIC,x,((wells,I.CONDITION),),x.state)
 x=op('well_bind','Bind i7transposomes1hRT',K.BINDING,x,((well,I.STRUCTURAL),(tn,I.CATALYST)),x.state);x=wash('well_wash','Three Wash300 washes',x)
 mg=inp('well_mg','10mMMgCl2;37°C1h');x=op('well_tag','Final i7 CUT&Tag tagmentation',K.TAGMENTATION,x,((well,I.STRUCTURAL),(final_conj,I.STRUCTURAL),(final_free,I.STRUCTURAL),(final_tn,I.CATALYST),(tn,I.CATALYST),(mg,I.CONDITION)),population(3, well=True))
 pooling=inp('pooling','reaggregate96well nuclei');x=op('pool','Pool nuclei after finaltag',K.GENERIC,x,((pooling,I.CONDITION),),x.state);x=wash('pre_dnase_wash','Two100µlTAPS washes',x)
 dn=inp('dnase_enzyme','RQ1DNase0°C10min thenStopBuffer',M.CATALYST);x=op('dnase','Digest accessible/extranuclear DNA; physical class recovery unassigned',K.DIGESTION,x,((dn,I.CATALYST),),x.state)
 x=wash('dnase_wash','SourceTAPS wash afterDNaseStop',x)
 strainer=inp('strainers','two20µm strainers300g10min',M.SELECTION);passed=g.product('passed','strainer flowthrough nuclei',M.MOLECULAR,state=x.state);ret=g.product('strainer_retained','physically retained clumps/material',M.WASTE)
 g.react('strain','Pass nuclei through strainers',K.SELECTION,((x,I.TEMPLATE),(strainer,I.SELECTION)),(passed,ret));g.discard(ret,'Physical retained fraction; not computational cellQC.')
 staining=inp('count_staining','DAPI and ICELL8 Second Diluent')
 stained=op('prepare_count','Prepare nuclei for counting',K.GENERIC,passed,((staining,I.CONDITION),),passed.state)
 production=g.product('untested_nuclei','Retained nuclei for chip preparation',M.MOLECULAR,state=stained.state)
 sample=g.product('count_sample','Analytical nuclei sample for cell counting',M.QC,state=stained.state)
 g.react('allocate_count','Withdraw an analytical nuclei sample',K.SPLIT,((stained,I.TEMPLATE),),
         (production,sample),changes_molecule=False)
 counter=inp('countess','Countess 3 cell counter')
 measured=g.product('nuclei_concentration','Measured nuclei concentration',M.CONDITION)
 g.react('count_nuclei','Measure nuclei concentration',K.GENERIC,
         ((sample,I.TEMPLATE),(counter,I.CONDITION)),(measured,),changes_molecule=False)
 dispenser=inp('icell8','Nuclei adjusted to 857 nuclei/µL; 640 µL dispensed')
 normalized=op('adjust_concentration','Adjust retained nuclei concentration using the count',K.GENERIC,
               production,((measured,I.CONDITION),(dispenser,I.CONDITION)),production.state)
 x=op('dispense','Dispense adjusted nuclei into ICELL8 nanowells',K.GENERIC,normalized,(),normalized.state)
 g.declare_reviewed_scope(('count_staining','prepare_count','allocate_count','countess','count_nuclei',
                           'adjust_concentration'),
                          'Meers et al., Methods, Single-cell MulTI-Tag')
 sds=inp('sds','source microwellSDSdenaturation; conditions delegatedref62');x=op('release','SDS release native taggedDNA',K.DEPROTEINIZATION,x,((sds,I.CONDITION),),population(3, well=True))
 tr=inp('triton','source microwellTritonX100 neutralization');x=op('neutralize','Neutralize SDS',K.CHEMICAL_CONVERSION,x,((tr,I.CONDITION),),x.state)
 f = inp("i5_primer", "sci_Ad1.1_TAGATCGC", M.OLIGO,
         indexing_primer("P5", SCI_AD1_1, P5, TARGET_PREFIX, I5))
 r = inp("i7_primer", "sci_Ad2.1_TAAGGCGA", M.OLIGO,
         indexing_primer("P7", SCI_AD2_1, P7, WELL_PREFIX, I7))
 pol = inp("polymerase", "KAPA HiFi PCR mix from the cited single-cell CUT&Tag method", M.CATALYST)
 initialized=g.product('initial_extension_out', 'Tagged DNA after initial microwell extension',
                       M.MOLECULAR, state=extended_pcr_precursor())
 carried_f=g.product('i5_carried', 'i5 primer carried into cycling', M.OLIGO,state=f.state)
 carried_r=g.product('i7_carried', 'i7 primer carried into cycling', M.OLIGO,state=r.state)
 carried_mix=g.product('polymerase_carried', 'KAPA HiFi PCR mix carried into cycling',M.CATALYST)
 g.react('initial_extension','Initial extension in the assembled microwell PCR (58 °C 5 min, 72 °C 10 min)',
         K.EXTENSION,((x,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(pol,I.CATALYST)),
         (initialized,carried_f,carried_r,carried_mix))
 geometry = StrandPCRGeometry(initialized.state, (
     PCRStrandContact("selected_complement", carried_f.id, carried_f.state, len(TARGET_PREFIX)),
     PCRStrandContact("selected_fragment", carried_r.id, carried_r.state, len(WELL_PREFIX)),
 ), "Both published primers can bind the selected completed duplex. Occupancy of the "
    "mixed native precursors remains unassigned.")
 daughter = completed_pcr_daughter(geometry, carried_f.state)
 selected = daughter_view(daughter)
 mixture = daughter_view(daughter)
 others = population(2, well=True, indexed=True)
 for strand in others.strands.values():
  mixture.strand(strand.name, strand.segs, label=strand.label, mod5=strand.mod5)
 lib = g.product("amplified", "Indexed PCR daughter plus other library classes",
                 M.MOLECULAR, state=mixture, chemical_state=daughter, inferred=True)
 g.react("pcr", "Amplify with the two ICELL8 indexing primers", K.PCR,
         ((initialized, I.TEMPLATE), (carried_f, I.STRUCTURAL),
          (carried_r, I.STRUCTURAL), (carried_mix, I.CATALYST)),
         (lib,), geometry=geometry)
 collect=inp('collect_condition','reaggregate microwell contents');x=op('collect','Pool microwell products',K.GENERIC,lib,((collect,I.CONDITION),),lib.state)
 x=wash('cleanup1','First1.3×HighPrep cleanup',x);x=wash('cleanup2','Second1.3×HighPrep cleanup;20µlTris/EDTA',x)
 final = g.product("library", daughter.name, M.LIBRARY, state=selected, chemical_state=daughter,
                   inferred=True)
 g.react("retain", "Present the selected amplified library for sequencing", K.GENERIC,
         ((x, I.TEMPLATE),), (final,), changes_molecule=False)
 g.sequence(final, SequencingPlan(library=daughter, acquired_roles=tuple(READ_LENGTHS),
                                  read_lengths=READ_LENGTHS, limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()

# Explicit curator-written source targets, including all3 selected target rounds.
REVIEWED=('nuclei','wga_beads','bind_wga','target1_oligo','target1_me','target1_anneal','target1_antibody','target1_conjugate','target1_free','target1_tn5','target1_bind','target1_bindwash','target1_bindwash_selection','target1_mg','target1_tagment','target1_edta','target1_edta_selection','target2_oligo','target2_me','target2_anneal','target2_antibody','target2_conjugate','target2_free','target2_tn5','target2_bind','target2_bindwash','target2_bindwash_selection','target2_mg','target2_tagment','target2_edta','target2_edta_selection','target3_oligo','target3_me','target3_anneal','target3_antibody','target3_conjugate','target3_free','target3_tn5','target3_bind','target3_bindwash','target3_bindwash_selection','secondary','secondary_bind','secondary_wash','secondary_wash_selection','well_adapter','well_tn5','well_partition','distribute','well_bind','well_wash','well_wash_selection','well_mg','well_tag','pooling','pool','pre_dnase_wash','pre_dnase_wash_selection','dnase_enzyme','dnase','dnase_wash','dnase_wash_selection','strainers','strain','icell8','dispense','sds','release','triton','neutralize','i5_primer','i7_primer','polymerase','initial_extension','pcr','collect_condition','collect','cleanup1','cleanup1_selection','cleanup2','cleanup2_selection','retain','library')
def oligos():
 return ('Tn5MErev —5′-/5Phos/'+TN5MEREV+'-3′',)+tuple(name+' —5′-'+seq+'-3′' for name,seq in (('P5_i5_1 amino H3K27me3',P5_I5_1),('P5_i5_3 amino H3K4me2',P5_I5_3),('P5_i5_6 amino H3K36me3',P5_I5_6),('P7_i7_13',P7_I7_13),('sciAd1.1',SCI_AD1_1),('sciAd2.1',SCI_AD2_1)))
