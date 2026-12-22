"""SDR-seq native V2 mixed droplets and source-specific library PCRs."""
from chemdraw import Construct, Scene, Segment, feature, complement_segments, revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
import seqprimers as sp
TITLE='SDR-seq — source V2 matched DNA/RNA libraries'
NOTES='01_sdr_seq.html'
SOURCE=('<a href="https://doi.org/10.1038/s41592-025-02805-0">'
        'Lindenhofer et al., Nature Methods (2025)</a>, Supplementary Tables 1–3, and '
        '<a href="https://doi.org/10.17504/protocols.io.6qpvr9q43vmk/v1">'
        'detailed protocol v1 (11 August 2025)</a>.')
CS='GTACTCGCAGTAGTC'
RNA_FORWARD=CS+'GACACGTC'
R2N='GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG'
R2='GTGACTGGAGTTCAGACGTGT'
RNA_DROPLET_R2=R2+'GCTCTTCCGATCT'
P5='AATGATACGGCGACCACCGAGATCTACAC'
P7='CAAGCAGAAGACGGCATACGAGAT'
R1N_INDEX_ARM='TCGTCGGCAGCGTC'
R2N_INDEX_ARM='GTCTCGTGGGCTCGG'
I5_EXAMPLE = 'CTCTCTAT'
I7_EXAMPLE = 'TCGCCTTA'
TAPESTRI_SOURCE = 'Mission Bio Tapestri V2 User Guide PN 3354G, Figure 2 and sections 5–8'
INDEX_SOURCE = 'SDR-seq V2 Supplementary Table 2, Extended Data Fig. 3e and cited protocols.io v1 step 10.1'
RT_SAMPLE=feature('sdr.rt_sample','sample_index','whitelist',whitelist='publishedV2RTsamplebarcodefamily',note='representativeRT_primer1_8 TCGCCTTA')
UMI=feature('sdr.umi','umi','random')
CELL1=feature('sdr.cell1','cell_barcode','unknown',group='sdr.cell',part='1')
CELL2=feature('sdr.cell2','cell_barcode','unknown',group='sdr.cell',part='2')
I5=feature('sdr.i5','sample_index','whitelist',whitelist='sourceV2Nextera_R1N_S50x')
I7=feature('sdr.i7','sample_index','whitelist',whitelist='sourceV2N70x')
SEQUENCING_ENDING = (
    "Cycle counts are recommendations from detailed protocol v1. The displayed S502/N701 "
    "index pair is an example from the V2 orders. The full bead-side Read 1 site, occupied "
    "Index 2 priming method and exact run and index choices remain open."
)


def indexing_primer(name, flow_cell, index, arm, index_feature):
    return Construct([
        Segment(f"{flow_cell} end", P5 if flow_cell == "P5" else P7, flow_cell.lower()),
        Segment(f"{flow_cell} index example", index, "cbc", feature=index_feature),
        Segment("Indexing primer contact", arm),
    ], name=name)


I5_PRIMER = indexing_primer("V2 Nextera R1N S502", "P5", I5_EXAMPLE, R1N_INDEX_ARM, I5)
DNA_I7_PRIMER = indexing_primer("V2 Nextera R2N N701", "P7", I7_EXAMPLE, R2N_INDEX_ARM, I7)
RNA_I7_PRIMER = indexing_primer("V2 Illumina R2 N701", "P7", I7_EXAMPLE, R2, I7)
R1N_CONTACT = Segment("Bead-side R1N contact", R1N_INDEX_ARM, "r1", inferred=True)
R1N_UNASSIGNED = role("Unassigned Read 1 site interval", inferred=True)
PCR_PRIMER_EXCEPTIONS = {
    "droplet_pcr": "Published Supplementary Table 2 gives the common capture and reverse "
    "overhangs and the full universal RNA forward oligo. The illustrated 120-target panel is "
    "a representative amplicon class with locus-specific primer arms unassigned. The complete "
    "Mission Bio bead-primer order remains open between its local R1N contact and the "
    "inferred 3′ common sequence (CS); both cell-barcode widths are undisclosed.",
}


def target_strands():
    dna = [R1N_CONTACT, R1N_UNASSIGNED, *cell_parts(), role("gDNA-specific forward arm and genomic target"),
           Segment("DNA R2N site complement", revcomp(R2N), "r2", inferred=True)]
    rna = [R1N_CONTACT, R1N_UNASSIGNED, *cell_parts(), Segment("V2 RT-handle spacer", RNA_FORWARD[len(CS):]),
           *rt_parts()[1:], role("Targeted cDNA"),
           Segment("RNA R2 site complement", revcomp(RNA_DROPLET_R2), "r2", inferred=True)]
    return {"gDNAcopies": dna, "rnacopies": rna}


def indexed_strand(insert, reverse):
    # The primer tails are new. Their binding arms already occur on the incoming target strands.
    first_tail = I5_PRIMER.segments[:-1]
    opposite_tail = complement_segments(reverse.segments[:-1], suffix=" complement")
    return [*first_tail, *insert, *opposite_tail]


def read_contents(name):
    if name == "dna":
        return {
            "Read 1": "Cell barcode and genomic amplicon", "Read 2": "Genomic amplicon",
            "Index 1 (i7)": "Library sample index", "Index 2 (i5)": "Library sample index",
        }
    return {
        "Read 1": "Cell barcode, RT sample barcode and eight-base UMI", "Read 2": "RNA amplicon",
        "Index 1 (i7)": "Library sample index", "Index 2 (i5)": "Library sample index",
    }


def rt_parts():return [Segment('V2CS/amplificationhandle',RNA_FORWARD),Segment('sourceRTsamplebarcodeexample','TCGCCTTA',feature=RT_SAMPLE),Segment('N8UMI','N'*8,feature=UMI),Segment('dT16','T'*16),Segment('VNanchor','VN',placeholder=True)]
def cell_parts():
 return [role('Cell barcode 1; width unassigned', molecular_feature=CELL1),
         role('Variable linker, 14–17 bases'),
         role('Cell barcode 2; width unassigned', molecular_feature=CELL2),
         # Methods (SDR-seq data analysis) read structure: a 15-bp constant linker follows
         # cell BC2. Tapestri V2 PN 3354G Figure 2 shows the bead oligo as R1-BC-CS, with
         # one CS between barcode and GSP in the product; every SDR-seq droplet forward
         # primer starts with the 15-nt CS (Supplementary Tables 1-2). Inferred identity.
         Segment('Constant linker = common sequence (CS)', CS, inferred=True)]
def ss(name,parts):
 sc=Scene();sc.strand(name,parts,label='source5′→3′DNAoligo');return sc

def mixture(stage):
 sc=Scene()
 sc.strand('originalgenome',[role('original genomicDNA; sourcefixation/nativefragmentextentunassigned')],label='independentoriginalDNA')
 sc.strand('originalRNA',[role('originalpolyARNAwithphysicalU orretainedprocessingproducts; RNAfateunassigned')],label='independentRNA')
 if stage!='fixed':sc.strand('RTcDNA',[*rt_parts(),role('antisensetranscriptcDNA; actual firststrand')],label='originalRTprimer+newnormalDNAcDNA; possibleoriginal retained')
 if stage in ('dropletPCR','dnaindexed','rnaindexed'):
  for strand, parts in target_strands().items():
   selected = (stage == 'dnaindexed' and strand == 'gDNAcopies') or (stage == 'rnaindexed' and strand == 'rnacopies')
   if selected:
    parts = indexed_strand(parts, DNA_I7_PRIMER if strand == 'gDNAcopies' else RNA_I7_PRIMER)
   label = 'Indexed target amplicon' if selected else 'Co-carried target amplicon before indexing'
   sc.strand(strand, parts, label=f'INFERRED — {label}, {strand}')
   mate = complement_segments(parts)
   unknown = tuple(part.name for part in mate if part.is_role_token())
   sc.anneal(strand + '_mate', mate, to=strand, pair=(mate[-1].name, parts[0].name),
             unpaired=unknown, label=f'INFERRED — reciprocal {strand} strand')
 sc.strand('residualoligos',[role('independentfreeprimers/beadoligos/offtargetDNA orhydrolysates; noassumedphysicaldiscard')],label='independentpotentialcarryover')
 return sc

def oligos():
 return [f'<b>V2RT_primer1_8</b>:5′-{RNA_FORWARD}TCGCCTTANNNNNNNNTTTTTTTTTTTTTTTTVN-3′',f'<b>Droplet_amplification_fwd</b>:5′-{RNA_FORWARD}-3′',f'<b>gDNAforward</b>:5′-{CS}-gdna_specific-3′',f'<b>gDNAreverse</b>:5′-{R2N}-gdna_specific-3′',f'<b>RNA reverse</b>:5′-{RNA_DROPLET_R2}-cDNA_specific-3′',f'<b>Nextera_R1N_S502</b>:5′-{P5}CTCTCTAT{R1N_INDEX_ARM}-3′',f'<b>DNA_N701</b>:5′-{P7}TCGCCTTA{R2N_INDEX_ARM}-3′',f'<b>RNA_N701</b>:5′-{P7}TCGCCTTA{R2}-3′']
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def op(i,l,k,x,extra,state,reason=None):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state);g.react(i,l,k,((x,I.TEMPLATE),*extra),(y,),**({'reason':reason} if reason else {}),**({'changes_molecule':False} if k==K.GENERIC else {}));return y
 def clean(i,l,x,selection_label=None):
  selection=inp(i+'_selection',selection_label or l,M.SELECTION)
  retained=g.product(i+'_out',l+' retained fraction',M.MOLECULAR,state=x.state)
  waste=g.product(i+'_waste','Physical nonretained fraction; composition unassigned',M.WASTE)
  g.react(i,l,K.CLEANUP,((x,I.TEMPLATE),(selection,I.SELECTION)),(retained,waste))
  g.discard(waste,'Physical cleanup waste; the retained fraction may still contain other molecular classes.')
  return retained
 cell=g.input('fixed_cells','sourcefixed/permeabilizedcell input; selectedglyoxalroute',M.BIOLOGICAL,state=mixture('fixed'),primary=True)
 rtprimer=inp('rt_primer','sourceV2RT_primer1_8 representativefamily',M.OLIGO,ss('RTprimer',rt_parts()))
 rt=inp('rt_enzyme','MaximaHMinus;sourceprimaryEP0752; detailedmaterialsEP0751catalogdifference retainedunassigned',M.CATALYST)
 rtconditions=inp('rt_conditions','500µMdNTPeach;10min50°C,3cycles8/15/20/30/42/50°C,final50°C5min')
 x=op('rt','Copy RNA in situ with a barcoded poly(dT) primer',K.REVERSE_TRANSCRIPTION,cell,((rtprimer,I.STRUCTURAL),(rt,I.CATALYST),(rtconditions,I.CONDITION)),mixture('RT'))
 other=inp('other_rt_wells','independentRTwells pooledbeforeTapestri',M.MOLECULAR,mixture('RT'))
 pooled=g.product('pooled_rt','physicalpooledRTcells',M.MOLECULAR,state=x.state);g.react('pool_rt','PoolRTcells into10mlPBS/1%BSA',K.POOL,((x,I.TEMPLATE),(other,I.TEMPLATE)),(pooled,),changes_molecule=False)
 x=clean('rt_wash','500g5mincellpellet;resuspendMissionBioCellBuffer;count/dilute4000–8000cells/µl',pooled)
 device=inp('device','Tapestriv2 firstdropletencapsulation')
 enc=g.product('encapsulated','firstdropletpopulation; actualmixedcells',M.MOLECULAR,state=x.state)
 unused=g.product('unallocated_cells','possibleunallocatedsourcecells; amountunassigned',M.MOLECULAR,state=x.state)
 g.react('encapsulate','Encapsulate sourcecells in firstdropletpopulation',K.PARTITION,((x,I.TEMPLATE),(device,I.CONDITION)),(enc,unused));g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Unallocatedpopulation notassumedphysicallydestroyed.'));x=enc
 protease=inp('proteinase_k','sourceproteinaseK firstdropletlysis/digestion',M.CATALYST)
 dr=inp('gdna_reverse','sourceR2N–gdna_specific',M.OLIGO,ss('gDNAreverse',[Segment('R2N',R2N),role('gDNAtargetspecific3arm')]))
 rr=inp('rna_reverse','sourceR2–cDNA_specific; panelmembersunassigned',M.OLIGO,ss('rnareverse',[Segment('RNA R2 overhang', RNA_DROPLET_R2), role('RNA target-specific 3′ arm')]))
 x=op('lyse_digest','Lyse the cells and carry the reverse primers in the first droplets',
      K.DEPROTEINIZATION,x,((protease,I.CATALYST),(dr,I.STRUCTURAL),(rr,I.STRUCTURAL)),x.state)
 f=inp('gdna_forward','CS–gdna_specific sourcepool',M.OLIGO,ss('gDNAforward',[Segment('sourceCS',CS),role('gDNAtargetspecific3arm')]))
 rf=inp('rna_forward','sourceDroplet_amplification_fwd',M.OLIGO,ss('rnaforward',[Segment('sourceV2forward',RNA_FORWARD)]))

 bead=inp('bead','MissionBiobarcodingbead; nativeorderedbases/photo-linkerunassigned',M.OLIGO,ss('beadnative',[R1N_CONTACT, R1N_UNASSIGNED, *cell_parts()]))
 pcrpol=inp('droplet_polymerase','Tapestriv2 nativePCRpolymeraseunassigned',M.CATALYST)
 fuse=inp('fusion_conditions','Second droplet contributes forward primers, PCR mix and barcoding beads')
 x=op('fuse','Second droplet:addbarcodebead/forwardPCRmix toactualmixedlysate',K.GENERIC,x,((f,I.STRUCTURAL),(rf,I.STRUCTURAL),(bead,I.STRUCTURAL),(fuse,I.CONDITION)),x.state)
 release_source = 'SDR-seq cited protocols.io v1 step 9; Mission Bio Tapestri V2 PN 3354G, step 5'
 uv=g.input('uv_condition','UV exposure of the intact barcoding droplet',M.CONDITION,source=release_source)
 barcode_primer = g.product('released_barcode_primer', 'Cleaved barcode-bearing primer contribution',
                            M.OLIGO, state=bead.state, inferred=True)
 released = g.product('uv_out', 'Mixed droplets after barcode-primer release',
                      M.MOLECULAR, state=x.state)
 g.react('uv', 'Release bead barcode primers within the droplet before PCR', K.CHEMICAL_CONVERSION,
         ((x, I.TEMPLATE), (uv, I.CONDITION)), (released, barcode_primer), source=release_source,
         reason='The primer is a co-present product of photorelease. Its linker and exact '
                'native sequence remain open, and no separate primer recovery is asserted.')
 x = released
 y=g.product('mixed_amplicons','jointcellbarcodedgDNA/cDNAamplicons pluspossibleoriginals',M.MOLECULAR,state=mixture('dropletPCR'))
 g.react('droplet_pcr','Add the cell barcode to DNA and cDNA by targeted droplet PCR',K.PCR,((x,I.TEMPLATE),(f,I.STRUCTURAL),(rf,I.STRUCTURAL),(dr,I.STRUCTURAL),(rr,I.STRUCTURAL),(barcode_primer,I.STRUCTURAL),(pcrpol,I.CATALYST)),(y,),geometry=PCRGeometry.unavailable(x.state,reason='The actual droplets contain genomic DNA, first-strand cDNA, RNA and released barcode primers. Panel-specific first copies and full primer contacts remain unassigned.'))
 breaker = inp('breaker', 'Tapestri Extraction Agent and aqueous phase separation')
 aqueous = g.product('aqueous_amplicons', 'Aqueous fraction carrying mixed DNA and cDNA amplicons',
                     M.MOLECULAR, state=y.state)
 oil = g.product('excluded_emulsion_oil', 'Separated oil and nontransferred fractions', M.WASTE)
 g.react('break_emulsion', 'Break the emulsion and recover the aqueous amplicon fraction', K.EXTRACTION,
         ((y, I.TEMPLATE), (breaker, I.CONDITION)), (aqueous, oil), source=TAPESTRI_SOURCE)
 g.discard(oil, 'The guide transfers the aqueous layer without collecting oil.')
 cleanup_enzyme = inp('amplicon_cleanup_enzyme', 'Tapestri Cleanup Enzyme with DNA Cleanup Buffer', M.CATALYST)
 digested = g.product('digested_amplicons', 'Aqueous amplicons after the kit cleanup digest',
                      M.MOLECULAR, state=aqueous.state)
 g.react('digest_amplicon_mixture', 'Apply the kit cleanup digest to the recovered amplicons', K.CHEMICAL_CONVERSION,
         ((aqueous, I.TEMPLATE), (cleanup_enzyme, I.CATALYST)), (digested,), source=TAPESTRI_SOURCE)
 y=clean('recover_amplicons','Recover co-carried amplicons on AMPure XP',digested, 'AMPure XP, wash and aqueous elution')
 g.declare_reviewed_scope(('breaker', 'break_emulsion', 'amplicon_cleanup_enzyme',
                           'digest_amplicon_mixture', 'recover_amplicons_selection', 'recover_amplicons'), TAPESTRI_SOURCE)
 dna=g.product('dna_aliquot','15µl recoveredmixedamplicons forDNAindexPCR',M.MOLECULAR,state=y.state)
 rna=g.product('rna_aliquot','15µl recoveredmixedamplicons forRNAindexPCR',M.MOLECULAR,state=y.state)
 rem=g.product('remaining_amplicons','unallocatedrecoveredmixedamplicons',M.MOLECULAR,state=y.state)
 rule=inp('split_rule','15µl inputeachindexPCR; allocationdoesnotpurifymodalities')
 g.react('split_index_inputs','Takephysicalmixedaliquots fordistinctoverhangPCRs',K.SAMPLING,((y,I.TEMPLATE),(rule,I.CONDITION)),(dna,rna,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Unallocatedmixedmaterialnotassumeddestroyed.'))
 i5 = inp('index_i5', 'V2 Nextera R1N S502 example', M.OLIGO, I5_PRIMER)
 di7 = inp('dna_i7', 'V2 Nextera R2N N701 example', M.OLIGO, DNA_I7_PRIMER)
 ri7 = inp('rna_i7', 'V2 Illumina R2 N701 example', M.OLIGO, RNA_I7_PRIMER)
 index_source = INDEX_SOURCE
 dna_i5=g.product('dna_i5_aliquot','R1N-i5 aliquot for the DNA PCR',M.OLIGO,state=i5.state)
 rna_i5=g.product('rna_i5_aliquot','R1N-i5 aliquot for the RNA PCR',M.OLIGO,state=i5.state)
 g.react('allocate_i5','Use a separate portion of the common R1N-i5 stock in each PCR',
         K.SPLIT,((i5,I.TEMPLATE),),(dna_i5,rna_i5),changes_molecule=False,source=index_source)
 g.declare_reviewed_scope(('allocate_i5',),index_source)
 for name,input_,forward,reverse,stage,lens in [('dna',dna,dna_i5,di7,'dnaindexed',{'Read 1':161,'Read 2':161,'Index 1 (i7)':8,'Index 2 (i5)':8}),('rna',rna,rna_i5,ri7,'rnaindexed',{'Read 1':76,'Read 2':46,'Index 1 (i7)':8,'Index 2 (i5)':8})]:
  mix=g.input(name+'_index_mix','25 µL Mission Bio Library PCR MM (2×) for this indexing reaction',
              M.MOLECULAR,source=index_source)
  enzyme=g.product(name+'_index_enzyme','Polymerase in the allocated master mix',M.CATALYST)
  other=g.product(name+'_index_components','Other co-present components of the allocated mix',M.MOLECULAR)
  g.react(name+'_index_inventory','Identify contributions in the allocated master mix',K.GENERIC,
          ((mix,I.TEMPLATE),),(enzyme,other),changes_molecule=False,source=index_source)
  g.declare_reviewed_scope((mix.id,name+'_index_inventory'),index_source)
  output=g.product(name+'_indexed',name+'preferentialindexedcopies withpossibleotherclasses',M.MOLECULAR,state=mixture(stage))
  # Published Extended Data Fig. 3e assigns the R2N/R2 sites to the recovered amplicon classes.
  overhang_strand = 'gDNAcopies' if name == 'dna' else 'rnacopies'
  contacts = (
      PCRStrandContact(overhang_strand + '_mate', forward.id, forward.state, len(R1N_INDEX_ARM)),
      PCRStrandContact(overhang_strand, reverse.id, reverse.state, len(reverse.state.segments[-1])),
  )
  local_geometry = StrandPCRGeometry(
      input_.state, contacts,
      'INFERRED — the common i5 primer contacts the bead-side R1N prefix on one strand, '
      'and the modality-specific i7 primer contacts the opposite R2N or R2 site. The rest of the bead site and population occupancy remain open.',
  )
  g.react(name+'_index_pcr',f'Index the {name.upper()} amplicon class in the mixed input',K.PCR,((input_,I.TEMPLATE),(forward,I.STRUCTURAL),(reverse,I.STRUCTURAL),(enzyme,I.CATALYST),(other,I.STRUCTURAL)),(output,),geometry=local_geometry,source=index_source)
  output=clean(name+'_cleanup','Recover the indexed library on AMPure XP',output,
               'AMPure XP, ethanol wash and aqueous elution (Tapestri V2 steps 7.7–7.22)')
  g.declare_reviewed_scope((name+'_cleanup_selection', name+'_cleanup'), TAPESTRI_SOURCE)
  analytical=g.product(name+'_qc_sample','Analytical aliquot of the cleaned '+name+' library',M.QC)
  retained=g.product(name+'_qc_stock','Cleaned '+name+' library retained after QC sampling',M.MOLECULAR,state=output.state)
  g.react(name+'_allocate_qc','Reserve a separate library aliquot for the Bioanalyzer',K.SPLIT,
          ((output,I.TEMPLATE),),(analytical,retained),changes_molecule=False)
  instrument=g.input(name+'_bioanalyzer','Bioanalyzer analysis shown in source Step 10.3',M.CONDITION)
  trace=g.product(name+'_qc_trace','Measured '+name+' library size profile',M.QC)
  g.react(name+'_measure_qc','Measure the size profile of the indexed library aliquot',K.GENERIC,
          ((analytical,I.TEMPLATE),(instrument,I.CONDITION)),(trace,),changes_molecule=False)
  g.mark_terminal(Terminal(trace.id,Disposition.QC,'Source Step 10.3 shows this modality’s example trace.'))
  g.declare_reviewed_scope((name+'_allocate_qc',instrument.id,name+'_measure_qc'),SOURCE+'; protocols.io Step 10.3')
  lib=g.product(name+'_library',name+'sequencinglibrary; co-recoveredclassesnotassumedabsent',M.LIBRARY,state=retained.state)
  g.react(name+'_retain','Retain'+name+'nativeindexedlibrary',K.GENERIC,((retained,I.TEMPLATE),),(lib,),changes_molecule=False)
  uses = {'Read 1': 'extract_then_include' if name == 'dna' else 'extract',
          'Read 2': 'include', 'Index 1 (i7)': 'demultiplex', 'Index 2 (i5)': 'demultiplex'}
  library = Construct(lib.state.strands[overhang_strand].segs,
                      name=f"Representative SDR-seq V2 {name.upper()} library")
  primer_set = sp.NEXTERA if name == 'dna' else sp.TRUSEQ
  primers = (primer_set['R2'], primer_set['I1'])
  contents = read_contents(name)
  unplaced = tuple(sp.read_spec(role, f'{lens[role]} recommended', contents[role], uses[role])
                   for role in ('Read 1', 'Index 2 (i5)'))
  primed_lengths = {primer.role: lens[primer.role] for primer in primers}
  primed_uses = {primer.role: uses[primer.role] for primer in primers}
  g.sequence(lib, SequencingPlan(library=library, primers=primers, read_lengths=primed_lengths,
                                 acquired_roles=tuple(lens), unplaced_reads=unplaced,
                                 read_length_basis='recommended', read_uses=primed_uses, limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('fixed_cells','rt_primer','rt_enzyme','rt_conditions','rt','other_rt_wells','pool_rt','rt_wash_selection','rt_wash','device','encapsulate','proteinase_k','lyse_digest','gdna_forward','rna_forward','gdna_reverse','rna_reverse','bead','droplet_polymerase','fusion_conditions','fuse','uv_condition','uv','droplet_pcr','split_rule','split_index_inputs','index_i5','dna_i7','rna_i7','dna_index_pcr','rna_index_pcr','dna_retain','rna_retain','dna_library','rna_library')
