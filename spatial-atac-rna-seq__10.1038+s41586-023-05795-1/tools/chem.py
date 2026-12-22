"""Source-owned native 2023 spatial epigenome/transcriptome graph.

All molecular choices below belong to this declared assay. The 2023 paper explicitly
assigns RT/ligations/cDNA processing to both assays; no later protocol is substituted.
"""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,feature,revcomp,oligo,complement_segments
from protocol_model import Drawing, role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from multimodal_spatial import HybridizationLigationRound
from assembly_geometry import pcr_product
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from tagmentation import compact_gapped_duplex
import illumina as il
import nextera as nx
import seqprimers as sp

CUTTAG = False
TITLE = 'spatial-ATAC–RNA-seq'
NOTES = '01_spatial_atac_rna_seq.html'
SOURCE = 'Zhang et al., <a href="https://doi.org/10.1038/s41586-023-05795-1">Nature2023, published Methods244–292 and SupplementaryTables4–6</a>.'
SUMMARY = 'Independent tissue DNA and RNA-derived cDNA receive the same two channel coordinates; streptavidin separates biotinylated originals before distinct native library preparations. In the PE150 ATAC library, both raw reads contribute genomic sequence and raw Read 2 also carries spatial coordinates. In the PE150 RNA library, Read 1 supplies transcript sequence and Read 2 supplies spatial coordinates and the UMI. Native index acquisition is unassigned. The released DNA workflow gives the read assignments above; the author README reverses the raw-read names.'
CAVEAT = ('The graph uses the2023 publication. A1/B1 and N501/N701 are source-printed reference members; actual study-specific primer/index assignments remain unverified. The DNA reference readout is INFERRED, including compatible standardNextera sequencing primers. The B/A-ended fragment is representative. Native end occupancy, full first-cycle completion and actual RNA index members and exact insertion positions remain unassigned. Biotin stays on the original RT-primer cDNA; PCR copying does not reproduce that modification. Residual RNA/DNA and other molecular classes have unresolved recovery unless a physical separation is specified.')
FINAL_LIBRARY = None
SEQ_PRIMERS = ()
SEQUENCING_INTRO = (
    "Both libraries use NovaSeq 6000 paired-end 150-base acquisition. In the released "
    "DNA workflow, raw Read 2 passes the linker filter and supplies a genomic segment "
    "and spatial barcodes to reformatted Read 1 and Read 2, respectively. Raw Read 1 "
    "supplies the other genomic mate in reformatted Read 3. The author README's "
    "raw-read summary reverses these names. The "
    '<a href="https://github.com/di-0579/Spatial_epigenome-transcriptome_co-sequencing/blob/main/Data_preprocessing/Spatial-ATAC-seq/Snakefile">released workflow</a> '
    "specifies which reads are passed to the conversion script. For RNA, raw Read 1 "
    "supplies transcript sequence and Read 2 supplies spatial barcodes and the UMI. "
    "Native index acquisition and loaded DNA primers remain open.")
SEQUENCING_UNAVAILABLE = ''
A_FEATURE=feature('spatial_a','spatial_barcode','whitelist',whitelist='Zhang2023 Table5 A1–A100')
B_FEATURE=feature('spatial_b','spatial_barcode','whitelist',whitelist='Zhang2023 Table6 B1–B100')
UMI=feature('spatial_rna_umi','umi','random')
I5=feature('reference_i5','sample_index','fixed',note='Table4 N501 reference, not study assignment')
I7=feature('reference_i7','sample_index','fixed',note='Table4 N701 reference, not study assignment')
RT_HANDLE='CATCGGCGTACGACT'
RT_UMI='N'*10
RT_POLYT='T'*15+'VN' # /iBiodT/ is an additional physical T before these15T.
TN5_A=nx.S5+nx.ME
TN5_B=RT_HANDLE+nx.ME
TN5_REV=nx.ME_RC
A_PREFIX='AGGCCAGAGCATTCG';A1='AACGTGAT';A_SUFFIX='GTGGCCGATGTTTCG'
B_PREFIX='CAAGCGTTGGCTTCTCGCATCT';B1='AACGTGAT';B_SUFFIX='ATCCACGTGCTTGAG'
LINKER1='AGTCGTACGCCGATGCGAAACATCGGCCAC'
LINKER2='CGAATGCTCTGGCCTCTCAAGCACGTGGAT'
TSO_WRITTEN='AAGCAGTGGTATCAACGCAGAGTGAATrGrG+G'
TSO_DNA='AAGCAGTGGTATCAACGCAGAGTGAATGGG'
PCR2='AAGCAGTGGTATCAACGCAGAGT'
N501=il.P5+'TAGATCGC'+nx.S5+nx.ME
N701=il.P7+'TCGCCTTA'+nx.S7+nx.ME+B_PREFIX
RNA_XT_SOURCE = (
    "Zhang et al. Nature 2023, Methods and Supplementary Table 4; Li et al. Nature Protocols "
    "2025, steps 109–112; Illumina Adapter Sequences #1000000002694 v22."
)
RNA_XT_P5 = Construct([
    Segment("P5 arm", il.P5, "p5", inferred=True),
    Segment("N501 reference i5", "TAGATCGC", inferred=True, feature=I5),
    Segment("P5 primer S5 contact", nx.S5, "s5", inferred=True),
    Segment("P5 primer mosaic end", nx.ME, "me", inferred=True),
], name="N501 example P5 primer")
RNA_XT_P7 = Construct([
    Segment("P7 arm", il.P7, "p7", inferred=True),
    Segment("Sample index", "N" * 8, placeholder=True, inferred=True,
            feature=feature("rna_xt_i7", "sample_index", "unknown")),
    Segment("P7 primer S7 contact", nx.S7, "s7", inferred=True),
], name="Nextera N7xx-compatible index primer family")
NEXTERA_READ_PRIMERS = (sp.NEXTERA["R1"], sp.NEXTERA["R2"])
# The obligatory substrate5′P in this neutral nick constructor is local source
# evidence: RT/Tn5ME-B carry5P, and Table5 barcodeA carries5P for the second nick.
A_ROUND=HybridizationLigationRound('barcode A',RT_HANDLE,A_PREFIX,A_SUFFIX,LINKER1,A_FEATURE,phosphorylated_5=True,barcode_length=8)
B_ROUND=HybridizationLigationRound('barcode B',A_PREFIX,B_PREFIX,B_SUFFIX,LINKER2,B_FEATURE,phosphorylated_5=False,barcode_length=8)

def ss(label,parts,**kw):
 sc=Scene();sc.strand('strand',list(parts),label=label,**kw);return sc

def barcode_parts(stage):
 a=[Segment('A outgoing arm',A_PREFIX),Segment('A barcode','N'*8,placeholder=True,feature=A_FEATURE),Segment('A ligating arm',A_SUFFIX)]
 b=[Segment('B PCR arm',B_PREFIX),Segment('B barcode','N'*8,placeholder=True,feature=B_FEATURE),Segment('B ligating arm',B_SUFFIX)]
 return (b if stage>=2 else [])+(a if stage>=1 else [])

def rt_parts(*,copied=False):
 return [Segment('RT handle',RT_HANDLE),Segment('RNA UMI',RT_UMI,'umi',placeholder=True,feature=UMI),Segment('unmodified copied T' if copied else 'internal biotin-dT','T',note='ordinary DNA copy; biotin not copied' if copied else 'physical /iBiodT/'),Segment('dT15','T'*15),Segment('VN anchor','VN',placeholder=True)]

def native_state(stage=0,*,tagged=False,rt=False,switched=False,rna_only=False,dna_only=False):
 sc=Scene()
 if not rna_only:
  if tagged:
   core=Segment('genomic insert','X'*24,placeholder=True)
   transferred_b=[Segment('transferred B5P handle',RT_HANDLE),
                  Segment('transferred mosaic end',nx.ME),
                  Segment('B-side stagger','X'*nx.TAGMENTATION_GAP,placeholder=True),core]
   transferred_a=[Segment('transferred A handle',TN5_A[:-len(nx.ME)],inferred=True),
                  Segment('A mosaic end',nx.ME,inferred=True),
                  Segment('A-side stagger','X'*nx.TAGMENTATION_GAP,placeholder=True),
                  *complement_segments([core])]
   sc.strand('DNA',barcode_parts(stage)+transferred_b,
             label='INFERRED — B/A-ended DNA',mod5='p' if stage<2 else '')
   sc.anneal('opposite DNA',transferred_a,to='DNA',
             pair=("genomic insert'",'genomic insert'),label='')
  else:
   sc.strand('DNA',[role('original tissue genomic DNA')],label='native genomic DNA')
 if not dna_only:
  sc.strand('RNA',[role('original RNA and possible RNA-derived fragments; recovery unassigned')],label='independent RNA population')
  if rt:
   parts=barcode_parts(stage)+rt_parts()+[role('first-strand transcript cDNA; native hybrid alignment unassigned')]
   if switched:parts.append(Segment('DNA copy of TSO',revcomp(TSO_DNA),inferred=True,note='normalDNA copied from modified TSO; RNA/LNA chemistry not copied'))
   sc.strand('cDNA',parts,label='original biotinylated ss cDNA'+(' on streptavidin' if rna_only else ''),mod5='p' if stage<2 else '')
   sc.note('cDNA','Physical biotin remains at RT-primer dT. Source ss/hybrid second-strand inventory is not replaced by a completed amplicon.')
 if tagged or rt:
  sc.strand('carried classes',[role('possible unconverted DNA/RNA/nonproductive and reaction constituents; partition unassigned')],label='independent co-carried populations')
 for key in ('DNA','cDNA'):
  if key not in sc.strands:continue
  if key=='DNA':
   if stage>=1:sc.footer('Sealed ligation A',key,'A ligating arm')
   if stage>=2:sc.footer('Sealed ligation B',key,'B ligating arm')
  else:
   if stage>=1:sc.junction(key,'A ligating arm','RT handle','sealed ligation A')
   if stage>=2:sc.junction(key,'B ligating arm','A outgoing arm','sealed ligation B')
 return sc

def transposome_scene():
 sc=Scene()
 for key,seq,phos in [('A',TN5_A,''),('B',TN5_B,'p')]:
  arm=seq[:-len(TN5_REV)]
  sc.strand('transfer'+key,[Segment(key+' outer arm',arm),Segment(key+' mosaic end',nx.ME)],label='Tn5ME-'+key,mod5=phos)
  sc.anneal('nontransfer'+key,[Segment(key+' nontransfer',TN5_REV)],to='transfer'+key,pair=(key+' nontransfer',key+' mosaic end'),label='Tn5MErev',mod5='p')
 return sc

def dna_reference():
 # Mathematical N501/N701 product reference only. Native PCR geometry below
 # receives actual source-bounded gapped intermediates, never this finalduplex.
 body=[Segment('Tn5 A outer',nx.S5),Segment('Tn5 A ME',nx.ME),role('genomic insert; length unassigned')]
 right=[Segment('Tn5 B ME rc',nx.ME_RC),Segment('shared handle rc',revcomp(RT_HANDLE)),Segment('A ligating arm rc',revcomp(A_SUFFIX)),Segment('A barcode rc','N'*8,placeholder=True,feature=A_FEATURE),Segment('A outgoing arm rc',revcomp(A_PREFIX)),Segment('B ligating arm rc',revcomp(B_SUFFIX)),Segment('B barcode rc','N'*8,placeholder=True,feature=B_FEATURE),Segment('B PCR arm rc',revcomp(B_PREFIX))]
 parts=[Segment('P5',il.P5),Segment('reference i5','TAGATCGC',feature=I5),*body,*right,Segment('R2 ME rc',nx.ME_RC),Segment('S7 rc',nx.S7_RC),Segment('reference i7 rc',revcomp('TCGCCTTA'),feature=I7),Segment('P7 rc',il.P7_RC)]
 for s in parts:s.inferred=True
 return Construct(parts,name='INFERRED N501/N701 representative DNA product')
DNA_REFERENCE=dna_reference()
FINAL_CAPTIONS={'dna_library':'INFERRED — N501/N701 representative DNA product and compatible standardNextera readout. The source prints these ordered oligos; actual sample assignment, native first-cycle completion and loaded sequencing primers remain unverified. Genomic length is unassigned.'}

def dna_copies():
 sc=Scene.duplex(list(DNA_REFERENCE),label='INFERRED representative DNA PCR daughter',unpaired=tuple(s.name+"'" for s in DNA_REFERENCE if s.is_role_token()))
 return sc

def rna_copies():
 parts=barcode_parts(2)+rt_parts(copied=True)+[role('transcript cDNA copy'),Segment('Normal DNA TSO-derived end',revcomp(TSO_DNA),inferred=True)]
 sc=Scene.duplex(parts,label='RNA-derived PCR daughters; original biotin not copied',unpaired=('transcript cDNA copy\'',))
 sc.strand('possible free classes',[role('possible freeRNA/fragments/primers/non-targetDNA; component-specific partition unassigned')],label='independent possible freeco-carriedclasses')
 sc.note('top','These are copies initiated by PCR Primer1/2; neither primer introduces RT-primer biotin or TSO RNA/LNA modifications.')
 return sc

def rna_xt_adapters():
    sc = Scene()
    for arm, seq in (("S5", nx.S5), ("S7", nx.S7)):
        strand = f"{arm} transferred strand"
        sc.strand(strand, xt_transfer(arm, seq))
        sc.anneal(f"{arm} shortest strand", [Segment("Mosaic complement", nx.ME_RC, "me")],
                  to=strand, pair=("Mosaic complement", f"{arm} mosaic end"))
    return sc


def xt_transfer(arm, sequence):
    return [Segment(f"{arm} handle", sequence, arm.lower(), inferred=True),
            Segment(f"{arm} mosaic end", nx.ME, "me", inferred=True)]


def rna_tagged(source):
    amplicon = Construct(source.strands["top"].segs)
    retained = amplicon.slice("B barcode", "VN anchor").segments
    fragment = Segment("Transcript fragment", "N" * 24, placeholder=True)
    core = [*retained, fragment]
    b_stagger = Segment("Stagger near barcode B", "N" * nx.TAGMENTATION_GAP, placeholder=True)
    transcript_stagger = Segment("Stagger in transcript", "N" * nx.TAGMENTATION_GAP, placeholder=True)
    sc = Scene()
    sc.strand("B-side transfer", [*xt_transfer("S7", nx.S7), b_stagger, *core],
              label="Inferred S7 end on barcode B side")
    sc.anneal("transcript-side transfer",
              [*xt_transfer("S5", nx.S5), transcript_stagger, *complement_segments(core)],
              to="B-side transfer", pair=("Transcript fragment'", "Transcript fragment"),
              label="Inferred S5 end in transcript-derived DNA")
    for arm, parent in (("S7", "B-side transfer"), ("S5", "transcript-side transfer")):
        sc.anneal(f"{arm} short strand", [Segment("Mosaic complement", nx.ME_RC, "me")],
                  to=parent, pair=("Mosaic complement", f"{arm} mosaic end"), above=arm == "S5")
    compact_gapped_duplex(sc, top="B-side transfer", bottom="transcript-side transfer",
                          left_short="S7 short strand", right_short="S5 short strand",
                          gap_nt=nx.TAGMENTATION_GAP)
    sc.note("B-side transfer", "The chosen fragment retains spatial B, spatial A and the UMI. "
            "The 9-base gaps describe transfer geometry; native cut coordinates and insert lengths remain open.")
    sc.strand("other fragments", [role("Other RNA-derived fragments and co-carried products")],
              label="Independent molecular populations with unassigned recovery")
    return sc


def completed_xt_reference(state):
    s5 = state.strands["transcript-side transfer"].segs
    s7 = state.strands["B-side transfer"].segs
    return Construct([*s5, *complement_segments(s7[:3])],
                     name="Inferred RNA fragment with both Nextera primer contacts")


def xt_duplex(reference, label):
    state = Scene.duplex(reference.segments, label=label)
    state.strand("other fragments", [role("Other RNA-derived fragments and co-carried products")],
                 label="Independent molecular populations with unassigned recovery")
    return state


def oligos():
 for name,seq,mods in [('Tn5ME-A',TN5_A,''),('Tn5ME-B',TN5_B,'/5Phos/'),('Tn5MErev',TN5_REV,'/5Phos/'),('A1',A_PREFIX+A1+A_SUFFIX,'/5Phos/'),('B1',B_PREFIX+B1+B_SUFFIX,''),('linker1',LINKER1,''),('linker2',LINKER2,''),('PCR Primer1',B_PREFIX,''),('PCR Primer2',PCR2,''),('N501 reference',N501,''),('N701 reference',N701,'')]:yield f'{name}:5′-{mods}{seq}-3′'
 for primer in (RNA_XT_P5,RNA_XT_P7):
  yield oligo('INFERRED RNA '+primer.name,primer.segments)
 yield 'RT primer:5′-/5Phos/'+RT_HANDLE+RT_UMI+'/iBiodT/'+RT_POLYT+'-3′'
 yield 'Template switch primer:5′-'+TSO_WRITTEN+'-3′;terminal rG/rG/LNA-G'


def _measure_and_present_library(g, key, stock, library, allocation_step):
    source = "Published Spatial CUT&Tag–RNA library Methods, PMC10076218 JATS line 292" if CUTTAG else (
        "Published Spatial ATAC–RNA library Methods, PMC10076218 JATS line 284"
    )
    aliquot = g.product(key + '_bioanalyzer', 'Analytical library aliquot for Bioanalyzer',
                        M.QC, state=stock.state)
    analyzer = g.input(key + '_bioanalyzer_chip', 'Agilent Bioanalyzer High Sensitivity chip',
                       M.CONDITION, source=source)
    measured = g.product(key + '_bioanalyzer_measured', 'Analyzed library-size and concentration aliquot',
                         M.QC)
    retained = g.product(key + '_post_qc_stock', 'Retained library stock after the QC aliquot',
                         M.LIBRARY, state=stock.state, inferred=stock.inferred)
    g.react(allocation_step, 'Withdraw a separate analytical library aliquot',
            K.SPLIT, ((stock, I.TEMPLATE),), (retained, aliquot),
            changes_molecule=False, source=source)
    measure_step = key + '_measure_final_library'
    g.react(measure_step, 'Measure library size distribution and concentration',
            K.GENERIC, ((aliquot, I.TEMPLATE), (analyzer, I.CONDITION)), (measured,),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analyzed material stays out of the sequencing stock.'))
    sequencer = g.input(key + '_sequencer', 'Illumina NovaSeq 6000',
                        M.CONDITION, source=source)
    handoff_step = key + '_sequencing_handoff'
    g.react(handoff_step, 'Present the retained library for paired-end sequencing',
            K.GENERIC, ((retained, I.TEMPLATE), (sequencer, I.CONDITION)), (library,),
            changes_molecule=False, source=source)
    g.declare_reviewed_scope((analyzer.id, measure_step, sequencer.id, handoff_step), source)

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(key,label,kind=M.CONDITION,state=None,inferred=False):return g.input(key,label,kind,state=state,inferred=inferred,source=SOURCE)
 def op(key,label,kind,x,state,reagents=(),**kw):
  out=g.product(key+'_out',label,M.MOLECULAR,state=state)
  g.react(key,label,kind,((x,I.TEMPLATE),*reagents),(out,),**kw);return out
 def unresolved(x,why):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,why))
 def recover(key,label,x,*,action=None,product_name=None):
  beads=inp(key+'_selection',label,M.SELECTION)
  kept=g.product(key+'_out',product_name or 'retained '+x.label,M.MOLECULAR,state=x.state)
  waste=g.product(key+'_removed','physically removed supernatant/washes',M.WASTE)
  g.react(key,action or label,K.CLEANUP,((x,I.TEMPLATE),(beads,I.SELECTION)),(kept,waste),changes_molecule=False)
  g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
  return kept
 def pcr_ports(components):
  return tuple(zip(components, (I.STRUCTURAL, I.STRUCTURAL, I.CATALYST)))
 def carry_pcr_components(stage, location, components):
  carried = tuple(
      g.product(f'{stage}_{role}', f'{label} {location}', component.kind,
                state=component.state, chemical_state=component.chemical_state,
                inferred=component.inferred, source=SOURCE)
      for role, label, component in zip(
          ('forward', 'reverse', 'mix'), ('Forward primer', 'Reverse primer', 'PCR mix'), components)
  )
  return carried
 def amp(key,label,x,state,fwd,rev,pol,conditions=(),carried=(),geometry=None):
  out=g.product(key+'_out',label,M.MOLECULAR,state=state,inferred=True)
  rest=g.product(key+'_originals','original templates/nonselected molecular classes',M.MOLECULAR,state=x.state)
  if geometry is None:
   geometry=PCRGeometry.unavailable(x.state,reason='Actual incoming native ss/gapped source material shown; complete first-cycle/native end geometry unassigned. A conditional completed-product reference is a separate output.')
  g.react(key,label,K.PCR,((x,I.TEMPLATE),(fwd,I.STRUCTURAL),(rev,I.STRUCTURAL),(pol,I.CATALYST),*tuple((c,I.CONDITION) for c in conditions)),(out,rest,*carried),geometry=geometry)
  unresolved(rest,'PCR does not erase original templates or physically remove co-carried molecular classes; later recovery unassigned.');return out
 tissue=g.input('tissue','fresh-frozen tissue section',M.BIOLOGICAL,state=native_state(),primary=True)
 fix=inp('fixative','0.2% formaldehyde5min;glycine quench')
 x=op('fix','Fix and quench tissue',K.CROSS_LINKING,tissue,tissue.state,((fix,I.CONDITION),))
 x=recover('fix_wash','Two source tissue washes after fixation',x)
 perm=inp('perm','source assay-specific digitonin/NP40 permeabilization')
 x=op('permeabilize','Permeabilize fixed tissue',K.PERMEABILIZATION,x,x.state,((perm,I.CONDITION),))
 if CUTTAG:
  antibody=inp('primary_antibody','selected histone-mark primary antibody;4°C overnight',M.MOLECULAR)
  x=op('bind_primary','Bind primary antibody',K.BINDING,x,x.state,((antibody,I.STRUCTURAL),))
  secondary=inp('secondary','guinea-pig anti-rabbit secondary;30minRT',M.MOLECULAR)
  x=op('bind_secondary','Bind secondary antibody',K.BINDING,x,x.state,((secondary,I.STRUCTURAL),));x=recover('antibody_wash','Source wash after secondary antibody',x)
 adapters=inp('transposome','source Tn5ME-A and5P-Tn5ME-B each paired with5P-MErev',M.ADAPTER,transposome_scene())
 enzyme=inp('tn5','pA-Tn5' if CUTTAG else 'Tn5',M.CATALYST)
 if CUTTAG:
  x=op('tether_tn5','Bind pA-Tn5 adaptor complex1hRT in300mMNaCl',K.BINDING,x,x.state,((adapters,I.STRUCTURAL),(enzyme,I.CATALYST)));x=recover('tn5_wash','Source300-wash beforeMg activation',x)
 activation=inp('activation','10mMMgCl2;37°C1h' if CUTTAG else 'source transposition mixture;37°C30min')
 tagged=g.product('tagged','tagmented DNA and independent RNA',M.MOLECULAR,state=native_state(tagged=True))
 other=g.product('tag_other','other transposition/unconverted DNA classes',M.MOLECULAR,state=x.state)
 g.react('tagment','Tagment accessible chromatin',K.TAGMENTATION,((x,I.TEMPLATE),(adapters,I.STRUCTURAL),(enzyme,I.CATALYST),(activation,I.CONDITION)),(tagged,other));unresolved(other,'Off-products/unconverted DNA are not chemically discarded; later recovery unassigned.')
 edta=inp('edta','40mMEDTA5minRT withRNase inhibitor')
 x=op('stop_tn5','Stop transposition',K.QUENCHING,tagged,tagged.state,((edta,I.CONDITION),));x=recover('tag_wash','Two0.5×DPBS-RI washes',x)
 rtprimer=inp('rt_primer','5P RT primer withN10 andphysical internalbiotin-dT',M.OLIGO,ss('native RT primer',rt_parts(),mod5='p'))
 rt=inp('rt_enzyme','MaximaHMinus+dNTPs;RT30min then42°C90min',M.CATALYST)
 x=op('rt','Copy RNA in situ',K.REVERSE_TRANSCRIPTION,x,native_state(tagged=True,rt=True),((rtprimer,I.STRUCTURAL),(rt,I.CATALYST)));x=recover('rt_wash','NEBuffer3.1/RNaseinhibitor tissue wash',x)
 ligase=inp('ligase','T4DNA ligase;37°C30min each channel set',M.CATALYST)
 for key,round_,stage in [('a',A_ROUND,1),('b',B_ROUND,2)]:
  adapter=inp('barcode_'+key,'source barcode/linker preannealed plate;representative1',M.ADAPTER,round_.adapter_scene())
  geom=AdapterLigationGeometry.known('splinted',round_.adapter_scene(),x.state,statement='Source Tables4–6 plus computed antiparallel nick; preceding5P is source RT/Tn5ME-B forA andsource5P-A forB.')
  y=g.product('lig_'+key+'_out','source channel-'+key+' ligated populations',M.MOLECULAR,state=native_state(stage,tagged=True,rt=True))
  residual=g.product('lig_'+key+'_residual','unligated/partially ligated molecular classes',M.MOLECULAR,state=x.state)
  g.react('lig_'+key,'Ligate spatial barcode '+key.upper(),K.LIGATION,((x,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST)),(y,residual),geometry=geom);unresolved(residual,'Ligation is not physical purification; subsequent recovery of unligated classes unassigned.')
  x=recover('lig_'+key+'_wash','Source post-ligation tissue wash',y)
 prot=inp('proteinase','proteinaseK/SDS58°C2h then65°Covernight',M.CATALYST)
 x=op('reverse_crosslink','Lyse and reverse-crosslink',K.DEPROTEINIZATION,x,x.state,((prot,I.CATALYST),));x=recover('lysate_cleanup','ZymoDCC-5;elute100µl',x)
 strept=inp('streptavidin','DynabeadsMyOneStreptavidinC1;1hRT',M.SELECTION)
 dna=g.product('dna_supernatant','Supernatant enriched for tagged chromatin DNA',
               M.MOLECULAR,state=native_state(2,tagged=True,rt=False))
 cdna=g.product('rna_bound','Bead fraction enriched for original biotinylated cDNA',
                M.MOLECULAR,state=native_state(2,tagged=False,rt=True,rna_only=True))
 g.react('separate','Separate biotinylated cDNA on beads from DNA in the supernatant',
         K.AFFINITY_CAPTURE,((x,I.TEMPLATE),(strept,I.SELECTION)),(dna,cdna),
         reason='Possible co-carried RNA and other classes in the DNA-enriched supernatant remain unassigned.')
 dna=recover('dna_cleanup','DNA supernatantZymoDCC-5;elute20µl',dna)
 p5=inp('dna_p5','source P5PCR primer;N501 conditional reference',M.OLIGO,Construct([Segment('N501',N501)],name='Table 4 N501 reference'),inferred=True)
 p7=inp('dna_p7','source indexed i7PCR primer;N701 conditional reference',M.OLIGO,Construct([Segment('N701',N701)],name='Table 4 N701 reference'),inferred=True)
 pol=inp('dna_pol','NEBNextMasterMix;source assay-specific PCR programme',M.CATALYST)
 dna_components = (p5, p7, pol)

 initial=inp('dna_initial','72 °C, 5 min before cycling')
 extended=g.product('dna_initial_extension_out','Tagged DNA after the opening extension',
                    M.MOLECULAR,state=dna.state)
 extended_components=carry_pcr_components('dna_after_extension', 'after initial extension', dna_components)
 g.react('dna_initial_extension','Initial extension within the assembled DNA PCR',K.EXTENSION,
         ((dna,I.TEMPLATE),(initial,I.CONDITION),*pcr_ports(dna_components)),
         (extended,*extended_components),
         reason='The source defines the opening extension; exact native gap completion remains open.')

 preamp_components=carry_pcr_components('dna_preamp', 'after the first five cycles', extended_components)
 dna_preamp_program = inp('dna_preamp_program', 'First five cycles of the spatial ATAC PCR')
 dna=amp('dna_pcr','INFERRED — preamplify the spatial ATAC DNA',
         extended,dna_copies(),*extended_components,
         conditions=(dna_preamp_program,),carried=preamp_components)
 allocation=inp('qpcr_rule','5 µL for qPCR and 45 µL retained for production')
 qc=g.product('qpcr_input','Analytical aliquot of the existing PCR mixture',M.MOLECULAR,state=dna.state)
 rest=g.product('dna_main','Retained production PCR mixture',M.MOLECULAR,state=dna.state)
 remaining_components=carry_pcr_components('dna_production', 'in the production remainder', preamp_components)
 g.react('qpcr_sample','Withdraw an analytical aliquot for qPCR',K.SAMPLING,
         ((dna,I.TEMPLATE),(allocation,I.CONDITION),*pcr_ports(preamp_components)),
         (qc,rest,*remaining_components),changes_molecule=False)
 newp5=inp('qpcr_p5','Fresh P5 primer · inferred N501 example',M.OLIGO,p5.state,inferred=True)
 newp7=inp('qpcr_p7','Fresh indexed i7 primer · inferred N701 example',M.OLIGO,p7.state,inferred=True)
 qpcr_mix=inp('qpcr_mix','Fresh NEBNext Master Mix for the analytical qPCR',M.CATALYST)
 dye=inp('dna_qpcr_dye','SYBR Green for the 20-cycle analytical qPCR')
 qc_contacts=StrandPCRGeometry(qc.state, (
  PCRStrandContact('bottom',newp5.id,p5.state,len(N501)),
  PCRStrandContact('top',newp7.id,p7.state,len(N701)),
 ),'The published Methods call for newly added P5 and indexed i7 primers in this aliquot. '
    'Table 4 N501/N701 are a compatible representative pair on already amplified daughters. '
    'The identity of the source’s “new P5 PCR primer” and the selected i7 member remain open.')
 amplified_qc=amp('qpcr','INFERRED — amplify the analytical aliquot for qPCR',
                  qc,dna_copies(),newp5,newp7,qpcr_mix,conditions=(dye,),geometry=qc_contacts)
 measurement=g.product('dna_qpcr_measured','Measured analytical qPCR fraction',M.QC)
 threshold=g.product('additional_cycles','Additional cycles selected at one-third of saturated signal',
                     M.CONDITION)
 g.react('read_dna_qpcr','Use the measured DNA signal to select additional production cycles',
         K.GENERIC,((amplified_qc,I.TEMPLATE),),(measurement,threshold),
         changes_molecule=False,source=SOURCE)
 g.mark_terminal(Terminal(measurement.id,Disposition.QC,
                          'Analytical products remain separate from the 45 µL production fraction.'))
 dna_continuation=StrandPCRGeometry(rest.state, (
  PCRStrandContact('bottom',remaining_components[0].id,p5.state,len(N501)),
  PCRStrandContact('top',remaining_components[1].id,p7.state,len(N701)),
 ), 'Both source-printed reference primers pair on the representative daughters already in the retained '
    '45 µL production mix. The native sample index assignments and first-cycle genomic contacts remain open.')
 dna=amp('dna_additional','INFERRED — continue the retained production PCR for the selected cycles',
         rest,rest.state,*remaining_components,conditions=(threshold,),geometry=dna_continuation)
 dna=recover('dna_final_cleanup','1.3×AMPureXP' if CUTTAG else '1×AMPureXP',dna,
             action='Recover the indexed chromatin DNA library',
             product_name='Chromatin-accessibility library')
 library=g.product('dna_library','INFERRED representative nativeDNA library',M.LIBRARY,state=dna.state,inferred=True)
 _measure_and_present_library(g, 'dna', dna, library, 'retain_dna')
 acquired_dna_reference = Construct(library.state.strands['top'].segs, name=DNA_REFERENCE.name)
 g.sequence(library, SequencingPlan(
     library=acquired_dna_reference, primers=NEXTERA_READ_PRIMERS,
     acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
     read_lengths={'Read 1': 150, 'Read 2': 150},
     read_uses={'Read 1': 'include', 'Read 2': 'extract_then_include'},
     limitation='INFERRED standard Nextera read contacts on the N501/N701 daughter '
                'actually carried into the graph sequencing handoff. The source reports '
                'PE150. The raw Read 2 linker filter supplies both a genomic segment '
                'and separate spatial barcodes in reformatted files. Native loaded '
                'primer identities, study index members and index acquisitions remain open.',
 ))

 cdna=recover('bound_wash','Two B&W/Tween washes, then Tris/Tween',cdna,
              action='Retain the original cDNA on its beads')
 tso=inp('tso','physical sourceTSO withterminalrGrG+G',M.OLIGO,ss('modifiedTSO',[Segment('TSO',TSO_DNA,note='terminalRNA/RNA/LNA-G; modificationsnotcopied')]))
 switch_conditions = inp('switch_conditions', '30 min at room temperature, then 90 min at 42 °C')
 cdna=op('switch','Template-switch the bead-bound cDNA',K.TEMPLATE_SWITCHING,cdna,
         native_state(2,tagged=False,rt=True,switched=True,rna_only=True),
         ((tso,I.STRUCTURAL),(rt,I.CATALYST),(switch_conditions,I.CONDITION)))
 cdna=recover('switch_wash','Tris/Tween thenwater bead washes',cdna)
 p1_reference=Construct([Segment('PCR Primer 1',B_PREFIX)],name='Table 4 PCR Primer 1')
 f=inp('rna_f','source PCR Primer 1',M.OLIGO,p1_reference)
 p2_reference=Construct([Segment('PCR Primer 2',PCR2)],name='Table 4 PCR Primer 2')
 r=inp('rna_r','sourcePCRPrimer2',M.OLIGO,p2_reference)
 kapa=inp('kapa','KAPAHiFiHotStart;source5initialcycles',M.CATALYST)
 original_bound=cdna
 bound_reference=Construct([
  replace(part,note='T in the original; DNA extension copies the nucleotide without copying biotin')
  if part.name=='internal biotin-dT' else part
  for part in cdna.state.strands['cDNA'].segs
 ],name='Representative bead-bound switched first strand')
 open_hold=inp('rna_pcr_open_hold','Source 95 °C initial denaturation within the five-cycle PCR')
 opening=g.product('rna_denatured_reference','Representative denatured bead-bound PCR template',
                   M.MOLECULAR,state=Drawing(tuple(cdna.state.rows())),chemical_state=bound_reference)
 rna_components = (f, r, kapa)
 opening_components = carry_pcr_components('rna_opening', 'after initial denaturation', rna_components)
 g.react('rna_pcr_open','Denature bead-bound cDNA within the source PCR',K.THERMAL_TREATMENT,
         ((cdna,I.TEMPLATE),(open_hold,I.CONDITION),*pcr_ports(rna_components)),
         (opening,*opening_components))
 extension=PrimerExtension(bound_reference,p2_reference,len(PCR2),
     'Table 4 PCR Primer 2 pairs to the copied TSO on a representative bead-bound first strand. '
     'The nucleotide at the source biotin-dT is copied without the biotin group.')
 first_copy=extension.product('First RNA-library Primer 2 copy')
 seeded=g.product('rna_initial_copy','Representative free Primer 2 daughter',
                  M.MOLECULAR,state=ss('Primer 2 daughter',list(first_copy)),chemical_state=first_copy)
 bead_parent=g.product('rna_carried_bead_parent','Original bead-bound and co-carried molecules',
                       M.MOLECULAR,state=original_bound.state)
 first_copy_components = carry_pcr_components('rna_copy_one', 'after the first selected copy', opening_components)
 g.react('rna_pcr_first_extension','Extend Primer 2 on the switched strand within the source PCR',
         K.EXTENSION,((opening,I.TEMPLATE),*pcr_ports(opening_components)),
         (seeded,bead_parent,*first_copy_components),geometry=extension)
 opposite=PrimerExtension(first_copy,p1_reference,len(B_PREFIX),
     'Table 4 PCR Primer 1 pairs to the copied barcode-B arm on the free Primer 2 daughter.')
 opposite_copy=opposite.product('First copy initiated by PCR Primer 1')
 daughter_pair=Scene()
 daughter_pair.strand('primer 2 copy',list(first_copy),label='retained Primer 2 daughter')
 daughter_pair.strand('primer 1 copy',list(opposite_copy),label='new Primer 1 daughter')
 two_copies=g.product('rna_opposite_copy','Selected Primer 1 and Primer 2 daughters',
                       M.MOLECULAR,state=daughter_pair,chemical_state=opposite_copy)
 opposite_components = carry_pcr_components('rna_copy_two', 'after the opposite copy', first_copy_components)
 g.react('rna_pcr_opposite_extension','Extend Primer 1 on the free Primer 2 daughter',
         K.EXTENSION,((seeded,I.TEMPLATE),*pcr_ports(first_copy_components)),
         (two_copies,*opposite_components),geometry=opposite)
 first_mixture=rna_copies()
 first_mixture.strand('bead originals',[role('original biotinylated cDNA/RNA and possible co-carried classes; remain on beads')],
                      label='original bead-associated molecules during preamplification')
 first=g.product('rna_first_mixture','Preamplified mixture with original bead-bound cDNA and free daughters',
                 M.MOLECULAR,state=first_mixture)
 rna_preamp_components = carry_pcr_components('rna_preamp', 'after five PCR cycles', opposite_components)
 g.react('rna_first_pcr','Amplify the daughter strands while beads remain present',
         K.PCR,((two_copies,I.TEMPLATE),(bead_parent,I.TEMPLATE),*pcr_ports(opposite_components)),
         (first,*rna_preamp_components),geometry=StrandPCRGeometry(
  two_copies.state, (
   PCRStrandContact('primer 2 copy',opposite_components[0].id,p1_reference,opposite.anneal_nt),
   PCRStrandContact('primer 1 copy',opposite_components[1].id,p2_reference,extension.anneal_nt),
  ),
  'The carried primers pair locally to the opposite representative daughter strands. '
  'The separate bead-associated population and paired whole-founder occupancy remain open.',
  template_id=two_copies.id,
 ),source=SOURCE)
 cdna=first
 bead_rule=inp('bead_removal_selection','Source removebeads after5PCRcycles',M.SELECTION)
 free=g.product('free_cdna','free daughterDNA inPCRsolution',M.MOLECULAR,state=rna_copies());beads=g.product('removed_beads','removed originalbiotinDNA/matrix and possibleco-carriedclasses',M.MOLECULAR,state=original_bound.state)
 solution_components = carry_pcr_components('rna_bead_free', 'in the recovered PCR solution', rna_preamp_components)
 g.react('remove_beads','Physically remove original cDNA beads',K.SELECTION,
         ((cdna,I.TEMPLATE),(bead_rule,I.SELECTION),*pcr_ports(rna_preamp_components)),
         (free,beads,*solution_components))
 unresolved(beads,'Source removes beads; subsequentstorage/disposal unassigned. Originalbiotin/RNA classes are not chemically erased by PCR.')
 dye=inp('rna_qpcr_dye','SYBR Green added to the bead-free PCR solution')
 monitored=g.product('rna_add_dye_out','Retained PCR solution with SYBR Green',M.MOLECULAR,
                     state=free.state,chemical_state=free.chemical_state)
 monitored_components = carry_pcr_components('rna_monitored', 'after SYBR Green addition', solution_components)
 g.react('rna_add_dye','Add SYBR Green to the retained PCR solution',K.GENERIC,
         ((free,I.TEMPLATE),(dye,I.CONDITION),*pcr_ports(solution_components)),
         (monitored,*monitored_components),changes_molecule=False)
 rna_continuation=StrandPCRGeometry(monitored.state, (
  PCRStrandContact('bottom',monitored_components[0].id,p1_reference,opposite.anneal_nt),
  PCRStrandContact('top',monitored_components[1].id,p2_reference,extension.anneal_nt),
 ), 'The carried primers pair to the retained bead-free daughter strands in the same PCR. '
    'Companion material remains separate and the full native template population is unresolved.')
 cdna=amp('rna_more_pcr','INFERRED — continue the existing PCR to the onset of the qPCR plateau',
          monitored,monitored.state,*monitored_components,geometry=rna_continuation)
 cdna=recover('rna_preamp_cleanup','0.8×AMPureXP;elute20µl',cdna)
 mass=inp('rna_1ng_rule','1ng selected cDNA input intoXT')
 aliquot=g.product('rna_1ng','cDNA aliquot for Nextera XT',M.MOLECULAR,state=cdna.state)
 excess=g.product('rna_preamp_rest','Remaining preamplified cDNA',M.MOLECULAR,state=cdna.state)
 g.react('sample_rna','Select a cDNA aliquot for Nextera XT',K.SAMPLING,
         ((cdna,I.TEMPLATE),(mass,I.CONDITION)),(aliquot,excess),changes_molecule=False)
 unresolved(excess,'Unsampled source preamplification remainder. No physical discard is prescribed.')
 xt=inp('xt','Inferred S5 and S7 transfers from the Nextera ATM adapter family',
        M.ADAPTER,rna_xt_adapters(),inferred=True)
 xtpol=inp('xt_tn5','Nextera XT ATM and Tagment DNA buffer, 55 °C for 5 min',M.CATALYST)
 tagged=op('rna_tagment','Transfer Nextera adapters onto amplified cDNA',K.TAGMENTATION,aliquot,
           rna_tagged(aliquot.state),((xt,I.STRUCTURAL),(xtpol,I.CATALYST)))
 nt=inp('nt','Nextera XT NT buffer, 5 min at room temperature')
 tagged=op('rna_stop','Neutralize Nextera XT',K.QUENCHING,tagged,tagged.state,((nt,I.CONDITION),))
 fp=inp('rna_index_p5','N501 P5 primer example from the later author protocol',
        M.OLIGO,RNA_XT_P5,inferred=True)
 rp=inp('rna_index_p7','Inferred Nextera N7xx-compatible indexed P7 primer',
        M.OLIGO,RNA_XT_P7,inferred=True)
 npm=inp('npm','RNA indexing PCR mix and the published 12-cycle program',M.CATALYST)
 completed_reference=completed_xt_reference(tagged.state)
 completed=g.product('rna_xt_completed','Inferred copy-completed Nextera primer sites',
                     M.MOLECULAR,state=xt_duplex(completed_reference,'Inferred copied Nextera arms'),
                     chemical_state=completed_reference,inferred=True)
 copied_primers=carry_pcr_components('rna_xt','within the assembled RNA indexing PCR',(fp,rp,npm))
 g.react('rna_xt_complete','Copy the transferred arms within the RNA indexing reaction',
         K.EXTENSION,((tagged,I.TEMPLATE),*pcr_ports((fp,rp,npm))),
         (completed,*copied_primers),source=RNA_XT_SOURCE,
         reason='Completion represents a productive PCR pathway; the source starts PCR at 95 °C '
                'and does not specify which cycle completes individual strands.')
 fp,rp,npm=copied_primers
 geometry=PCRGeometry.exact(
     completed_reference,
     PCRPrimer(RNA_XT_P5.name,RNA_XT_P5.top(),len(nx.ADAPTOR_S5),inferred=True),
     PCRPrimer(RNA_XT_P7.name,RNA_XT_P7.top(),len(nx.S7),inferred=True),
     statement='Both compatible primer 3′ contacts follow from the copied Nextera arms. '
               'N501 is an example supported by the later author method; the 2023 index '
               'members and actual completed native intervals remain unassigned.',
     amplicon_id='rna_index_pcr_out')
 daughter=pcr_product(geometry,RNA_XT_P5,RNA_XT_P7,name='RNA indexing copy',
                      whole_placeholders=True)
 rna_reference=Construct([
     replace(part,name=part.name.rsplit(': ',1)[-1].rstrip("'"))
     for part in daughter
 ],name='Inferred RNA-derived P5/P7 library')
 indexed=g.product('rna_index_pcr_out','Inferred P5/P7 RNA-derived library',
                   M.MOLECULAR,state=xt_duplex(rna_reference,'Indexed RNA-derived duplex'),
                   chemical_state=rna_reference,inferred=True)
 g.react('rna_index_pcr','Add the P5 and indexed P7 arms to copied Nextera sites',
         K.PCR,((completed,I.TEMPLATE),*pcr_ports(copied_primers)),(indexed,),
         geometry=geometry,source=RNA_XT_SOURCE)
 tagged=recover('rna_final_cleanup','0.7× AMPure XP',indexed,
                action='Recover the indexed RNA-derived library',
                product_name='RNA-derived library')
 lib=g.product('rna_library','Recovered RNA-derived library',M.LIBRARY,state=tagged.state,
               chemical_state=rna_reference,inferred=True)
 _measure_and_present_library(g, 'rna', tagged, lib, 'retain_rna')
 g.sequence(lib,SequencingPlan(
     library=rna_reference,primers=NEXTERA_READ_PRIMERS,
     acquired_roles=('Read 1','Read 2'),read_lengths={'Read 1':150,'Read 2':150},
     read_uses={'Read 1':'include','Read 2':'extract'},
     unassigned_roles=('Index 1 (i7)','Index 2 (i5)'),
     limitation='In this representative orientation, Read 1 enters transcript-derived DNA. '
                'Read 2 enters from the B side and reaches spatial B, spatial A and the RNA UMI. '
                'The sample-specific 2023 indexing oligos and acquired index-read cycle counts '
                'remain open. The N501 example was named in the later 2025 procedure.'))
 reviewed=list(REVIEWED_SHARED)
 reviewed+=list(REVIEWED_CUT if CUTTAG else REVIEWED_ATAC)
 reviewed.extend((dna_preamp_program.id, switch_conditions.id))
 g.declare_reviewed_scope(reviewed,SOURCE)
 return g.require_publishable()

# Explicit source inventory, not generated from graph nodes. Each named recovery
# contributes its known selection reagent and physical operation.
RECOVERY_SHARED=('fix_wash','tag_wash','rt_wash','lig_a_wash','lig_b_wash','lysate_cleanup','dna_cleanup','dna_final_cleanup','bound_wash','switch_wash','rna_preamp_cleanup','rna_final_cleanup')
REVIEWED_SHARED=('tissue','fixative','fix','perm','permeabilize','transposome','tn5','activation','tagment','edta','stop_tn5','rt_primer','rt_enzyme','rt','ligase','barcode_a','lig_a','barcode_b','lig_b','proteinase','reverse_crosslink','streptavidin','separate','dna_p5','dna_p7','dna_pol','dna_initial','dna_initial_extension','dna_pcr','dna_library','retain_dna','tso','switch','rna_f','rna_r','kapa','rna_pcr_open_hold','rna_pcr_open','rna_pcr_first_extension','rna_pcr_opposite_extension','rna_first_pcr','bead_removal_selection','remove_beads','rna_qpcr_dye','rna_add_dye','rna_more_pcr','rna_1ng_rule','sample_rna','xt','xt_tn5','rna_tagment','nt','rna_stop','rna_xt_complete','rna_index_p5','rna_index_p7','npm','rna_index_pcr','rna_library','retain_rna')+tuple(x for key in RECOVERY_SHARED for x in (key+'_selection',key))
REVIEWED_CUT=('primary_antibody','bind_primary','secondary','bind_secondary','antibody_wash_selection','antibody_wash','tether_tn5','tn5_wash_selection','tn5_wash','cut_hold','dna_prehold')
REVIEWED_ATAC=('qpcr_rule','qpcr_sample','qpcr_p5','qpcr_p7','qpcr_mix','dna_qpcr_dye','qpcr','read_dna_qpcr','additional_cycles','dna_additional')
