"""Source-owned native 2023 spatial epigenome/transcriptome graph.

All molecular choices below belong to this declared assay. The 2023 paper explicitly
assigns RT/ligations/cDNA processing to both assays; no later protocol is substituted.
"""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,feature,revcomp,oligo,complement_segments
from protocol_model import Drawing,role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from multimodal_spatial import HybridizationLigationRound
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import illumina as il
import nextera as nx
import seqprimers as sp

CUTTAG = True
TITLE = 'spatial-CUT&amp;Tag–RNA-seq'
NOTES = '01_spatial_cuttag_rna_seq.html'
SOURCE = 'Zhang et al., <a href="https://doi.org/10.1038/s41586-023-05795-1">Nature2023, published Methods244–292 and SupplementaryTables4–6</a>.'
SUMMARY = 'Independent tissue DNA and RNA-derived cDNA receive the same two channel coordinates; streptavidin separates biotinylated originals before distinct native library preparations. In both PE150 libraries, Read 2 carries spatial coordinates. Read 1 supplies genomic sequence for CUT&amp;Tag or transcript sequence for RNA. The RNA barcode read also carries the UMI. Native index acquisition is unassigned.'
CAVEAT = ('The graph follows the 2023 preparation. The CUT&Tag DNA readout uses the published N501/N701 primer orders on a representative product. The RNA readout uses the standard Nextera XT arms on a selected barcode-bearing product. Both read-primer placements are inferred. The B/A-ended fragment is representative. Native end occupancy, exact RNA indexing primer orders and acquired index roles remain open. Original RT-primer cDNA retains its biotin; PCR daughters do not inherit that modification.')
XT_ADAPTER_SOURCE = ('https://support-docs.illumina.com/SHARE/AdapterSequences/Content/'
                     'Nextera_Illumina-Sequences.htm')
FINAL_LIBRARY = None
SEQ_PRIMERS = ()
SEQUENCING_ENDING = 'Source native acquisition: NovaSeq6000 paired-end150 for both libraries. DNARead1 maps genomic DNA; RNARead1 maps transcript-derived DNA; Read2 supplies spatial identifiers and RNAUMI where present. Native index-read acquisition is unassigned; the DNA compatible-primer panel is a conditional reference.'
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
NEXTERA_READ_PRIMERS=(sp.NEXTERA['R1'],sp.NEXTERA['R2'])
FINAL_CAPTIONS={'dna_library':'INFERRED — N501/N701 representative DNA product and compatible standardNextera readout. The source prints these ordered oligos; actual sample assignment, native first-cycle completion and loaded sequencing primers remain unverified. Genomic length is unassigned.'}
RNA_XT_CAPTION = ('INFERRED — compatible Nextera XT read sites on one RNA-derived library. '
                  'The insert boundaries, actual PCR index members and installed sequencing primers remain open.')

def dna_copies():
 sc=Scene.duplex(list(DNA_REFERENCE),label='INFERRED representative DNA PCR daughter',unpaired=tuple(s.name+"'" for s in DNA_REFERENCE if s.is_role_token()))
 return sc

def rna_copy_template():
 parts=barcode_parts(2)+rt_parts(copied=True)+[
  role('transcript cDNA copy'),
  Segment('normal DNA TSO-derived end',revcomp(TSO_DNA),inferred=True),
 ]
 return Construct(parts,name='Representative free paired cDNA daughter')

def rna_copies(template=None):
 reference=rna_copy_template() if template is None else template
 sc=Scene.duplex(list(reference),label='RNA-derived PCR daughters; original biotin not copied',
                 unpaired=("transcript cDNA copy'",))
 sc.strand('possible free classes',[role('possible freeRNA/fragments/primers/non-targetDNA; component-specific partition unassigned')],label='independent possible freeco-carriedclasses')
 sc.note('top','These are copies initiated by PCR Primer1/2; neither primer introduces RT-primer biotin or TSO RNA/LNA modifications.')
 return sc

def rna_xt_barcode_side(source_copies):
 return [
  Segment('Nextera XT S7',nx.S7,inferred=True),
  Segment('Nextera XT mosaic end',nx.ME,inferred=True),
  role('XT junction and retained cDNA before barcode B'),
  *source_copies.slice('B barcode','RNA UMI').segments,
 ]

def rna_xt_reference(source_copies):
 # Follow the barcode-carrying original orientation. Read 2 enters from
 # the S7/ME side in this reference; read processing identifies its payload.
 return Construct([
  Segment('P7',il.P7,inferred=True),
  Segment('XT i7 (representative N701)',XT_I7,inferred=True,feature=XT_I7_FEATURE),
  *rna_xt_barcode_side(source_copies),
  role('transcript-derived DNA and distal cut unassigned'),
  Segment('Nextera XT mosaic end rc',nx.ME_RC,inferred=True),
  Segment('Nextera XT S5 rc',nx.S5_RC,inferred=True),
  Segment('XT i5 rc (representative N501)',revcomp(XT_I5),inferred=True,feature=XT_I5_FEATURE),
  Segment('P5 rc',revcomp(il.P5),inferred=True),
 ],name='INFERRED representative Nextera XT RNA library')

def rna_xt_index_primer(name, flow_cell_arm, index, feat, annealing_arm):
 return Construct([
  Segment('Flow-cell arm',flow_cell_arm,inferred=True),
  Segment('XT index ('+name+')',index,inferred=True,feature=feat),
  Segment('Template-binding arm',annealing_arm,inferred=True),
 ],name=name)

# Nextera XT Index Kit members N501/N701 drawn as INFERRED representatives; the
# study names Nextera XT indexing but not the members used.
XT_I5='TAGATCGC'
XT_I7='TCGCCTTA'
XT_I5_FEATURE=feature('rna_xt_i5','sample_index','fixed',note='representative Nextera XT N501')
XT_I7_FEATURE=feature('rna_xt_i7','sample_index','fixed',note='representative Nextera XT N701')
RNA_XT_P5 = rna_xt_index_primer('N501 reference',il.P5,XT_I5,XT_I5_FEATURE,nx.S5)
RNA_XT_P7 = rna_xt_index_primer('N701 reference',il.P7,XT_I7,XT_I7_FEATURE,nx.S7)

def xt_transposome_scene():
 # Standard Nextera adapters in the Nextera XT Amplicon Tagment Mix (INFERRED).
 sc=Scene()
 for key,outer in (('S5',nx.S5),('S7',nx.S7)):
  sc.strand('XT '+key,[Segment('XT '+key+' outer arm',outer,inferred=True),
                       Segment('XT '+key+' mosaic end',nx.ME,inferred=True)],
            label='Nextera '+key+'–ME transferred strand')
  sc.anneal('XT '+key+' rev',[Segment('XT '+key+' ME complement',nx.ME_RC,inferred=True)],
            to='XT '+key,pair=('XT '+key+' ME complement','XT '+key+' mosaic end'),
            label='ME complement',mod5='p')
 return sc

def rna_tagged(source_copies, reference=None):
 if reference is None:
  sc=ss('INFERRED — barcode-side Nextera XT tag',[
   *rna_xt_barcode_side(source_copies),
   role('retained cDNA and opposite native tagmentation end unassigned'),
  ])
 else:
  sc=Scene.duplex(list(reference),label=reference.name,
                  unpaired=tuple(part.name+"'" for part in reference if part.is_role_token()))
 sc.strand('other fragments',[role('other RNA-derived fragments and co-carried products')],
           label='independent molecular populations with unassigned recovery')
 return sc

def oligos():
 for name,seq,mods in [('Tn5ME-A',TN5_A,''),('Tn5ME-B',TN5_B,'/5Phos/'),('Tn5MErev',TN5_REV,'/5Phos/'),('A1',A_PREFIX+A1+A_SUFFIX,'/5Phos/'),('B1',B_PREFIX+B1+B_SUFFIX,''),('linker1',LINKER1,''),('linker2',LINKER2,''),('PCR Primer1',B_PREFIX,''),('PCR Primer2',PCR2,''),('N501 reference',N501,''),('N701 reference',N701,'')]:yield f'{name}:5′-{mods}{seq}-3′'
 for primer in (RNA_XT_P5,RNA_XT_P7):
  yield oligo('INFERRED RNA Nextera XT '+primer.name,primer.segments)
 yield 'RT primer:5′-/5Phos/'+RT_HANDLE+RT_UMI+'/iBiodT/'+RT_POLYT+'-3′'
 yield 'Template switch primer:5′-'+TSO_WRITTEN+'-3′;terminal rG/rG/LNA-G'


def _measure_and_present_library(g, key, stock, library, allocation_step):
    source = "Published spatial CUT&Tag–RNA library Methods, PMC10076218 JATS line 292"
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
 def recover(key,label,x):
  beads=inp(key+'_selection',label,M.SELECTION);kept=g.product(key+'_out','retained '+x.label,M.MOLECULAR,state=x.state)
  waste=g.product(key+'_removed','physically removed supernatant/washes',M.WASTE)
  g.react(key,label,K.CLEANUP,((x,I.TEMPLATE),(beads,I.SELECTION)),(kept,waste),changes_molecule=False);g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.');return kept
 def pcr_ports(components):
  return tuple(zip(components, (I.STRUCTURAL, I.STRUCTURAL, I.CATALYST, I.CONDITION)))
 def carry_pcr_components(stage, location, components):
  carried = tuple(
      g.product(f'{stage}_{role}', f'{label} {location}', component.kind,
                state=component.state, chemical_state=component.chemical_state,
                inferred=component.inferred, source=SOURCE)
      for role, label, component in zip(
          ('forward', 'reverse', 'mix', 'water'),
          ('Forward primer', 'Reverse primer', 'PCR mix', 'Added water'), components)
  )
  return carried
 def amp(key,label,x,state,fwd,rev,pol,conditions=(),geometry=None,carried=()):
  out=g.product(key+'_out',label,M.MOLECULAR,state=state,inferred=True)
  rest=g.product(key+'_originals','original templates/nonselected molecular classes',M.MOLECULAR,state=x.state)
  g.react(key,label,K.PCR,((x,I.TEMPLATE),(fwd,I.STRUCTURAL),(rev,I.STRUCTURAL),(pol,I.CATALYST),*tuple((c,I.CONDITION) for c in conditions)),(out,rest,*carried),geometry=geometry or PCRGeometry.unavailable(x.state,reason='Actual incoming native ss/gapped source material shown; complete first-cycle/native end geometry unassigned. A conditional completed-product reference is a separate output.'))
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
  binding=inp('tn5_binding','1 h at room temperature in the 300 mM NaCl wash buffer')
  x=op('tether_tn5','Bind the pA-Tn5 adapter complex',K.BINDING,x,x.state,
       ((adapters,I.STRUCTURAL),(enzyme,I.CATALYST),(binding,I.CONDITION)))
  x=recover('tn5_wash','Source300-wash beforeMg activation',x)
 activation=inp('activation','10mMMgCl2;37°C1h' if CUTTAG else 'source transposition mixture;37°C30min')
 tagged=g.product('tagged','tagmented DNA and independent RNA',M.MOLECULAR,state=native_state(tagged=True))
 other=g.product('tag_other','other transposition/unconverted DNA classes',M.MOLECULAR,state=x.state)
 g.react('tagment','Tagment antibody-targeted chromatin',K.TAGMENTATION,((x,I.TEMPLATE),(adapters,I.STRUCTURAL),(enzyme,I.CATALYST),(activation,I.CONDITION)),(tagged,other));unresolved(other,'Off-products/unconverted DNA are not chemically discarded; later recovery unassigned.')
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
 dna=g.product('dna_supernatant','DNA-enriched supernatant; possible carriedRNA/classes unassigned',M.MOLECULAR,state=native_state(2,tagged=True,rt=False))
 cdna=g.product('rna_bound','biotinylated original cDNA-enriched bead fraction',M.MOLECULAR,state=native_state(2,tagged=False,rt=True,rna_only=True))
 g.react('separate','Separate biotinylated cDNA on beads from DNA in the supernatant',K.AFFINITY_CAPTURE,((x,I.TEMPLATE),(strept,I.SELECTION)),(dna,cdna))
 dna=recover('dna_cleanup','DNA supernatantZymoDCC-5;elute20µl',dna)
 p5=inp('dna_p5','N501 P5 primer',M.OLIGO,Construct([Segment('N501',N501)],name='N501'),inferred=True)
 p7=inp('dna_p7','N701 example i7 primer',M.OLIGO,Construct([Segment('N701',N701)],name='N701'),inferred=True)
 pol=inp('dna_pol','NEBNextMasterMix;source assay-specific PCR programme',M.CATALYST)
 dna_components = (p5, p7, pol)

 hold=inp('cut_hold','58 °C initial hold within the assembled DNA PCR')
 preheld=g.product('dna_prehold_out','Tagged DNA after the initial hold',M.MOLECULAR,state=dna.state)
 preheld_components=carry_pcr_components('dna_prehold', 'after the 58 °C hold', dna_components)
 g.react('dna_prehold','Hold the assembled DNA PCR at 58 °C',K.THERMAL_TREATMENT,
         ((dna,I.TEMPLATE),(hold,I.CONDITION),*pcr_ports(dna_components)),
         (preheld,*preheld_components),changes_molecule=False)
 dna, dna_components = preheld, preheld_components

 initial=inp('dna_initial','72 °C, 5 min before cycling')
 extended=g.product('dna_initial_extension_out','Tagged DNA after the opening extension',
                    M.MOLECULAR,state=dna.state)
 extended_components=carry_pcr_components('dna_after_extension', 'after initial extension', dna_components)
 g.react('dna_initial_extension','Initial extension within the assembled DNA PCR',K.EXTENSION,
         ((dna,I.TEMPLATE),(initial,I.CONDITION),*pcr_ports(dna_components)),
         (extended,*extended_components),
         reason='The source defines the opening extension; exact native gap completion remains open.')

 cycling_components=carry_pcr_components('dna_cycling','in the ongoing PCR',extended_components)
 founders=amp('dna_founders','INFERRED — make N501/N701 PCR daughters',
              extended,dna_copies(),*extended_components,carried=cycling_components)
 cycling=StrandPCRGeometry(founders.state,(
     PCRStrandContact('bottom',cycling_components[0].id,p5.state,len(N501)),
     PCRStrandContact('top',cycling_components[1].id,p7.state,len(N701)),
 ),'Supplementary Table 4 prints N501 and the N701–N707 family. '
   'N701 represents the i7 choice. These contacts are on inferred completed daughters '
   'during the same reported 12-cycle PCR. The first-cycle native gaps remain open.')
 dna=amp('dna_pcr','Amplify the CUT&Tag library with N501 and N701',
         founders,founders.state,*cycling_components,geometry=cycling)
 dna=recover('dna_final_cleanup','1.3×AMPureXP' if CUTTAG else '1×AMPureXP',dna)
 library=g.product('dna_library','INFERRED representative nativeDNA library',M.LIBRARY,state=dna.state,inferred=True)
 _measure_and_present_library(g, 'dna', dna, library, 'allocate_dna_qc')
 g.sequence(library,SequencingPlan(library=DNA_REFERENCE,primers=NEXTERA_READ_PRIMERS,acquired_roles=('Read 1','Read 2'),unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),read_lengths={'Read 1':150,'Read 2':150},read_uses={'Read 1': 'include', 'Read 2': 'extract_then_include'},
                      limitation='Illumina NovaSeq 6000 PE150. The paper describes joint CUT&Tag and ATAC reformatting. '
                                 'The released ATAC code splits acquired Read 2 into a genomic suffix and a spatial barcode read. INFERRED N501/N701 compatible-standard-primer reference. Native study primer/index member, loaded sequencing-primer identities and first-cycle gap completion remain unverified; sourcePE150known, native indexacquisition unassigned.'))
 cdna=recover('bound_wash','TwoB&W/Tween washes thenTris/Tween',cdna)
 tso=inp('tso','physical sourceTSO withterminalrGrG+G',M.OLIGO,ss('modifiedTSO',[Segment('TSO',TSO_DNA,note='terminalRNA/RNA/LNA-G; modificationsnotcopied')]))
 cdna=op('switch','Template-switch the bead-bound cDNA (30 min at room temperature, then 90 min at 42 °C)',K.TEMPLATE_SWITCHING,cdna,native_state(2,tagged=False,rt=True,switched=True,rna_only=True),((tso,I.STRUCTURAL),(rt,I.CATALYST)))
 cdna=recover('switch_wash','Tris/Tween thenwater bead washes',cdna)
 p1_reference=Construct([Segment('PCR Primer 1',B_PREFIX)],name='Table 4 PCR Primer 1')
 f=inp('rna_f','source PCR Primer 1',M.OLIGO,p1_reference)
 p2_reference=Construct([Segment('PCR Primer 2',PCR2)],name='Table 4 PCR Primer 2')
 r=inp('rna_r','source PCR Primer 2',M.OLIGO,p2_reference)
 kapa=inp('kapa','KAPA HiFi HotStart Master Mix; source five-cycle program',M.CATALYST)
 original_bound=cdna
 bound_reference=Construct([
  replace(part,note='The template retains biotin; the new DNA copies only the base')
  if part.name=='internal biotin-dT' else part
  for part in cdna.state.strands['cDNA'].segs
 ],name='Representative bead-bound switched first strand')
 open_hold=inp('rna_pcr_open_hold','Source 95 °C initial hold within the five-cycle PCR')
 opening=g.product('rna_denatured_reference','Representative denatured bead-bound PCR template',
                   M.MOLECULAR,state=Drawing(tuple(cdna.state.rows())),chemical_state=bound_reference)
 rna_water=inp('rna_pcr_water','92.4 µL RNase-free water added to the on-bead PCR')
 g.declare_reviewed_scope((rna_water.id,), 'Published Methods, cDNA library construction')
 rna_components = (f, r, kapa, rna_water)
 opening_components = carry_pcr_components('rna_opening', 'after initial denaturation', rna_components)
 g.react('rna_pcr_open','Denature bead-bound cDNA within the source PCR',K.THERMAL_TREATMENT,
         ((cdna,I.TEMPLATE),(open_hold,I.CONDITION),*pcr_ports(rna_components)),
         (opening,*opening_components))
 extension=PrimerExtension(bound_reference,p2_reference,len(PCR2),
     'Table 4 PCR Primer 2 pairs to the copied TSO on a representative bead-bound first strand. '
     'The primer extends across the transcript and barcode arms; the copied DNA carries no biotin.')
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
 daughter_pair.strand('primer 1 copy',list(opposite_copy),label='INFERRED — newly copied Primer 1 strand')
 daughter_pair.anneal('primer 2 copy',list(first_copy),to='primer 1 copy',
     pair=(first_copy.segments[-1].name,opposite_copy.segments[0].name),
     unpaired=tuple(part.name for part in first_copy if part.is_role_token()),
     label='INFERRED — retained Primer 2 strand paired across the copied interval')
 two_copies=g.product('rna_opposite_copy','Selected Primer 1 and Primer 2 daughters',
                       M.MOLECULAR,state=daughter_pair,chemical_state=opposite_copy)
 opposite_components = carry_pcr_components('rna_copy_two', 'after the opposite copy', first_copy_components)
 g.react('rna_pcr_opposite_extension','Extend Primer 1 on the free Primer 2 daughter',
         K.EXTENSION,((seeded,I.TEMPLATE),*pcr_ports(first_copy_components)),
         (two_copies,*opposite_components),geometry=opposite)
 g.declare_reviewed_scope(('rna_pcr_opposite_extension',),
                          'Published Supplementary Information Table 4 and on-bead PCR')
 free_template=rna_copy_template()
 first_mixture=rna_copies(free_template)
 first_mixture.strand('bead originals',[role('original biotinylated cDNA/RNA and possible co-carried classes; remain on beads')],label='original bead-associated population retained through first5cycles')
 first=g.product('rna_first_mixture','first5cycle PCR mixture with original beads and free daughterDNA',M.MOLECULAR,state=first_mixture,chemical_state=free_template)
 rna_preamp_components = carry_pcr_components('rna_preamp', 'after five PCR cycles', opposite_components)
 first_pcr_geometry = PCRGeometry.exact(
     opposite_copy, PCRPrimer('Table 4 PCR Primer 1', B_PREFIX),
     PCRPrimer('Table 4 PCR Primer 2', PCR2),
     statement='Both printed primers face inward on the computed daughter duplex. '
               'Earlier bead-bound parent occupancy and other product classes remain open.')
 g.react('rna_first_pcr','Continue amplification within the source five-cycle on-bead PCR',K.PCR,
         ((two_copies,I.TEMPLATE),(bead_parent,I.TEMPLATE),*pcr_ports(opposite_components)),(first,*rna_preamp_components),
         geometry=first_pcr_geometry)
 cdna=first
 bead_rule=inp('bead_removal_selection','Source removebeads after5PCRcycles',M.SELECTION)
 free=g.product('free_cdna','free daughterDNA inPCRsolution',M.MOLECULAR,
                state=rna_copies(free_template),chemical_state=free_template);beads=g.product('removed_beads','removed originalbiotinDNA/matrix and possibleco-carriedclasses',M.MOLECULAR,state=original_bound.state)
 solution_components = carry_pcr_components('rna_bead_free', 'in the recovered PCR solution', rna_preamp_components)
 g.react('remove_beads','Physically remove original cDNA beads',K.SELECTION,
         ((cdna,I.TEMPLATE),(bead_rule,I.SELECTION),*pcr_ports(rna_preamp_components)),
         (free,beads,*solution_components))
 unresolved(beads,'Source removes beads; subsequentstorage/disposal unassigned. Originalbiotin/RNA classes are not chemically erased by PCR.')
 dye=inp('rna_qpcr_dye','SYBR Green added to the retained PCR solution')
 monitored=g.product('rna_add_dye_out','Retained PCR solution with SYBR Green',M.MOLECULAR,
                     state=free.state,chemical_state=free.chemical_state)
 monitored_components = carry_pcr_components('rna_monitored', 'after SYBR Green addition', solution_components)
 g.react('rna_add_dye','Add SYBR Green to the retained PCR solution',K.GENERIC,
         ((free,I.TEMPLATE),(dye,I.CONDITION),*pcr_ports(solution_components)),
         (monitored,*monitored_components),changes_molecule=False)
 free_geometry=PCRGeometry.exact(
  free_template,PCRPrimer('Table 4 PCR Primer 1',B_PREFIX,anneal_nt=len(B_PREFIX)),
  PCRPrimer('Table 4 PCR Primer 2',PCR2,anneal_nt=len(PCR2)),
  statement='The source primers bind the B-barcode ligation arm and copied TSO site '
            'of a representative paired daughter after bead removal.')
 cdna=amp('rna_more_pcr','Continue the existing PCR to the onset of the qPCR plateau',
          monitored,rna_copies(free_template),*monitored_components[:3],
          conditions=monitored_components[3:], geometry=free_geometry)
 cdna=recover('rna_preamp_cleanup','0.8×AMPureXP;elute20µl',cdna)
 mass=inp('rna_1ng_rule','1ng selected cDNA input intoXT')
 aliquot=g.product('rna_1ng','1ng forXT',M.MOLECULAR,state=cdna.state);excess=g.product('rna_preamp_rest','remainingpreampnotallocated',M.MOLECULAR,state=cdna.state)
 g.react('sample_rna','Take1ng fornativeXTpreparation',K.SAMPLING,((cdna,I.TEMPLATE),(mass,I.CONDITION)),(aliquot,excess),changes_molecule=False);unresolved(excess,'Unsampledsourcepreamp remainder; no physical discard prescribed.')
 xt=inp('xt','INFERRED — Nextera XT ATM adapters: S5–ME and S7–ME with ME complement',M.ADAPTER,
         xt_transposome_scene(),inferred=True)
 xtpol=inp('xt_tn5','Tn5 transposase in Nextera XT Amplicon Tagment Mix',M.CATALYST)
 xtcond=inp('xt_condition','Tagment DNA buffer, 55 °C for 5 min')
 g.declare_reviewed_scope((xtcond.id,),SOURCE)
 tagged=op('rna_tagment','Tagment the amplified cDNA with Nextera XT',K.TAGMENTATION,aliquot,rna_tagged(free_template),((xt,I.STRUCTURAL),(xtpol,I.CATALYST),(xtcond,I.CONDITION)))
 nt=inp('nt','NTbuffer5minRT')
 tagged=op('rna_stop','Neutralize nativeXT',K.QUENCHING,tagged,tagged.state,((nt,I.CONDITION),))
 fp=inp('rna_index_p5','INFERRED Nextera XT N501 index primer (representative)',M.OLIGO,
        RNA_XT_P5,inferred=True)
 rp=inp('rna_index_p7','INFERRED Nextera XT N701 index primer (representative)',M.OLIGO,
        RNA_XT_P7,inferred=True)
 npm=inp('npm','sourcePCRmix;12cycle programme begins95°C30s; no extra72°Cprehold imposed',M.CATALYST)
 xt_reference=rna_xt_reference(free_template)
 tagged=amp('rna_index_pcr','Index the RNA library with Nextera XT primers',
            tagged,rna_tagged(free_template,xt_reference),fp,rp,npm)
 tagged=recover('rna_final_cleanup','0.7×AMPureXP',tagged)
 lib=g.product('rna_library','Nextera XT-indexed RNA-derived library',M.LIBRARY,state=tagged.state)
 _measure_and_present_library(g, 'rna', tagged, lib, 'allocate_rna_qc')
 g.sequence(lib,SequencingPlan(library=xt_reference,primers=NEXTERA_READ_PRIMERS,
                      acquired_roles=('Read 1','Read 2'),
                      unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
                      read_lengths={'Read 1':150,'Read 2':150},read_uses={'Read 1': 'include', 'Read 2': 'extract'},
                      limitation='NovaSeq 6000 PE150. RNA preprocessing aligns Read 1 and extracts A/B coordinates and the UMI from Read 2. The source names Nextera XT and an indexed P7 primer. Arm sequences come from standard Nextera XT parts (inferred); N501/N701 are drawn as representative index primers because the paper does not list the members used or report index-read cycles.'))
 reviewed=list(REVIEWED_SHARED)
 reviewed+=list(REVIEWED_CUT if CUTTAG else REVIEWED_ATAC)
 reviewed.append('dna_founders')
 g.declare_reviewed_scope(reviewed,SOURCE)
 return g.require_publishable()

# Explicit source inventory, not generated from graph nodes. Each named recovery
# contributes its known selection reagent and physical operation.
RECOVERY_SHARED=('fix_wash','tag_wash','rt_wash','lig_a_wash','lig_b_wash','lysate_cleanup','dna_cleanup','dna_final_cleanup','bound_wash','switch_wash','rna_preamp_cleanup','rna_final_cleanup')
REVIEWED_SHARED=('tissue','fixative','fix','perm','permeabilize','transposome','tn5','activation','tagment','edta','stop_tn5','rt_primer','rt_enzyme','rt','ligase','barcode_a','lig_a','barcode_b','lig_b','proteinase','reverse_crosslink','streptavidin','separate','dna_p5','dna_p7','dna_pol','dna_initial','dna_initial_extension','dna_pcr','dna_library','allocate_dna_qc','tso','switch','rna_f','rna_r','kapa','rna_pcr_open_hold','rna_pcr_open','rna_pcr_first_extension','rna_first_pcr','bead_removal_selection','remove_beads','rna_qpcr_dye','rna_add_dye','rna_more_pcr','rna_1ng_rule','sample_rna','xt','xt_tn5','rna_tagment','nt','rna_stop','rna_index_p5','rna_index_p7','npm','rna_index_pcr','rna_library','allocate_rna_qc')+tuple(x for key in RECOVERY_SHARED for x in (key+'_selection',key))
REVIEWED_CUT=('primary_antibody','bind_primary','secondary','bind_secondary','antibody_wash_selection','antibody_wash','tn5_binding','tether_tn5','tn5_wash_selection','tn5_wash','cut_hold','dna_prehold')
REVIEWED_ATAC=('qpcr_rule','qpcr_sample','qpcr_p5','qpcr','additional_cycles','dna_additional')
