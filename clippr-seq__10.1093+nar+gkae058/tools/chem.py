"""Source-qualified public preparation with partial molecular detail; no full source/absence audit."""
from copy import deepcopy
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from chemdraw import (Scene,Segment,MolecularState,
                     Workflow,workflow_panel,workflow_from_protocol_graph)
from protocol_model import role,closed_circle

def unresolved_strand(label):
 s=Scene();s.strand('unassembled',[role(label,inferred=True)],label=label);return s
class T:
 def __init__(self,g,x):self.g=g;self.x=x
 def inp(self,k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(self.g.input(k,label,kind,**kw),role)
 def op(self,k,label,ports=(),kind=S.MAGIC,chemical_state=None,state=None,**kw):
  y=self.g.product(k+'_product','Source preparation: '+label+'; whole occupied molecules/yield/sideproducts unassembled',K.MOLECULAR,chemical_state=chemical_state,state=state)
  if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; detailed molecular products/occupancy unassembled, not source-absence evidence.')
  if kind==S.GENERIC:kw['changes_molecule']=False
  self.g.react(k,label,kind,((self.x,R.TEMPLATE),)+tuple(ports),(y,),**kw);self.x=y;return y
 def clean(self,k,label,ports=()):
  y=self.g.product(k+'_kept','Actual retained source workup fraction',K.MOLECULAR,state=self.x.state);w=self.g.product(k+'_excluded','Actual excluded source fraction; purity not asserted',K.WASTE)
  self.g.react(k,label,S.CLEANUP,((self.x,R.TEMPLATE),)+tuple(ports)+(self.inp(k+'_condition',label),),(y,w));self.g.discard(w,'Actual excluded workup fraction; no invented molecular partition or complete purification');self.x=y;return y
 def aliquot(self,k,label,qc=False):
  y=self.g.product(k+'_selected','Actual allocation: '+label,K.QC if qc else K.MOLECULAR,state=self.x.state);r=self.g.product(k+'_remainder','Untransferred source stock; actual amount/later fate unassigned',K.MOLECULAR,state=self.x.state)
  self.g.react(k,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
  self.g.mark_terminal(Terminal(y.id if qc else r.id,Disposition.QC if qc else Disposition.UNRESOLVED,label if qc else 'Untransferred stock not silently consumed/discarded'))
  self.x=r if qc else y;return y
 def library(self,k,label,platform,reads):
  y=self.g.product(k+'_library',label+'; whole library ends and primer landing unassigned',K.LIBRARY,state=self.x.state)
  source = 'Published PMC11014417, library preparation Methods line 69'
  instrument = self.g.input(k + '_sequencer', platform, K.CONDITION, source=source)
  self.g.react(k + '_loading', 'Submit this retained library allocation for sequencing',
               S.GENERIC, ((self.x, R.TEMPLATE), (instrument, R.CONDITION)),
               (y,), changes_molecule=False, source=source)
  self.g.declare_reviewed_scope((instrument.id, k + '_loading'), source)
  self.g.sequence(y,SequencingPlan(acquired_roles=tuple(reads),read_lengths=reads,limitation=platform+'; source run lengths only; whole adapter/index/primerlanding geometry unassembled.'));return y

AUTHORITY='Published OUP/NAR2024 PDF Methods77–122/Resultsmethodologyp4/actualFig1p5; associatedSIrolemap p1 andTableS8rawXML validationroles. AMXMLidentityheaderonly excluded; conservative4identity exposure/capexception recorded. No vendor/predecessor recipe inheritance.'

def _finish(g,x,prefix,ng):
 b=T(g,x);b.aliquot(prefix+'_rna_input',str(ng)+'ng RNA selected for separate Collibri library')
 stock=g.input(prefix+'_kit_inventory', 'Collibri Stranded RNA kit reagent collection',
               K.MOLECULAR, source='Published Methods, Next generation sequencing experiment',
               chemical_state={'input_class':'reagent collection',
                               'scope':'Stock packaging and study-specific formulation unassigned.'})
 vendor = 'Thermo Fisher Collibri MAN0017583 Rev D.0, Technology overview and Figure 1, pp. 18–29'
 adapter = g.product(prefix + '_kit_adapters', 'Reference 2× helper Adaptor Mix',
                     K.ADAPTER, state=unresolved_strand(
                         "RNA/DNA helper oligos with one degenerate single-stranded end; ordered oligos unassigned"), inferred=True)
 ligase = g.product(prefix + '_kit_ligase', 'Reference 10× Ligation Enzyme Mix', K.CATALYST, inferred=True)
 rt = g.product(prefix + '_kit_rt', 'Reference SuperScript IV RT mix', K.CATALYST, inferred=True)
 ligation_buffer = g.product(prefix + '_kit_ligation_buffer', 'Reference 2× Ligation Buffer',
                             K.MOLECULAR, inferred=True)
 rt_buffer = g.product(prefix + '_kit_rt_buffer', 'Reference RT buffer',
                       K.CONDITION, inferred=True)
 index_mix = g.product(prefix + '_kit_index_mix', 'Reference Index Primer Mix', K.MOLECULAR, inferred=True)
 pcr_f = g.product(prefix + '_kit_pcr_f', 'Reference forward indexing primer', K.OLIGO,
                   state=unresolved_strand('Forward indexing contribution; ordered oligo unassigned'),
                   source=vendor, inferred=True)
 pcr_r = g.product(prefix + '_kit_pcr_r', 'Reference reverse indexing primer', K.OLIGO,
                   state=unresolved_strand('Reverse indexing contribution; ordered oligo unassigned'),
                   source=vendor, inferred=True)
 polymerase = g.product(prefix + '_kit_polymerase', 'Reference library amplification master mix',
                        K.CATALYST, inferred=True)
 rnase = g.product(prefix + '_kit_rnase', 'Reference RNase III', K.CATALYST, inferred=True)
 beads = [g.product(prefix + '_kit_' + fraction + '_beads', 'Reference cleanup bead allocation for ' + fraction,
                    K.SELECTION, inferred=True) for fraction in ('rna', 'cdna', 'pcr')]
 g.react(prefix+'_kit_components','Reference functional components of the named kit; actual formulations unassigned',
         S.GENERIC,((stock,R.TEMPLATE),),(adapter, ligase, ligation_buffer, rt, rt_buffer, index_mix, polymerase, rnase, *beads),
         changes_molecule=False)
 g.react(prefix + '_index_primer_components', 'Reference forward and reverse roles of the same Index Primer Mix',
         S.GENERIC, ((index_mix, R.TEMPLATE),), (pcr_f, pcr_r), changes_molecule=False, source=vendor)
 fragment_view = Scene()
 five_end = role('5′ terminal RNA nucleotide; base unassigned', inferred=True, length_bp=1)
 three_end = role('3′ terminal RNA nucleotide; base unassigned', inferred=True, length_bp=1)
 rna_region = role('Selected host RNA fragment interior; bases unassigned', inferred=True)
 fragment_view.strand('kit-reference RNA', (five_end, rna_region, three_end), mod5='P', mod3='OH',
                      label='INFERRED — guide-reference directional recipient ends')
 fragment_view.ligation_end('kit-reference RNA', five_end.name, kind='single-strand',
                            polarity='5-prime', owner='substrate', text='5′ phosphate')
 fragment_view.ligation_end('kit-reference RNA', three_end.name, kind='single-strand',
                            polarity='3-prime', owner='substrate', text='3′ hydroxyl')
 b.op(prefix + '_fragment', 'INFERRED — fragment RNA with RNase III',
      ((rnase, R.CATALYST),), kind=S.FRAGMENTATION, source=vendor,
      state=fragment_view)
 b.clean(prefix + '_fragment_cleanup', 'INFERRED — retain fragmented RNA after bead cleanup',
         ports=((beads[0], R.SELECTION),))
 hybrid = g.product(prefix + '_helper_hybrid', 'Reference RNA and hybridized helper-adapter preparation',
                    K.MOLECULAR, state=b.x.state, inferred=True)
 carried_adapters = g.product(prefix + '_carried_adapters', 'Helper adapters already present from hybridization',
                              K.ADAPTER, state=adapter.state, inferred=True)
 g.react(prefix + '_helper_hybridization', 'INFERRED — hybridize helper adapters to RNA fragments',
         S.HYBRIDIZATION, ((b.x, R.TEMPLATE), (adapter, R.STRUCTURAL)),
         (hybrid, carried_adapters), source=vendor)
 b.x = hybrid
 ligation_mix_source = 'Thermo Fisher Collibri MAN0017583 Rev D.0, ligation master mix steps 4–5'
 ligation_mix = g.product(prefix + '_ligation_master_mix', 'Prepared reference ligation master mix',
                          K.MOLECULAR, inferred=True)
 g.react(prefix + '_prepare_ligation_mix', 'INFERRED — prepare reference ligation master mix',
         S.GENERIC, ((ligation_buffer,R.TEMPLATE),(ligase,R.CATALYST)),(ligation_mix,),changes_molecule=False,
         source=ligation_mix_source)
 carried_ligase = g.product(prefix + '_ligation_master_mix_enzyme', 'Ligase in the prepared mixture',
                            K.CATALYST, inferred=True)
 carried_buffer = g.product(prefix + '_ligation_master_mix_buffer', 'Buffer in the prepared mixture',
                            K.CONDITION, inferred=True)
 g.react(prefix + '_ligation_mix_inventory', 'Identify the buffer and ligase carried in the reference mix',
         S.GENERIC, ((ligation_mix,R.TEMPLATE),),(carried_ligase,carried_buffer),changes_molecule=False,
         source=ligation_mix_source)
 g.declare_reviewed_scope((prefix + '_prepare_ligation_mix',prefix + '_ligation_mix_inventory'),
                          ligation_mix_source)
 ligated_rna = Scene()
 retained_rna = hybrid.state.strands['kit-reference RNA'].segs
 five_helper = role('5′ helper-adaptor region', inferred=True)
 three_helper = role('3′ helper-adaptor region', inferred=True)
 ligated_rna.strand('adapter-bearing RNA', (five_helper, *retained_rna, three_helper),
                    label='INFERRED — guide-reference dual-adapter RNA')
 ligated_rna.note('adapter-bearing RNA', 'Collibri Figure 1 places both directional helper adaptors '
                  'on one RNA fragment. The historical adapter sequences and seals remain unresolved.')
 ligated = g.product(prefix + '_helper_ligation_product', 'Reference adapter-ligated RNA mixture',
                     K.MOLECULAR, state=ligated_rna, inferred=True)
 carried_primer = g.product(prefix + '_rt_priming_component',
                            'RT priming component present in the retained mixture; identity unassigned',
                            K.OLIGO, inferred=True)
 g.react(prefix + '_helper_ligation', 'INFERRED — add ligation mix to the existing RNA–adaptor mixture',
         S.LIGATION, ((b.x, R.TEMPLATE), (carried_adapters, R.STRUCTURAL),
                      (carried_buffer, R.CONDITION), (carried_ligase, R.CATALYST)),
         (ligated, carried_primer), source=vendor,
         geometry=AdapterLigationGeometry.unavailable(
             'The guide adds buffer and enzyme mix in the same vessel after helper-adaptor hybridization. '
               'Figure 1 identifies an RNA 5′ phosphate and 3′ hydroxyl in the kit reference. '
             'The helper oligos have a degenerate single-stranded end. Study-specific contacts and sealed junctions remain open.',
             b.x.state, carried_adapters.state))
 b.x = ligated
 copied_interval = Segment('selected RNA-derived cDNA interval', 'X' * 24,
                           placeholder=True, inferred=True)
 cdna = Scene()
 cdna.strand('cDNA', [
     role('RT-primer region contacting the RNA 3′ helper adaptor', inferred=True),
     copied_interval,
     role('copy toward the RNA 5′ helper adaptor; extent unassigned', inferred=True),
 ], label='INFERRED first-strand cDNA class')
 b.op(prefix + '_rt', 'INFERRED — add RT mix to the retained adapter-ligated RNA mixture',
      ((carried_primer, R.STRUCTURAL), (rt, R.CATALYST), (rt_buffer, R.CONDITION)),
      kind=S.REVERSE_TRANSCRIPTION,
      reason='The guide adds the RT enzyme and buffer to the existing ligation mixture. '
             'The physically occupied priming oligo and register remain unresolved.',
      state=cdna, source=vendor)
 b.clean(prefix + '_cdna_cleanup', 'INFERRED — recover the first-strand preparation using beads',
         ports=((beads[1], R.SELECTION),))
 library_regions = [
     role('indexed library end; sequence and width unassigned', inferred=True),
     copied_interval,
     role('opposite library end; sequence and width unassigned', inferred=True),
 ]
 indexed = Scene.duplex(
     library_regions, label='INFERRED indexed cDNA with a representative copied interval',
     unpaired=tuple(part.name + "'" for part in library_regions if part.is_role_token()))
 indexed.note('top', 'The terminal regions are schematic. Their strand pairing and widths remain open.')
 pcr_mixture = deepcopy(indexed)
 original = b.x.state.strands['cDNA']
 pcr_mixture.strand('parent cDNA', original.segs,
                    label='Original first-strand cDNA, independent of the amplified duplex')
 b.op(prefix + '_library_finish', 'INFERRED — amplify and index the first-strand preparation',
      ((pcr_f, R.STRUCTURAL), (pcr_r, R.STRUCTURAL), (polymerase, R.CATALYST)),
      kind=S.PCR, state=pcr_mixture, source=vendor,
      geometry=PCRGeometry.unavailable(
          b.x.state, reason='The guide’s first-strand cleanup precedes PCR on this branch’s '
          'recovered cDNA. No complete index-primer contact can be assigned from the '
          'separate study validation-oligo table. The indexed amplicon is a product class, '
          'with the actual primer orders and study index unresolved.'))
 pcr_cleanup = prefix + '_pcr_cleanup'
 indexed.note('top', 'The selected amplified class is shown after cleanup. '
                     'Recovery of the original first strands remains unassigned.')
 cleanup_buffer = g.input(pcr_cleanup + '_condition', 'Reference bead wash and elution supply',
                          K.CONDITION, source=vendor)
 kept = g.product(pcr_cleanup + '_kept', 'Recovered amplified cDNA library',
                  K.MOLECULAR, state=indexed, inferred=True)
 waste = g.product(pcr_cleanup + '_excluded', 'Removed bead-cleanup fractions', K.WASTE)
 g.react(pcr_cleanup, 'INFERRED — recover the amplified cDNA after bead cleanup',
         S.CLEANUP, ((b.x, R.TEMPLATE), (beads[2], R.SELECTION), (cleanup_buffer, R.CONDITION)),
         (kept, waste), changes_molecule=False, source=vendor)
 g.discard(waste, 'The guide separates the removed fractions. Molecular recovery is unassigned.')
 b.x = kept
 g.declare_reviewed_scope(tuple(prefix + '_' + item for item in (
     'helper_hybridization', 'helper_ligation', 'rt', 'cdna_cleanup', 'cdna_cleanup_condition',
     'index_primer_components', 'library_finish', 'pcr_cleanup', 'pcr_cleanup_condition')), vendor)
 qc_source = 'Published PMC11014417, library preparation Methods line 69'
 aliquot = g.product(prefix + '_library_qc_selected', 'Separate library QC aliquot',
                     K.QC, state=b.x.state)
 retained = g.product(prefix + '_library_qc_remainder', 'Library stock retained for loading',
                      K.MOLECULAR, state=b.x.state)
 g.react(prefix + '_library_qc', 'Separate the cDNA library quality-check aliquot',
         S.SPLIT, ((b.x, R.TEMPLATE),), (aliquot, retained), source=qc_source)
 b.x = retained
 analyzer = g.input(prefix + '_library_analyzer', 'Agilent TapeStation 4200 with DNA ScreenTape',
                    K.CONDITION, source=qc_source)
 measured = g.product(prefix + '_library_qc_measured', 'Assessed library aliquot',
                      K.QC, state=aliquot.state)
 g.react(prefix + '_measure_library', 'Assess the cDNA library on the TapeStation',
         S.GENERIC, ((aliquot, R.TEMPLATE), (analyzer, R.CONDITION)), (measured,),
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical material.'))
 g.declare_reviewed_scope((analyzer.id, prefix + '_measure_library'), qc_source)
 b.aliquot(prefix+'_loading_allocation','Actual source loading allocation; amount unassigned')
 b.library(prefix,'Separate '+prefix+' library','Illumina NextSeq550',{'Read 1':150})

def protocol_graph():
 g=ProtocolGraph('CLiPPR-seq selected betaTC6 capture/RNaseR and paired CLiPP control',authority=AUTHORITY,representation='published_instance')
 cells=g.input('cells','Actual betaTC6 cells; source cell number/culture allocation unassigned',K.BIOLOGICAL,primary=True);b=T(g,cells)
 g.add_source_item(SourceItem('terminology','Abstract/Methodsheading says proximity ligation; actualFig1p5 and overview describe AMT365nm RNA-duplex crosslinking, polyA capture,254nm photoreversal.','No phosphodiester RNA-RNA partner join or physically joined partner-read inferred; source BLAST comparison and validation are computational/assay stages outside molecular production.'))
 g.add_source_item(SourceItem('wavelength','Methodsprints254nM; actualFigure1p5/Results says254nm UV.','Model adopts originalFigure1 wavelength interpretation, preserves literalMethods notation; no publication-error assertion or normalized source text.'))
 g.add_source_item(SourceItem('bounded_exception','3selected chemistry originals plus distinctAMXMLidentityheaderonly exposure =4 conservative identities.','AMchemistryexcluded; capoverrunrecorded, no more investigation. This partial source-positive model is not a cap-compliance or absence claim.'))
 amt=g.input('amt','Actual prepared AMT20ugml irradiation medium;1mgmlstock diluted inDMEM/2xPBS',K.MOLECULAR,chemical_state={'class':'PsoralenAMT duplex crosslinking reagent','RNA_relation':'Source365nm induced RNA-duplex crosslink class, not phosphodiesterligation; atommap/occupancy unassembled'})
 b.op('crosslink','37C30min AMT incubation then two7min365nm exposures onice5cm',((amt,R.STRUCTURAL),b.inp('uv_conditions','Actual365nm programme')),kind=S.CROSS_LINKING,chemical_state={'RNA':'AMT-crosslinked duplex-associated and unreacted RNA classes; not perfect capture of all direct interactions'})
 b.clean('rna_isolation','Selected conventional TRIzol isolation; source aqueous RNA precipitation, full workup recipe unassembled',ports=(b.inp('trizol_supplies','Actual TRIzol/precipitation molecular supplies, packaging/doses unassembled',K.MOLECULAR,R.STRUCTURAL),))
 b.op('dnase','Actual source DNase treatment on precipitation-isolated RNA',(b.inp('dnase_enzyme','Actual source DNase; dose/subtype unassigned',K.CATALYST,R.CATALYST),),kind=S.DIGESTION)
 b.aliquot('total_rna_qc','Actual RNA quality/quantity assay allocations; QubitRNAHS and spectrophotometry/TapeStation alternatives not normalized to fixed doses',True)
 b.aliquot('capture_rna_input','Actual10ug total RNA allocation for NEBNextpolyA magnetic isolation')
 module=g.input('polya_module','Actual NEBNextpolyA magnetic isolation aggregate supplies; stock packaging/doses unassembled',K.MOLECULAR)
 cap=g.product('polya_support','Magnetic capture support bearing oligo-dT25; occupancy unassigned',K.SELECTION,chemical_state={'capture_oligo':'Support-linked oligo-dT25 binds RNA poly(A); coupling chemistry unassigned'})
 ol=g.product('polya_oligo','Same support-associated oligo-dT molecular inventory; not a second added free oligo',K.OLIGO,chemical_state={'attachment':'Copresent on capture support','dT_length':POLYA_CAPTURE_LENGTH})
 work=g.product('polya_other','Other actual isolation module supplies, detailed internal workup unassembled',K.MOLECULAR)
 g.react('capture_inventory','Actual module component inventory, not independent fresh additions',S.GENERIC,((module,R.TEMPLATE),),(cap,ol,work),changes_molecule=False)
 selected=g.product('captured_rna','Actual source polyA/crosslinked-associated RNA capture preparation',K.MOLECULAR,state=polya_capture_scene(),inferred=True);unbound=g.product('capture_unbound','Actual unbound capture fraction',K.WASTE)
 g.react('polya_capture','Source10ugRNA oligo-dT magnetic isolation; exact whole duplex/end geometry unassembled',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(cap,R.SELECTION),(ol,R.STRUCTURAL),(work,R.STRUCTURAL)),(selected,unbound));g.discard(unbound,'Actual nonselected fraction, no perfect polyA or partner-specificity claim');b.x=selected
 elu=g.product('polya_eluate','Recovered mRNA and associated RNA; sequencing-route elution volume open',K.MOLECULAR)
 res=g.product('polya_residual','Capture support and residual material after RNA recovery',K.MOLECULAR)
 elution=g.input('polya_elution_conditions','Heat-elution and magnetic separation reference from E7490',
                 K.CONDITION)
 g.react('polya_elution','INFERRED — release recovered RNA from bead-bound oligo-dT and transfer the eluate',
         S.STRAND_SEPARATION,((b.x,R.TEMPLATE),(elution,R.CONDITION)),(elu,res),
         source='Published Methods, Next generation sequencing experiment; NEB E7490 manual v11.0_2/24 §1.25–1.28',
         reason='The named module identifies the RNA–oligo-dT release mechanism. Exact study settings and revision remain open.')
 g.mark_terminal(Terminal(res.id,Disposition.UNRESOLVED,'Residual support fate and RNA carryover unresolved.'))
 b.x=elu
 b.aliquot('polya_qc','Actual capturedRNA quantity/quality assay allocations; amounts unassigned',True)
 b.op('photoreverse', 'Photoreverse the AMT cross-links in the recovered RNA',
      kind=S.CHEMICAL_CONVERSION,
      ports=(b.inp('photoreversal_conditions', '254 nm UV for 5 minutes'),),
      chemical_state={'RNA': 'Released RNA partners with residual cross-linked and UV-damaged classes possible'},
      source='Published Figure 1, Results and Methods, Reversal of crosslinking')
 treated=g.product('clippr_half','Actual one-half de-crosslinked RNA allocation for RNaseR',K.MOLECULAR);control=g.product('clipp_half','Actual other-half untreated CLiPP control',K.MOLECULAR)
 g.react('branch_halves','Actual source half/half physical split before RNaseR',S.SPLIT,((b.x,R.TEMPLATE),),(treated,control))
 b.x=treated;b.op('rnase_r','RNase R enrichment follows reference 20; study-specific dose unassigned',(b.inp('rnase_r_enzyme','Actual RNaseR exonuclease class; dose unassigned',K.CATALYST,R.CATALYST),),kind=S.DIGESTION,chemical_state={'RNA':'CircularRNA-enriched heterogeneous preparation with copresent degradation products; no instantaneous separation or perfect specificity'})
 _finish(g,b.x,'clippr',10);_finish(g,control,'clipp',25)
 return _publication_coverage(g)

def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph()
 c('AMT actual molecular contributor',g.materials['amt'].kind,K.MOLECULAR)
 c('No phosphodiester partnerligation',any(s.kind==S.PROXIMITY_LIGATION for s in g.steps.values()),False)
 c('DNase applies to isolated RNA',g.steps['dnase'].inputs[0].material,'rna_isolation_kept')
 c('Capture uses actual10ug allocation',g.steps['polya_capture'].inputs[0].material,'capture_rna_input_selected')
 c('Attached oligo is produced not fresh', 'polya_oligo' in g.steps['capture_inventory'].outputs,True)
 c('RNA QC takes the released RNA rather than the retained support',g.steps['polya_qc'].inputs[0].material,'polya_eluate')
 c('Photoreversal follows captureQC stock',g.steps['photoreverse'].inputs[0].material,'polya_qc_remainder')
 c('RNaseR only treated half',g.steps['rnase_r'].inputs[0].material,'clippr_half')
 c('Control independently takes untreated half',g.steps['clipp_rna_input'].inputs[0].material,'clipp_half')
 c('Two independent NGS outputs',len(g.sequencing),2)
 c('No physical pool',any(s.kind==S.POOL for s in g.steps.values()),False)
 c('Support remainder explicit','polya_residual' in g.terminals,True)
 c('No validation ASO in production',any('aso' in k.lower()for k in g.materials),False)
 for p in ['clippr','clipp']:
  c(p+' indexing consumes the prepared cDNA and two kit primers',
    [i.material for i in g.steps[p+'_library_finish'].inputs[:3]],
    [p+'_cdna_cleanup_kept',p+'_kit_pcr_f',p+'_kit_pcr_r'])
  c(p+' QC distinct',g.terminals[p+'_library_qc_measured'].disposition,Disposition.QC)
  c(p+' loading remainder explicit',p+'_loading_allocation_remainder'in g.terminals,True)
 p=sources_root()/HERE.parent.name/'nar_gkae058_PMC11014417.pdf.txt'
 if have(c,Source(p,'https://doi.org/10.1093/nar/gkae058')):
  t=p.read_text();c('Printed published identity','Nucleic Acids Research, 2024'in t,True);c('Source single-end150','150 bp single-end sequencing'in t,True)
 c('Publication graph validates with declared limitations',g.publication_problems(),[]);c.report()


def _cover_reviewed_targets(g, groups):
 """Only the literal curator-reviewed targets below receive these source assignments."""
 for source,targets in groups:
  for target in targets:
   label=g.materials[target].label if target in g.materials else g.steps[target].label
   key='reviewed_'+target
   g.add_source_item(SourceItem(key,label,source))
   g.cover_source_item(SourceCoverage(key,'modelled',target))

PAGE_FILE='clippr-seq.html'
SOURCE_TARGETS=(
 ('Printed published OUP/NAR2024 Methods77–108: selected betaTC6 AMT/TRIzol/DNase and10ugpolyA isolation/QC; inventory views are bookkeeping, not separate fresh doses.',
  ('cells','amt','uv_conditions','crosslink','trizol_supplies','rna_isolation_condition','rna_isolation','dnase_enzyme','dnase','total_rna_qc','capture_rna_input','polya_module','capture_inventory','polya_capture','polya_elution','polya_qc')),
 ('NEB E7490 manual v11.0_2/24, §1.25–1.28; heat release and eluate collection as a named-module reference, study revision open.',
  ('polya_elution_conditions',)),
 ('Same published Methods109–114 and Results methodologyPDFp4/Fig1p5: photoreversal, physicalhalves andRNaseR enrichment; detailed ref20 conditions not inherited.',
  ('photoreversal_conditions','photoreverse','branch_halves','rnase_r_enzyme','rnase_r')),
 ('Same published Methods115–122/Fig1:10ngtreated and25nguntreatedCollibrilibraries/DNAScreenTapeQC/NextSeq550SE150. Componentviews are class-level inventories; wholekitrecipe/bodies unassembled.',
  ('clippr_rna_input','clippr_kit_inventory','clippr_kit_components','clippr_fragment','clippr_fragment_cleanup','clippr_fragment_cleanup_condition','clippr_library_qc','clippr_loading_allocation','clippr_loading','clippr_library',
   'clipp_rna_input','clipp_kit_inventory','clipp_kit_components','clipp_fragment','clipp_fragment_cleanup','clipp_fragment_cleanup_condition','clipp_library_qc','clipp_loading_allocation','clipp_loading','clipp_library')),
)

def _publication_coverage(g):
 g.cover_source_item(SourceCoverage('terminology','modelled','crosslink'))
 g.cover_source_item(SourceCoverage('wavelength','modelled','photoreverse'))
 g.cover_source_item(SourceCoverage('bounded_exception','excluded',reason='Historical source-identity/cap record, not a molecular operation; recorded in the source review and publicly qualified source scope.'))
 _cover_reviewed_targets(g,SOURCE_TARGETS)
 return g.require_publishable()

POLYA_CAPTURE_LENGTH = 25


def polya_capture_scene():
 """Show a representative paired interval, with the endogenous tail length unresolved."""
 sc=Scene()
 sc.strand('mrna', [role('polyadenylated mRNA body', inferred=True),
                    Segment('representative poly(A) interval', 'A' * POLYA_CAPTURE_LENGTH,
                            inferred=True)], label='INFERRED captured mRNA tail interval')
 sc.anneal('bead_oligo', [Segment('bead oligo-dT25', 'T' * POLYA_CAPTURE_LENGTH)],
           to='mrna', pair=('bead oligo-dT25', 'representative poly(A) interval'),
           label='NEBNext support-linked oligo-dT25')
 return sc


def rna_classes(kind):
 """Draw representative RNA classes with unresolved native binding geometry."""
 sc=polya_capture_scene() if kind=='captured' else Scene()
 if kind in {'input','associated','released'}:
  sc.strand('mrna',[role('polyadenylated mRNA body',inferred=True),
                   role('poly(A) tail; length unassigned')],label='mRNA class')
 if kind=='input':
  sc.note('mrna','Candidate association before AMT/UV; exact partners and occupied sites remain open.')
 if kind in {'associated','captured'}:
  sc.note('mrna','AMT-stabilized RNA association; crosslink positions remain unassigned.')
 circle=closed_circle('Circular RNA class',
     (role('circRNA body; sequence and backsplice coordinate unassigned',inferred=True),),
     closure_label='Pre-existing closed RNA backbone')
 rows=sc.rows() if sc.strands else []
 rows+=circle.rows()
 if kind=='enriched':
  rest=Scene()
  rest.strand('debris',[role('RNase R digestion products and resistant linear species',inferred=True)],
              label='Other RNA classes')
  rows+=rest.rows()
 return rows


def molecular_walkthroughs():
 def start(kind,name):return Workflow(MolecularState(name,tuple(rna_classes(kind))),track_graph=False)
 def step(w,title,kind,note):w.react(title,rna_classes(kind),name=title,note=note)
 common=start('input','INFERRED — candidate RNA association before AMT crosslinking')
 step(common,'1 · AMT incubation and 365 nm UV duplex crosslinking','associated',
      'Selected betaTC6 route: 20 µg/ml AMT, 37°C for 30 min, then two 7 min exposures at 365 nm on ice, 5 cm from the source. The existing circRNA backbone is already circular. AMT stabilizes an RNA-duplex association; the source procedure does not create a new covalent phosphodiester mRNA–circRNA read junction.')
 step(common,'2 · TRIzol isolation, DNase and RNA QC','associated',
      'Retain RNA through the selected source precipitation route and remove DNA contamination. The associated species represent candidate captured complexes, not an assertion that every molecule is crosslinked or every observed pair is a direct biological interaction.')
 step(common,'3 · INFERRED pairing in magnetic oligo-dT capture','captured',
      'Poly(A) RNA provides the capture handle. Associated RNA can be recovered through the preserved duplex/crosslink relationship even though a circRNA has no poly(A) tail. The defining Methods and NEB E7490 guide support oligo-dT25. The 25-base poly(A) interval illustrates its full pairing capacity, with native tail length and occupancy unresolved. Source input is 10 µg total RNA.')
 step(common,'4 · Photoreverse for 5 min; divide recovered RNA into two halves','released',
      'Figure1 and Results identify 254 nm UV; the Methods literal 254 nM is preserved in the source-discrepancy discussion. Reversal releases candidate RNA partners for separate downstream preparations. This is not physical concatenation of their sequences. Source UV damage and incomplete reversal are not assumed absent.')
 treated=start('released','One half: CLiPPR RNaseR branch')
 step(treated,'5R · RNaseR treatment enriches circular RNA classes','enriched',
      'RNaseR acts on susceptible linear RNAs. Closed circles lack a normal free-end entry point, but the preparation is not a perfectly pure circle fraction: resistant linear RNAs and digestion products remain possible. No source circle sequence, RNaseR dose or perfect digestion endpoint is invented from the method name.')
 return common,treated


def render_page():
 from page import head,caveat,table
 from protocol_views import assemble_page,WorkflowSection
 g=protocol_graph()
 return assemble_page(g,[head('CLiPPR-seq — capture of mRNA-associated circular RNA'),
 '<main class="wrap" data-protocol-complete="true"><h1>CLiPPR-seq</h1><p>AMT crosslinking preserves RNA-duplex associations before poly(A) capture. Photoreversal releases the associated RNAs; RNase R enriches circular RNA for sequencing. A separate untreated CLiPP library supplies the mRNA comparison.</p><p><a href="https://doi.org/10.1093/nar/gkae058">Singh et al., Nucleic Acids Research (2024)</a> · <a href="01_clippr-seq.html">Research note and evidence scope</a></p>',
 caveat('<strong>Source-qualified preparation, with partial molecular detail.</strong> The published PDF supports the betaTC6 workflow below. The oligo-dT25 duplex shows only the inferred paired segment. Endogenous RNA sequences, occupied crosslinks and complete Collibri library molecules remain unassembled. The method enriches candidate associations; it does not establish exclusive direct binding or a covalently joined partner read.'),
 '<h2>Step by step: capture an association, then sequence two separate RNA fractions</h2>',
 '<p>These inferred molecular-class drawings distinguish an existing RNA circle, its mRNA association, oligo-dT selection, photoreversal and the two library branches. Unknown RNA sequences and kit arms remain bracketed. They explain source-supported molecular order, not fully validated occupied duplexes or biochemical yields.</p>',
 *(workflow_panel(w,caption=caption)for w,caption in zip(molecular_walkthroughs(),(
     'Shared capture and release', 'CLiPPR RNase R enrichment'))),
 *(workflow_panel(workflow_from_protocol_graph(g, prefix + '_library',
                                              stop_steps={prefix + '_rna_input'}),
                  caption=caption)
   for prefix, caption in (('clippr', 'CLiPPR library from 10 ng RNase R-treated RNA'),
                           ('clipp', 'CLiPP library from 25 ng untreated RNA'))),
 '<h2>Known molecular parts</h2>',table(('Part','Role and limit'),(('AMT plus 365-nm UV','RNA-duplex crosslinking class; occupied sites and atom maps unassembled.'),('Oligo-dT magnetic support','Captures poly(A) RNA and associated crosslinked RNA. The support bears oligo-dT25; native tail length and hybrid occupancy remain unresolved.'),('RNase R','Circular-RNA enrichment; linear fragments and incompletely digested material are not assumed absent.'),('Collibri stranded RNA preparation','Actual kit oligo, catalyst and nucleotide inventory classes are retained; the guide supplies the staged preparation shown below. Exact study oligo orders and kit revision remain open.'))),
 '<h2>Separate library quality checks</h2>',
 *(workflow_panel(workflow_from_protocol_graph(
     g, prefix + '_library_qc_measured', stop_steps={prefix + '_library_qc'}), caption=caption)
   for prefix, caption in (('clippr', 'CLiPPR library QC'), ('clipp', 'CLiPP library QC'))),
 '<h2>Read setup</h2><p>Illumina NextSeq 550, single-end 150 bases for each library. No physical pooling is asserted. Whole read-primer landing sites and index layout remain unassembled; candidate partners are inferred by comparing circRNA sequences with the CLiPP mRNA library and by validation.</p>',
 '<h2>Source wording and scope</h2><p>The abstract and Methods heading say “proximity ligation”; Figure 1 and the executed overview describe AMT crosslinking and photoreversal. This page models that physical capture without inventing a phosphodiester RNA–RNA join. Methods prints “254 nM”; Figure 1 and Results identify 254 nm UV. The page uses the figure wavelength interpretation and preserves both source values.</p><p>The PMC-hosted PDF visibly uses the published OUP/NAR2024 layout. Associated supplement index and TableS8 were checked for reagent roles; their validation, knockdown and reporter oligos are not assigned as sequencing adapters. The associated author manuscript is not used as a substitute for the inspected published chemistry. For the capture oligo see the <a href="https://www.neb.com/en/-/media/nebus/files/manuals/manuale7490.pdf">NEBNext E7490 guide</a>, Section 1. Historical lot and full Collibri library geometry remain open.</p>',
 '<details><summary>Full molecular workflow, physical fractions and unresolved chemistry</summary>',WorkflowSection('Source-qualified molecular workflow'),'</details></main>'])

if __name__=='__main__':selftest()
