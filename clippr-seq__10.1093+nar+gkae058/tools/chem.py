"""Source-qualified public preparation with partial molecular detail; no full source/absence audit."""
from copy import deepcopy
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from chemdraw import (Construct,Scene,Segment,MolecularState,feature,revcomp,
                     Workflow,workflow_panel,workflow_from_protocol_graph)
from protocol_model import role,closed_circle
import illumina as il
import seqprimers as sp

COLLIBRI_GUIDE = ("Thermo Fisher Collibri MAN0017583 Rev D.0, Figure 1, index tables, "
                  "Chapter 2 pp. 18–29 and Sequencing and Data analysis pp. 31–32")
COLLIBRI_FORWARD_TRIM = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
COLLIBRI_REVERSE_TRIM = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
COLLIBRI_R1 = sp.custom("Read 1", "Inferred Collibri Read 1 contact",
                       revcomp(COLLIBRI_REVERSE_TRIM), COLLIBRI_GUIDE,
                       "The kit's reverse read-through motif identifies this candidate footprint. "
                       "The study does not name the instrument Read 1 primer; the standard "
                       "TruSeq Read 1 site is inferred from the kit motif.")
# MAN0017583 Rev D.0 p. 4: each Index Primer Mix well holds an i7-indexed primer pre-mixed with a
# universal (or indexed) i5 primer; p. 31: single-index libraries give the i5 read TCTTTCCC
# (MiSeq-type) or AGATCTCG (NextSeq-type), i.e. P5 joined directly to the Read 1 site. With
# the p. 32 trim motifs these support standard TruSeq-form primers, marked inferred. Table 1
# IX001 is the representative i7 member; the study does not report its indexes.
COLLIBRI_IX001 = "ATGCCTAA"
PCR_GEOMETRY_LIMIT = ("Singh et al. delegate library preparation to the Collibri kit. MAN0017583 Rev D.0 "
                      "does not print the helper adaptor or RT primer sequences, so the indexing primers' "
                      "3′ contacts on the first-strand cDNA cannot be placed.")


def reference_library(prefix, insert):
 return Construct((
     Segment('P5', il.P5[:-4], 'p5', inferred=True),
     Segment('Read 1 arm', COLLIBRI_R1.seq, 'r1', inferred=True),
     insert,
     Segment('Published forward read-through interval', COLLIBRI_FORWARD_TRIM, 'r2', inferred=True),
     Segment('TruSeq Read 2 site, last base', revcomp(il.TRUSEQ_READ2)[len(COLLIBRI_FORWARD_TRIM):],
             'r2', inferred=True),
     Segment('i7 index IX001 (representative)', COLLIBRI_IX001, 'cbc', inferred=True,
             feature=feature(f'{prefix}.collibri.index', 'sample_index', 'fixed')),
     Segment('P7 copy', revcomp(il.P7), 'p7', inferred=True),
 ), name='Inferred single-index Collibri reference library')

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
 def library(self,k,label,platform,library):
  y=self.g.product(k+'_library',label,K.LIBRARY,state=self.x.state,inferred=True)
  source = 'Published PMC11014417, library preparation Methods line 69'
  instrument = self.g.input(k + '_sequencer', platform, K.CONDITION, source=source)
  self.g.react(k + '_loading', 'Submit this retained library allocation for sequencing',
               S.GENERIC, ((self.x, R.TEMPLATE), (instrument, R.CONDITION)),
               (y,), changes_molecule=False, source=source)
  self.g.declare_reviewed_scope((instrument.id, k + '_loading'), source)
  self.g.sequence(y, SequencingPlan(
      library=library, primers=(COLLIBRI_R1,), acquired_roles=('Read 1',),
      read_lengths={'Read 1': 150}, read_uses={'Read 1': 'include'},
      limitation='The study reports 150-base single-end acquisition. The library diagram uses the vendor’s '
                 'single-index option with IX001 as the example; the study does not report its kit variant, '
                 'index identities or index reads.'))
  return y

AUTHORITY='Published OUP/NAR2024 PDF Methods77–122/Resultsmethodologyp4/actualFig1p5; associatedSIrolemap p1 andTableS8rawXML validationroles. AMXMLidentityheaderonly excluded; conservative4identity exposure/capexception recorded. No vendor/predecessor recipe inheritance.'

def _finish(g,x,prefix,ng):
 b=T(g,x);b.aliquot(prefix+'_rna_input',str(ng)+'ng RNA selected for separate Collibri library')
 stock=g.input(prefix+'_kit_inventory', 'Collibri Stranded RNA kit reagent collection',
               K.MOLECULAR, source='Published Methods, Next generation sequencing experiment',
               chemical_state={'input_class':'reagent collection',
                               'scope':'Stock packaging and study-specific formulation unassigned.'})
 vendor = COLLIBRI_GUIDE
 adapter = g.product(prefix + '_kit_adapters', 'Reference 2× helper Adaptor Mix',
                     K.ADAPTER, state=unresolved_strand(
                         "RNA/DNA helper oligos with one degenerate single-stranded end; sequences not printed in MAN0017583"), inferred=True)
 ligase = g.product(prefix + '_kit_ligase', 'Reference 10× Ligation Enzyme Mix', K.CATALYST, inferred=True)
 rt = g.product(prefix + '_kit_rt', 'Reference SuperScript IV RT mix', K.CATALYST, inferred=True)
 ligation_buffer = g.product(prefix + '_kit_ligation_buffer', 'Reference 2× Ligation Buffer',
                             K.MOLECULAR, inferred=True)
 rt_buffer = g.product(prefix + '_kit_rt_buffer', 'Reference RT buffer',
                       K.CONDITION, inferred=True)
 index_mix = g.product(prefix + '_kit_index_mix', 'Reference Index Primer Mix', K.MOLECULAR, inferred=True)
 pcr_f = g.product(prefix + '_kit_pcr_f', 'Universal P5–Read 1 primer (inferred TruSeq form)', K.OLIGO,
                   state=Construct([Segment('P5', il.P5[:-4], 'p5', inferred=True),
                                    Segment('Read 1 site', il.TRUSEQ_READ1, 'r1', inferred=True)]),
                   source=vendor, inferred=True)
 pcr_r = g.product(prefix + '_kit_pcr_r', 'i7 index primer, IX001 shown (inferred TruSeq form)', K.OLIGO,
                   state=Construct([Segment('P7', il.P7, 'p7', inferred=True),
                                    Segment('IX001 index complement', revcomp(COLLIBRI_IX001), 'cbc',
                                            inferred=True),
                                    Segment('Read 2 site', il.TRUSEQ_READ2, 'r2', inferred=True)]),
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
 five_end = role('5′ terminal RNA nucleotide; base is transcript-specific', inferred=True, length_bp=1)
 three_end = role('3′ terminal RNA nucleotide; base is transcript-specific', inferred=True, length_bp=1)
 rna_region = role('Selected host RNA fragment interior; bases are transcript-specific', inferred=True)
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
                  'on one RNA fragment. The guide does not print the helper sequences or their junctions.')
 ligated = g.product(prefix + '_helper_ligation_product', 'Reference adapter-ligated RNA mixture',
                     K.MOLECULAR, state=ligated_rna, inferred=True)
 carried_primer = g.product(prefix + '_rt_priming_component',
                            'RT primer in the retained mixture; not identified in MAN0017583',
                            K.OLIGO, inferred=True)
 g.react(prefix + '_helper_ligation', 'INFERRED — add ligation mix to the existing RNA–adaptor mixture',
         S.LIGATION, ((b.x, R.TEMPLATE), (carried_adapters, R.STRUCTURAL),
                      (carried_buffer, R.CONDITION), (carried_ligase, R.CATALYST)),
         (ligated, carried_primer), source=vendor,
         geometry=AdapterLigationGeometry.unavailable(
             'The guide adds buffer and enzyme mix in the same vessel after helper-adaptor hybridization. '
               'Figure 1 identifies an RNA 5′ phosphate and 3′ hydroxyl in the kit reference. '
             'The helper oligos have a degenerate single-stranded end. The guide does not print their sequences, '
             'so contacts and sealed junctions are not drawn.',
             b.x.state, carried_adapters.state))
 b.x = ligated
 copied_interval = role('RNA-derived cDNA', inferred=True)
 cdna = Scene()
 cdna.strand('cDNA', [
     role('RT-primer region contacting the RNA 3′ helper adaptor', inferred=True),
     copied_interval,
     role('copy toward the RNA 5′ helper adaptor (extent not described)', inferred=True),
 ], label='INFERRED first-strand cDNA class')
 b.op(prefix + '_rt', 'INFERRED — add RT mix to the retained adapter-ligated RNA mixture',
      ((carried_primer, R.STRUCTURAL), (rt, R.CATALYST), (rt_buffer, R.CONDITION)),
      kind=S.REVERSE_TRANSCRIPTION,
      reason='The guide adds the RT enzyme and buffer to the existing ligation mixture. '
             'The guide does not identify the RT priming oligo or its register.',
      state=cdna, source=vendor)
 b.clean(prefix + '_cdna_cleanup', 'INFERRED — recover the first-strand preparation using beads',
         ports=((beads[1], R.SELECTION),))
 library = reference_library(prefix, copied_interval)
 indexed = Scene.duplex(
     library.segments, label=library.name,
     unpaired=tuple(part.name + "'" for part in library if part.is_role_token()),
 )
 indexed.note('top', 'The kit guide adds the complete Illumina-compatible adapters in indexing PCR. '
                    'Its published trim sequences support the displayed insert-adjacent arms. '
                    'The standard TruSeq-form primers and the representative IX001 index are inferred.')
 pcr_mixture = deepcopy(indexed)
 original = b.x.state.strands['cDNA']
 pcr_mixture.strand('parent cDNA', original.segs,
                    label='Original first-strand cDNA, independent of the amplified duplex')
 finish_step = prefix + '_library_finish'
 b.op(finish_step, 'INFERRED — indexing PCR completes the library ends',
      ((pcr_f, R.STRUCTURAL), (pcr_r, R.STRUCTURAL), (polymerase, R.CATALYST)),
      kind=S.PCR, state=pcr_mixture, source=vendor,
      geometry=PCRGeometry.unavailable(b.x.state, reason=PCR_GEOMETRY_LIMIT))
 pcr_cleanup = prefix + '_pcr_cleanup'
 indexed.note('top', 'The selected amplified class is shown after cleanup. '
                     'The guide does not describe the fate of the original first strands.')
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
 b.library(prefix,'Separate '+prefix+' library','Illumina NextSeq 550',library)

def protocol_graph():
 g=ProtocolGraph('CLiPPR-seq selected betaTC6 capture/RNaseR and paired CLiPP control',authority=AUTHORITY,representation='published_instance')
 cells=g.input('cells','Actual betaTC6 cells; source cell number/culture allocation unassigned',K.BIOLOGICAL,primary=True);b=T(g,cells)
 g.add_source_item(SourceItem('terminology','Abstract/Methodsheading says proximity ligation; actualFig1p5 and overview describe AMT365nm RNA-duplex crosslinking, polyA capture,254nm photoreversal.','No phosphodiester RNA-RNA partner join or physically joined partner-read inferred; source BLAST comparison and validation are computational/assay stages outside molecular production.'))
 g.add_source_item(SourceItem('wavelength','Methodsprints254nM; actualFigure1p5/Results says254nm UV.','Model adopts originalFigure1 wavelength interpretation, preserves literalMethods notation; no publication-error assertion or normalized source text.'))
 g.add_source_item(SourceItem('bounded_exception','3selected chemistry originals plus distinctAMXMLidentityheaderonly exposure =4 conservative identities.','AMchemistryexcluded; capoverrunrecorded, no more investigation. This partial source-positive model is not a cap-compliance or absence claim.'))
 amt=g.input('amt','Actual prepared AMT20ugml irradiation medium;1mgmlstock diluted inDMEM/2xPBS',K.MOLECULAR,chemical_state={'class':'PsoralenAMT duplex crosslinking reagent','RNA_relation':'Source365nm induced RNA-duplex crosslink class, not phosphodiesterligation; atommap/occupancy unassembled'})
 b.op('crosslink','37C30min AMT incubation then two7min365nm exposures onice5cm',((amt,R.STRUCTURAL),b.inp('uv_conditions','Actual365nm programme')),kind=S.CROSS_LINKING,state=tuple(rna_classes('associated')),chemical_state={'RNA':'AMT-crosslinked duplex-associated and unreacted RNA classes; not perfect capture of all direct interactions'})
 b.clean('rna_isolation','Selected conventional TRIzol isolation; source aqueous RNA precipitation, full workup recipe unassembled',ports=(b.inp('trizol_supplies','Actual TRIzol/precipitation molecular supplies, packaging/doses unassembled',K.MOLECULAR,R.STRUCTURAL),))
 b.op('dnase','Actual source DNase treatment on precipitation-isolated RNA',(b.inp('dnase_enzyme','Actual source DNase; dose/subtype unassigned',K.CATALYST,R.CATALYST),),kind=S.DIGESTION)
 b.aliquot('total_rna_qc','Actual RNA quality/quantity assay allocations; QubitRNAHS and spectrophotometry/TapeStation alternatives not normalized to fixed doses',True)
 b.aliquot('capture_rna_input','Actual10ug total RNA allocation for NEBNextpolyA magnetic isolation')
 module=g.input('polya_module','Actual NEBNextpolyA magnetic isolation aggregate supplies; stock packaging/doses unassembled',K.MOLECULAR)
 cap=g.product('polya_support','Oligo d(T)25 magnetic beads',K.SELECTION,chemical_state={'capture_oligo':'Bead-linked oligo d(T)25 binds RNA poly(A); NEB does not describe the coupling chemistry'})
 ol=g.product('polya_oligo','Bead-linked oligo d(T)25 (on the same beads, not a free oligo)',K.OLIGO,state=Construct([Segment('oligo d(T)25','T'*POLYA_CAPTURE_LENGTH)]),chemical_state={'attachment':'Copresent on capture support','dT_length':POLYA_CAPTURE_LENGTH})
 work=g.product('polya_other','Other actual isolation module supplies, detailed internal workup unassembled',K.MOLECULAR)
 g.react('capture_inventory','Actual module component inventory, not independent fresh additions',S.GENERIC,((module,R.TEMPLATE),),(cap,ol,work),changes_molecule=False)
 selected=g.product('captured_rna','Actual source polyA/crosslinked-associated RNA capture preparation',K.MOLECULAR,state=tuple(rna_classes('captured')),inferred=True);unbound=g.product('capture_unbound','Actual unbound capture fraction',K.WASTE)
 g.react('polya_capture','Source10ugRNA oligo-dT magnetic isolation; exact whole duplex/end geometry unassembled',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(cap,R.SELECTION),(ol,R.STRUCTURAL),(work,R.STRUCTURAL)),(selected,unbound));g.discard(unbound,'Actual nonselected fraction, no perfect polyA or partner-specificity claim');b.x=selected
 elu=g.product('polya_eluate','Recovered mRNA and associated RNA; sequencing-route elution volume open',
               K.MOLECULAR,state=tuple(rna_classes('associated')),inferred=True)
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
      state=tuple(rna_classes('released')),
      chemical_state={'RNA': 'Released RNA partners with residual cross-linked and UV-damaged classes possible'},
      source='Published Figure 1, Results and Methods, Reversal of crosslinking')
 treated=g.product('clippr_half','Actual one-half de-crosslinked RNA allocation for RNaseR',
                   K.MOLECULAR,state=b.x.state)
 control=g.product('clipp_half','Actual other-half untreated CLiPP control',K.MOLECULAR,state=b.x.state)
 g.react('branch_halves','Actual source half/half physical split before RNaseR',S.SPLIT,((b.x,R.TEMPLATE),),(treated,control))
 b.x=treated;b.op('rnase_r','RNase R enrichment follows reference 20; study-specific dose unassigned',(b.inp('rnase_r_enzyme','Actual RNaseR exonuclease class; dose unassigned',K.CATALYST,R.CATALYST),),kind=S.DIGESTION,state=tuple(rna_classes('enriched')),chemical_state={'RNA':'CircularRNA-enriched heterogeneous preparation with copresent degradation products; no instantaneous separation or perfect specificity'})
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
  plan = g.sequencing[p + '_library']
  r1 = sp.locate(plan.library, plan.primers[0])
  c(p + ' inferred library preserves both ends through loading',
    (plan.library.top().startswith(il.P5), plan.library.top().endswith(revcomp(il.P7)),
     g.materials[p + '_pcr_cleanup_kept'].state is g.materials[p + '_library'].state),
    (True, True, True))
  c(p + ' vendor-motif-derived Read 1 footprint directly precedes the insert',
    (r1.free5, r1.reads_from), (0, 'RNA-derived cDNA'))
  c(p + ' physical i7 window does not assign an acquired index read',
    (len(next(part for part in plan.library if part.feature)), plan.acquired_roles),
    (8, ('Read 1',)))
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
                   role('poly(A) tail; length varies per transcript')],label='mRNA class')
 if kind=='input':
  sc.note('mrna','Candidate association before AMT/UV; exact partners and occupied sites remain open.')
 if kind in {'associated','captured'}:
  sc.note('mrna','AMT-stabilized RNA association; crosslink positions are not mapped by this protocol.')
 circle=closed_circle('Circular RNA class',
     (role('circRNA body; sequence and backsplice site are transcript-specific',inferred=True),),
     closure_label='Pre-existing closed RNA backbone')
 rows=sc.rows() if sc.strands else []
 rows+=circle.rows()
 if kind=='enriched':
  rest=Scene()
  rest.strand('debris',[role('RNase R digestion products and resistant linear species',inferred=True)],
              label='Other RNA classes')
  rows+=rest.rows()
 return rows


def capture_walkthrough(graph):
 workflow=Workflow(MolecularState('Candidate RNA association before crosslinking',
                                  tuple(rna_classes('input'))),track_graph=False)
 for action, material in (
     ('Crosslink RNA duplex associations', 'crosslink_product'),
     ('INFERRED — capture the mRNA tail and associated RNA', 'captured_rna'),
     ('Release captured RNA from bead-bound oligo-dT', 'polya_eluate'),
     ('Reverse crosslinks in the recovered RNA', 'photoreverse_product'),
     ('Select the treated branch and enrich circles with RNase R', 'rnase_r_product'),
 ):
  state = graph.materials[material].state
  workflow.react(action, state.rows() if isinstance(state, Scene) else state, name=action)
 return workflow


def library_walkthrough(graph, prefix):
 starting = graph.materials[prefix + '_fragment_product'].state
 workflow = Workflow(MolecularState('Fragmented RNA from this preparation', tuple(starting.rows())),
                     track_graph=False)
 for suffix, action, note in (
     ('helper_ligation_product', 'Attach helper adaptors to the fragmented RNA',
      'The two adaptors are ligated to the same fragment. The guide does not print their sequences.'),
     ('rt_product', 'Copy the adaptor-bearing RNA into cDNA',
      'The guide depicts reverse transcription from the 3′ helper-adaptor region.'),
     ('library_finish_product', 'Indexing PCR completes the library ends',
      'The vendor trim motifs support the inferred insert-adjacent arms. Inferred TruSeq-form index primers '
      'add P5, P7 and the representative IX001 index. Bead cleanup recovers the amplified library.'),
 ):
  material = graph.materials[prefix + '_' + suffix]
  workflow.react(action, material.state.rows(), name=action, note=note)
 return workflow


def render_page():
 from page import head
 from protocol_views import assemble_page, SequencingReadout, SourceRead, WorkflowSection
 graph = protocol_graph()
 preparations = (
     ('clippr', 'CLiPPR library from RNase R-treated RNA',
      'cDNA from RNase R-enriched RNA. Backsplice alignments identify candidate circles.'),
     ('clipp', 'CLiPP library from untreated RNA',
      'cDNA from the untreated fraction supplies the comparison mRNA sequences.'),
 )
 workflows = []
 readouts = []
 for prefix, caption, content in preparations:
  workflows.extend((f'<h3>{caption}</h3>', workflow_panel(library_walkthrough(graph, prefix))))
  sequencing = SequencingReadout(
      prefix + '_library', caption=caption + ' in the inferred single-index Collibri model',
      reads=(SourceRead('Read 1', 150, content, 'include'),),
  )
  readouts.extend((f'<h3>{caption}</h3>', sequencing.render_library(graph)))
 return assemble_page(graph, [
     head('CLiPPR-seq — capture of mRNA-associated circular RNA'),
     '<main class="wrap" data-protocol-complete="true"><h1>CLiPPR-seq</h1>',
     '<p>AMT crosslinking preserves RNA-duplex associations before poly(A) capture. Photoreversal '
     'releases the associated RNAs. RNase R enriches circular RNA for CLiPPR, while the separate '
     'untreated CLiPP library supplies the mRNA comparison.</p>',
     '<p><a href="https://doi.org/10.1093/nar/gkae058">Singh et al., Nucleic Acids Research (2024)</a> '
     '· <a href="01_clippr-seq.html">Research notes and source evidence</a></p>',
     '<h2>Capture and release RNA associated with mRNA</h2>',
     '<p>The oligo-dT25 duplex illustrates the local capture contact. Native poly(A) tail length and '
     'crosslink occupancy remain open. Figure 1 gives 254 nm where Methods prints “254 nM.”</p>',
     workflow_panel(capture_walkthrough(graph)),
     '<h2>Build the libraries from the separate RNA fractions</h2>',
     *workflows,
     '<details><summary>Separate library quality checks</summary>',
     *(workflow_panel(workflow_from_protocol_graph(
         graph, prefix + '_library_qc_measured', stop_steps={prefix + '_library_qc'}), caption=caption)
       for prefix, caption, _ in preparations),
     '</details>',
     '<details><summary>Full molecular workflow and physical fractions</summary>',
     WorkflowSection('Source-qualified molecular workflow'), '</details>',
     '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
     '<p>NextSeq 550 reads each library from the inferred insert-adjacent site. Candidate '
     'interactions come from comparing circRNA sequences with the separate CLiPP mRNAs. '
     'The molecular model leaves the backsplice coordinate open.</p>',
     *readouts, '</section></main>',
 ])


if __name__ == '__main__':
 selftest()
