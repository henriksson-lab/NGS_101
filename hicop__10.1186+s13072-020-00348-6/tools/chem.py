"""Source-qualified public preparation with partial molecular detail; no full source/absence audit."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from copy import deepcopy
from chemdraw import Scene,Segment,complement_segments,MolecularState,Workflow,workflow_panel, revcomp
from protocol_model import role
from restriction import MBOI

class T:
 def __init__(self,g,x):self.g=g;self.x=x
 def inp(self,k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(self.g.input(k,label,kind,**kw),role)
 def op(self,k,label,ports=(),kind=S.MAGIC,chemical_state=None,state=None,**kw):
  y=self.g.product(k+'_product','Source preparation: '+label+'; whole occupied molecules/yield/sideproducts unassembled',K.MOLECULAR,chemical_state=chemical_state,state=state)
  if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; detailed molecular products/occupancy unassembled, not source-absence evidence.')
  if kind==S.GENERIC:kw['changes_molecule']=False
  self.g.react(k,label,kind,((self.x,R.TEMPLATE),)+tuple(ports),(y,),**kw);self.x=y;return y
 def clean(self,k,label,ports=(),state=None):
  y=self.g.product(k+'_kept','Actual retained source workup fraction',K.MOLECULAR,state=self.x.state if state is None else state);w=self.g.product(k+'_excluded','Actual excluded source fraction; purity not asserted',K.WASTE)
  self.g.react(k,label,S.CLEANUP,((self.x,R.TEMPLATE),)+tuple(ports)+(self.inp(k+'_condition',label),),(y,w));self.g.discard(w,'Actual excluded workup fraction; no invented molecular partition or complete purification');self.x=y;return y
 def aliquot(self,k,label,qc=False):
  y=self.g.product(k+'_selected','Actual allocation: '+label,K.QC if qc else K.MOLECULAR,state=self.x.state);r=self.g.product(k+'_remainder','Untransferred source stock; actual amount/later fate unassigned',K.MOLECULAR,state=self.x.state)
  self.g.react(k,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
  self.g.mark_terminal(Terminal(y.id if qc else r.id,Disposition.QC if qc else Disposition.UNRESOLVED,label if qc else 'Untransferred stock not silently consumed/discarded'))
  self.x=r if qc else y;return y
 def library(self,k,label,platform,reads):
  y=self.g.product(k+'_library',label+'; whole library ends/primerlanding unassembled',K.LIBRARY,state=self.x.state)
  instrument=self.g.input(k+'_sequencer', platform, K.CONDITION)
  self.g.react(k+'_loading','Actual sequencing loading contribution',S.GENERIC,
               ((self.x,R.TEMPLATE),(instrument,R.CONDITION)),(y,),changes_molecule=False)
  self.g.sequence(y,SequencingPlan(acquired_roles=tuple(reads), read_lengths=reads,limitation=platform+'; source run lengths only; whole adapter/index/primerlanding geometry unassembled.'));return y

RAO_END_PREP = ("Rao et al. 2014, Extended Experimental Procedures pp. S32–S33, "
                "steps 42–51; delegated by Zhang et al. HiCoP Methods")


def finishing_scene(stage, body=None):
 """Draw the same representative contact interval at each finishing stage."""
 if body is None:
  junction = MBOI.site[:MBOI.bottom_cut] + MBOI.site[MBOI.top_cut:]
  body = (role("genomic flank A", inferred=True),
          Segment("ideal filled MboI junction", junction, inferred=True),
          role("genomic flank B", inferred=True))
 _, core, _ = body
 other = complement_segments(body)
 if stage == "tailed":
  top = (*body, Segment("top 3′ dA", "A", inferred=True))
  bottom = (*other, Segment("bottom 3′ dA", "A", inferred=True))
 else:
  top, bottom = body, other
 scene = Scene()
 end_mark = "p" if stage in {"repaired", "tailed"} else ""
 scene.strand("top", top, mod5=end_mark, label=f"INFERRED — {stage} contact-bearing example")
 scene.anneal("bottom", bottom, to="top", pair=(other[1].name, core.name),
              unpaired=tuple(part.name for part in bottom if part.is_role_token()),
              label="opposing strand", mod5=end_mark)
 scene.mark("top", core.name, "Internal biotin-bearing contact region")
 if stage == "fragmented":
  scene.note("top", "Selected interval that retains a contact. Sonication breakpoints lie outside the view.")
 if stage == "tailed":
  for strand in ("top", "bottom"):
   scene.ligation_end(strand, f"{strand} 3′ dA", kind="cohesive", polarity="3-prime",
                      owner="substrate", text="intended 3′ dA")
 return scene


def intended_atail_scene():
 return finishing_scene("tailed")


def conditional_adapter_contact(substrate):
 source_view = deepcopy(substrate)
 tip = Segment("Complementary adapter candidate", "T", inferred=True)
 source_view.anneal("candidate donor", [tip], to="top",
                    pair=(tip.name, "top 3′ dA"), label="Conditional 3′ dT donor end")
 source_view.ligation_end("candidate donor", tip.name, kind="cohesive",
                          polarity="3-prime", owner="adapter")
 return source_view


def adapter_geometry(substrate, stock):
 return AdapterLigationGeometry.unavailable(
     "The delegated Rao end preparation establishes a compatible 5′-phosphorylated, "
     "opposed 3′ dA class. HiCoP reports adapter addition after that stage. "
     "The 3′ dT shown separately is a compatible candidate. The actual "
     "HiCoP stock and sealed junction remain open.",
     substrate, stock)

AUTHORITY='Published2020 PMC7329539 mainMethods141–143/Results67–71 and actualFig1PDFp2/Fig3p5; publishedMOESM1DOCXcaptions/roles. Sourcequalified HiCoP contact/column route only, not CoP-only Tn5/HiSeq or unpublished/preprint defaults.'

def protocol_graph():
 g=ProtocolGraph('HiCoP source-qualified K562 accessible-contact library',authority=AUTHORITY,representation='published_instance')
 cells=g.input('crosslinked_cells','Actual source-prepared10^7 crosslinkedK562cells; upstream fixation/lysis allocation unassembled for selectedHiCoP',K.BIOLOGICAL,primary=True,chemical_state={'source':'HiCoPMethods143crosslinkedcells','upstream':'No silentCoP2percent ormouse1percentfixationrecipe inheritance'})
 b=T(g,cells)
 g.add_source_item(SourceItem('selection_boundary','Main67–71/Fig1/3 distinguishes OCEAN-C FAIRE enrichment from HiCoP silica-column purification of protein-free sonicated contact fragments.','Physical selection boundary retained; no exclusiveaccessiblecontact specificity claimed. OCEAN-C originalunread; comparison qualified to definingHiCoP account, no separateCoP-only count.'))
 g.add_source_item(SourceItem('branch_scope','SelectedHiCoPMethods143: NovaSeqPE150/13–19PCRcycles/0.55–0.75xbeads.','PrecedingCoP-seqNGSsection Tn5/5cycleqPCR/HiSeq alternatives not merged; no actualHiCoPqPCRaliquot orTn5addition invented.'))
 b.op('mboi_digest','ActualMboIdigestion of crosslinkedcells; dose/endoccupancy unassembled',(b.inp('mboi','ActualMboI enzyme',K.CATALYST,R.CATALYST),),kind=S.DIGESTION)
 supplies=g.input('fill_supplies','Aggregate actual source fill-in supplies; number/stockpackaging/doses unassembled',K.MOLECULAR)
 pol=g.product('fill_polymerase','Actual polymerase catalyst class performing sourcefill-in; identity/dose unassembled',K.CATALYST)
 bio=g.product('biotin_dctp','Actual source biotin-labelled dCTP nucleotide contributor; attachment atom/linker unassigned',K.MOLECULAR,chemical_state={'nucleotide':'biotin-labelled dCTP','meaning':'Affinity handle; not sampleindex/UMI','attachment':'Source name alone does not define exact modified atom/linker'})
 other=g.product('fill_other','Other actual fill-in molecular supplies; exactNTmix/buffers unassembled',K.MOLECULAR)
 g.react('fill_inventory','Component inventory view, not documented premix or extra fresh doses',S.GENERIC,((supplies,R.TEMPLATE),),(pol,bio,other),changes_molecule=False)
 b.op('fill', 'INFERRED — fill MboI ends using biotin-dCTP',
      ((pol,R.CATALYST),(bio,R.STRUCTURAL),(other,R.STRUCTURAL)), kind=S.EXTENSION,
      state=contact_class('filled'),
      chemical_state={'DNA':'Intended filled MboI contact ends; actual occupancy and biotin attachment chemistry remain open.'})
 current = g.product('joining_template', 'Selected filled fragment end from the contact stock',
                     K.MOLECULAR, state=contact_class('filled', sides=('A',)), inferred=True)
 partners = g.product('joining_partners', 'Compatible partner end class from the same contact stock',
                      K.MOLECULAR, state=contact_class('filled', sides=('B',)), inferred=True)
 g.react('joining_inventory', 'Show two ends from the same filled preparation',
         S.GENERIC, ((b.x,R.TEMPLATE),), (current,partners), changes_molecule=False)
 ligase, catalyst_role = b.inp('t4_ligase', 'Source T4 DNA ligase', K.CATALYST, R.CATALYST)
 joined = g.product('contact_join_product', 'Selected fully filled and joined contact class',
                    K.MOLECULAR, state=contact_class('joined'), inferred=True)
 g.react('contact_join', 'INFERRED — join filled genomic ends in proximity',
         S.PROXIMITY_LIGATION,
         ((current,R.TEMPLATE),(partners,R.TEMPLATE),(ligase,catalyst_role)), (joined,))
 b.x = joined
 b.clean('contact_wash', 'Wash the contact material before sonication', state=joined.state)
 b.op('sonicate','Sonicate the washed contact material in cold TE buffer',
      (b.inp('sonication_conditions','Q800R2 for 20 min, 15 s on/25 s off, at 60% amplitude'),),
      kind=S.FRAGMENTATION,
      state=finishing_scene('fragmented'),
      chemical_state={'DNA':'Sonicated contact fragments; exact break positions unassigned'})
 selected=g.product('column_input','Actual360ulremainingchromatin forCoPcolumn',K.MOLECULAR,state=b.x.state);saved=g.product('saved_input','Actual40ulsparedinputfrom400ulsonicate; separatecontrolstock',K.MOLECULAR,state=b.x.state)
 g.react('input_split','Actual40ulinput/360ulcolumnallocation',S.SPLIT,((b.x,R.TEMPLATE),),(selected,saved));g.mark_terminal(Terminal(saved.id,Disposition.UNRESOLVED,'Savedsourceinputcontrolprocessedseparately; notpooled intoselectedHiCoPlibrary'));b.x=selected
 column=g.input('cop_column','ActualPCRpurificationcolumn silica selection;sourceDongShengN1093, not generic DNAcleanupsubstitution',K.SELECTION)
 captured=g.product('column_bound','Actualcolumn-retainedprotein-freecontactfragmentpopulation; specificitynotabsolute',K.MOLECULAR,state=selected.state);flow=g.product('column_nonselected','Actualnonselectedprotein-bound/othercolumnfraction',K.WASTE)
 g.react('cop_select','SourceCoPsilica-columnselection BEFORE decrosslinking',S.SELECTION,((b.x,R.TEMPLATE),(column,R.SELECTION)),(captured,flow));g.discard(flow,'Actualnonselectedcolumnfraction; noperfectaccessibilityclaim');b.x=captured
 b.clean('column_elute','Actual40ulEBelution; retainedcolumnmaterial excluded, not magicallydecrosslinked')
 b.op('rnase','Actual1ul100mgmlRNase A37C30min',(b.inp('rnase_a','ActualRNase A1ul100mgml',K.CATALYST,R.CATALYST),),kind=S.DIGESTION,state=b.x.state)
 b.op('pk','Actual5ul10mgmlProteinaseK55C30min',(b.inp('proteinase_k','ActualProteinaseK5ul10mgml',K.CATALYST,R.CATALYST),),kind=S.DEPROTEINIZATION,state=b.x.state)
 b.op('reverse_crosslinks','Reverse crosslinks at 65 °C overnight',
      (b.inp('reverse_conditions','Source overnight heat treatment following proteinase K'),),
      kind=S.DEPROTEINIZATION, state=b.x.state)
 b.clean('dna_purify','ActualPCRcolumnDNApurification/elute50ulEB')
 b.aliquot('dna_qc','ActualQubitDNAquantificationallocation;volumeunassigned',True)
 raw=g.input('c1_raw','Actual5ul10mgmlC1streptavidinbeads',K.MOLECULAR)
 washed=g.product('c1_washed','ActualC1beadsafter1x200ulTWBwash',K.MOLECULAR);waste=g.product('c1_prewash_waste','ActualTWBprewashsupernatant',K.WASTE)
 g.react('c1_prewash','Sourcebeadprewash200ulTWB',S.CLEANUP,((raw,R.TEMPLATE),b.inp('c1_prewash_conditions','TWB5mMTris7.5/.5mMEDTA/1MNaCl/.05percentTween20')),(washed,waste));g.discard(waste,'Actualprewashsupernatant')
 support=g.product('c1_prepared','ActualwashedC1beads resuspended50ul2xbindingbuffer',K.SELECTION,chemical_state={'support':'SourceC1streptavidin','binding':'Biotin-affinity, not covalentbiotinbondcleavage'})
 g.react('c1_resuspend','Actual50ul2xbindingbuffer10Tris7.5/1EDTA/2MNaCl',S.GENERIC,((washed,R.TEMPLATE),b.inp('c1_binding_buffer','Actual50ul2xbindingbuffer')),(support,),changes_molecule=False)
 bound=g.product('biotin_bound','ActualC1boundbiotinDNApreparation;supportremainscopresent',
                 K.MOLECULAR,state=b.x.state);unbound=g.product('biotin_nonselected','ActualunboundC1capturesupernatant',K.WASTE)
 g.react('biotin_capture','AddpreparedbeadstoactualDNAstock;RT15minrotation',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(support,R.SELECTION)),(bound,unbound));g.discard(unbound,'Actualnonselectedcapturesupernatant, notperfectbiotinpurity');b.x=bound
 b.clean('capture_wash_first','First 200 µL TWB wash at 55 °C for 2 minutes, then retain magnetic beads')
 b.clean('capture_wash','Repeat the TWB wash and recover retained beads for end repair')
 repair = g.input("repair_mix", "T4 PNK, T4 DNA polymerase, Klenow and dNTPs",
                  K.CATALYST, source=RAO_END_PREP)
 repaired = g.product("repaired_contacts", "end-repaired bead-associated contact DNA",
                      K.MOLECULAR, state=finishing_scene("repaired", b.x.state.strands["top"].segs))
 g.react("end_repair", "Repair the captured contact DNA ends", S.END_REPAIR,
         ((b.x, R.TEMPLATE), (repair, R.CATALYST)), (repaired,), source=RAO_END_PREP)
 b.x = repaired
 b.clean("repair_wash", "Magnetically recover the repaired bead-associated DNA and wash",
         state=repaired.state)
 tail_enzyme = g.input("tail_enzyme", "Klenow exo-minus", K.CATALYST, source=RAO_END_PREP)
 tail_dATP = g.input("tail_datp", "dATP for 3′ dA addition", K.MOLECULAR,
                     source=RAO_END_PREP)
 tailed = g.product("tailed_contacts", "dA-tailed bead-associated contact DNA",
                    K.MOLECULAR, state=finishing_scene("tailed", b.x.state.strands["top"].segs))
 g.react("a_tail", "Add one 3′ dA per compatible repaired end", S.TAILING,
         ((b.x, R.TEMPLATE), (tail_enzyme, R.CATALYST), (tail_dATP, R.STRUCTURAL)),
         (tailed,), source=RAO_END_PREP)
 b.x = tailed
 b.clean("tail_wash", "Magnetically recover the dA-tailed bead-associated DNA and wash",
         state=tailed.state)
 stock = Scene()
 stock.strand("HiCoP adapter", [role("Ordered adapter strands and terminal chemistry unassigned")])
 ligation_source = "Zhang et al., Published HiCoP Methods, HiCoP procedure line 143"
 ad = g.input("adapters", "Adapter stock used for HiCoP; exact members unassigned",
              K.ADAPTER, state=stock, source=ligation_source)
 ligation = g.input("adapter_ligation_supplies", "HiCoP adapter joining supplies",
                    K.MOLECULAR)
 tailing_view = b.x.state
 contact_body = tailing_view.strands["top"].segs[:-1]
 ligated_scene = Scene()
 for strand in ("top", "bottom"):
  inherited = tailing_view.strands[strand].segs
  arms = tuple(role(f"{strand} adapter arm at the {end} side", inferred=True)
               for end in ("5′", "3′"))
  parts = (arms[0], *inherited, arms[1])
  label = "INFERRED — adapter-bearing contact fragment retaining the end-prep dA"
  if strand == "top":
   ligated_scene.strand(strand, parts, label=label)
  else:
   ligated_scene.anneal(strand, parts, to="top",
                        pair=(inherited[1].name, contact_body[1].name),
                        unpaired=tuple(part.name for part in parts if part.is_role_token())
                                 + (inherited[-1].name,),
                        label=label)
 ligated_scene.mark("top", contact_body[1].name, "Retained biotin-bearing contact region")
 ligated_scene.note("top", "The end-prep dA nucleotides remain within the adapter-bearing example. "
                    "The native donor arms and sealed bonds are unresolved.")
 ligated = g.product("adapter_ligation_product", "adapter-bearing PCR precursor",
                     K.MOLECULAR, state=ligated_scene)
 g.react("adapter_ligation", "Add adapters to the prepared DNA fragments", S.LIGATION,
         ((b.x, R.TEMPLATE), (ad, R.STRUCTURAL), (ligation, R.STRUCTURAL)),
         (ligated,), geometry=adapter_geometry(b.x.state, ad.state), source=ligation_source)
 b.x = ligated
 pcr=g.input('pcr_supplies','ActualPCRaggregateinventory;stocknumber/packagingunassigned',K.MOLECULAR)
 f=g.product('pcr_forward','ActualIlluminaprimerforwardfunctionalclass;body/role/indexlayoutunassembled',K.OLIGO);r=g.product('pcr_reverse','ActualIlluminaprimerreversefunctionalclass;body/role/indexlayoutunassembled',K.OLIGO);cat=g.product('pcr_enzyme','ActualPCRpolymeraseclassfromsourcesupplies;identityunassigned',K.CATALYST);nt=g.product('pcr_nt','ActualPCRnucleotideclassfromsourcesupplies;dosesunassigned',K.MOLECULAR);buff=g.product('pcr_other','OtheractualPCRsupplies;packagingunassembled',K.MOLECULAR)
 g.react('pcr_inventory','ActualPCRcomponents inventory;notnewindependentadditions',S.GENERIC,((pcr,R.TEMPLATE),),(f,r,cat,nt,buff),changes_molecule=False)
 cycle_program=g.input('hicop_pcr_cycles','13–19 amplification cycles; sample-specific count open',
                       K.CONDITION,source=ligation_source)
 copied_contact = Scene()
 parent_top = b.x.state.strands["top"].segs
 parent_bottom = b.x.state.strands["bottom"].segs
 copied_left = Segment("copied opposite dA", revcomp(parent_bottom[-2].top), inferred=True)
 copied_top = (parent_top[0], copied_left, *parent_top[1:])
 core = contact_body[1]
 copied_contact.strand("top", copied_top,
                       label="INFERRED — adapter-bearing amplification product")
 opposite = complement_segments(copied_top)
 copied_contact.anneal("bottom", opposite, to="top", pair=(core.name + "'", core.name),
                       unpaired=tuple(part.name for part in opposite if part.is_role_token()),
                       label="Inferred complementary copy")
 copied_contact.note("top", "The end-prep dA and the complement of the opposite dA "
                     "lie inside the selected copy. Complete terminal arms remain unresolved.")
 b.op('pcr','Source13–19cyclesPCRwithIlluminaprimers',((f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),(nt,R.STRUCTURAL),(buff,R.STRUCTURAL),(cycle_program,R.CONDITION)),kind=S.PCR,state=copied_contact,geometry=PCRGeometry.unavailable(b.x.state,reason='The ligated HiCoP linker-library substrate enters the 13–19-cycle PCR. '
                       'The selected Illumina primer and adaptor bodies remain unresolved. '
                       'Rao step 60 is a distinct preparation rather than an assignment of these sites.'),
      source='Published HiCoP Methods, HiCoP procedure line 143')
 size = g.input('size_beads', '0.55–0.75× VAHTS DNA Clean beads', K.SELECTION)
 selected = g.product('size_select_kept', 'Recovered size-selected PCR library', K.MOLECULAR,state=b.x.state)
 excluded = g.product('size_select_excluded', 'Material outside the recovered size fraction', K.WASTE)
 g.react('size_select', 'Recover the library by VAHTS bead size selection', S.SELECTION,
         ((b.x, R.TEMPLATE), (size, R.SELECTION)), (selected, excluded), changes_molecule=False)
 g.discard(excluded, 'Outside the recovered library fraction; exact length partition remains open.')
 b.x = selected
 qc_source = 'Published HiCoP Methods, library size selection and Qubit measurement'
 assay = g.product('final_qubit_aliquot','Separate final-library aliquot for Qubit',K.QC,state=selected.state)
 retained = g.product('library_qc_remainder','Size-selected DNA retained for sequencing',K.MOLECULAR,
                      state=selected.state)
 g.react('library_qc','Reserve a final-library aliquot for concentration measurement',S.SPLIT,
         ((selected,R.TEMPLATE),),(assay,retained),changes_molecule=False,source=qc_source)
 fluorometer = g.input('final_qubit','Qubit fluorometer',K.CONDITION,source=qc_source)
 result = g.product('final_library_concentration','Final HiCoP library concentration',K.QC)
 g.react('measure_final_library','Measure the final library aliquot on the Qubit',S.GENERIC,
         ((assay,R.TEMPLATE),(fluorometer,R.CONDITION)),(result,),changes_molecule=False,source=qc_source)
 g.mark_terminal(Terminal(result.id,Disposition.QC,'Separate from the earlier recovered-DNA quantification.'))
 g.declare_reviewed_scope((fluorometer.id,'measure_final_library'),qc_source)
 b.x = retained
 b.aliquot('loading_allocation','Actualsequencingloadingallocation;amountunassigned')
 b.library('hicop','ActualHiCoPlibrary','IlluminaNovaSeq',{'Read 1':150,'Read 2':150})
 return _publication_coverage(g)

def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph()
 c('BiotindCTPfromactualsupplies','biotin_dctp'in g.steps['fill_inventory'].outputs,True)
 c('NoextraexternalbiotindCTP',not any('biotin_dctp'in s.outputs for s in g.steps.values()),False)
 c('Joiningpartnerssamepreparation','joining_partners'in g.steps['joining_inventory'].outputs,True)
 c('Columnuses360ulselectedallocation',g.steps['cop_select'].inputs[0].material,'column_input')
 c('Inputcontrolnotdiscarded',g.terminals['saved_input'].disposition,Disposition.UNRESOLVED)
 c('RNaseafterphysicalcolumneluate',g.steps['rnase'].inputs[0].material,'column_elute_kept')
 c('PKbeforecrosslinkreversal',g.steps['reverse_crosslinks'].inputs[0].material,'pk_product')
 c('CaptureusespostQCstock',g.steps['biotin_capture'].inputs[0].material,'dna_qc_remainder')
 c('C1supportpreparedfromactualwashedbeads',g.steps['c1_resuspend'].inputs[0].material,'c1_washed')
 c('FinishingusesretainedbeadDNA',g.steps['end_repair'].inputs[0].material,'capture_wash_kept')
 c('Knownadapterinventoryconsumed',any(i.material=='adapters'for i in g.steps['adapter_ligation'].inputs),True)
 c('PCRbothfunctionalprimersconsumed',all(any(i.material==p for i in g.steps['pcr'].inputs)for p in ('pcr_forward','pcr_reverse')),True)
 c('Bothprimersproducedsameinventory',all(p in g.steps['pcr_inventory'].outputs for p in ('pcr_forward','pcr_reverse')),True)
 c('NoCoPqPCRaddition',any('qpcr'in k for k in g.steps),False)
 c('NoTn5branch',any('tn5'in k for k in g.materials),False)
 c('Noimaginedphysicalpool',any(s.kind==S.POOL for s in g.steps.values()),False)
 c('Loadingremainderexplicit','loading_allocation_remainder'in g.terminals,True)
 c('SourcePE150structured',g.sequencing['hicop_library'].read_lengths,{'Read 1':150,'Read 2':150})
 p=sources_root()/HERE.parent.name/'s13072-020-00348-6_PMC7329539.xml.txt'
 if have(c,Source(p,'https://doi.org/10.1186/s13072-020-00348-6')):
  t=p.read_text();c('Actualsourceinputallocation','40 μl of chromatin was spared as input'in ' '.join(t.split()),True);c('ActualsourcePCRrange','13 to 19 cycles'in t,True);c('ActualsourceNovaSeq','Novaseq-PE150'in t,True)
 c('SourceintendedAendretainedwithoutknownadapter',[(e.owner,e.polarity)for e in intended_atail_scene().ligation_ends],[('substrate','3-prime'), ('substrate','3-prime')])
 c("PCR geometry uses the adapter-ligation product",
   g.steps["pcr"].geometry.template is g.materials["adapter_ligation_product"].state, True)
 c('Occupiedsubstrateviewinferredbydefault',all(seg.inferred for st in intended_atail_scene().strands.values() for seg in st.segs),True)
 c('Publication graph validates with declared limitations',g.publication_problems(),[]);c.report()


def _cover_reviewed_targets(g, groups):
 """Only the literal curator-reviewed targets below receive these source assignments."""
 for source,targets in groups:
  for target in targets:
   label=g.materials[target].label if target in g.materials else g.steps[target].label
   key='reviewed_'+target
   g.add_source_item(SourceItem(key,label,source))
   g.cover_source_item(SourceCoverage(key,'modelled',target))

PAGE_FILE='hicop.html'
SOURCE_TARGETS=(
 ('Published HiCoP2020 mainMethods143/Fig3PDFp5: preparedcrosslinkedcells/MboI/biotindCTPfill/T4joining/wash/400ulTEsonication and40ulinput/360ulcolumnallocation. Ingredient inventories are bookkeeping; full ends unassembled.',
  ('crosslinked_cells','mboi','mboi_digest','fill_supplies','fill_inventory','fill','t4_ligase','joining_inventory','contact_join','contact_wash_condition','contact_wash','sonication_conditions','sonicate','input_split')),
 ('Same publishedMethods143 and Results67–71/Fig1PDFp2: actual silica selection before de-crosslinking,40ulEB/RNase A/PK/65Cover night/DNAcleanup50ulEB/Qubit.',
  ('cop_column','cop_select','column_elute_condition','column_elute','rnase_a','rnase','proteinase_k','pk','reverse_conditions','reverse_crosslinks','dna_purify_condition','dna_purify','dna_qc')),
 ('Same publishedMethods143:5ulC1/200ulprewash/50ulbindingbuffer/RT15mincapture/repeatedTWB55C2minwash. Whole capture occupancy unassembled.',
  ('c1_raw','c1_prewash_conditions','c1_prewash','c1_binding_buffer','c1_resuspend','biotin_capture','capture_wash_first_condition','capture_wash_first','capture_wash_condition','capture_wash')),
 ('Same publishedMethods143: endrepair/dAtail/adapteraddition/13–19cyclesPCR/0.55–0.75xbeads/Qubit/NovaSeqPE150. End repair and dA tailing follow the explicit delegation to Rao Extended Experimental Procedures steps 42–51. HiCoP primer pair and adapter identities remain open.',
  ('repair_mix','end_repair','repair_wash_condition','repair_wash','tail_enzyme','tail_datp','a_tail','tail_wash_condition','tail_wash','adapters','adapter_ligation_supplies','adapter_ligation','pcr_supplies','pcr_inventory','hicop_pcr_cycles','pcr','size_beads','size_select','library_qc','loading_allocation','hicop_loading','hicop_sequencer','hicop_library')),
)

def _publication_coverage(g):
 g.cover_source_item(SourceCoverage('selection_boundary','modelled','cop_select'))
 g.cover_source_item(SourceCoverage('branch_scope','modelled','hicop_library'))
 _cover_reviewed_targets(g,SOURCE_TARGETS)
 return g.require_publishable()

def contact_class(kind, *, sides=('A', 'B')):
 sc=Scene()
 def duplex(key,parts,label):
  bottom=complement_segments(parts);sc.strand(key,parts,label=label)
  sc.anneal(key+'_other',bottom,to=key,pair=(bottom[-1].name,parts[0].name),
            unpaired=tuple(x.name for x in bottom if x.is_role_token()),label='DNA complement class')
 if kind in {'chromatin','digested','filled'}:
  for side in sides:
   parts=[role('genomic partner '+side,inferred=True)]
   if kind=='filled':
    core=Segment('ideal filled MboI end '+side,MBOI.site,inferred=True,note='Derived fully filled end class; actual occupied ends and biotin incorporation unassembled')
    parts=parts+[core]if side=='A'else[core]+parts
   duplex(side,parts,'INFERRED partner '+side)
  if kind=='digested':sc.note(sides[-1],'MboI recognizes '+MBOI.site+'; exact occupied cuts, cohesive-end populations and fragment boundaries remain unassembled here.')
  if kind=='filled':sc.note(sides[-1],'Biotin-dCTP is the source fill-in nucleotide. These are ideal filled ends, not proof of full conversion or an occupied biotin atom map.')
  return sc
 if MBOI.end!='5-prime':raise ValueError('Intended filled-junction view requires the declared 5-prime cohesive-end enzyme')
 # A local ideal fully filled and ligated motif, independent of unknown flanks.
 junction=MBOI.site[:MBOI.bottom_cut]+MBOI.site[MBOI.top_cut:]
 parts=[role('genomic partner A',inferred=True),Segment('ideal filled-MboI join',junction,inferred=True),role('genomic partner B',inferred=True)]
 if kind=='library':parts=[role('source adapter / PCR end',inferred=True)]+parts+[role('other source library end',inferred=True)]
 duplex('contact',parts,'INFERRED contact DNA'if kind!='library'else'INFERRED library class')
 if kind == 'joined':
  sc.mark('contact', 'ideal filled-MboI join', 'Representative genomic join')
 if kind in {'joined','sonicated','column','purified','bound'}:
  sc.note('contact','Ideal fully filled '+MBOI.name+' junction '+junction+' is derived from the recognition/cut declaration; selected genomic partners, complete occupied ends and actual biotin incorporation remain unassembled.')
 return sc


def molecular_walkthrough(graph):
 w=Workflow(MolecularState('Source-prepared crosslinked K562 chromatin',tuple(contact_class('chromatin').rows())),track_graph=False)
 def step(title,kind,note):w.react(title,contact_class(kind).rows(),name=title,note=note)
 step('1 · Digest prepared crosslinked chromatin with MboI','digested',
      'Start with source-prepared 10⁷ crosslinked K562 cells. The defining HiCoP Methods names MboI, but upstream fixation allocation and detailed digestion conditions remain unassembled. The preceding CoP-only fixation/Tn5/HiSeq recipes are not substituted. Partner classes are local examples, not a declared genomic interaction or pair of measured fragments.')
 step('2 · INFERRED — fill restriction ends with biotin-dCTP-containing supplies','filled',
      'The source explicitly names biotin-labelled dCTP fill-in. The end views show an ideal fully filled MboI class derived from the canonical cut definition; actual end occupancy, polymerase identity/dose, remaining nucleotide mix and conversion are unassembled. Biotin is a covalently incorporated affinity handle, not a cell barcode or antibody input.')
 step('3 · INFERRED — T4 DNA ligase joins filled contact ends','joined',
      'Source T4 ligation creates contact DNA before the accessibility enrichment. The ideal fully filled local junction is computed from the MboI recognition and cut positions; it is not imported from a generic Hi-C recipe or presented as an observed whole genomic molecule. Unligated/background products and nonspecific interactions remain possible.')
 step('4 · Sonicate; retain separate 40-µl input and 360-µl column allocation','sonicated',
      'Wash, resuspend in 400 µl cold TE and sonicate on Q800R2 for 20 min, 15 s on / 25 s off at 60% amplitude. Save 40 µl input; the remaining 360 µl enters the CoP column. This local view follows a contact-bearing fragment class, not every sonicated molecule; break positions and junction recovery remain unassembled.')
 step('5 · Silica-column selection happens before crosslink reversal','column',
      'Use the named PCR purification column, DongSheng N1093; elute in 40 µl EB. The source attributes enrichment to preferential recovery of protein-free DNA rather than protein-bound chromatin. This physical selection occurs while crosslinked chromatin is still the input. It is distinct from an ordinary post-deproteinization DNA cleanup, and does not establish exclusive regulatory contacts or perfect purity.')
 step('6 · RNaseA, proteinaseK and overnight crosslink reversal; recover DNA','purified',
      'For the independently retained selected/input stocks: RNaseA 1 µl at source100 mg/ml, 37°C 30 min; ProteinaseK 5 µl at 10 mg/ml, 55°C 30 min; then 65°C overnight. Purify DNA into 50 µl EB and allocate Qubit QC. Source literal RNaseA concentration is retained. This stage follows the accessibility selection; saved input is not pooled into the selected HiCoP library.')
 step('7 · Streptavidin C1 capture enriches biotin-bearing contact DNA','bound',
      'Prepare 5 µl C1 beads at 10 mg/ml: prewash in 200 µl TWB, resuspend in 50 µl 2×binding buffer, add to recovered DNA and rotate 15 min at room temperature. Wash in 200 µl TWB at 55°C for 2 min with mixing, reclaim magnetically and repeat. Bound DNA remains with support for finishing. Biotin–streptavidin is affinity binding, not a new DNA junction or a covalent bond that must be cleaved.')
 w.react('8 · INFERRED — repair and dA-tail the selected DNA ends', graph.materials['tailed_contacts'].state.rows(),
      note='The delegated Rao procedure uses T4 PNK, T4 DNA polymerase and Klenow for end repair, then Klenow exo-minus and dATP for dA tailing. Both intended 3′ dA ends are shown on the representative contact fragment.')
 w.react('INFERRED — add adapters to prepare the PCR substrate', graph.materials['adapter_ligation_product'].state.rows(),
      note='The HiCoP procedure adds adapters before amplification. Their exact identities and the primer binding sites remain open.')
 step('9 · Add adapters; PCR 13–19 cycles and size-select','library',
      'The source adds adapters to DNA fragments, amplifies with Illumina primers for 13–19 cycles, and selects using 0.55–0.75× VAHTS DNA Clean beads. Whole adapter/primer orders, sample-index architecture and occupied landing remain unassembled; no canonical kit shell is filled in. This is not the preceding CoP-only Tn5/five-cycle/qPCR branch.')
 step('10 · Quantify and allocate the selected NovaSeq PE150 library','library',
      'Use Qubit and physically allocate library for Illumina NovaSeq paired-end150. Untransferred stocks, saved input and discarded workup fractions remain distinct in the full graph. Exact index cycles and complete read-primer landing are not inferred from the platform label; contact calling and interaction filtering are subsequent computational analyses.')
 return w


def render_page():
 from page import head,caveat,table
 from chemdraw import panel
 from protocol_views import assemble_page,WorkflowSection
 g=protocol_graph()
 return assemble_page(g,[head('HiCoP — column-selected accessible chromatin contacts'),
 '<main class="wrap" data-protocol-complete="true"><h1>HiCoP</h1><p>HiCoP combines contact ligation with silica-column enrichment of protein-free chromatin fragments. Biotin capture then retains contact-library DNA for adapter addition, PCR and paired-end sequencing.</p><p><a href="https://doi.org/10.1186/s13072-020-00348-6">Zhang et al., Epigenetics &amp; Chromatin (2020)</a> · <a href="01_hicop.html">Research note and evidence scope</a></p>',
 caveat('<strong>Partial molecular declaration from the published HiCoP procedure.</strong> Complete genomic contact products, occupied ends, exact adapter/primer bodies and read-primer landing sites remain unassembled. Column and affinity selection do not establish exclusive regulatory contacts. The intended substrate A-tail view below is inferred in an unresolved genomic context.'),
 '<h2>Preparation</h2><ol><li>Digest 10⁷ source-prepared crosslinked cells with MboI, fill with biotin-labelled dCTP and join contacts with T4 ligase.</li><li>Sonicate in 400 µl TE. Save 40 µl as input and column-select the remaining 360 µl before de-crosslinking.</li><li>Elute 40 µl, treat with RNase A and proteinase K, reverse crosslinks and purify DNA into 50 µl EB; retain an actual Qubit allocation.</li><li>Capture DNA on prepared C1 streptavidin beads and wash. Retain bead-associated DNA for end repair/dA-tailing and adapter addition.</li><li>Amplify 13–19 cycles, select with 0.55–0.75× VAHTS beads, quantify and allocate the library for sequencing.</li></ol>',
 '<h2>Step by step</h2><p>INFERRED — these local ideal molecule classes explain the selected source operations. Filled MboI ends and the derived junction are conditional examples; complete genomic partners, occupied biotin/end geometry and library finishing remain unassembled.</p>',
 workflow_panel(molecular_walkthrough(g),caption='Contact formation, pre-decrosslink column selection, biotin capture and source library continuation'),
 '<h2>Known molecular parts</h2>',table(('Part','Role and limit'),(('Biotin-labelled dCTP','Source fill-in nucleotide and affinity handle; exact modified atom/linker and occupied sites unassembled.'),('Silica column','Physical enrichment occurs before crosslink reversal. Excluded material and saved input remain separate.'),('C1 streptavidin beads','5 µl at 10 mg/ml, prewashed and resuspended in 50 µl binding buffer; retained DNA proceeds to library finishing.'),('Illumina primer pair','Both PCR functional classes are explicit; whole bodies, sample-index architecture and occupied sites remain unresolved.'))),
 panel(conditional_adapter_contact(g.steps["adapter_ligation"].geometry.scenes[0]).rows(),
       caption='INFERRED — intended 3′ dA ends and a conditional compatible donor'),
 '<h2>Read setup</h2><p>Illumina NovaSeq, paired-end 150 bases. Exact read-primer sites, index cycles and complete library molecules remain unresolved. No physical sample pool is invented.</p>',
 '<h2>Source boundary</h2><p>The defining article contrasts OCEAN-C’s FAIRE selection with HiCoP’s silica-column selection. This comparison is qualified to the HiCoP article; OCEAN-C’s full original was not reviewed. CoP-only accessibility, its Tn5/HiSeq alternatives and its five-cycle/qPCR workflow are not merged into the selected HiCoP preparation. The upstream fixation allocation remains unresolved. HiCoP specifically delegates end repair and dA tailing to Rao et al. 2014 Extended Experimental Procedures steps 42–51. Rao’s subsequent indexed-adapter ligation and PCR recipe does not identify the exact oligos used in HiCoP.</p>',
 '<details><summary>Full molecular workflow, physical fractions and unresolved chemistry</summary>',WorkflowSection('Source-qualified molecular workflow'),'</details></main>'])

if __name__=='__main__':selftest()
