"""Source-qualified public preparation with partial molecular detail; no full source/absence audit."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, protocol_graph_panels, revcomp
from illumina import P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ1, TRUSEQ_READ2
from seqprimers import TRUSEQ, locate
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
  y=self.g.product(k+'_library',label,K.LIBRARY,state=self.x.state)
  instrument=self.g.input(k+'_sequencer', platform, K.CONDITION)
  self.g.react(k+'_loading','Actual sequencing loading contribution',S.GENERIC,
               ((self.x,R.TEMPLATE),(instrument,R.CONDITION)),(y,),changes_molecule=False)
  self.g.sequence(y,SequencingPlan(
      library=y.state, primers=(TRUSEQ["R1"], TRUSEQ["R2"]),
      acquired_roles=tuple(reads), read_lengths=reads,
      limitation="This inferred molecule represents the dominant adapter architecture observed in "
                 "the sampled K562-HiCoP2 run. Zhang et al. name neither the adapter kit nor the "
                 "PCR primer orders ('Illumina primers'), and do not report an index read."
  ));return y

RAO_END_PREP = ("Rao et al. 2014, Extended Experimental Procedures pp. S32–S33, "
                "steps 42–51; delegated by Zhang et al. HiCoP Methods")
READ_THROUGH_SOURCE = (
    "K562-HiCoP2, GSM4287674/SRR10982079 paired read-through and "
    "Illumina Adapter Sequences, TruSeq Single Indexes, Index Adapter 4"
)
RAO_FILL_IN = ("Rao et al. 2014, Extended Experimental Procedures step 14 (fill-in master mix: "
               "biotin-14-dATP, dCTP, dGTP, dTTP, Klenow); HiCoP is 'a modification of the HiC "
               "procedure [17]' and labels with biotin-dCTP instead")
RUN_INDEX = "TGACCA"
READ2_BINDING = revcomp(TRUSEQ_READ2)
PCR_PRIMER_EXCEPTIONS = {
    "pcr": "Zhang et al., published HiCoP Methods, JATS line 143, identifies the "
           "13–19-cycle amplification reagents as Illumina primers. Zhang et al. do not name the adapter kit or print the PCR primer "
           "orders, and the read-through cannot tell whether the TGACCA index came from the "
           "adapter or a PCR primer. "
           "Matched reads support the output arms and sequencing primer sites. "
           "The Rao delegation covers end repair and dA tailing.",
}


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
 if stage == "repaired":
  scene.note("top", "The delegated end repair can remove biotin from unligated fragment ends. "
                    "The internal contact label stays within the illustrated fragment.")
 if stage == "tailed":
  for strand in ("top", "bottom"):
   scene.ligation_end(strand, f"{strand} 3′ dA", kind="cohesive", polarity="3-prime",
                      owner="substrate", text="intended 3′ dA")
 return scene


def intended_atail_scene():
 return finishing_scene("tailed")


def adapter_geometry(substrate, stock):
 return AdapterLigationGeometry.known(
     "cohesive", substrate, stock,
     statement="The source end preparation produces opposed 3′ dA ends. A compatible "
               "TruSeq 3′ dT contact is inferred from the matched library read-through "
               "and the manufacturer’s A-tailed single-index geometry. Zhang et al. do not name the adapter kit.",
 )


AUTHORITY='Published2020 PMC7329539 mainMethods141–143/Results67–71 and actualFig1PDFp2/Fig3p5; publishedMOESM1DOCXcaptions/roles. Sourcequalified HiCoP contact/column route only, not CoP-only Tn5/HiSeq or unpublished/preprint defaults.'

def protocol_graph():
 g=ProtocolGraph('HiCoP source-qualified K562 accessible-contact library',authority=AUTHORITY,representation='published_instance')
 cells=g.input('crosslinked_cells','Actual source-prepared10^7 crosslinkedK562cells; upstream fixation/lysis allocation unassembled for selectedHiCoP',K.BIOLOGICAL,primary=True,chemical_state={'source':'HiCoPMethods143crosslinkedcells','upstream':'No silentCoP2percent ormouse1percentfixationrecipe inheritance'})
 b=T(g,cells)
 g.add_source_item(SourceItem('selection_boundary','Main67–71/Fig1/3 distinguishes OCEAN-C FAIRE enrichment from HiCoP silica-column purification of protein-free sonicated contact fragments.','Physical selection boundary retained; no exclusiveaccessiblecontact specificity claimed. OCEAN-C is a separate organic-extraction workflow. Its adapter and PCR procedure is not inherited.'))
 g.add_source_item(SourceItem('branch_scope','SelectedHiCoPMethods143: NovaSeqPE150/13–19PCRcycles/0.55–0.75xbeads.','PrecedingCoP-seqNGSsection Tn5/5cycleqPCR/HiSeq alternatives not merged; no actualHiCoPqPCRaliquot orTn5addition invented.'))
 b.op('mboi_digest','Cut cross-linked chromatin with MboI',(b.inp('mboi','ActualMboI enzyme',K.CATALYST,R.CATALYST),),kind=S.DIGESTION)
 supplies=g.input('fill_supplies','Fill-in supplies: biotin-dCTP (Zhang et al.) with polymerase and unlabelled dNTPs following the cited Hi-C fill-in (Rao et al. 2014 step 14)',K.MOLECULAR,source=RAO_FILL_IN)
 pol=g.product('fill_polymerase','INFERRED — Klenow fragment (DNA polymerase I large fragment), as in the cited Rao et al. 2014 fill-in; Zhang et al. do not name the polymerase',K.CATALYST,inferred=True,source=RAO_FILL_IN)
 bio=g.product('biotin_dctp','Biotin-labelled dCTP (Zhang et al.; catalogue product and linker length not stated)',K.MOLECULAR,chemical_state={'nucleotide':'biotin-labelled dCTP','meaning':'Affinity handle; not sampleindex/UMI','attachment':'Source name alone does not define exact modified atom/linker'})
 other=g.product('fill_other','INFERRED — unlabelled dATP, dGTP and dTTP, as in the cited Rao et al. 2014 fill-in with the biotin label moved to dCTP',K.MOLECULAR,inferred=True,source=RAO_FILL_IN)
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
 g.react('cop_select','Select contact fragments on the silica column before reversing cross-links',S.SELECTION,((b.x,R.TEMPLATE),(column,R.SELECTION)),(captured,flow));g.discard(flow,'Actualnonselectedcolumnfraction; noperfectaccessibilityclaim');b.x=captured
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
 g.react('biotin_capture','Capture biotin-bearing DNA on streptavidin beads',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(support,R.SELECTION)),(bound,unbound));g.discard(unbound,'Actualnonselectedcapturesupernatant, notperfectbiotinpurity');b.x=bound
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
 tip = Segment("Compatible 3′ dT", "T", inferred=True)
 stock.strand("Adapter candidate", (role("Adapter body (kit not named by Zhang et al.)"), tip),
              label="Compatible TruSeq donor window")
 stock.ligation_end("Adapter candidate", tip.name, kind="cohesive",
                    polarity="3-prime", owner="adapter")
 ligation_source = "Zhang et al., Published HiCoP Methods, HiCoP procedure line 143"
 ad = g.input("adapters", "Adapter stock used for HiCoP; full orders open",
              K.ADAPTER, state=stock, source=READ_THROUGH_SOURCE)
 ligation = g.input("adapter_ligation_supplies", "HiCoP adapter joining supplies",
                    K.MOLECULAR)
 tailing_view = b.x.state
 contact_body = tailing_view.strands["top"].segs[:-1]
 left_dT = Segment("dT beside the left genomic flank", revcomp(tailing_view.strands["bottom"].segs[-1].top),
                   "r1", inferred=True)
 right_dA = tailing_view.strands["top"].segs[-1]
 left_stem = Segment("Inferred proximal Read 1 arm", TRUSEQ_READ1[-13:-1], "r1", inferred=True)
 right_stem = Segment("Inferred proximal Read 2 arm", READ2_BINDING[1:13], "r2", inferred=True)
 ligated_parts = (role("Distal left adapter arm"), left_stem, left_dT, *contact_body,
                  right_dA, right_stem, role("Distal right adapter arm"))
 ligated_scene = Scene.duplex(
     ligated_parts, label="Inferred contact DNA with compatible proximal adapter stems",
     unpaired=tuple(part.name + "'" for part in ligated_parts if part.is_role_token()),
 )
 ligated_scene.mark("top", contact_body[1].name, "Retained biotin-bearing contact region")
 ligated_scene.note("top", "Compatible local geometry follows the source dA treatment "
                    "and the matched read-through. Zhang et al. do not name the adapter kit.")
 ligated = g.product("adapter_ligation_product", "Adapter-bearing PCR precursor",
                     K.MOLECULAR, state=ligated_scene, inferred=True, source=READ_THROUGH_SOURCE)
 g.react("adapter_ligation", "Ligate adapters to the prepared DNA fragments", S.LIGATION,
         ((b.x, R.TEMPLATE), (ad, R.STRUCTURAL), (ligation, R.STRUCTURAL)), (ligated,),
         geometry=adapter_geometry(b.x.state, ad.state), source=ligation_source)
 b.x = ligated
 pcr=g.input('pcr_supplies','PCR supplies (Zhang et al.: "Illumina primers"; polymerase and kit not named)',K.MOLECULAR)
 f=g.product('pcr_forward','Forward Illumina PCR primer (sequence not printed by Zhang et al.)',K.OLIGO);r=g.product('pcr_reverse','Reverse Illumina PCR primer (sequence not printed by Zhang et al.)',K.OLIGO);cat=g.product('pcr_enzyme','PCR polymerase (not named by Zhang et al.)',K.CATALYST);nt=g.product('pcr_nt','dNTPs for PCR',K.MOLECULAR);buff=g.product('pcr_other','PCR buffer',K.MOLECULAR)
 g.react('pcr_inventory','PCR components from the same supplies',S.GENERIC,((pcr,R.TEMPLATE),),(f,r,cat,nt,buff),changes_molecule=False)
 cycle_program=g.input('hicop_pcr_cycles','13–19 amplification cycles; sample-specific count open',
                       K.CONDITION,source=ligation_source)
 # Carry the observed proximal adapter regions and contact fragment from
 # the ligated precursor. Raw read-through scopes the inferred distal arms
 # and index to this deposited run; it does not identify the PCR oligo orders.
 _, proximal_left, retained_dT, flank_a, core, flank_b, retained_dA, proximal_right, _ = (
     b.x.state.strands["top"].segs
 )
 copied_contact = Construct((
     Segment("P5 region", TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)], "p5", inferred=True),
     Segment("Read 1 primer region", TRUSEQ_READ1[:-13], "r1", inferred=True),
     proximal_left, retained_dT, flank_a, core, flank_b, retained_dA, proximal_right,
     Segment("Read 2 primer region", READ2_BINDING[13:], "r2", inferred=True),
     Segment("Sample index", RUN_INDEX, "cbc", inferred=True,
             feature=feature("hicop_sample_index", "sample_index", "fixed")),
     Segment("P7 complement", P7_RC, "p7", inferred=True),
 ), name="Inferred K562-HiCoP2 library")
 b.op('pcr','Amplify the adapter-bearing contact DNA',((f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),(nt,R.STRUCTURAL),(buff,R.STRUCTURAL),(cycle_program,R.CONDITION)),kind=S.PCR,state=copied_contact,geometry=PCRGeometry.unavailable(b.x.state,reason=PCR_PRIMER_EXCEPTIONS["pcr"]),
      source=ligation_source + "; " + READ_THROUGH_SOURCE)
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
 b.library('hicop','Size-selected HiCoP library','Illumina NovaSeq',{'Read 1':150,'Read 2':150})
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
 library = g.materials["hicop_library"].state
 plan = g.sequencing["hicop_library"]
 c("The retained PCR molecule is the sequencing library",
   plan.library is g.materials["pcr_product"].state and plan.library is library, True)
 c("Both reconstructed arms carry their observed bases and surround the MboI contact",
   (library.top().startswith(TRUSEQ_P5_FULL),
    library.top().endswith(READ2_BINDING + RUN_INDEX + P7_RC),
    "GATCGATC" in library.top()), (True, True, True))
 c("Read 1 and Read 2 enter opposite ends of the retained contact fragment",
   tuple((site.strand, site.free5) for site in (locate(library, primer) for primer in plan.primers)),
   (("bottom", 0), ("top", 0)))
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


def render_page():
    from page import head, caveat
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    g = protocol_graph()
    plan = g.sequencing['hicop_library']
    readout = SequencingReadout(
        'hicop_library',
        caption='Inferred retained K562-HiCoP2 library (SRR10982079)',
        note='Mate read-through supports the two arms and the six-base TGACCA interval. '
             'The HiCoP method reports paired 150-base NovaSeq reads.',
        reads=(
            SourceRead('Read 1', plan.read_lengths['Read 1'], 'Genomic sequence from one fragment end', 'include'),
            SourceRead('Read 2', plan.read_lengths['Read 2'], 'Genomic sequence from the opposite fragment end', 'include'),
        ),
    ).render(g)
    return assemble_page(g, [
        head('HiCoP — column-selected accessible chromatin contacts'),
        '<main class="wrap" data-protocol-complete="true"><h1>HiCoP</h1>'
        '<p>HiCoP combines contact ligation with silica-column enrichment of protein-free chromatin fragments.</p>'
        '<p><a href="https://doi.org/10.1186/s13072-020-00348-6">Zhang et al., Epigenetics &amp; Chromatin (2020)</a> · '
        '<a href="01_hicop.html">Research note and evidence scope</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        caveat('Silica-column selection takes place before crosslink reversal. Biotin affinity and column enrichment leave possible nonspecific products.'),
        '<h2>How the reads are built</h2>',
        '<p>MboI digest and fill-in place the biotin handle before proximity ligation. After shearing, '
        'the silica column enriches contact-bearing chromatin. Cross-links are then '
        'reversed, and streptavidin selects DNA carrying the fill-in label. End '
        'preparation, adapter ligation, PCR and size selection produce the library.</p>',
        protocol_graph_panels(
            g, collapse_precursors=True,
            first_view=(('contact_join_product', 'joining_template'),
                        ('sonicate_product', 'contact_wash_kept'),
                        ('column_bound', 'column_input'),
                        ('biotin_bound', 'dna_qc_remainder'),
                        ('tailed_contacts', 'repair_wash_kept'),
                        ('adapter_ligation_product', 'tail_wash_kept'),
                        ('pcr_product', 'adapter_ligation_product'),
                        ('size_select_kept', 'pcr_product')),
        ),
        readout,
        '<details><summary>Read evidence and source scope</summary>',
        '<p>The inferred library matches phased read-through in the sampled '
        '<a href="https://www.ebi.ac.uk/ena/browser/view/SRR10982079">K562-HiCoP2 archive</a>. '
        'The two biological reads support the arrangement in this library. '
        'Zhang et al. do not name the adapter kit or print the PCR primers, so reads cannot show whether the index came from the adapter or from PCR.</p>',
        '<p>The upstream fixation allocation remains open. Rao et al. Extended Experimental Procedures steps 42–51 supply end repair and dA tailing only. '
        'The preceding CoP-only accessibility, Tn5, HiSeq and qPCR procedures describe a separate route.</p></details>',
        '</main>',
    ])


if __name__ == '__main__':
    selftest()
