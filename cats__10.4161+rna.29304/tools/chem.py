"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,revcomp,feature,complement_segments
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g,key,x,label):
 y,a=split(g,key,x,('Retained preparation after source assay allocation; assay amount unassigned',label));g.mark_terminal(Terminal(a.id,Disposition.QC,'Separate analytical material; no implicit return to preparation.'));return y

def switched_reference():
    """Representative switched first strand derived from the Fig. 2 control."""
    insert = "TCACCGGGTGTAAATCAGCTTG"
    return Construct([
        Segment("RT handle", DT_BODY),
        Segment("anchored RT primer", "T" * 30 + revcomp(insert[-1]), inferred=True),
        Segment("copied cel-miR-39", revcomp(insert[:-1]), inferred=True),
        Segment("selected switching junction", "CCC", inferred=True),
        Segment("copied TSO body", revcomp(TSO_BODY), inferred=True),
    ], "Representative switched first cDNA")


def strand_scene(reference):
    scene = Scene()
    scene.strand("cDNA", list(reference), label=reference.name)
    return scene


def pcr(g, precursor, reference):
    # Figure 2A and Methods use opposite names for the same two oligos.
    p5 = Construct([Segment("P5 arm", P5), Segment("TSO landing", TSO_BODY[:21])],
                   "P5 primer (Methods reverse)")
    p7 = indexed_forward()
    f = g.input("pcr_p0", p5.name, K.OLIGO, state=p5)
    r = g.input("pcr_p1", p7.name, K.OLIGO, state=p7)
    enzyme = g.input("pcr_enzyme", "Qiagen Taq PCR master mix", K.CATALYST)
    for identifier, primer, stock, overlap, name in (
        ("pcr_first_copy", p5, f, len(TSO_BODY[:21]), "P5-initiated second cDNA"),
        ("pcr_index_copy", p7, r, len(DT_BODY), "P7-initiated indexed strand"),
        ("pcr_duplex_copy", p5, f, len(PCR_R), "Representative indexed duplex"),
    ):
        extension = PrimerExtension(reference, primer, overlap,
                                    "Selected copy in the same PCR using the source primer 3′ end.")
        reference = extension.product(name)
        state = reference if identifier == "pcr_duplex_copy" else strand_scene(reference)
        product = g.product(identifier + "_product", name + "; reaction companions remain",
                            K.MOLECULAR, state=state, chemical_state=reference)
        g.react(identifier, name, S.EXTENSION,
                ((precursor, R.TEMPLATE), (stock, R.STRUCTURAL), (enzyme, R.CATALYST)),
                (product,), geometry=extension)
        precursor = product
    geometry = PCRGeometry.exact(
        reference, PCRPrimer(p5.name, p5.top()), PCRPrimer(p7.name, p7.top()),
        statement="Both full primer sites are present in the representative derived duplex.",
    )
    product = g.product("pcr_product", "Amplified duplex class with reaction companions",
                        K.MOLECULAR, state=reference)
    g.react("pcr", "Accumulate indexed duplexes in the same source 100 µl PCR",
            S.PCR,
            ((precursor, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
             (enzyme, R.CATALYST)), (product,), geometry=geometry)
    return product


def finish(g,x,reference,limitation):
 if sp.locate(reference, CUSTOM_PRIMER, min_anneal=len(CUSTOM_PRIMER.seq)) is None:
  raise ValueError('Figure S4 custom primer does not pair across the selected control library')
 lib=g.product('library','Source recovered sequencing preparation with selected control sequence',
               K.LIBRARY,state=x.state,inferred=True)
 g.react('library_identity','Source recovered sequencing library',S.GENERIC,
         ((x,R.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib,SequencingPlan(library=reference, primers=(CUSTOM_PRIMER,),
                              acquisition='unspecified', limitation=limitation))
 g.add_source_item(SourceItem('pending','Full source-specific substrate/adapter/end/read geometry and historical kit originals','Selected original scope only; ordinary unresolved work is not confirmed source absence.'))
 return g

from illumina import P5,P7,TRUSEQ_READ2,TRUSEQ_SMALL_RNA_RA5
SOURCE='Published2014PMC4179956main68–82/154–166 and actualpublishedSI FigS1–S4/oligopatterns;twooriginals. Selected optimized5primeBiotin TSO8, not all TSO blocking controls. RNA/DNA are branches ofone method.'
DT_BODY=TRUSEQ_READ2[13:]
TSO_BODY=TRUSEQ_SMALL_RNA_RA5
PCR_F=P7+'CGTGAT'+TRUSEQ_READ2
PCR_R=P5+TSO_BODY[:21]
CUSTOM_SEQ=TSO_BODY+'GGG'
CUSTOM_PRIMER = sp.SeqPrimer('Read 1', 'Figure S4 CATS custom primer', CUSTOM_SEQ)
def dt_primer():
 s=Scene();s.strand('one-base anchoredRTprimer',[Segment('source adapter',DT_BODY),Segment('source dT30','T'*30),Segment('sourceVanchor','V',placeholder=True)]);return s

def blocked_tso():
 s=Scene();s.strand('source TSO8',[Segment('source DNA adapter body',TSO_BODY),Segment('source RNA guanosines','GGG',note='Exact source3prime rGrGrG, not three DNA dGs')],mod5='Biotin');return s

def indexed_forward():
 return Construct([
     Segment("P7 arm", P7),
     Segment("six-base sample index", "CGTGAT",
             feature=feature("cats_sample_index", "sample_index", "fixed")),
     Segment("Read 2 body", TRUSEQ_READ2),
 ], "P7 primer (Methods forward)")

def graph_for_template(template,rt_aliquot=1):
 if template not in {'RNA','DNA'}:raise ValueError('Explicit source RNA/DNA branch required')
 if rt_aliquot not in {1,10}:raise ValueError('Source permits1ul or10ul RT aliquot; actual chosen route required')
 g=ProtocolGraph('CATS — source '+template+' selected optimized route',authority=SOURCE,representation='published_instance')
 x=g.input('template','Source short '+template+' input; selected1ng synthetic control branch, exact molecule preparation unassembled; native plasma/longfragment branches separate',K.MOLECULAR,primary=True)
 x=op(g,'tail',x,('Source E.coliPAP/1xPAPbuffer/RNaseinhibitor10U/0.1mMATP37C10min;65C20min inactivation' if template=='RNA' else 'SourceTdT/1xTdTbuffer/0.1mMdATP37C30min;70C10min inactivation'),S.TAILING,('SourceE.colipolyApolymerase' if template=='RNA' else 'Source terminaldeoxynucleotidetransferase'))
 primer=g.input('rt_primer','Source0.1uM anchoredpoly-dT primer for1nginput;5pguses0.001uM separately',K.OLIGO,state=dt_primer());enzyme=g.input('smartscribe','Source single SmartScribeRT addition1ul withFirstStrandbuffer,dNTP/DTT/RNaseinhibitor; subsequentlyretained duringTSOincubation',K.CATALYST);y=g.product('first_copy','Source first-copy DNA/inputtemplate/unextendedprimers/reagents; co-retainedSmartScribe tracked as separate same-tube component; variable terminal bases predominantlyC, not inventedexactCCC',K.MOLECULAR)
 retained=g.product('retained_smartscribe','Same-tube SmartScribe component retained afterfirst15min;notphysicalfractionornewenzymeaddition',K.CATALYST)
 g.react('first_synthesis','Source1ul tailedtemplate+2.5ul1xRTbuffercontaining20%DMSO+1ulprimer;72C2min/42C1min BEFOREenzyme master mix;42C15min',S.REVERSE_TRANSCRIPTION if template=='RNA' else S.EXTENSION,((x,R.TEMPLATE),(primer,R.STRUCTURAL),(enzyme,R.CATALYST)),(y,retained,))
 reference = switched_reference()
 tso=g.input('tso','Source later1ul10uM5primeBiotinTSO8; three3primeRNAguanosines; no5primeblockedbiotintemplate added',K.OLIGO,state=blocked_tso())
 x=g.product('ts_product','Template-switched and unswitched first-copy DNA plus original templates, oligos, enzyme and other products',
             K.MOLECULAR,state=strand_scene(reference),chemical_state=reference)
 g.react('switch','Source addTSO AFTERfirst15min;another42C15min;70C10min inactivation',S.TEMPLATE_SWITCHING,((y,R.TEMPLATE),(tso,R.STRUCTURAL),(retained,R.CATALYST)),(x,))
 used = g.product('rt_transfer_0', f'Source {rt_aliquot} µl RT product to PCR',
                  K.MOLECULAR, state=strand_scene(reference), chemical_state=reference)
 rest = g.product('rt_transfer_1', 'Untransferred RT stock', K.MOLECULAR)
 g.react('rt_transfer', 'Transfer the source RT aliquot to PCR', S.SPLIT,
         ((x, R.TEMPLATE),), (used, rest))
 g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                          'Untransferred RT stock volume and fate are open.'))
 x=pcr(g, used, reference)
 x=cleanup(g,'column',x,'SourceQIAquickPCRPurification column cleanup; small-empty/concatemer products not declared absent')
 x=cleanup(g,'gel',x,'Source preparative4%agarose/PureLinkGelExtraction fornext-generationsequencing;actualsizewindowunassembled')
 x=assay(g,'bioanalyzer',x,'Separate sourceAgilentHighSensitivityDNAQC aliquot')
 reference = x.state
 x = op(g, 'dilute_for_denaturation', x, 'Dilute the library to 5 nM before denaturation',
        S.GENERIC, 'Library dilution; diluent composition unresolved', state=reference)
 alkali = g.input('loading_naoh', '0.2 N NaOH for five minutes', K.CONDITION)
 strands = []
 loading = Scene()
 for key, parts in (('forward', list(reference)),
                    ('reverse', complement_segments(list(reference)))):
  scene = Scene()
  scene.strand(key, parts, label='Representative separated library strand')
  loading.strand(key, parts, label='Representative unpaired library strand')
  strands.append(g.product('loading_'+key, 'Library '+key+' strand class', K.MOLECULAR,
                           state=scene))
 g.react('denature_load', 'Alkaline-denature the diluted library', S.STRAND_SEPARATION,
         ((x, R.TEMPLATE), (alkali, R.CONDITION)), strands)
 dilution = g.input('loading_dilution', 'Final dilution to 11 pM', K.CONDITION)
 x = g.product('loading_library', 'Diluted denatured library before MiSeq loading',
               K.MOLECULAR, state=loading)
 g.react('dilute_to_load', 'Dilute the denatured library shortly before MiSeq loading',
         S.GENERIC, (*((strand, R.TEMPLATE) for strand in strands), (dilution, R.CONDITION)), (x,),
         changes_molecule=False)
 return finish(g,x,reference,'SourceMiSeqReagentKit50cycles run77cycles; customDNAsequencingprimer '+CUSTOM_SEQ+' fromSI FigS4, not an arbitraryrepair ofstandardprimer. Exact index cycles, read mask and distribution of switching junctions remain open. FigS4 dualTSO8ACA methodseparate, not selected. Nativeplasma/Mg-fragmentedRNA PNKenhancement andDNA95C5min denaturation branchesnotautomaticallyappliedtosyntheticcontrol. NoUMI assigned; CGTGATfixedsampleindex distinctfromnontemplatedC/Gswitchingbases.')
def protocol_graph():return graph_for_template('RNA')
def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();r=protocol_graph();d=graph_for_template('DNA',10);c('RNAcopies useRT, DNAcopy usesextension', (r.steps['first_synthesis'].kind,d.steps['first_synthesis'].kind),(S.REVERSE_TRANSCRIPTION,S.EXTENSION));c('TSO followsfirstcopy',r.steps['switch'].inputs[0].material,'first_copy');c('SmartScribeexternalstockaddedonceandretainedforTS',sum(i.material=='smartscribe' for step in r.steps.values() for i in step.inputs)==1 and r.steps['switch'].inputs[2].material=='retained_smartscribe',True);c('SmallRTaliquotretainsstock','rt_transfer_1' in r.terminals,True);c('TSO8 retains5primeBiotin',blocked_tso().strands['source TSO8'].mod5,'Biotin');c('Remaining source limits prevent full publication',bool(r.publication_problems()),True)
 src=Source(sources_root()/'cats__10.4161+rna.29304'/'rna.29304_PMC4179956.xml.txt','Publishedmain162wholePCRprimerbodies')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());c('BothwholePCRprimerssourceexact',all(x in t for x in (PCR_F,PCR_R)),True)
 si=Source(sources_root()/'cats__10.4161+rna.29304'/'rna.29304_supp_rna-11-817-s01.pdf.txt','PublishedSI TSO8/FigS4')
 if have(c,si,label='PublishedSI'):
  t=''.join(si.path.read_text().split());c('WholeBiotinTSOwith3RNAguanosinessourceexact','Biotin-'+TSO_BODY+'rGrGrG' in t,True);c('Customprimerliteralverified',CUSTOM_SEQ.lower() in t.lower(),True)
 c.report()
if __name__=='__main__':selftest()
