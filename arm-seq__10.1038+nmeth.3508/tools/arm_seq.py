"""ARM-seq with source-qualified NEBNext small-RNA library transitions."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, panel, protocol_graph_panels, revcomp
import illumina as il
from pcr import PCRGeometry, PrimerExtension
from protocol_model import molecule, role
from protocol_graph import (ProtocolGraph, MaterialKind, InputRole, StepKind,
                            Terminal, Disposition, SequencingPlan, DetailView, AnnotationSlot)
from protocol_views import assemble_page
from page import head, info
PAGE_FILE="arm-seq.html"
SOURCE = 'Cozen et al. 2015 doi:10.1038/nmeth.3508, Methods Treatment of RNA with AlkB; library preparation'
KIT_HISTORY = (
    "https://www.yumpu.com/en/document/view/11511314/"
    "manual-nebnext-multiplex-small-rna-library-prep-set-for-illumina-"
)
KIT_SEQUENCE = "https://s3.amazonaws.com/pr-journal/77pfw26.pdf"
AUTHORS_PROTOCOL = "https://escholarship.org/uc/item/5h07t9bb"
KIT_AUTHORITY = (
    "NEB E7300S/L vendor manual v1.2 (January 2013) pp. 4–6, "
    "v5.0 (May 2018) p. 18 oligo table; Hrabeta-Robinson et al. 2017, §§2.5 and 3.6"
)
BOUNDARY = (
    "The 2015 authors name NEBNext Small RNA Library Prep. The 2013 NEB manual and "
    "the authors’ detailed 2017 protocol support the workflow. The 3′ adapter and "
    "SR RT-primer bodies are inferred from the same product family’s sequence table. "
    "Exact 2015 kit edition, 5′ adapter body, PCR primer assignments and run lengths remain open."
)
RNA = role("Selected small RNA with unassigned sequence")
ADAPTER_3 = Segment("NEBNext 3′ SR adapter", il.TRIM_SEEN_IN_READ1[:21], inferred=True)
RT_PRIMER = Segment("NEBNext SR RT primer", revcomp(ADAPTER_3.top), inferred=True)
ADAPTER_5 = role("Historical NEBNext 5′ RNA adapter; body open")


def adapter_primed_rna(ligated, primer, excess_adapter, *, adapter5=None):
    leading = adapter5.segs if adapter5 is not None else ()
    parts = (*leading, *ligated.segs)
    recipient, adapter3 = ligated.segs
    scene = Scene()
    scene.strand("ligated RNA", parts, mod3=ligated.mod3,
                 mod5=adapter5.mod5 if adapter5 is not None else ligated.mod5)
    scene.anneal("retained primer", [primer], to="ligated RNA",
                 pair=(primer.name, adapter3.name))
    scene.junction("ligated RNA", recipient.name, adapter3.name, "3′ adapter ligation")
    if leading:
        scene.junction("ligated RNA", leading[-1].name, recipient.name, "5′ adapter ligation")
    scene.strand("excess adapter", excess_adapter.segs, label="Excess 3′ adapter",
                 mod5=excess_adapter.mod5, mod3=excess_adapter.mod3)
    scene.anneal("blocking primer", [primer], to="excess adapter",
                 pair=(primer.name, excess_adapter.segs[0].name))
    return scene


def ligation_adapter(*, five_prime=False):
    segment = ADAPTER_5 if five_prime else ADAPTER_3
    scene = Scene()
    scene.strand("adapter", [segment], label="INFERRED — kit-family RNA adapter",
                 mod5="" if five_prime else "rApp", mod3="OH" if five_prime else "NH2")
    scene.ligation_end("adapter", segment.name, kind="single-strand",
                       polarity="3-prime" if five_prime else "5-prime", owner="adapter")
    return scene


def protocol_graph():
    g=ProtocolGraph('ARM-seq — matched treatment and control library preparations',authority=SOURCE+'; associated author manuscript, whole VOR equivalence not established',representation='published_instance')
    source=g.input('source_rna','Actual selected bulk RNA sample stock; transcript/modified-site identities and total stock amount unassigned',MaterialKind.MOLECULAR,primary=True)
    treated=g.product('treated_input','RNA selected for AlkB treatment',MaterialKind.MOLECULAR)
    control=g.product('control_input','Separate RNA selected for the matched storage-buffer control',MaterialKind.MOLECULAR)
    remaining=g.product('source_stock','Unallocated source RNA stock class; amount/presence unassigned, not claimed discarded',MaterialKind.MOLECULAR)
    allocation = g.input('source_allocation_amount', '50 µg RNA for each of the matched preparations',
                         MaterialKind.CONDITION)
    g.react('source_allocate', 'Allocate matched RNA inputs before treatment', StepKind.SPLIT,
            ((source, InputRole.TEMPLATE), (allocation, InputRole.CONDITION)),
            (treated, control, remaining))
    g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Source stock outside selected matched preparations; amount/fate unassigned'))
    for prefix,template in (('treated_',treated),('control_',control)):
        def reagent(key,label,kind=MaterialKind.MOLECULAR,role=InputRole.STRUCTURAL):
            return(g.input(prefix+key,label,kind),role)
        def op(key,label,kind,extras=(),chemical_state=None):
            nonlocal template
            product=g.product(prefix+key+'_product','Actual '+label+' material; whole occupied molecules, recovery and residual modification fractions unassigned',MaterialKind.MOLECULAR,chemical_state=chemical_state)
            options = {'changes_molecule': False} if kind == StepKind.GENERIC else {}
            g.react(prefix+key,label,kind,((template,InputRole.TEMPLATE),)+tuple(extras),(product,), **options)
            template = product
        def cleanup(key,label,extras=(),*,source=None):
            nonlocal template
            retained = g.product(prefix + key + '_kept',
                                 'Actual retained ' + label + ' material; purity/recovery unassigned',
                                 MaterialKind.MOLECULAR, state=template.state,
                                 inferred=template.inferred, chemical_state=template.chemical_state)
            waste=g.product(prefix+key+'_waste','Actual removed '+label+' fractions',MaterialKind.WASTE)
            g.react(prefix+key,label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),)+tuple(extras),(retained,waste),source=source);g.discard(waste,'Physical source workup reject, not a quantitative recovery assertion');template=retained
        common=(reagent('iron','Actual 75 µM ferrous ammonium sulfate; molecular cofactor contribution'),reagent('akg','Actual 1 mM alpha-ketoglutarate'),reagent('ascorbate','Actual 2 mM sodium ascorbate'),reagent('bsa','Actual 50 µg/ml BSA carrier'),reagent('reaction_buffer','Actual fresh HEPES-KOH pH8 reaction buffer; 200 µl reaction,37°C100min',MaterialKind.CONDITION,InputRole.CONDITION))
        if prefix=='treated_':
            enzyme=reagent('alkb','Actual 50 µg wild-type E.coli AlkB',MaterialKind.CATALYST,InputRole.CATALYST)
            op('demethylate','Treat RNA with AlkB',StepKind.CHEMICAL_CONVERSION,common+(enzyme,),{'scope':'Source AlkB-sensitive methylation removal, not universal repair or site-by-site DNA mutation prediction'})
        else:
            op('incubate','Incubate the matched RNA control with storage buffer',StepKind.THERMAL_TREATMENT,common+(reagent('storage_buffer','Actual source AlkB storage-buffer contribution, no AlkB enzyme'),),{'scope':'Untreated source control; no demethylation activity assigned'})
        op('stop','Stop the reaction with EDTA and ammonium acetate',StepKind.QUENCHING,(reagent('stop_reagent','Actual source 11 mM EDTA/200 mM ammonium acetate stop-buffer components'),reagent('stop_condition','200 µL stop solution in the same buffer addition',MaterialKind.CONDITION,InputRole.CONDITION)))
        cleanup('phenol_extract', 'Extract RNA with phenol and recover the aqueous fraction',
                (reagent('phenol', 'Phenol extraction reagent'),))
        cleanup('ethanol_precipitate', 'Precipitate RNA with ethanol and retain the pellet',
                (reagent('ethanol', 'Ethanol precipitation reagent'),))
        cleanup('pellet_wash', 'Wash the RNA pellet and remove the wash liquid')
        op('resuspend', 'Resuspend the washed RNA pellet in water', StepKind.GENERIC,
           (reagent('water', 'RNA pellet resuspension water'),))
        cleanup('mirvana','Select RNA shorter than 200 nt with the MirVana kit',(reagent('mirvana_reagent','Actual historical MirVana miRNA Isolation Kit contribution; internal recipe unassembled',MaterialKind.SELECTION,InputRole.SELECTION),))
        cleanup('concentrate','Concentrate the retained small-RNA stock',(reagent('concentration_column','RNA Clean and Concentrate-25 column. The source describes RNA concentrated to 25 µg.',MaterialKind.SELECTION,InputRole.SELECTION),))
        selected=g.product(prefix+'dnase_input','Retained RNA aliquot for DNase treatment',MaterialKind.MOLECULAR)
        stock=g.product(prefix+'small_rna_stock','Nominal remaining15µg source-described small-RNA stock; actual stock origin/yield relationship not normalized',MaterialKind.MOLECULAR)
        dnase_amount = reagent('dnase_input_amount', '10 µg from a source-described 25 µg RNA stock',
                                 MaterialKind.CONDITION, InputRole.CONDITION)
        g.react(prefix+'dnase_allocate', 'Take the RNA aliquot for DNase treatment', StepKind.SPLIT,
                ((template, InputRole.TEMPLATE), dnase_amount), (selected, stock))
        g.mark_terminal(Terminal(stock.id, Disposition.UNRESOLVED,
                                 'Untransferred source RNA stock; no disposal or recovery yield inferred.'))
        template = selected
        op('dnase','Digest DNA in the selected RNA aliquot',StepKind.DIGESTION,(reagent('dnase_enzyme','Actual source DNase I',MaterialKind.CATALYST,InputRole.CATALYST),))
        cleanup('dnase_cleanup','Actual post-DNase column cleanup',(reagent('dnase_column','Actual source RNA column cleanup materials',MaterialKind.SELECTION,InputRole.SELECTION),))
        eligible = Scene()
        eligible.strand("RNA", [RNA], label="INFERRED — selected RNA with ligatable ends", mod5="P", mod3="OH")
        eligible.ligation_end("RNA", RNA.name, kind="single-strand", polarity="3-prime", owner="substrate")
        one=g.product(prefix+'kit_input','Actual 1 µg RNA allocation for historical NEBNext Small RNA Library Prep Kit for Illumina',
                      MaterialKind.MOLECULAR,state=eligible,inferred=True)
        rest=g.product(prefix+'post_dnase_stock','Untransferred post-DNase RNA stock; nominal9µg before unassigned cleanup losses, actual recovered mass unassigned',MaterialKind.MOLECULAR)
        g.react(prefix+'kit_allocate', 'Select the RNA input for library preparation', StepKind.SPLIT,
                ((template, InputRole.TEMPLATE),), (one, rest))
        g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 'Source RNA remaining after allocation; mass unassigned.'))
        template = one
        adapter3 = g.input(prefix + "kit_adapter3", "Inferred NEBNext 3′ SR adapter, 5′ rApp and 3′ amine",
                           MaterialKind.ADAPTER, state=ligation_adapter(), source=KIT_AUTHORITY, inferred=True)
        ligase3 = g.input(prefix + "kit_ligase3", "NEBNext 3′ ligation enzyme mix", MaterialKind.CATALYST)
        joined = molecule("3′-adapted RNA", (RNA, ADAPTER_3),
                          junctions=((RNA.name, ADAPTER_3.name, "3′ adapter ligation"),))
        joined.strands["molecule"].mod5 = eligible.strands["RNA"].mod5
        joined.strands["molecule"].mod3 = adapter3.state.strands["adapter"].mod3
        ligated3 = g.product(prefix + "kit_ligated3", "RNA bearing the NEBNext 3′ adapter with excess adapter present",
                             MaterialKind.MOLECULAR, state=joined)
        g.react(prefix + "kit_ligate3", "INFERRED — ligate the NEBNext 3′ adapter to compatible RNA",
                StepKind.LIGATION, ((one, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL),
                                    (ligase3, InputRole.CATALYST)), (ligated3,),
                geometry=AdapterLigationGeometry.known(
                    "single-strand", one.state, adapter3.state,
                    statement="The inferred adenylated adapter joins the accessible RNA 3′ hydroxyl. "
                              "The distal adapter amine remains on the joined strand."), source=KIT_AUTHORITY)
        primer = g.input(prefix + "kit_rt_primer", "Inferred NEBNext SR RT primer",
                         MaterialKind.OLIGO, state=Construct([RT_PRIMER]), inferred=True, source=KIT_AUTHORITY)
        primed = g.product(prefix + "kit_primed", "Primer-bound adapted RNA with blocked free adapter",
                           MaterialKind.MOLECULAR, state=adapter_primed_rna(
                               ligated3.state.strands["molecule"], primer.state.segments[0],
                               adapter3.state.strands["adapter"]))
        g.react(prefix + "kit_prime", "INFERRED — anneal RT primer and block excess 3′ adapter",
                StepKind.HYBRIDIZATION, ((ligated3, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL)),
                (primed,), source=KIT_AUTHORITY)
        primed.state.ligation_end("ligated RNA", RNA.name, kind="single-strand",
                                  polarity="5-prime", owner="substrate")
        adapter5 = g.input(prefix + "kit_adapter5", "Historical NEBNext 5′ RNA adapter, ordered strand open",
                           MaterialKind.ADAPTER, state=ligation_adapter(five_prime=True), inferred=True)
        ligase5 = g.input(prefix + "kit_ligase5", "NEBNext 5′ ligation enzyme mix", MaterialKind.CATALYST)
        ligated5 = g.product(prefix + "kit_ligated5", "Doubly adapted, RT-primed RNA mixture",
                             MaterialKind.MOLECULAR, state=adapter_primed_rna(
                                 primed.state.strands["ligated RNA"],
                                 primed.state.strands["retained primer"].segs[0],
                                 primed.state.strands["excess adapter"],
                                 adapter5=adapter5.state.strands["adapter"]))
        g.react(prefix + "kit_ligate5", "Ligate the 5′ RNA adapter to compatible 5′ monophosphate RNA",
                StepKind.LIGATION, ((primed, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL),
                                    (ligase5, InputRole.CATALYST)), (ligated5,),
                geometry=AdapterLigationGeometry.known(
                    "single-strand", primed.state, adapter5.state,
                    statement="The kit-family 5′ adapter hydroxyl joins the eligible RNA 5′ monophosphate. "
                              "The exact 2015 donor oligo remains open."), source=KIT_AUTHORITY)
        rt = g.input(prefix + "kit_rt_enzyme", "NEBNext kit reverse transcriptase, exact formulation open",
                     MaterialKind.CATALYST)
        adapted_rna = ligated5.state.strands["ligated RNA"]
        retained_primer = ligated5.state.strands["retained primer"].segs[0]
        cdna_parts = (retained_primer, role("RNA-derived cDNA"), role("Copy of 5′ RNA adapter"))
        hybrid = Scene()
        hybrid.strand("adapted RNA", adapted_rna.segs, mod3=adapted_rna.mod3,
                      label="INFERRED — retained adapter-ligated RNA template")
        hybrid.anneal("first cDNA strand", cdna_parts, to="adapted RNA",
                      pair=(retained_primer.name, ADAPTER_3.name),
                      unpaired=tuple(part.name for part in cdna_parts if part.is_role_token()),
                      label="INFERRED — copied strand from the retained SR RT primer")
        copied = g.product(prefix + "kit_cdna", "Reference first-strand cDNA with RNA template",
                           MaterialKind.MOLECULAR, state=hybrid, inferred=True)
        g.react(prefix + "kit_rt", "INFERRED — extend the retained adapter-bound RT primer",
                StepKind.REVERSE_TRANSCRIPTION, ((ligated5, InputRole.TEMPLATE),
                                                (ligated5, InputRole.SELF_PRIMER), (rt, InputRole.CATALYST)),
                (copied,), source=KIT_AUTHORITY)
        rt_handoff = "NEB E7300S/L January 2013 manual v1.2, steps 14–15, pp. 5–6"
        heat = g.input(prefix + "kit_rt_heat", "Reference 70 °C heat-inactivation step",
                       MaterialKind.CONDITION, source=rt_handoff, inferred=True)
        heated_view = Scene()
        heated_view.strand("retained first cDNA", cdna_parts,
                           label="INFERRED — first cDNA in the PCR input")
        heated_view.strand("retained RNA", adapted_rna.segs, mod3=adapted_rna.mod3,
                           label="INFERRED — source RNA remains in the same tube")
        heated_view.note("retained RNA", "Post-heating RNA–cDNA pairing is unassigned.")
        heated = g.product(prefix + "kit_rt_inactivated", "cDNA and RNA in the same heated RT mixture",
                           MaterialKind.MOLECULAR, state=heated_view, inferred=True)
        g.react(prefix + "kit_inactivate_rt", "INFERRED — heat-inactivate RT before adding PCR reagents",
                StepKind.THERMAL_TREATMENT, ((copied, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (heated,), source=rt_handoff,
                reason="The guide brings the RT mixture directly into PCR. RNA and other reaction "
                       "constituents remain present, and post-heating hybrid occupancy is open.")
        g.declare_reviewed_scope((prefix + "kit_rt_heat", prefix + "kit_inactivate_rt",
                                  prefix + "kit_rt_inactivated"), rt_handoff)
        fwd = g.input(prefix + "kit_forward", "NEBNext SR PCR forward primer, 2015 stock unassigned", MaterialKind.OLIGO)
        idx = g.input(prefix + "kit_index", "NEBNext index PCR primer, selected member unassigned", MaterialKind.OLIGO)
        pol = g.input(prefix + "kit_polymerase", "NEBNext kit library PCR polymerase", MaterialKind.CATALYST)
        library_view = Scene.duplex((
            Segment("PCR-derived outer library arm and index", "X" * 12, placeholder=True, inferred=True),
            RT_PRIMER,
            Segment("RNA-derived insert", "X" * 12, placeholder=True, inferred=True),
            Segment("Opposite primer-derived library end", "X" * 12, placeholder=True, inferred=True),
        ), label="INFERRED — regional indexed cDNA; historical terminal arms unassigned")
        dna = g.product(prefix + "kit_library", "Adapter-derived indexed DNA library",
                        MaterialKind.LIBRARY, state=library_view, inferred=True)
        g.react(prefix + "kit_prepare", "Amplify and index the adapter-derived cDNA library", StepKind.PCR,
                ((heated, InputRole.TEMPLATE), (fwd, InputRole.STRUCTURAL), (idx, InputRole.STRUCTURAL),
                 (pol, InputRole.CATALYST)), (dna,), geometry=PCRGeometry.unavailable(
                    heated.state, reason="The retained input contains the RT-derived DNA strand and "
                    "co-present RNA. A reciprocal DNA copy would supply the opposite primer site. "
                    "The defining Methods name the NEBNext kit family without a revision; "
                    "the comparator E7300 Set 1 and later combined-kit formulations do not "
                    "identify the 2015 PCR stocks. The copied 5′ adapter and the actual "
                    "first-cycle contact remain unassigned."),
                source=KIT_AUTHORITY)
        if prefix == "treated_":
            kit_rna5 = il.TRUSEQ_SMALL_RNA_RA5
            known_cdna = heated.state.strands["retained first cDNA"].segs
            reference_template = Construct([
                *known_cdna[:-1],
                Segment("Copied reference 5′ SR adapter", revcomp(kit_rna5), inferred=True),
            ], name="Conditional kit-family first strand")
            reference_primer = Construct([
                Segment("E7300 v5.0 SR primer", il.P5 + kit_rna5[:21],
                        inferred=True, note="The last internucleotide bond is phosphorothioate."),
            ])
            reference_contact = PrimerExtension(
                reference_template, reference_primer, 20,
                "NEB E7300 v5.0, p. 18. The SR primer can extend from the copied 5′ SR "
                "adapter in the reference preparation. The historical adapter and primer assignments remain open.",
            )
            g.annotate(DetailView(prefix + "kit_prepare", "INFERRED — E7300 reference PCR contact",
                                  reference_contact.statement, state=reference_contact))
            reference_daughter = reference_contact.product("Conditional SR-primer daughter")
            reference_index = Construct([
                Segment("E7300 v5.0 P7", il.P7, inferred=True),
                Segment("E7300 v5.0 Index 1 example", "CGTGAT", inferred=True,
                        feature=feature("arm.e7300_2018.index_1", "sample_index", "fixed")),
                Segment("Shared E7300 v5.0 index-primer arm", il.TRUSEQ_READ2, inferred=True,
                        note="The last internucleotide bond is phosphorothioate."),
            ], name="May 2018 NEB E7300 Index 1 primer example")
            index_contact = PrimerExtension(
                reference_daughter, reference_index, len(retained_primer.top),
                "NEB E7300 v5.0, p. 18. The common index-primer suffix pairs with the "
                "copied SR RT-primer interval if the SR-primer daughter reaches it.",
            )
            g.annotate(DetailView(prefix + "kit_prepare", "INFERRED — E7300 index contact on the SR-primer daughter",
                                  index_contact.statement, state=index_contact.rows()))
        template = dna
        gel_source = SOURCE + "; Life Technologies E-Gel SizeSelect, MAN0006812 (2012), Run Conditions"
        gel = g.input(prefix + "gel_material", "2% SizeSelect agarose E-Gel", MaterialKind.SELECTION)
        ladder = g.input(prefix + "gel_ladder", "50 bp E-Gel ladder in its own marker lane",
                         MaterialKind.MOLECULAR)
        band = g.product(prefix + "egel_kept", "DNA in the collection-well size window",
                         MaterialKind.MOLECULAR, state=dna.state, inferred=True)
        gel_waste = g.product(prefix + "egel_waste", "Other gel regions and the marker lane",
                              MaterialKind.WASTE)
        g.react(prefix + "egel", "Run the gel to select library DNA corresponding to 18–120 nt RNA inserts",
                StepKind.SELECTION,
                ((template, InputRole.TEMPLATE), (gel, InputRole.SELECTION),
                 (ladder, InputRole.STRUCTURAL)),
                (band, gel_waste), changes_molecule=False, source=gel_source)
        g.discard(gel_waste, "The selected library does not include other gel regions or the marker lane.")
        template = band
        cleanup("recover_egel", "Collect the DNA band from the E-Gel recovery well",
                source=gel_source)
        cleanup("library_column", "Column-clean and concentrate the recovered library",
                (reagent("library_column_material", "Source library column and concentration materials",
                         MaterialKind.SELECTION, InputRole.SELECTION),))
        aliquot = g.product(prefix + "analytical_library_aliquot",
                            "Aliquot withdrawn from the concentrated library", MaterialKind.QC, state=template.state, inferred=template.inferred)
        qa = g.product(prefix + "bioanalyzer_input", "Library dilution for BioAnalyzer",
                       MaterialKind.QC, state=aliquot.state, inferred=aliquot.inferred)
        library = g.product(prefix + "qa_stock", "Concentrated library stock after the analytical withdrawal",
                            MaterialKind.LIBRARY, state=template.state, inferred=template.inferred)
        g.react(prefix + "qa_allocate", "Withdraw a BioAnalyzer aliquot from the concentrated library",
                StepKind.SPLIT, ((template, InputRole.TEMPLATE),), (aliquot, library), source=SOURCE)
        diluent = g.input(prefix + "bioanalyzer_diluent", "Analytical diluent, composition and amount unassigned",
                          MaterialKind.CONDITION)
        g.react(prefix + "qa_dilute", "Dilute the withdrawn library sample for BioAnalyzer",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (diluent, InputRole.CONDITION)),
                (qa,), changes_molecule=False, source=SOURCE)
        assay_source = (SOURCE + '; Agilent High Sensitivity DNA Kit Guide '
                        'G2938-90321 Rev. B, pp. 14–19, 21–23')
        chip = g.input(prefix + 'qa_chip', 'Agilent analytical chip with gel-dye matrix',
                       MaterialKind.CONDITION, source=assay_source)
        marker = g.input(prefix + 'qa_marker', 'High Sensitivity DNA marker in the sample and ladder wells',
                         MaterialKind.MOLECULAR, source=assay_source)
        ladder = g.input(prefix + 'qa_ladder', 'High Sensitivity DNA ladder in its own well',
                         MaterialKind.MOLECULAR, source=assay_source)
        loaded = g.product(prefix + 'qa_loaded_chip', 'Loaded chip with diluted library and separate ladder',
                           MaterialKind.QC)
        g.react(prefix + 'qa_load_chip', 'Load the analytical dilution and sizing standards on the assay chip',
                StepKind.GENERIC,
                ((qa, InputRole.TEMPLATE), (marker, InputRole.STRUCTURAL),
                 (ladder, InputRole.STRUCTURAL), (chip, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=assay_source)
        analyzer = g.input(prefix + 'qa_instrument', 'BioAnalyzer chip electrophoresis and fluorescence detection',
                           MaterialKind.CONDITION, source=assay_source)
        qa_result = g.product(prefix + 'qa_readout', 'Library and ladder electropherograms',
                              MaterialKind.QC)
        used_chip = g.product(prefix + 'qa_used_chip', 'Used chip with analytical DNA and assay materials',
                              MaterialKind.WASTE)
        g.react(prefix + 'qa', 'Separate and detect library DNA on the BioAnalyzer chip',
                StepKind.GENERIC, ((loaded, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                (qa_result, used_chip), changes_molecule=False, source=assay_source)
        g.mark_terminal(Terminal(qa_result.id, Disposition.QC, 'Source analytical library traces.'))
        g.discard(used_chip, 'Removed after the analytical run according to the kit guide.')
        g.declare_reviewed_scope(tuple(prefix + key for key in
            ('qa_chip', 'qa_marker', 'qa_ladder', 'qa_load_chip', 'qa_instrument', 'qa')),
            assay_source)
        load = g.product(prefix + 'loading', 'Selected MiSeq library loading contribution',
                         MaterialKind.LIBRARY, state=library.state, inferred=library.inferred)
        stored = g.product(prefix + 'library_stock', 'Untransferred prepared library stock',
                           MaterialKind.LIBRARY, state=library.state, inferred=library.inferred)
        g.react(prefix + 'load_allocate', 'Allocate the recovered library for sequencing',
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (load, stored),
                changes_molecule=False)
        g.mark_terminal(Terminal(stored.id, Disposition.UNRESOLVED,
                                 'Prepared library remainder, amount and fate unassigned.'))
        g.sequence(load, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_uses={
                'Read 1': 'Trim barcode and adapter sequence, then merge with Read 2',
                'Read 2': 'Trim barcode and adapter sequence, then merge with Read 1',
            },
            limitation='The published analysis retains merged reads corresponding to RNA inserts of '
                       'at least 15 nt. This analysis threshold is separate from the 18–120 nt gel '
                       'selection window. Actual acquired lengths, index masks and full primer '
                       'landing remain unassembled. The local 3′ adapter and RT contact is inferred.'))
    g.declare_reviewed_scope(('source_rna','source_allocate','source_allocation_amount','treated_input','control_input','source_stock'),SOURCE)
    for prefix in ('treated_','control_'):g.declare_reviewed_scope(tuple(prefix+k for k in SHARED_TARGETS),SOURCE)
    g.declare_reviewed_scope(('treated_alkb','treated_demethylate','treated_demethylate_product','control_storage_buffer','control_incubate','control_incubate_product'),SOURCE)
    return g.require_publishable()

# Curator-written target inventory for the inspected source route. No graph/node enumeration.
SHARED_TARGETS=tuple("""iron akg ascorbate bsa reaction_buffer stop_reagent stop_condition stop stop_product phenol phenol_extract phenol_extract_kept phenol_extract_waste ethanol ethanol_precipitate ethanol_precipitate_kept ethanol_precipitate_waste pellet_wash pellet_wash_kept pellet_wash_waste water resuspend resuspend_product mirvana_reagent mirvana mirvana_kept mirvana_waste concentration_column concentrate concentrate_kept concentrate_waste dnase_allocate dnase_input dnase_input_amount small_rna_stock dnase_enzyme dnase dnase_product dnase_column dnase_cleanup dnase_cleanup_kept dnase_cleanup_waste kit_allocate kit_input post_dnase_stock kit_adapter3 kit_ligase3 kit_ligate3 kit_ligated3 kit_rt_primer kit_prime kit_primed kit_adapter5 kit_ligase5 kit_ligate5 kit_ligated5 kit_rt_enzyme kit_rt kit_cdna kit_forward kit_index kit_polymerase kit_prepare kit_library gel_material gel_ladder egel egel_kept egel_waste recover_egel recover_egel_kept recover_egel_waste library_column_material library_column library_column_kept library_column_waste qa_allocate analytical_library_aliquot bioanalyzer_diluent qa_dilute bioanalyzer_input qa_stock qa_readout load_allocate loading library_stock""".split())

def render_page():
    import seqprimers as sp

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["treated_loading"]
    return assemble_page(graph, (
        head("ARM-seq — modification-sensitive RNA recovery"),
        '<main class="wrap" data-protocol-complete="true"><h1>ARM-seq</h1>',
        info('<a href="https://doi.org/10.1038/nmeth.3508">Cozen et al. (2015)</a>.'),
        '<p class="research-notes"><a href="01_arm_seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(
            [sp.read_spec(role, None, "RNA-derived mate. " + plan.read_uses[role] + ".",
                          "include") for role in plan.acquired_roles],
            "Both treated and control libraries use this paired MiSeq readout. " + plan.limitation),
        panel(graph.materials["treated_loading"].state.rows(),
              caption="INFERRED — regional small-RNA library from the AlkB-treated arm"),
        info("The paired mates are trimmed and merged to recover RNA insert sequence. "
             "The analysis compares insert abundance between the treated and storage-buffer "
             "control libraries to detect modification-sensitive recovery."),
        '<h2>From matched RNA inputs to separate small-RNA libraries</h2>',
        info("AlkB treatment reduces reverse-transcription blocks in the treated sample. "
             "The matched preparations remain separate. The treated library workflow "
             "illustrate the shared adapter order, reverse transcription, indexing and "
             "gel selection. Historical kit stocks and primer sites remain open."),
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("treated_egel_kept", "treated_input"),
        )),
        '<details><summary>Inferred NEBNext stocks and conditional PCR contacts</summary>',
        info(BOUNDARY),
        AnnotationSlot.AFTER_WORKFLOW,
        '<p>The E-Gel selection corresponds to 18–120 nt RNA inserts. Separate '
        'BioAnalyzer aliquots are analyzed before the retained stock is loaded.</p>',
        '</details></main>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Matched source preparations allocated before treatment',tuple(g.steps['source_allocate'].outputs),('treated_input','control_input','source_stock'))
    c('Control does not receive AlkB','control_alkb' in g.materials,False)
    c('BSA remains molecular material',g.materials['treated_bsa'].kind,MaterialKind.MOLECULAR)
    c('Actual source10µg allocation retains stock',g.terminals['treated_small_rna_stock'].disposition,Disposition.UNRESOLVED)
    c('Kit input derives from postDNase cleanup',g.steps['treated_kit_allocate'].inputs[0].material,'treated_dnase_cleanup_kept')
    c("Historical kit stages preserve 3′ ligation, primer binding, 5′ ligation, RT and PCR",
      tuple(g.steps["treated_" + step].kind for step in
            ("kit_ligate3", "kit_prime", "kit_ligate5", "kit_rt", "kit_prepare")),
      (StepKind.LIGATION, StepKind.HYBRIDIZATION, StepKind.LIGATION,
       StepKind.REVERSE_TRANSCRIPTION, StepKind.PCR))
    c('Actual kit output is DNA library',g.materials['treated_kit_library'].kind,MaterialKind.LIBRARY)
    c('Actual analytical fractions terminate as QC',tuple(g.terminals[k+'qa_readout'].disposition for k in ('treated_','control_')),(Disposition.QC,Disposition.QC))
    c('Both loading paths retain the gel-selected DNA state',
      all(g.materials[prefix + 'loading'].state is g.materials[prefix + 'egel_kept'].state
          is not None for prefix in ('treated_', 'control_')), True)
    c('Two actual DNA library sequencing outputs',len(g.sequencing),2)
    c('Run lengths remain unassigned',tuple(bool(p.read_lengths) for p in g.sequencing.values()),(False,False))
    c('Normal publication gate',g.publication_problems(),[])
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/'arm-seq__10.1038+nmeth.3508'/'nmeth.3508_PMC4553111.pdf.txt','Accepted-manuscript sourceMethods351–402 only')
    if have(c,source,label='Source stock/control/kit assertions'):
        text=' '.join(source.path.read_text().split())
        c('Source control uses storage buffer','using AlkB storage buffer instead of AlkB' in text,True)
        c('Source historical kit and actual stock quantities','1 µg was used as input for NEBNext Small RNA Library Prep Kit' in text,True)
    c.report(exit_on_fail=True)

if __name__ == '__main__':
    selftest()
