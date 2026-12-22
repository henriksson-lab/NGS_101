#!/usr/bin/env python3
"""Source inventory checks; molecular construction validates topology during render."""
from pathlib import Path
import re
import build_page
from checks import Check, Source, have
from storage import sources_root
from presentation_audit import sequencing_end_problems

page = build_page.render(build_page.M)
check = Check()
model = build_page.M
graph = model.protocol_graph()
template = graph.materials['sequencing_ready_library'].chemical_state
check('The closed duplex retains an inferred hairpin dT facing the opposite-strand dA',
      (template.insert.segments[0].top, template.insert.segments[0].bottom_text()), ('T', 'A'))
check('The closed duplex retains the cDNA dA facing its hairpin dT',
      (template.insert.segments[-1].top, template.insert.segments[-1].bottom_text()), ('A', 'T'))
check('Both hairpin bodies and the A/T seam pairs remain on the acquired circuit',
      graph.sequencing['sequencing_ready_library'].library.top().upper(), template.pass_sequence.upper())
check('The first-strand cDNA starts with the RT-primer region and its paired poly(T) interval',
      [(part.name, part.top) for part in model.FIRST_STRAND[:2]],
      [('RT-primer remainder', '[RT-primer remainder]'),
       ("copy of the illustrative poly(A) interval'", model.revcomp(model.EXAMPLE_TAIL))])
check('QC measurement supplies the calculated dilution without consuming the production stock',
      (graph.steps['allocate_loading_qc'].outputs,
       tuple(item.material for item in graph.steps['prepare_plate_input'].inputs)),
      (('post_binding_qc', 'retained_for_loading'),
       ('retained_for_loading', 'loading_concentration', 'loading_calculator', 'sequencing_control',
        'loading_buffer')))
check('A separate pre-binding sample determines the concentration of the retained primer-annealing stock',
      (graph.steps['allocate_pre_abc_qc'].outputs,
       tuple(item.material for item in graph.steps['normalize_pre_abc_library'].inputs),
       graph.steps['anneal_sequencing_primer'].inputs[0].material,
       graph.materials['pre_abc_library'].chemical_state is template),
      (('pre_abc_qc', 'pre_abc_stock'), ('pre_abc_stock', 'pre_abc_concentration'),
       'pre_abc_library', True))
check('The separate Revio SPRQ sequencing control enters only at plate preparation',
      tuple((step.id, item.role.value) for step in graph.steps.values()
            for item in step.inputs if item.material == 'sequencing_control'),
      (('prepare_plate_input', 'spike-in'),))
check('The bound stock and diluted library retain the same closed template',
      graph.materials['post_binding_eluate'].chemical_state, template)
check('The 26 µL dilution supplies the 23 µL plate input with the same template',
      (graph.steps['load_sprq_plate'].inputs[0].material,
       graph.materials['sprq_loading_mix'].chemical_state is template,
       page.index('Transfer the retained Iso-Seq mixture to the SPRQ plate')
       < page.index('id="sequencing-readout"')),
      ('sprq_loading_mix', True, True))
check('The open readout still flags the genuine unresolved hairpin junction',
      sequencing_end_problems(page),
      ['Representative bc01 monomer with two matching hairpins: closed template has unresolved hairpin junction sequence'])
adapter_insert = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                        'Insert-SMRTbell-prep-kit-3.0.pdf.txt',
                        'SMRTbell 3.0 insert 102-167-100 Rev08, p. 1 configuration')
if have(check, adapter_insert, label='official SMRTbell adapter stock'):
    printed = re.search(r'SMRTbell adapter\s+(\d{3}-\d{3}-\d{3})', adapter_insert.path.read_text())
    check('Orange-cap adapter stock matches the exact kit insert',
          printed[1] if printed else None, model.ADAPTER_STOCK)
primer_insert = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                       'Insert-Revio-SPRQ-polymerase-kit.pdf.txt',
                       'Revio SPRQ 103-548-900 Rev02 insert, p. 1 configuration')
if have(check, primer_insert, label='official Revio SPRQ primer stock'):
    printed = re.search(r'Standard\s+sequencing primer\s+(\d{3}-\d{3}-\d{3})',
                        primer_insert.path.read_text())
    check('Standard sequencing primer stock matches the exact kit insert',
          printed[1] if printed else None, model.STANDARD_PRIMER_STOCK)
source = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                'IsoSeq_v2_primers_12.fasta',
                'PacBio official IsoSeq_v2_primers_12.fasta, linked from the source note')
if have(check, source, label='official twelve-barcode PCR primer inventory'):
    rows = {}
    name = None
    for line in source.path.read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].strip()
            rows[name] = ''
        elif line.strip():
            if name is None:
                raise ValueError('sequence precedes its FASTA identity')
            rows[name] += line.strip()
    expected = {f'IsoSeqX_bc{i:02d}_5p': build_page.M.barcoded_primer(i)
                for i in range(1, len(build_page.M.ISOSEQ_BARCODES) + 1)}
    expected['IsoSeqX_3p'] = build_page.M.ISOSEQ_3P
    check('all displayed PCR primers agree with complete official FASTA records', expected, rows)
check.report()
