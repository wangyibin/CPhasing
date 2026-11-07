"""Refinement provenance across alignment, block expansion and GFA reassembly."""
from copy import deepcopy
import ast
import importlib
import json
import os
from pathlib import Path
from types import SimpleNamespace

from click.testing import CliRunner
import pytest

from cphasing.algorithms.inversion.config import settings_for
from cphasing.algorithms.inversion.protection import load_protection, write_protection
from cphasing.algorithms.inversion import runner


def agp_text(components, obj="chr", gap=100):
    rows, pos, part = [], 1, 1
    for index, (name, start, end, sign) in enumerate(components):
        if index and gap:
            rows.append(f"{obj}\t{pos}\t{pos+gap-1}\t{part}\tU\t{gap}\tcontig\tyes\tmap\n")
            pos += gap
            part += 1
        size = end - start + 1
        rows.append(f"{obj}\t{pos}\t{pos+size-1}\t{part}\tW\t{name}\t{start}\t{end}\t{sign}\n")
        pos += size
        part += 1
    return "".join(rows)


def case(tmp_path, lengths=(300000, 300000), signs=(1, -1)):
    group = dict(name="chr", names=["A", "B"], lengths=list(lengths), signs=list(signs))
    audit = dict(status="changed", signs=[1, 1], order=[0, 1])
    agp = tmp_path / "input.agp"
    agp.write_text(agp_text([(n, 1, size, "+") for n, size in zip(group['names'], lengths)]))
    return agp, tmp_path / "protection.json", [group], {0: audit}, settings_for(1)


@pytest.mark.parametrize('length,count', [(249999, 0), (250000, 0), (250001, 1)])
def test_only_changed_multi_bin_units_are_protected(tmp_path, length, count):
    args = case(tmp_path, lengths=(300000, length))
    data = write_protection(*args)
    assert len(data['protected_components']) == count
    assert len(data['single_bin_carried']) == 1 - count
    protected, loaded = load_protection(args[1], args[0])
    assert loaded == data
    assert protected == ({'chr': {'B'}} if count else {})


@pytest.mark.parametrize('reverse,rename', [(False, False), (True, False), (True, True)])
def test_whole_chromosome_alignment_and_renaming(tmp_path, reverse, rename):
    args = case(tmp_path)
    components = [('A', 1, 300000, '+'), ('B', 1, 300000, '+')]
    if reverse:
        components = [('B', 1, 300000, '-'), ('A', 1, 300000, '-')]
    obj = 'renamed' if rename else 'chr'
    args[0].write_text(agp_text(components, obj))
    data = write_protection(*args)
    assert data['groups'] == [dict(group='chr', scaffold=obj, reversed=reverse)]
    assert data['protected_components'][0]['orientation'] == ('-' if reverse else '+')
    # Renaming the AGP file, as the corrected pipeline does, preserves validity.
    renamed = args[0].with_name('corrected.agp')
    args[0].rename(renamed)
    assert load_protection(args[1], renamed)[0] == {obj: {'B'}}


def test_gapless_blocks_expand_for_matching_but_keep_the_existing_block_guard(tmp_path):
    agp, output, groups, records, config = case(tmp_path, signs=(-1, -1))
    groups[0]['names'][0] = 'block'
    groups[0]['lengths'][0] = 400000
    block_map = tmp_path / 'blocks.tsv'
    block_map.write_text('Block\tSegment\tOrientation\tStart\tEnd\tOffset\n'
                        'block\tX\t-\t11\t200010\t0\nblock\tY\t+\t1\t200000\t200000\n')
    agp.write_text(agp_text([('X', 11, 200010, '-'), ('Y', 1, 200000, '+'), ('B', 1, 300000, '+')]))
    data = write_protection(agp, output, groups, records, config, block_map=block_map)
    assert [row['component'] for row in data['protected_components']] == ['B']
    assert data['gapless_blocks'] == [dict(group='chr', unit='block', length_bp=400000)]


@pytest.mark.parametrize('change', ['individual_flip', 'order', 'length'])
def test_unexpected_post_refinement_changes_do_not_publish(tmp_path, change):
    args = case(tmp_path)
    components = [('A', 1, 300000, '+'), ('B', 1, 300000, '+')]
    if change == 'individual_flip':
        components[1] = ('B', 1, 300000, '-')
    elif change == 'order':
        components.reverse()
    else:
        components[1] = ('B', 1, 299999, '+')
    args[0].write_text(agp_text(components))
    args[1].write_text('previous record')
    with pytest.raises(ValueError, match='Cannot match refined tour'):
        write_protection(*args)
    assert args[1].read_text() == 'previous record'


@pytest.mark.parametrize('change', ['agp', 'component', 'schema', 'malformed'])
def test_stale_or_malformed_record_is_rejected(tmp_path, change):
    args = case(tmp_path)
    data = write_protection(*args)
    if change == 'agp':
        args[0].write_text(args[0].read_text() + '# edited\n')
    elif change == 'malformed':
        args[1].write_text('[]')
    else:
        if change == 'component':
            data['protected_components'][0]['orientation'] = '-'
        else:
            data['schema'] = 'old'
        args[1].write_text(json.dumps(data))
    with pytest.raises(ValueError, match='Invalid inversion protection'):
        load_protection(args[1], args[0])


def test_incomplete_refiner_does_not_reuse_latest_record(tmp_path):
    contacts = tmp_path / 'contacts.pairs'
    contacts.touch()
    refiner = runner.ScaffoldInversionRefiner(contacts, output_dir=tmp_path)
    (tmp_path / 'latest.json').write_text('{"status": "complete"}')
    with pytest.raises(ValueError, match='No completed inversion'):
        refiner.write_protection(tmp_path / 'input.agp', tmp_path / 'protection.json')


def test_pipeline_corrected_rename_script_and_archive_keep_bound_record(tmp_path, monkeypatch):
    pipeline = importlib.import_module('cphasing.pipeline.pipeline')
    work = tmp_path / '4.scaffolding'
    work.mkdir()
    monkeypatch.chdir(work)
    agp, _, groups, records, config = case(work)
    generated = work / 'groups.scaffolding.corrected.agp'
    corrected = work / 'groups.corrected.agp'
    agp.rename(generated)
    metadata = Path(str(generated) + '.inversion.json')
    write_protection(generated, metadata, groups, records, config)
    generated.rename(corrected)
    source = Path(pipeline.__file__)
    branches = [node for node in ast.walk(ast.parse(source.read_text()))
                if isinstance(node, ast.If) and isinstance(node.test, ast.Name)
                and node.test.id == 'refine_inversions'
                and any(isinstance(item, ast.Name) and item.id == 'generated_protection'
                        for item in ast.walk(node))]
    assert len(branches) == 1
    namespace = dict(os=os, refine_inversions=True, generated_corrected_agp=str(generated),
        corrected_agp=str(corrected), output_dir=tmp_path, _append_command_script=pipeline._append_command_script)
    exec(compile(ast.Module(body=branches, type_ignores=[]), str(source), 'exec'), namespace)
    renamed_metadata = Path(str(corrected) + '.inversion.json')
    assert not metadata.exists()
    assert load_protection(renamed_metadata, corrected)[0] == {'chr': {'B'}}
    script = (work / 'scaffolding.cmd.sh').read_text()
    assert 'mv' in script and generated.name + '.inversion.json' in script
    moved = pipeline._organize_scaffolding_outputs(work)
    assert {path.name for path in moved} == {corrected.name, renamed_metadata.name}
    assert load_protection(work / 'intermediate' / renamed_metadata.name,
                           work / 'intermediate' / corrected.name)[0] == {'chr': {'B'}}


def test_gfa_cli_rejects_stale_record_without_overwriting_output(tmp_path):
    from cphasing.cli import cli  # Register commands before importing gfa_cli.
    from cphasing.gfa_cli import reassemble
    args = case(tmp_path)
    write_protection(*args)
    args[0].write_text(args[0].read_text() + '# changed\n')
    graph = tmp_path / 'input.gfa'
    graph.write_text('S\tA\t*\tLN:i:300000\nS\tB\t*\tLN:i:300000\nL\tA\t+\tB\t-\t10M\n')
    contacts = tmp_path / 'contacts.tsv'
    contacts.write_text('A_1\tB_1\t20\n')
    output = tmp_path / 'previous.agp'
    output.write_text('previous output\n')
    command = [str(args[0]), str(graph), '--inversion-protection', str(args[1]), '-o', str(output)]
    result = CliRunner().invoke(reassemble, command)
    assert result.exit_code != 0 and 'require --split-contacts' in result.output
    result = CliRunner().invoke(reassemble, command + ['--split-contacts', str(contacts)])
    assert result.exit_code != 0 and 'AGP checksum mismatch' in result.output
    assert output.read_text() == 'previous output\n'
    write_protection(*args)
    original = args[1].read_bytes()
    result = CliRunner().invoke(reassemble, [str(args[0]), str(graph), '--split-contacts', str(contacts),
        '--inversion-protection', str(args[1]), '-o', str(args[1])])
    assert result.exit_code != 0 and 'distinct' in result.output
    assert args[1].read_bytes() == original


@pytest.mark.parametrize('length', [250000, 300000])
def test_gfa_defers_only_observable_flips_and_can_use_contact_evidence(tmp_path, length):
    from cphasing.gfa import Gfa
    args = case(tmp_path, lengths=(300000, length))
    write_protection(*args)
    graph = tmp_path / 'input.gfa'
    graph.write_text(f'S\tA\t*\tLN:i:300000\nS\tB\t*\tLN:i:{length}\nL\tA\t+\tB\t-\t10M\n')
    contacts = tmp_path / 'contacts.tsv'
    contacts.write_text('A_1\tB_1\t1\n')
    output = tmp_path / 'output.agp'
    g = Gfa(graph)
    options = dict(split_contacts=contacts, remove_redundant=False, restore_missing=False,
                   extend_ends=False, local_reorder=False, inversion_protection=args[1])
    g.rescue_agp_with_gfa(args[0], output, **options)
    report = json.loads(Path(str(output) + '.audit.json').read_text())
    assert report['component_accounting_passed']
    assert report['after']['gaps'] == (1 if length > 250000 else 0)
    assert report['reason_counts'].get('legacy:orientation_conflict_deferred', 0) == (1 if length > 250000 else 0)
    # Two isolated nodes still have competing global orientations. More
    # contacts alone must not waive the existing ambiguity check.
    contacts.write_text('A_1\tB_1\t20\n')
    g.rescue_agp_with_gfa(args[0], output, **dict(options, local_reorder=True))
    report = json.loads(Path(str(output) + '.audit.json').read_text())
    assert report['after']['gaps'] == (1 if length > 250000 else 0)
    assert report['component_accounting_passed']
    # Neither protection nor its diagnostics leak into subsequent ordinary calls.
    g.rescue_agp_with_gfa(args[0], output, **dict(options, inversion_protection=None))
    report = json.loads(Path(str(output) + '.audit.json').read_text())
    assert report['after']['gaps'] == 0
    assert 'inversion_protection' not in report


def test_contact_supported_reorder_can_override_protection(tmp_path):
    from cphasing.gfa import Gfa
    agp, output, groups, records, config = case(tmp_path)
    groups[0].update(names=list('ABCD'), lengths=[300000] * 4, signs=[1, -1, 1, 1])
    records[0].update(order=list(range(4)), signs=[1] * 4)
    agp.write_text(agp_text([(n, 1, 300000, '+') for n in 'ABCD']))
    write_protection(agp, output, groups, records, config)
    graph = tmp_path / 'input.gfa'
    graph.write_text(''.join(f'S\t{n}\t*\tLN:i:300000\n' for n in 'ABCD') +
                     'L\tA\t+\tB\t-\t10M\nL\tB\t-\tC\t+\t10M\nL\tC\t+\tD\t+\t10M\n')
    contacts = tmp_path / 'contacts.tsv'
    contacts.write_text('A_1\tB_1\t20\nB_0\tC_0\t20\nC_1\tD_0\t20\n')
    result = tmp_path / 'output.agp'
    Gfa(graph).rescue_agp_with_gfa(agp, result, split_contacts=contacts, restore_missing=False,
        remove_redundant=False, extend_ends=False, inversion_protection=output)
    report = json.loads(Path(str(result) + '.audit.json').read_text())
    assert report['reason_counts']['legacy:orientation_conflict_deferred'] == 1
    assert report['reason_counts']['reorder:accepted'] == 1
    assert report['after']['gaps'] == 0
    assert report['component_accounting_passed']
    assert [row.split()[8] for row in result.read_text().splitlines()] == ['+', '-', '+', '+']


def test_scaffolding_cli_publishes_after_alignment(tmp_path, monkeypatch):
    from cphasing.cli import scaffolding
    from cphasing.algorithms import scaffolding as sorters
    monkeypatch.chdir(tmp_path)
    agp, _, groups, records, _ = case(tmp_path)
    clusters, counts, clm, contacts, fasta = [tmp_path / p for p in ('groups.txt', 'counts.txt', 'input.clm', 'input.pairs', 'input.fa')]
    clusters.write_text('chr\t2\tA B\n')
    counts.write_text('Contig\tRECounts\tLength\nA\t1\t300000\nB\t1\t300000\n')
    clm.touch()
    contacts.write_text('#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 mapq\n')
    fasta.write_text('>A\nA\n>B\nA\n')
    monkeypatch.setattr(runner, '_worker', lambda index, *a: (index, deepcopy(records[index])))

    def optimizer(*a, **kwargs):
        def run():
            tour = tmp_path / 'chr.tour'
            tour.write_text('A+ B-\n')
            kwargs['inversion_refiner'].run([tour], dict(A=300000, B=300000), threads=1)
            # Simulate HaplotypeAlign and HaplotypeCluster after refinement.
            Path(kwargs['output']).write_text(agp_text([('B', 1, 300000, '-'), ('A', 1, 300000, '-')], 'renamed'))
        return SimpleNamespace(run=run)

    monkeypatch.setattr(sorters, 'CPhasingOptimize', optimizer)
    result = CliRunner().invoke(scaffolding, [str(clusters), str(counts), '--clm', str(clm),
        '--split-contacts', str(clm), '--method', 'fast', '--fasta', str(fasta), '-o', str(agp),
        '--disable-output-fasta', '--refine-inversions', '--inversion-contacts', str(contacts), '-t', '1'])
    assert result.exit_code == 0, result.output + repr(result.exception)
    protected, data = load_protection(str(agp) + '.inversion.json', agp)
    assert protected == {'renamed': {'B'}}
    assert data['groups'][0]['reversed']
