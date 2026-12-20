"""SNV-only switch statistics and the endpoint stratification of new connections."""
import argparse

from evaluate_phasing import (ENDPOINT_CLASSES, baseline_block_map, collect_summary,
                              evaluate_junctions, evaluate_new_junctions, evaluate_phasing,
                              get_overlapping_sites, is_snv, load_phasing, snv_sites)


def _snp(pos, gt, ps=1):
    return ('chr1', pos, 'ACGT'[pos % 4], 'TGCA'[pos % 4], gt, ps)


def _ins(pos, gt, ps=1):
    return ('chr1', pos, 'A', 'AT', gt, ps)


def _load(write_vcf, name, records):
    return load_phasing(write_vcf(name, records))


def test_is_snv():
    assert is_snv('A', ('C',))
    assert is_snv('A', ('C', 'G'))          # multi-allelic SNV, kept as --only_snvs does
    assert not is_snv('A', ('AT',))
    assert not is_snv('AT', ('A',))
    assert not is_snv('AC', ('GT',))         # MNP


def test_snv_sites_requires_snv_in_both_files(write_vcf):
    target = _load(write_vcf, 't.vcf', [_snp(10, '0|1'), _ins(20, '0|1'), _snp(30, '0|1')])
    truth = _load(write_vcf, 'g.vcf', [_snp(10, '0|1', None), _ins(20, '0|1', None),
                                       _snp(30, '0|1', None)])
    pairs = get_overlapping_sites(target, truth)
    assert len(pairs) == 3
    assert snv_sites(pairs, target, truth).tolist() == [[0, 0], [2, 2]]


def test_snv_sites_of_nothing_keeps_its_shape(write_vcf):
    target = _load(write_vcf, 't.vcf', [_ins(20, '0|1')])
    truth = _load(write_vcf, 'g.vcf', [_ins(20, '0|1', None)])
    sub = snv_sites(get_overlapping_sites(target, truth), target, truth)
    assert sub.shape == (0, 2)
    assert evaluate_phasing(sub, target, truth).assessed_pairs == 0


def test_snv_only_vcf_gives_identical_statistics(write_vcf):
    records = [_snp(p, gt) for p, gt in ((10, '0|1'), (20, '1|0'), (30, '0|1'), (40, '0|1'))]
    target = _load(write_vcf, 't.vcf', records)
    truth = _load(write_vcf, 'g.vcf', [_snp(p, '0|1', None) for p in (10, 20, 30, 40)])
    pairs = get_overlapping_sites(target, truth)
    full, snv = (evaluate_phasing(p, target, truth) for p in (pairs, snv_sites(pairs, target, truth)))
    assert (snv.switches, snv.assessed_pairs) == (full.switches, full.assessed_pairs) == (2, 3)


def test_wrong_indel_between_snvs_is_a_flip_in_full_but_clean_in_snv_only(write_vcf):
    """The case that rules out attributing full-chain switches to SNV pairs."""
    target = _load(write_vcf, 't.vcf', [_snp(10, '0|1'), _ins(20, '1|0'), _snp(30, '0|1')])
    truth = _load(write_vcf, 'g.vcf', [_snp(10, '0|1', None), _ins(20, '0|1', None),
                                       _snp(30, '0|1', None)])
    pairs = get_overlapping_sites(target, truth)
    full = evaluate_phasing(pairs, target, truth)
    snv = evaluate_phasing(snv_sites(pairs, target, truth), target, truth)
    assert (full.switches, full.assessed_pairs) == (2, 2)
    assert (snv.switches, snv.assessed_pairs) == (0, 1)


def test_snvs_bridged_only_by_an_indel_stay_one_block(write_vcf):
    """PS is untouched by the subset, so the tool's claim is still scored."""
    target = _load(write_vcf, 't.vcf', [_snp(10, '0|1', 1), _ins(20, '0|1', 1),
                                        _snp(30, '1|0', 1)])
    truth = _load(write_vcf, 'g.vcf', [_snp(10, '0|1', None), _ins(20, '0|1', None),
                                       _snp(30, '0|1', None)])
    pairs = get_overlapping_sites(target, truth)
    snv = evaluate_phasing(snv_sites(pairs, target, truth), target, truth)
    assert (snv.intersection_blocks, snv.assessed_pairs, snv.switches) == (1, 1, 1)


def test_snv_only_equals_only_snvs_run(write_vcf):
    """Without duplicate positions the subset and the load-time filter agree."""
    t = [_snp(10, '0|1'), _ins(15, '1|0'), _snp(20, '1|0'), _ins(25, '0|1'),
         _snp(30, '0|1'), _snp(40, '1|0', 2), _ins(45, '1|0', 2), _snp(50, '1|0', 2)]
    g = [r[:5] + (None,) for r in t]
    g = [r if k % 3 else r[:4] + ('1|0', None) for k, r in enumerate(g)]
    t_path, g_path = write_vcf('t.vcf', t), write_vcf('g.vcf', g)

    target, truth = load_phasing(t_path), load_phasing(g_path)
    pairs = get_overlapping_sites(target, truth)
    subset = evaluate_phasing(snv_sites(pairs, target, truth), target, truth)

    t2, g2 = load_phasing(t_path, only_snvs=True), load_phasing(g_path, only_snvs=True)
    filtered = evaluate_phasing(get_overlapping_sites(t2, g2), t2, g2)
    assert (subset.switches, subset.assessed_pairs, subset.intersection_blocks) == \
        (filtered.switches, filtered.assessed_pairs, filtered.intersection_blocks)
    assert subset.switch_positions == filtered.switch_positions


def _new_conn(write_vcf, t, b, g, snv_only=False):
    target, baseline, truth = (_load(write_vcf, n, r) for n, r in
                               (('t.vcf', t), ('b.vcf', b), ('g.vcf', g)))
    pairs = get_overlapping_sites(target, truth)
    if snv_only:
        pairs = snv_sites(pairs, target, truth)
    return evaluate_new_junctions(pairs, target, truth, baseline_block_map(target, baseline))


def test_new_connection_at_an_indel_endpoint(write_vcf):
    """Join scored at the indel in the full scan, stepped over to the SNV in the SNV-only one.

    The indel itself is misphased in the target, so the full scan calls the join
    wrong while the SNV-only scan sees the two blocks correctly oriented.
    """
    t = [_snp(10, '0|1', 1), _snp(20, '0|1', 1), _ins(30, '1|0', 1), _snp(40, '0|1', 1)]
    b = [_snp(10, '0|1', 5), _snp(20, '0|1', 5), _ins(30, '1|0', 6), _snp(40, '0|1', 6)]
    g = [r[:4] + ('0|1', None) for r in t]

    full = _new_conn(write_vcf, t, b, g)
    assert (full.junctions, full.errors) == (1, 1)
    assert full.by_endpoint_junctions == {'snv_nonsnv': 1}
    assert full.by_endpoint_errors == {'snv_nonsnv': 1}

    snv = _new_conn(write_vcf, t, b, g, snv_only=True)
    assert (snv.junctions, snv.errors) == (1, 0)
    assert snv.by_endpoint_junctions == {'snv_snv': 1}
    assert snv.structural_joins == full.structural_joins == 1


def test_endpoint_counts_sum_to_totals(write_vcf):
    t = [_snp(10, '0|1', 1), _ins(20, '0|1', 1), _ins(30, '1|0', 1), _snp(40, '1|0', 1),
         _snp(50, '0|1', 1)]
    b = [_snp(10, '0|1', 5), _ins(20, '0|1', 5), _ins(30, '1|0', 6), _snp(40, '1|0', 7),
         _snp(50, '0|1', 8)]
    g = [r[:4] + ('0|1', None) for r in t]
    res = _new_conn(write_vcf, t, b, g)
    assert res.junctions == 3
    assert dict(res.by_endpoint_junctions) == {'nonsnv_nonsnv': 1, 'snv_nonsnv': 1, 'snv_snv': 1}
    assert sum(res.by_endpoint_junctions.values()) == res.junctions
    assert sum(res.by_endpoint_errors.values()) == res.errors == 2


def test_summary_columns(write_vcf):
    target = _load(write_vcf, 't.vcf', [_snp(10, '0|1'), _ins(20, '1|0'), _snp(30, '0|1')])
    truth = _load(write_vcf, 'g.vcf', [_snp(10, '0|1', None), _ins(20, '0|1', None),
                                       _snp(30, '0|1', None)])
    pairs = get_overlapping_sites(target, truth)
    args = argparse.Namespace(
        label='', sample=None, vcf='t', gt_vcf='g', baseline_vcf=None, annotations=None,
        match='strict', only_snvs=False, keep_duplicate_positions=False, min_sv_length=0)
    within = evaluate_phasing(pairs, target, truth)
    chrwide = evaluate_phasing(pairs, target, truth, ignore_phase_blocks=True)
    junctions = evaluate_junctions(pairs, target, truth)
    snvs = snv_sites(pairs, target, truth)

    without = collect_summary(args, target, truth, pairs, within, junctions, chrwide)
    with_snv = collect_summary(args, target, truth, pairs, within, junctions, chrwide,
                               snv_within=evaluate_phasing(snvs, target, truth),
                               snv_chrwide=evaluate_phasing(snvs, target, truth,
                                                            ignore_phase_blocks=True))
    assert list(without) == list(with_snv)       # header independent of what ran
    assert without['snv_within_switches'] == ''
    assert (with_snv['within_switches'], with_snv['snv_within_switches']) == (2, 0)
    assert with_snv['snv_within_assessed_pairs'] == 1
    for prefix in ('newconn', 'snv_newconn'):
        for kind in ENDPOINT_CLASSES:
            assert f'{prefix}_{kind}_rate' in without


def test_cli_writes_snv_sections_and_beds(write_vcf, run_cli, tmp_path):
    t = write_vcf('t.vcf', [_snp(10, '0|1'), _ins(20, '1|0'), _snp(30, '1|0')])
    g = write_vcf('g.vcf', [_snp(10, '0|1', None), _ins(20, '0|1', None),
                            _snp(30, '0|1', None)])
    bed, tsv = tmp_path / 'snv.bed', tmp_path / 's.tsv'
    out = run_cli('--vcf', t, '--gt_vcf', g, '--snv_switch_error_bed', bed,
                  '--summary_tsv', tsv).stdout
    assert 'SNVs only' in out
    assert bed.read_text().split('\t')[:4] == ['chr1', '10', '30', 'snv_switch\n']
    header, values = (l.split('\t') for l in tsv.read_text().splitlines())
    row = dict(zip(header, values))
    assert (row['within_switches'], row['snv_within_switches']) == ('1', '1')


def test_cli_windowed_hamming_snvs_only(write_vcf, run_cli, tmp_path):
    """A wrongly phased indel costs the windowed Hamming distance, not its SNV-only twin."""
    t = write_vcf('t.vcf', [_snp(10, '0|1'), _ins(20, '1|0'), _snp(30, '0|1')])
    g = write_vcf('g.vcf', [_snp(10, '0|1', None), _ins(20, '0|1', None),
                            _snp(30, '0|1', None)])
    tsv = tmp_path / 's.tsv'
    out = run_cli('--vcf', t, '--gt_vcf', g, '--hamming_window_variants', '3',
                  '--summary_tsv', tsv).stdout
    assert 'HAMMING IN FIXED bp WINDOWS, SNVs only' in out
    header, values = (l.split('\t') for l in tsv.read_text().splitlines())
    row = dict(zip(header, values))
    for prefix in ('winbp', 'winvar'):
        assert (row[f'{prefix}_hamming'], row[f'{prefix}_covered_variants']) == ('1', '3')
        assert (row[f'snv_{prefix}_hamming'], row[f'snv_{prefix}_covered_variants']) == ('0', '2')
        assert row[f'snv_{prefix}_window'] == row[f'{prefix}_window']


def test_cli_writes_snv_excursions(write_vcf, run_cli, tmp_path):
    """A wrongly phased indel splits the all-variant stretches but not the SNV-only ones."""
    t = write_vcf('t.vcf', [_snp(10, '0|1'), _ins(20, '1|0'), _snp(30, '0|1'), _snp(40, '1|0')])
    g = write_vcf('g.vcf', [_snp(10, '0|1', None), _ins(20, '0|1', None),
                            _snp(30, '0|1', None), _snp(40, '0|1', None)])
    allv, snv = tmp_path / 'all.bed', tmp_path / 'snv.bed'
    run_cli('--vcf', t, '--gt_vcf', g, '--excursion_bed', allv, '--snv_excursion_bed', snv)

    def rows(path):
        lines = path.read_text().splitlines()
        assert lines[0] == '#chrom\tstart\tend\tn_variants\twrong\tblock'
        return [l.split('\t')[3:5] for l in lines[1:]]

    # all variants: 10 | 20 | 30 | 40 alternate, so four stretches of one
    assert rows(allv) == [['1', '0'], ['1', '1'], ['1', '0'], ['1', '1']]
    # SNVs only: 10, 30 agree and 40 is flipped, so two stretches
    snv_rows = rows(snv)
    assert sorted(n for n, _ in snv_rows) == ['1', '2']
    assert sum(int(n) for n, _ in snv_rows) == 3
