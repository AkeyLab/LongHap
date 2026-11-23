"""The ONT single-base SNV fallback (``ont_snv_fallback``, on by default).

With ``--ont`` a SNV is called from the 3-mer around it, so a read whose base next
to the SNV differs from the reference gives no call. A second het SNV right next
to the first is the clean way to trigger that: every read carrying the neighbour's
ALT fails the 3-mer at the focal SNV, one allele ends up with no 3-mer evidence,
and the strand filter marks the variant unphaseable. The fallback retries such
variants with single-base matches.
"""
import numpy as np
import pytest

from synthetic import ReadSpec, alternating_snvs

LENGTH = 1200


def _tiling(extra=()):
    """400 bp reads at 50 bp spacing; haplotypes alternate and each sees both strands."""
    specs = [ReadSpec(s, s + 400, i % 2, is_reverse=bool((i // 2) % 2))
             for i, s in enumerate(range(0, LENGTH - 400, 50))]
    return specs + list(extra)


def _locus(make_locus, positions, pattern=None, extra_reads=()):
    return make_locus(lambda seq: alternating_snvs(seq, positions, pattern),
                      length=LENGTH, read_specs=_tiling(extra_reads))


# SNVs at 540 and 541 sit next to each other, both ALT on haplotype 1
ADJACENT = [300, 420, 540, 541, 660, 780]
ADJ_IDX = (2, 3)


# Reads whose last base is the SNV at 660 have a truncated 3-mer there and only a
# single-base call, while every other read gives a 3-mer call, so 660 passes the
# strand filter on 3-mer evidence and still has fallback calls on offer.
END_AT = 660
END_READS = [ReadSpec(END_AT - 400, END_AT, h, name=f'ends{h}{r}', is_reverse=r)
             for h in (0, 1) for r in (False, True)]


def _phased_gts(read_phased_vcf, tmp_path):
    return {pos: (gt, ps) for pos, gt, ps in read_phased_vcf(str(tmp_path / 'phased.vcf.gz'))}


def test_adjacent_snvs_are_unphaseable_without_the_fallback(make_locus, run_longhap):
    locus = _locus(make_locus, ADJACENT)
    lh = run_longhap(locus, seqtech='ont', ont_snv_fallback=False)
    assert set(ADJ_IDX) <= set(lh.unphaseable.tolist())
    # the 3-mer saw only the REF allele there
    for i in ADJ_IDX:
        assert lh.allele_coverage[1, i] == 0


def test_the_fallback_phases_adjacent_snvs(make_locus, run_longhap, read_phased_vcf, tmp_path):
    locus = _locus(make_locus, ADJACENT)
    lh = run_longhap(locus, seqtech='ont')
    assert not set(ADJ_IDX) & set(lh.unphaseable.tolist())
    gts = _phased_gts(read_phased_vcf, tmp_path)
    assert set(gts) == set(ADJACENT)
    # one block, and every site agrees with haplotype 1 carrying all ALTs
    assert len({ps for _, ps in gts.values()}) == 1
    assert len({gt for gt, _ in gts.values()}) == 1, gts


def test_sites_with_3mer_evidence_are_untouched(make_locus, run_longhap):
    """The fallback changes nothing at variants that pass on 3-mer evidence alone."""
    locus = _locus(make_locus, ADJACENT, extra_reads=END_READS)
    on = run_longhap(locus, seqtech='ont', phase=False)
    off = run_longhap(locus, seqtech='ont', ont_snv_fallback=False, phase=False)
    # the reads ending at 660 really are fallback-only there
    end_idx = ADJACENT.index(END_AT)
    assert all(off.read_states[r.name][str(end_idx)] == -1 for r in END_READS)
    for i in range(len(ADJACENT)):
        if i in ADJ_IDX:
            continue
        assert np.array_equal(on.allele_coverage[:, i], off.allele_coverage[:, i]), i
        for read, states in off.read_states.items():
            assert on.read_states[read].get(str(i)) == states.get(str(i)), (read, i)


def test_a_locus_without_neighbouring_variants_is_unchanged(make_locus, run_longhap):
    locus = _locus(make_locus, [300, 420, 540, 660, 780], extra_reads=END_READS)
    on = run_longhap(locus, seqtech='ont', phase=False)
    off = run_longhap(locus, seqtech='ont', ont_snv_fallback=False, phase=False)
    assert np.array_equal(on.transition_matrix, off.transition_matrix)
    assert np.array_equal(on.unphaseable, off.unphaseable)
    assert dict(on.read_states) == dict(off.read_states)


def test_pacbio_ignores_the_flag(make_locus, run_longhap):
    locus = _locus(make_locus, ADJACENT)
    on = run_longhap(locus, seqtech='pacbio', phase=False)
    off = run_longhap(locus, seqtech='pacbio', ont_snv_fallback=False, phase=False)
    assert np.array_equal(on.transition_matrix, off.transition_matrix)
    assert dict(on.read_states) == dict(off.read_states)


# --------------------------------------------------------------------------- #
# reads split into several alignments (--use_supplementary)
# --------------------------------------------------------------------------- #
def _split_read(second_hap, first_hap=0):
    return [ReadSpec(250, 1000, first_hap, name='twice'),
            ReadSpec(250, 1000, second_hap, name='twice', is_supplementary=True, is_reverse=True)]


@pytest.mark.parametrize('scanned_first', [0, 1])
def test_a_3mer_call_from_one_alignment_beats_a_fallback_call_from_another(make_locus, run_longhap,
                                                                         scanned_first):
    """At 540 the haplotype-0 segment matches the REF 3-mer and the haplotype-1
    segment only has a single-base ALT call; the read keeps the 3-mer call
    whichever segment the scan reaches first."""
    split = _split_read(second_hap=1 - scanned_first, first_hap=scanned_first)
    locus = _locus(make_locus, ADJACENT, extra_reads=split)
    lh = run_longhap(locus, seqtech='ont', use_supplementary=True, supplementary_distance=0,
                     phase=False)
    for i in ADJ_IDX:
        assert lh.read_states['twice'][str(i)] == 0, lh.read_states['twice']


# 539 is ALT on haplotype 0 and 540/541 ALT on haplotype 1, so at 540 *both*
# haplotypes fail the 3-mer and every call there is a fallback call
BOTH_FAIL = [300, 420, 539, 540, 541, 660, 780]
BOTH_FAIL_PATTERN = '0010000'
FOCAL = 3


def test_both_haplotypes_can_be_rescued(make_locus, run_longhap):
    locus = _locus(make_locus, BOTH_FAIL, BOTH_FAIL_PATTERN)
    off = run_longhap(locus, seqtech='ont', ont_snv_fallback=False, phase=False)
    assert off.allele_coverage[:, FOCAL].sum() == 0
    on = run_longhap(locus, seqtech='ont', phase=False)
    assert on.allele_coverage[0, FOCAL] > 0 and on.allele_coverage[1, FOCAL] > 0
    assert FOCAL not in on.unphaseable.tolist()


def test_alignments_that_disagree_at_the_fallback_level_are_skipped(make_locus, run_longhap):
    locus = _locus(make_locus, BOTH_FAIL, BOTH_FAIL_PATTERN, extra_reads=_split_read(second_hap=1))
    lh = run_longhap(locus, seqtech='ont', use_supplementary=True, supplementary_distance=0,
                     phase=False)
    assert lh.read_states['twice'][str(FOCAL)] == -1
    # the rest of the reads still rescue the site
    assert FOCAL not in lh.unphaseable.tolist()


def test_alignments_that_agree_at_the_fallback_level_count_once(make_locus, run_longhap):
    locus = _locus(make_locus, BOTH_FAIL, BOTH_FAIL_PATTERN, extra_reads=_split_read(second_hap=0))
    with_split = run_longhap(locus, seqtech='ont', use_supplementary=True, supplementary_distance=0,
                             phase=False)
    assert with_split.read_states['twice'][str(FOCAL)] == 0
    plain = _locus(make_locus, BOTH_FAIL, BOTH_FAIL_PATTERN,
                   extra_reads=[ReadSpec(250, 1000, 0, name='twice')])
    single = run_longhap(plain, seqtech='ont', phase=False)
    assert with_split.allele_coverage[0, FOCAL] == single.allele_coverage[0, FOCAL]


def test_cli_flag_turns_the_fallback_off(make_locus, tmp_path):
    import longhap
    locus = _locus(make_locus, ADJACENT)
    common = ['--vcf', locus.vcf_path, '-b', locus.bam_path, '-c', locus.chrom,
              '-r', locus.ref_path, '--ont', '--log', str(tmp_path / 'lh.log')]
    for name, extra in (('on', []), ('off', ['--no_ont_snv_fallback'])):
        longhap.main(common + ['-o', str(tmp_path / f'{name}.vcf.gz'),
                               '--output_blocks', str(tmp_path / f'{name}.bed')] + extra)
    from cyvcf2 import VCF
    phased = {name: {v.POS for v in VCF(str(tmp_path / f'{name}.vcf.gz')) if v.genotypes[0][2]}
              for name in ('on', 'off')}
    assert {540, 541} <= phased['on']
    assert not {540, 541} & phased['off']
