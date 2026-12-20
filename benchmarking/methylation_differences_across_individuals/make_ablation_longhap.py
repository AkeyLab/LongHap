#!/usr/bin/env python3
"""Generate longhap_ablation.py from ../../longhap.py for the population ablation.

Adds three CLI options; every other line is unchanged:
  --ml_transform {new,old}  new: p = (ML + 0.5) / 256 (current); old: p = ML / 255 (pre-8e26da6)
  --dms_llr_thresh T        LLR threshold for calling a CpG's methylation state per haplotype (defines DMS)
  --read_llr_thresh T       LLR threshold for assigning an unphased read to a haplotype from its methylation
  --min_cpg_coverage N      minimum pooled pb-CpG-tools coverage for a CpG to be a candidate DMS [10, as in longhap.py]
Both thresholds default to --llr_thresh, so with no new flags the output equals longhap.py.
longhap.py now has --dms_llr_thresh, --read_llr_thresh and --min_cpg_coverage itself; for such a source only
--ml_transform is added (steps 3, 4, 4b and their CLI wiring are skipped).
The pseudo count in log10(p + eps) / log10(1 - p + eps) is kept at 1e-20 for both transforms: it is a
no-op for the new transform (p is in [1/512, 511/512]) and reproduces the old behaviour exactly.
Every replacement must match the expected number of times, or this script fails.
"""
import re, sys, pathlib

src = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else '../../longhap.py').read_text()
out = pathlib.Path(sys.argv[2] if len(sys.argv) > 2 else 'longhap_ablation.py')

def sub(pattern, repl, text, n, flags=0):
    new, k = re.subn(pattern, repl, text, flags=flags)
    if k != n:
        sys.exit(f'expected {n} match(es) for {pattern!r}, found {k}')
    return new

# 1. transform of the ML tag
src = sub(r'^(\s*)ml_tags = \(np\.array\(ml_tags\) \+ 0\.5\) / 256\s*$',
          r"\1ml_tags = ((np.array(ml_tags) + 0.5) / 256 if ML_TRANSFORM == 'new' else np.array(ml_tags) / 255)",
          src, 1, re.M)
# 2. pseudo count: 1e-20 in both log-likelihoods (present or not in the source)
src = sub(r"np\.log10\(1 - np\.concatenate\(methylation_probs\['ml'\]\)( \+ 1e-20)?\)",
          "np.log10(1 - np.concatenate(methylation_probs['ml']) + 1e-20)", src, 1)
src = sub(r"np\.log10\(np\.concatenate\(methylation_probs\['ml'\]\)( \+ 1e-20)?\)",
          "np.log10(np.concatenate(methylation_probs['ml']) + 1e-20)", src, 1)
native = "'--dms_llr_thresh'" in src
# 3. DMS threshold: the four meth_states_hap{1,2} lines
if not native:
    src = sub(r'(meth_states_hap[12] = np\.where\(\w+ - \w+ > )self\.llr_thresh',
              r'\1self.dms_llr_thresh', src, 4)
# 4. read-assignment threshold: reads_hap{1,2} and unassigned updates (4 comparisons)
if not native:
    src = sub(r'(p_hap[12] - p_hap[12] > )self\.llr_thresh', r'\1self.read_llr_thresh', src, 4)
# 4b. minimum pooled CpG coverage for candidate DMS (hard-coded 10 in longhap.py)
if not native:
    src = sub(r'\(self\.methylation_calls\.coverage >= 10\)', '(self.methylation_calls.coverage >= self.min_cpg_coverage)', src, 1)
# 5. module-level transform switch, CLI flags and attribute wiring
src = sub(r'^(import numpy as np\s*$)', r"\1\nML_TRANSFORM = 'new'", src, 1, re.M)
extra_flags = '' if native else (
    r"\n\2parser.add_argument('--dms_llr_thresh', type=float, default=None)"
    r"\n\2parser.add_argument('--read_llr_thresh', type=float, default=None)"
    r"\n\2parser.add_argument('--min_cpg_coverage', type=int, default=10)")
extra_wiring = '' if native else (
    r"\n\2longhap.dms_llr_thresh = args.llr_thresh if args.dms_llr_thresh is None else args.dms_llr_thresh"
    r"\n\2longhap.read_llr_thresh = args.llr_thresh if args.read_llr_thresh is None else args.read_llr_thresh"
    r"\n\2longhap.min_cpg_coverage = args.min_cpg_coverage")
src = sub(r"(\n(\s*)parser\.add_argument\('--llr_thresh',)",
          r"\n\2parser.add_argument('--ml_transform', choices=['new', 'old'], default='new')"
          + extra_flags + r"\1", src, 1)
src = sub(r"(\n(\s*)if longhap\.num_variants > 0:\n\s*longhap\.infer_variant_transitions\(\))",
          r"\n\2global ML_TRANSFORM\n\2ML_TRANSFORM = args.ml_transform"
          + extra_wiring +
          r"\n\2logging.info(f'ablation: ml_transform={ML_TRANSFORM} dms_llr_thresh={longhap.dms_llr_thresh} "
          r"read_llr_thresh={longhap.read_llr_thresh} min_cpg_coverage={longhap.min_cpg_coverage}')\1", src, 1)
out.write_text(src)
out.chmod(0o755)
print(f'wrote {out}')
