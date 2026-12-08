"""Fingerprint the arithmetic code and kernels actually used by a full-rectangle replay."""
import hashlib


def fingerprint(root,strict=False,include_manifest=True,previous_dispatch=False, reference_manifest_sha256=None):
    files=['adaptive_v2.py','hybrid_v2.py','cluster_cover.py','variance_sweep.py','outward.py',
           'replay_named_rules.py','local_rule_replay.py','wave_proof.py','angular_bridge.py','guided_recheck.py',
           'support_geometry.py','kernel_contact2/tag_contact.cpp','kernel_fast/scalar_fast.cpp','kernel_trace/trace_variance.cpp',
           'baseline/tag_contact2.dll','baseline/scalar_fast.dll','baseline/variance_trace.dll','baseline/midtrace.dll',
           'baseline/angulartrace.dll','baseline/peaklib.dll','collar_combined2.jsonl']
    if previous_dispatch:
        original='pre_weighted_arithmetic/replay_named_rules.py'
        if hashlib.sha256((root/original).read_bytes()).hexdigest()!='4bfe7256ebb19b0aed79b10d96f69b7b523f5a6691510bdee1662ccbebced8f7':
            raise ValueError('wrong original arithmetic dispatcher')
        files[files.index('replay_named_rules.py')]=original
    else:files.append('weighted_radial_exact.py')
    boundary=len(files)
    if include_manifest and reference_manifest_sha256 is None and (root.parent/'SHA256SUMS').is_file():files.append('../SHA256SUMS')
    if strict:files+=['kernel_audit/tag_contact.cpp','baseline/scalar_lib.cpp','baseline/tag_audit.dll','baseline/scalarlib.dll']
    digests=[hashlib.sha256((root/f).read_bytes()).hexdigest() for f in files]
    if reference_manifest_sha256 is not None:digests.insert(boundary,reference_manifest_sha256)
    parts=''.join(digests)
    return hashlib.sha256(parts.encode('ascii')).hexdigest()
