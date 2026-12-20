#!/usr/bin/env python3
"""Check the output files of cmig_reg_bids (the TractQuant atlas registration).

Usage:
  cmig_check_bids_reg_outputs.py --session --in_dir REGROOT/sub-X/ses-Y [--analysis_rootdir DIR]
  cmig_check_bids_reg_outputs.py --batch --in_dir REGROOT [--analysis_rootdir DIR] [--table FILE]

Options:
  --session            check one session; --in_dir is its folder in the cmig_reg root
  --batch              check every sub-*/ses-* of the cmig_reg root --in_dir
  --analysis_rootdir   the func analysis root: the tfMRI files expected are one per
                       analysis beta/sem map, for each mid/sst/nback task whose analysis
                       succeeded; without it, the tasks with a reg status file
  --atlas_id ID        the atlas the files are named after (default: ABCD3_cor10)
  --table FILE         with --batch: write the table here instead of to stdout

A session is ok when every status file it has reports errcode 0, the warp, anat and
dwi statuses (<folder>/desc-reg) are there, every expected file exists and is not
empty (the DWI series files when the dwi status has dwi_flag 1; the fiber ROI
unless the dwi status records it as not run, for want of a fiber tract file; t2 only when
there, as not every session has a T2w), and no
.tmp file (an interrupted write) is left. --session prints the problems and exits 1 if
there are any; --batch writes one row per session (state ok or failed, the problems).
Registration quality is not checked here.

Created:  11/16/2026 by Diliana Pecheva
"""

import argparse
import glob
import os
import re
import sys

import cmig_write_status

REG_TASKS = ('mid', 'sst', 'nback')
RSI_MEAS = ('RNI', 'RND', 'RNT', 'RT', 'RI', 'RD', 'RIF', 'RDF', 'HNI', 'HND', 'HNT',
            'HT', 'HI', 'HD', 'HIF', 'HDF', 'FI', 'FNI')
# the registration's files, by modality: {prefix}{atlas}_{name}.mat, or {prefix}{name}.mat
#   for the hemi- ones, whose atlas entity follows hemi-
REG_FILES = {
    'anat': ['bm', 'gm', 'wm', 'ja', 'nu', 'desc-synth_nu', 'desc-aseg_roi',
             'desc-aparcaseg_roi'],
    'dwi': (['b0', 'mf', 'vols', 'dtiE', 'dtiT', 'dtiFA', 'dtiMD', 'dtiLD', 'dtiTD',
             'desc-fiber_roi'] + ['rsi' + m for m in RSI_MEAS]),
    'warp': ['di1vol1', 'di2vol1', 'di3vol1', 'parvecaf', 'Mregaf', 'Mregrb', 'Matl',
             'dimsatl', 'Mdti', 'Mnu', 'MregT1nu', 'Mregnuaf', 'Mregnurb', 'volresfundefs', 'maskchecksum',
             'corrvec', 'corrvecold', 'fracoutb0', 'fracoutT1', 'fracoutnu', 'mincostaf',
             'corrnusynth', 'corrnuaf', 'corrnureg'],
}
# written only for a session with a T2w: not required, but checked when there
OPTIONAL_FILES = {'anat': ['t2']}
SURF_FILES = ['hemi-{0}_atlas-{1}_desc-{2}_vertices'.format(h, '{atlas}', s)
              for h in ('L', 'R') for s in ('white', 'pial')]
DWI_FILES = ['dwi', 'qmat', 'bvals']   # the DWI series: dwi status with dwi_flag 1
# an analysis map: task-<t>_cond-<c>[_run-<NN>]_<stat> or task-<t>[_run-<NN>]_desc-<c>_<stat>
MAP_RE = re.compile(r'_task-(?P<task>[^_]+)'
                    r'(?:_cond-(?P<cond>[^_]+)(?:_run-(?P<run>\d+))?'
                    r'|(?:_run-(?P<run2>\d+))?_desc-(?P<desc>[^_]+))'
                    r'_(?P<stat>beta|sem)\.nii\.gz$')


def split_session(session_dir):
    """(sub-X, ses-Y) from a session folder path."""
    return tuple(os.path.normpath(session_dir).split(os.sep)[-2:])


def atlas_label(atlas_id):
    """The atlas entity of the file names, as TractQuant_reg: atlas_id up to the first _,
    lower case."""
    return atlas_id.split('_')[0].lower()


def status_ok(fpath, what, problems):
    """Add a problem unless the status file exists with errcode 0."""
    status = cmig_write_status.read_status(fpath)
    if status is None:
        problems.append('{0}: no status file'.format(what))
    elif (status.get('errcode') or '').strip() != '0':
        problems.append('{0}: errcode {1}: {2}'.format(
            what, status.get('errcode'), status.get('errmsg', '')))


def analysis_tasks(analysis_dir, sub, ses):
    """{task: set of expected func names}: the mid/sst/nback tasks whose analysis
    succeeded, each with the reg names of its beta/sem maps (without the atlas entity
    and .mat) and dof files."""
    tasks = {}
    funcdir = os.path.join(analysis_dir, sub, ses, 'func')
    for task in REG_TASKS:
        fstatus = os.path.join(funcdir, '{0}_{1}_task-{2}_desc-analyze_status.tsv'.format(
            sub, ses, task))
        status = cmig_write_status.read_status(fstatus)
        if status is None or (status.get('errcode') or '').strip() != '0':
            continue
        names = set()
        for f in glob.glob(os.path.join(funcdir, '{0}_{1}_task-{2}_*.nii.gz'.format(sub, ses, task))):
            m = MAP_RE.search(os.path.basename(f))
            if not m or 'hemi-' in os.path.basename(f):
                continue
            run = m.group('run') or m.group('run2')
            cond = m.group('cond') or m.group('desc')
            # registration names nback's cue condition cue, also when the analysis called it c
            if task == 'nback' and cond == 'c':
                cond = 'cue'
            entity = 'task-{0}{1}'.format(task, '_run-' + run if run else '')
            names.add((entity, 'desc-{0}_{1}'.format(cond, m.group('stat'))))
            names.add((entity, 'dof'))
        if names:
            tasks[task] = names
    return tasks


def check_session(session_dir, analysis_dir=None, atlas_id='ABCD3_cor10'):
    """The problems with one session's cmig_reg outputs (empty if none)."""
    sub, ses = split_session(session_dir)
    atlas = atlas_label(atlas_id)
    pre = '{0}_{1}_'.format(sub, ses)
    problems = []
    expected = []

    for folder, what in (('warp', 'registration'), ('anat', 'anat'), ('dwi', 'dwi')):
        status_ok(os.path.join(session_dir, folder, pre + 'desc-reg_status.tsv'), what, problems)
    for modality, names in REG_FILES.items():
        expected += [(modality, '{0}atlas-{1}_{2}.mat'.format(pre, atlas, n)) for n in names]
    expected += [('anat', pre + s.format(atlas=atlas) + '.mat') for s in SURF_FILES]

    dwi_status = cmig_write_status.read_status(
        os.path.join(session_dir, 'dwi', pre + 'desc-reg_status.tsv')) or {}
    if (dwi_status.get('dwi_flag') or '').strip() == '1':
        expected += [('dwi', '{0}atlas-{1}_{2}.mat'.format(pre, atlas, n)) for n in DWI_FILES]
    # no fiber tract file: the fiber ROI is recorded as not run (errcode 0)
    if 'fiber: not run' in (dwi_status.get('errmsg') or ''):
        expected.remove(('dwi', '{0}atlas-{1}_desc-fiber_roi.mat'.format(pre, atlas)))

    have = sorted(re.sub(r'^.*_task-([^_]+)_desc-reg_status\.tsv$', r'\1', os.path.basename(f))
                  for f in glob.glob(os.path.join(session_dir, 'func', pre + 'task-*_desc-reg_status.tsv')))
    if analysis_dir:
        tasks = analysis_tasks(analysis_dir, sub, ses)
    else:
        tasks = dict((t, set()) for t in have)
    for task in sorted(set(tasks) | set(have)):
        fstatus = os.path.join(session_dir, 'func', '{0}task-{1}_desc-reg_status.tsv'.format(pre, task))
        status_ok(fstatus, 'tfMRI task-' + task, problems)
        # a task without maps (e.g. no runs selected) has nothing to warp, so no files are expected
        if analysis_dir:
            has_maps = bool(tasks.get(task))
        else:
            errmsg = (cmig_write_status.read_status(fstatus) or {}).get('errmsg') or ''
            has_maps = not re.search(r'\bno \S+ betas\b', errmsg)
        if has_maps:
            expected.append(('func', '{0}task-{1}_atlas-{2}_dof.mat'.format(pre, task, atlas)))
        for entity, name in sorted(tasks.get(task, ())):
            expected.append(('func', '{0}{1}_atlas-{2}_{3}.mat'.format(pre, entity, atlas, name)))

    for modality, names in OPTIONAL_FILES.items():
        for n in names:
            fname = '{0}atlas-{1}_{2}.mat'.format(pre, atlas, n)
            fpath = os.path.join(session_dir, modality, fname)
            if os.path.isfile(fpath) and os.path.getsize(fpath) == 0:
                problems.append('empty: {0}/{1}'.format(modality, fname))

    missing = []
    for modality, fname in dict.fromkeys(expected):
        fpath = os.path.join(session_dir, modality, fname)
        if not os.path.isfile(fpath):
            missing.append('{0}/{1}'.format(modality, fname))
        elif os.path.getsize(fpath) == 0:
            problems.append('empty: {0}/{1}'.format(modality, fname))
    if missing:
        problems.append('{0} missing: {1}'.format(len(missing), ', '.join(missing[:5]) +
                                                  (', ...' if len(missing) > 5 else '')))
    tmp = glob.glob(os.path.join(session_dir, '*', '*.tmp'))
    if tmp:
        problems.append('{0} unfinished .tmp files, e.g. {1}'.format(
            len(tmp), os.path.relpath(tmp[0], session_dir)))
    return problems


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--session', action='store_true')
    mode.add_argument('--batch', action='store_true')
    p.add_argument('--in_dir', required=True)
    p.add_argument('--analysis_rootdir', default=None)
    p.add_argument('--atlas_id', default='ABCD3_cor10')
    p.add_argument('--table', default=None)
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.session:
        problems = check_session(args.in_dir, args.analysis_rootdir, args.atlas_id)
        for msg in problems:
            print(msg)
        return 1 if problems else 0
    rows = ['participant_id\tsession_id\tstate\tproblems']
    for session_dir in sorted(glob.glob(os.path.join(args.in_dir, 'sub-*', 'ses-*'))):
        if not os.path.isdir(session_dir):
            continue
        sub, ses = split_session(session_dir)
        problems = check_session(session_dir, args.analysis_rootdir, args.atlas_id)
        rows.append('\t'.join([sub, ses, 'failed' if problems else 'ok',
                               '; '.join(problems) or 'n/a']))
    text = '\n'.join(rows) + '\n'
    if args.table:
        with open(args.table, 'w') as f:
            f.write(text)
    else:
        sys.stdout.write(text)
    return 0


if __name__ == '__main__':
    sys.exit(main())
