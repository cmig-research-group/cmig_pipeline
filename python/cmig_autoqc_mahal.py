#!/usr/bin/env python3
"""Mahalanobis distances for post QC selection (port of MMPS autoqc_mahal.m).

The reference (column draws, scanner residualization betas, imputation means,
mean and covariance factor per draw, median scaling of the median over draws
of the log distance) is fitted on a reference set of rows by fit_reference
and applied unchanged to any rows by apply_reference.

FAMILIES_80 maps the 11 MMPS families, and a task corr and a task var family
per task, to the release 8.0 compiled tables (cmig_compile_bids_tabdat.py);
load_family_80 reads one family's columns, and run_families_80 (the command
line) fits the references on every session with values (or on a list of
reference sessions, or on every session less an exclude list), applies them
to every session with values and writes the table
mr_y_qc__outlier.tsv: per family, as its group in the column names
(family_columns),
  mr_y_qc__outlier__<group>_score       the scaled log distance
  mr_y_qc__outlier__<group>_pctl        its percentile (percentile_ranks)
  mr_y_qc__outlier__<group>__miss_prop  proportion of input values missing
With scanner_flag 1 the references are residualized for the scanner type, the
manufacturer in mr_y_adm__info; with 0 they are not.

At each tabulated compile the command line runs on the tables just written.
The references are saved only with --ref_outdir, for use with --refdir.

Python 3.6.9 compatible; numpy only.

Created:  11/19/2026 by Don Hagler
Prev mod: 12/16/2026 by Don Hagler
Last mod: 12/17/2026 by Don Hagler
"""

import argparse
import csv
import json
import math
import os
import re
import sys

import numpy as np

REFERENCE_VERSION = 3

# strings that autoqc_check_vals treats as NaN
NAN_STRINGS = set(['', 'nan', 'na', 'n/a', '_nan_', 'inf', '_inf_'])


###############################################################################
# helpers matching MATLAB numerics

def _matlab_rank(A):
  """rank as MATLAB: singular values above max(size(A))*eps(max(s))."""
  if A.size == 0:
    return 0
  s = np.linalg.svd(A, compute_uv=False)
  tol = max(A.shape) * np.spacing(np.max(s))
  return int(np.sum(s > tol))


def _nanstd(D):
  """nanstd (n-1 normalization) per column; NaN where fewer than 2 values."""
  n = np.sum(~np.isnan(D), axis=0)
  m = _nanmean_cols(D)
  ss = np.nansum((D - m) ** 2, axis=0)
  with np.errstate(invalid='ignore', divide='ignore'):
    sd = np.sqrt(ss / (n - 1))
  sd[n < 2] = np.nan
  return sd


def _nanmean_cols(D):
  with np.errstate(invalid='ignore'):
    n = np.sum(~np.isnan(D), axis=0)
    s = np.nansum(D, axis=0)
    m = s / np.maximum(n, 1)
  m[n == 0] = np.nan
  return m


def _mahal_factor(Dr):
  """Mean and scaled R factor, as MATLAB mahal: qr of the centered data;
  distances are sum((R'\\(y-mu)').^2)*(n-1)."""
  n, p = Dr.shape
  if n <= p:
    raise ValueError('mahal: the number of rows (%d) must exceed the number '
                     'of columns (%d)' % (n, p))
  mu = np.mean(Dr, axis=0)
  R = np.linalg.qr(Dr - mu, mode='r')
  return mu, R / math.sqrt(n - 1)


def _mahal_apply(Y, mu, Rs):
  z = np.linalg.solve(Rs.T, (Y - mu).T)
  return np.sum(z * z, axis=0)


###############################################################################
# fit and apply

def _valid_columns(X, excess_nan_thresh):
  nan_ratio = np.mean(np.isnan(X), axis=0)
  sd = _nanstd(X)
  # NaN sd counts as nonzero, as std_vals~=0 in MATLAB
  return np.where((nan_ratio < excess_nan_thresh) & ~(sd == 0))[0]


def _unpack_R(rows):
  p = len(rows)
  Rs = np.zeros((p, p))
  for i, r in enumerate(rows):
    Rs[i, i:] = r
  return Rs


def fit_reference(X, colnames, scanner=None, ref_mask=None,
                  excess_nan_thresh=0.5, dependent_tol=1e-10,
                  subsample_seed=0, rows_per_col=10, n_draws=10):
  """Fit the Mahalanobis reference on the rows in ref_mask.

  X: nrows x ncols array (NaN for missing); colnames: names of X columns.
  scanner: per-row scanner labels (None: no residualization); an error if a
    label other than UNKNOWN_SCANNER has no reference row without NaNs.
  ref_mask: bool per row (None: all rows).
  n_draws seeded random draws (one RandomState from subsample_seed) of
  min(rank-1, floor(nrows/rows_per_col)) columns each, nrows the reference
  rows used; a draw's columns that are linear combinations of earlier ones
  (|R(i,i)| <= dependent_tol * max|R(i,i)|) are dropped, since with exact
  duplicates (e.g. A->B and B->A correlations) the covariance is singular.
  The distance is the median over draws of the log distance, scaled by the
  median and MAD of that of the reference rows.
  Returns the reference dict (numpy arrays; save_reference writes it as
  JSON).
  """
  X = np.asarray(X, dtype=float)
  nrows, ncols = X.shape
  if len(colnames) != ncols:
    raise ValueError('colnames does not match X')
  if ref_mask is None:
    ref_mask = np.ones(nrows, dtype=bool)
  ref_mask = np.asarray(ref_mask, dtype=bool)
  Xr = X[ref_mask]
  scan_r = None if scanner is None else \
    [s for s, m in zip(scanner, ref_mask) if m]

  # columns with < 50% NaN and nonzero SD, on the reference rows
  jv = _valid_columns(Xr, excess_nan_thresh)
  cols = [colnames[j] for j in jv]
  D = Xr[:, jv]

  # reference rows with excess NaNs are left out
  nanfrac = np.mean(np.isnan(D), axis=1) if D.shape[1] else \
    np.ones(D.shape[0])
  keep = nanfrac <= excess_nan_thresh
  D = D[keep]
  nanfrac = nanfrac[keep]

  ref = {
    'version': REFERENCE_VERSION,
    'excess_nan_thresh': excess_nan_thresh,
    'n_ref': int(np.sum(ref_mask)),
    'n_ref_used': int(D.shape[0]),
    'n_cols_input': int(ncols),
    'colnames': cols,
    'scanner_levels': None,
    'scanner_ref_level': None,
    'scanner_betas': None,
  }

  # residualize for scanner: per-level betas from rows without NaNs,
  #   offset of the most common level added back
  if scanner is not None:
    levels = sorted(set(scan_r))
    sv = np.array([levels.index(s) for s in scan_r], dtype=int)[keep]
    Xd = np.zeros((len(sv), len(levels)))
    Xd[np.arange(len(sv)), sv] = 1
    nonan = nanfrac == 0
    none = [v for i, v in enumerate(levels) if v != UNKNOWN_SCANNER and
            not np.any(nonan & (sv == i))]
    if none:
      raise ValueError('no reference session without missing values for '
                       'manufacturer %s' % ', '.join(none))
    B = np.dot(np.linalg.pinv(Xd[nonan]), D[nonan])
    i_most = int(np.argmax(np.bincount(sv, minlength=len(levels))))
    D = D - np.dot(Xd, B) + B[i_most]
    ref['scanner_levels'] = levels
    ref['scanner_ref_level'] = levels[i_most]
    ref['scanner_betas'] = B

  # impute NaNs with column means (0 for a column with no values)
  cmean = _nanmean_cols(D)
  cmean[np.isnan(cmean)] = 0
  D = np.where(np.isnan(D), cmean, D)
  ref['col_means'] = cmean

  # rank once (the slow step), shared by all draws
  mmax = _matlab_rank(D) - 1
  if mmax < 1:
    raise ValueError('rank of the reference data is too low')
  ref['rank'] = int(mmax + 1)
  # ~rows_per_col reference rows per column, at most rank-1 columns
  m = min(mmax, D.shape[0] // rows_per_col, D.shape[1])
  if m < 1:
    raise ValueError('too few reference rows (%d) for %d rows per column' %
                     (D.shape[0], rows_per_col))
  if n_draws < 1:
    raise ValueError('n_draws must be at least 1')
  rng = np.random.RandomState(subsample_seed)
  subs = [np.sort(rng.choice(D.shape[1], m, replace=False))
          for _ in range(n_draws)]
  ref['subsample_seed'] = int(subsample_seed)
  ref['subsample_rows_per_col'] = int(rows_per_col)
  ref['n_draws'] = len(subs)
  ref['subsample_n_drawn'] = int(len(subs[0]))

  # per draw: column indices (into colnames), dependent columns dropped,
  #   mean, R factor
  ref['draws'] = []
  lds = []
  for sub in subs:
    mu, Rs = _mahal_factor(D[:, sub])
    dropped = []
    dg = np.abs(np.diag(Rs))
    dep = dg <= dependent_tol * np.max(dg)
    if np.any(dep):
      dropped = [cols[j] for j in sub[dep]]
      sub = sub[~dep]
      mu, Rs = _mahal_factor(D[:, sub])
    ref['draws'].append({'idx': sub, 'dropped': dropped, 'mu': mu, 'R': Rs})
    lds.append(np.log(_mahal_apply(D[:, sub], mu, Rs)))
  ld = np.median(np.vstack(lds), axis=0)

  med = float(np.median(ld))
  ref['median'] = med
  ref['mad'] = float(np.median(np.abs(ld - med)))
  return ref


def apply_reference(X, colnames, reference, scanner=None):
  """Distances of all rows of X from the reference.

  Returns (mdist, nanfrac): mdist NaN for rows with more than
  excess_nan_thresh NaNs in the reference columns; a scanner label not in
  the reference is not residualized. mdist is the median over draws of the
  log distance, scaled by the reference's median and MAD.
  """
  X = np.asarray(X, dtype=float)
  pos = dict((n, j) for j, n in enumerate(colnames))
  missing = [n for n in reference['colnames'] if n not in pos]
  if missing:
    raise ValueError('%d reference columns missing, e.g. %s' %
                     (len(missing), missing[0]))
  D = X[:, [pos[n] for n in reference['colnames']]]
  nrows = D.shape[0]
  nanfrac = np.mean(np.isnan(D), axis=1)
  keep = nanfrac <= reference['excess_nan_thresh']
  D = D[keep]

  if reference.get('scanner_levels') is not None:
    if scanner is None:
      raise ValueError('reference is residualized for scanner; '
                       'scanner labels required')
    levels = reference['scanner_levels']
    B = reference['scanner_betas']
    i_ref = levels.index(reference['scanner_ref_level'])
    sc = [s for s, k in zip(scanner, keep) if k]
    iv = np.array([levels.index(s) if s in levels else i_ref for s in sc],
                  dtype=int)
    D = D - B[iv] + B[i_ref]

  D = np.where(np.isnan(D), reference['col_means'], D)
  lds = [np.log(_mahal_apply(D[:, dr['idx']], dr['mu'], dr['R']))
         for dr in reference['draws']]
  ld = np.median(np.vstack(lds), axis=0)
  ld = (ld - reference['median']) / reference['mad']
  mdist = np.full(nrows, np.nan)
  mdist[keep] = ld
  return mdist, nanfrac


def save_reference(reference, fname):
  """Write a reference as JSON: arrays as lists, R by its upper triangle."""
  r = dict(reference)
  for k in ('scanner_betas', 'col_means'):
    if r.get(k) is not None:
      r[k] = r[k].tolist()
  r['draws'] = [{'idx': d['idx'].tolist(), 'dropped': d['dropped'],
                 'mu': d['mu'].tolist(),
                 'R': [d['R'][i, i:].tolist() for i in range(len(d['R']))]}
                for d in reference['draws']]
  with open(fname, 'w') as f:
    json.dump(r, f)


def load_reference(fname):
  """A reference written by save_reference, with its arrays."""
  with open(fname, 'r') as f:
    r = json.load(f)
  for k in ('scanner_betas', 'col_means'):
    if r.get(k) is not None:
      r[k] = np.array(r[k], dtype=float)
  for d in r['draws']:
    d['idx'] = np.array(d['idx'], dtype=int)
    d['mu'] = np.array(d['mu'], dtype=float)
    d['R'] = _unpack_R(d['R'])
  return r


###############################################################################
# release 8.0 families, from the compiled tables

IDS = ('participant_id', 'session_id')
ADM_TABLE = 'mr_y_adm__info'
MANUFACTURER_COL = 'mr_y_adm__info__dev_manufact'
UNKNOWN_SCANNER = 'unknown'

# the table of the distances
MAHAL_TABLE = 'mr_y_qc__outlier'

# conditions read by the task beta families, by table name
TASK_CONDITIONS_80 = {
  'mid': ['lra', 'sra', 'na', 'lla', 'sla', 'lrpf', 'lrnf', 'srpf', 'srnf',
          'npf', 'nnf', 'llpf', 'llnf', 'slpf', 'slnf'],
  'sst': ['cg', 'cs', 'is'],
  'nback': ['0bpsf', '0bntf', '0bngf', '0bplc',
            '2bpsf', '2bntf', '2bngf', '2bplc'],
}


def _tables(prefix, parts):
  """prefix__a__b... for every combination of the lists in parts."""
  out = [prefix]
  for p in parts:
    out = ['%s__%s' % (t, s) for t in out for s in p]
  return out


def _family(name, modality, group, tables, pattern=r'.*', drop=()):
  return {'name': name, 'modality': modality, 'group': group,
          'tables': tables, 'pattern': pattern, 'drop': list(drop)}


def _tfmri_family(name, task):
  tables = ['mr_y_tfmri__%s__%s__%s' % (task, c, a)
            for c in TASK_CONDITIONS_80[task] for a in ('aseg', 'dst')]
  return _family(name, 'fmri', 'tfmri__%s__beta' % task, tables,
                 pattern=r'.*_beta')


_GPNET = ['aud', 'cio', 'cip', 'def', 'doa', 'frp', 'non', 'ret', 'sal',
          'smh', 'smm', 'vea', 'vis']


def _gpnet_duplicates(pre):
  """The network pairs b__a (b > a), duplicates of a__b."""
  return ['%s__%s__%s_mean' % (pre, b, a)
          for a in _GPNET for b in _GPNET if b > a]


def _tfmri_corr_family(name, task):
  """The resid (after the task model) network-network and
  network-subcortical correlations of a task."""
  pre = 'mr_y_tfmri__%s__corr__gpnet' % task
  return _family(name, 'fmri', 'tfmri__%s__corr' % task,
                 [pre, pre + '__aseg'],
                 pattern=r'%s(__aseg)?__resid__.*' % pre,
                 drop=_gpnet_duplicates(pre + '__resid'))


def _tfmri_var_family(name, task):
  """The resid (after the task model) variances of a task."""
  pre = 'mr_y_tfmri__%s__var' % task
  return _family(name, 'fmri', 'tfmri__%s__var' % task,
                 _tables(pre, [['aseg', 'dsk', 'dst', 'gp']]),
                 pattern=r'%s__resid__.*' % pre)


# every column but the dsk and dst hemisphere and whole-cortex values
_NO_WHOLE = r'(?!.*__(dsk|dst)(__[lr]h)?_(mean|sum)$).*'
_SURF = ['dsk', 'dst']
_RSI = ['ri', 'hi', 'rd', 'hd', 'fi', 'fni']

# family: post QC modality, group (the family in the column names of
#   MAHAL_TABLE), tables (tabulated/<table>.tsv), pattern (full match on the
#   data columns), columns dropped
FAMILIES_80 = [
  _family('fsurf', 'fsurf', 'smri__surf',
          _tables('mr_y_smri', [['thk', 'area'], ['dsk', 'dst', 'fzy']]),
          pattern=_NO_WHOLE),
  _family('sMRI_T1w', 'fsurf', 'smri__t1',
          _tables('mr_y_smri__t1', [['gm', 'wm', 'gwc'],
                                    ['dsk', 'dst', 'fzy']]) +
          ['mr_y_smri__t1__aseg'], pattern=_NO_WHOLE),
  _family('sMRI_T2w', 't2', 'smri__t2',
          _tables('mr_y_smri__t2', [['gm', 'wm', 'gwc'],
                                    ['dsk', 'dst', 'fzy']]) +
          ['mr_y_smri__t2__aseg'], pattern=_NO_WHOLE),
  _family('dMRI_DTI', 'dmri', 'dmri__dti',
          _tables('mr_y_dti__fs', [['fa', 'md'], ['at', 'aseg']]) +
          _tables('mr_y_dti__fs', [['fa', 'md'], ['gm', 'wm', 'gwc'],
                                   _SURF])),
  _family('dMRI_RSI', 'dmri', 'dmri__rsi',
          _tables('mr_y_rsi', [_RSI, ['at', 'aseg']]) +
          _tables('mr_y_rsi', [_RSI, ['gm', 'wm', 'gwc'], _SURF])),
  _family('rsfMRI_corr', 'fmri', 'rsfmri__corr__gpnet',
          ['mr_y_rsfmri__corr__gpnet'],
          drop=_gpnet_duplicates('mr_y_rsfmri__corr__gpnet')),
  _family('rsfMRI_subcort', 'fmri', 'rsfmri__corr__gpnet__aseg',
          ['mr_y_rsfmri__corr__gpnet__aseg']),
  _family('rsfMRI_var', 'fmri', 'rsfmri__var',
          _tables('mr_y_rsfmri__var', [['dsk', 'dst', 'gp', 'aseg']])),
  _tfmri_family('tfMRI_MID', 'mid'),
  _tfmri_family('tfMRI_SST', 'sst'),
  _tfmri_family('tfMRI_nBack', 'nback'),
  _tfmri_corr_family('tfMRI_MID_corr', 'mid'),
  _tfmri_corr_family('tfMRI_SST_corr', 'sst'),
  _tfmri_corr_family('tfMRI_nBack_corr', 'nback'),
  _tfmri_var_family('tfMRI_MID_var', 'mid'),
  _tfmri_var_family('tfMRI_SST_var', 'sst'),
  _tfmri_var_family('tfMRI_nBack_var', 'nback'),
]

FAMILY_NAMES_80 = [f['name'] for f in FAMILIES_80]


def family_columns(name):
  """The MAHAL_TABLE columns of a family: score, percentile, proportion
  missing."""
  pre = '%s__%s' % (MAHAL_TABLE,
                    FAMILIES_80[FAMILY_NAMES_80.index(name)]['group'])
  return [pre + '_score', pre + '_pctl', pre + '__miss_prop']


def percentile_ranks(v):
  """Percentile (0-100) of each value among the values of v that are not
  NaN: 100 * (r - 1) / (n - 1), r the rank from the lowest (1) to the
  highest (n), tied values the mean of their ranks. So the lowest value is 0,
  the highest 100 (unless tied), and the median 50; NaN for NaN, and for a
  single value."""
  v = np.asarray(v, dtype=float)
  out = np.full(v.shape, np.nan)
  ok = ~np.isnan(v)
  n = int(np.sum(ok))
  if n < 2:
    return out
  _, inv, cnt = np.unique(v[ok], return_inverse=True, return_counts=True)
  mean_rank = np.cumsum(cnt) - (cnt - 1) / 2.0
  out[ok] = 100.0 * (mean_rank[inv] - 1) / (n - 1)
  return out


def _num(s):
  try:
    return float(s)
  except ValueError:
    return np.nan


def read_table_80(fname, pattern=r'.*', drop=()):
  """(keys, names, data) of a compiled tsv: keys (pid, sid) per row, the
  data columns fully matching pattern (less drop), data float (NaN for
  empty, n/a or not a number). IOError for an empty table or a row whose
  number of fields differs from the header's."""
  rx = re.compile(pattern)
  drop = set(drop)
  with open(fname, 'r', newline='') as f:
    reader = csv.reader(f, delimiter='\t')
    header = next(reader, None)
    if header is None:
      raise IOError('%s is empty' % fname)
    if any(c not in header for c in IDS):
      raise IOError('%s lacks participant_id or session_id' % fname)
    jp, js = header.index(IDS[0]), header.index(IDS[1])
    idx = [j for j, c in enumerate(header)
           if c not in IDS and c not in drop and rx.fullmatch(c)]
    keys, rows = [], []
    for row in reader:
      if not row:
        continue
      if len(row) != len(header):
        raise IOError('%s: line %d has %d fields, the header %d' %
                      (fname, reader.line_num, len(row), len(header)))
      keys.append((row[jp], row[js]))
      rows.append([_num(row[j]) for j in idx])
  if len(set(keys)) != len(keys):
    raise IOError('%s: an id pair on more than one row' % fname)
  data = np.array(rows, dtype=float).reshape(len(rows), len(idx))
  return keys, [header[j] for j in idx], data


def load_family_80(tabulated_dir, family):
  """(keys, names, X) of one FAMILIES_80 entry (or name): the sessions with
  a value in any of the family's columns (sorted), the columns in table
  order, NaN where a session lacks a table or a value. An error for a table
  without rows, or no session with a value."""
  if isinstance(family, str):
    family = FAMILIES_80[FAMILY_NAMES_80.index(family)]
  parts = []
  for t in family['tables']:
    fname = os.path.join(tabulated_dir, t + '.tsv')
    if not os.path.isfile(fname):
      raise IOError('missing %s' % fname)
    keys, names, data = read_table_80(fname, family['pattern'],
                                      family['drop'])
    if not names:
      raise ValueError('%s: no columns match %s' % (fname, family['pattern']))
    if not keys:
      raise IOError('%s has no rows' % fname)
    parts.append((keys, names, data))
  allkeys = sorted(set(k for p in parts for k in p[0]))
  pos = dict((k, i) for i, k in enumerate(allkeys))
  names = [n for p in parts for n in p[1]]
  X = np.full((len(allkeys), len(names)), np.nan)
  j0 = 0
  for keys, nms, data in parts:
    X[[pos[k] for k in keys], j0:j0 + len(nms)] = data
    j0 += len(nms)
  has = np.any(~np.isnan(X), axis=1)
  if not np.any(has):
    raise ValueError('no sessions with values in the tables of %s' %
                     family['name'])
  return [k for k, h in zip(allkeys, has) if h], names, X[has]


def read_manufacturer(tabulated_dir, required=True):
  """{(pid, sid): manufacturer} from mr_y_adm__info ('' if n/a). Without
  the manufacturer column, an IOError if required, else {}."""
  fname = os.path.join(tabulated_dir, ADM_TABLE + '.tsv')
  out = {}
  with open(fname, 'r', newline='') as f:
    reader = csv.DictReader(f, delimiter='\t')
    if MANUFACTURER_COL not in (reader.fieldnames or []):
      if required:
        raise IOError('%s has no %s column' % (fname, MANUFACTURER_COL))
      return out
    for r in reader:
      v = (r.get(MANUFACTURER_COL) or '').strip()
      out[(r[IDS[0]], r[IDS[1]])] = '' if v.lower() in NAN_STRINGS else v
  return out


def read_ids(fname):
  """(pid, sid) pairs of a tsv with participant_id and session_id."""
  with open(fname, 'r', newline='') as f:
    return [(r[IDS[0]], r[IDS[1]])
            for r in csv.DictReader(f, delimiter='\t')]


def read_exclude(fname):
  """(pid, sid, modality) of a tsv with participant_id, session_id and an
  optional modality column (a post QC modality: the row excludes the session
  from the references of that modality's families; '' or no column: from
  every family)."""
  with open(fname, 'r', newline='') as f:
    return [(r[IDS[0]], r[IDS[1]], (r.get('modality') or '').strip())
            for r in csv.DictReader(f, delimiter='\t')]


def reference_fname(refdir, name):
  return os.path.join(refdir, 'mahal_ref_%s.json' % name)


def run_families_80(tabulated_dir, outdir, ref_ids=None, refdir=None,
                    ref_exclude=None, ref_source=None, scanner_flag=1,
                    n_draws=10, families=None, ref_outdir=None,
                    verbose=True):
  """Distances of the release 8.0 families.

  Each family's reference is fit on every session with the family's values;
  with ref_ids, on the ref_ids sessions among them; with ref_exclude ((pid,
  sid, modality) as read_exclude), on those not excluded for the family's
  modality. With ref_outdir each fitted reference is saved there
  (mahal_ref_<family>.json) with scanner_flag, ref_definition, ref_source
  (e.g. the file name), ref_ids and ref_excluded_ids (None without
  ref_exclude). With refdir the references are loaded instead. scanner_flag
  1 residualizes the fit for manufacturer (an IOError if mr_y_adm__info has
  no manufacturer column), 0 does not; n_draws sets the random column draws
  (fit_reference); the scanner labels are passed to the apply only for a
  residualized reference. The references are applied to every session with
  values and the table written by write_table. A family with a table missing
  or unreadable, or whose fit or apply fails, gets n/a, its error in info.
  Returns {family: info}.
  """
  if sum(x is not None for x in (ref_ids, ref_exclude, refdir)) > 1:
    raise ValueError('give at most one of ref_ids, ref_exclude and refdir')
  if refdir is not None and ref_outdir is not None:
    raise ValueError('ref_outdir is for fitted references, not with refdir')
  families = families or FAMILY_NAMES_80
  manuf = read_manufacturer(tabulated_dir, required=bool(scanner_flag))
  ref_set = None if ref_ids is None else set(tuple(k) for k in ref_ids)
  excl = None
  if ref_exclude is not None:
    excl = {}
    for pid, sid, mod in ref_exclude:
      excl.setdefault((pid, sid), set()).add(mod)
  for d in (outdir, ref_outdir):
    if d and not os.path.isdir(d):
      os.makedirs(d)
  results, infos = {}, {}
  for name in families:
    fam = FAMILIES_80[FAMILY_NAMES_80.index(name)]
    info = {'error': None}
    try:
      keys, names, X = load_family_80(tabulated_dir, fam)
      scanner = [manuf.get(k) or UNKNOWN_SCANNER for k in keys]
      info.update({
        'n_cols': len(names), 'n_sessions': len(keys),
        'n_no_manufacturer': sum(s == UNKNOWN_SCANNER for s in scanner)})
      if refdir is None:
        if ref_set is not None:
          mask = np.array([k in ref_set for k in keys], dtype=bool)
          ref_def = 'ref_ids: the listed sessions with values'
        elif excl is None:
          mask = np.ones(len(keys), dtype=bool)
          ref_def = 'all: every session with values'
        else:
          mask = np.array([not (excl.get(k, set()) & set(['', fam['modality']]))
                           for k in keys], dtype=bool)
          ref_def = ('all minus excluded: the sessions with values, less '
                     'those excluded for modality %s' % fam['modality'])
        info['n_ref_no_manufacturer'] = int(sum(
          s == UNKNOWN_SCANNER for s, m in zip(scanner, mask) if m))
        ref = fit_reference(X, names,
                            scanner=scanner if scanner_flag else None,
                            ref_mask=mask, n_draws=n_draws)
        ref['family'] = name
        ref['modality'] = fam['modality']
        ref['tables'] = fam['tables']
        ref['scanner_flag'] = int(bool(scanner_flag))
        ref['ref_definition'] = ref_def
        ref['ref_source'] = ref_source
        ref['ref_ids'] = [list(k) for k, m in zip(keys, mask) if m]
        ref['ref_excluded_ids'] = [list(k) for k, m in zip(keys, mask)
                                   if not m] if excl is not None else None
        if ref_outdir:
          save_reference(ref, reference_fname(ref_outdir, name))
      else:
        ref = load_reference(reference_fname(refdir, name))
      residualized = ref.get('scanner_levels') is not None
      draws = ref['draws']
      mdist, nanfrac = apply_reference(
        X, names, ref, scanner=scanner if residualized else None)
      results[name] = (keys, mdist, nanfrac)
      info.update({
        'n_ref': ref['n_ref'], 'n_ref_used': ref['n_ref_used'],
        'n_valid': len(ref['colnames']), 'rank': ref['rank'],
        'subsample_seed': ref.get('subsample_seed'),
        'n_draws': len(draws),
        'n_kept': [len(d['idx']) for d in draws],
        'n_dropped_dependent': [len(d['dropped']) for d in draws],
        'median': ref['median'], 'mad': ref['mad'],
        'scanner_flag': int(residualized),
        'scanner_levels': ref['scanner_levels'],
        'n_scored': int(np.sum(~np.isnan(mdist))),
        'n_nan': int(np.sum(np.isnan(mdist))),
      })
    except (IOError, ValueError, np.linalg.LinAlgError) as e:
      info['error'] = str(e)
    infos[name] = info
    if verbose:
      print('%s: %s' % (name, json.dumps(info)))
      sys.stdout.flush()
  write_table(os.path.join(outdir, MAHAL_TABLE + '.tsv'), families, results)
  return infos


def write_table(fname, families, results):
  """Write participant_id, session_id and each family's family_columns (n/a
  without values) from results {family: (keys, mdist, nanfrac)}, under a
  temporary name until it is complete."""
  allkeys = sorted(set(k for keys, _, _ in results.values() for k in keys))
  pos = dict((k, i) for i, k in enumerate(allkeys))
  cols = []
  M = np.full((len(allkeys), 3 * len(families)), np.nan)
  for j, name in enumerate(families):
    cols += family_columns(name)
    if name in results:
      keys, mdist, nanfrac = results[name]
      i = [pos[k] for k in keys]
      # as written below, so scores equal in the table share a percentile
      mdist = np.array([float('%.10g' % v) for v in mdist])
      M[i, 3 * j] = mdist
      M[i, 3 * j + 1] = percentile_ranks(mdist)
      M[i, 3 * j + 2] = nanfrac
  with open(fname + '.tmp', 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(list(IDS) + cols)
    for k, row in zip(allkeys, M):
      w.writerow(list(k) + ['n/a' if np.isnan(v) else '%.10g' % v
                            for v in row])
  os.rename(fname + '.tmp', fname)


def parse_args(argv=None):
  p = argparse.ArgumentParser(
    description='Mahalanobis distances of the release 8.0 post QC families')
  p.add_argument('--tabulated_dir', required=True,
                 help='the compiled tables (cmig_compile_bids_tabdat.py)')
  p.add_argument('--outdir', required=True,
                 help='output dir of the distances tsv')
  p.add_argument('--ref_file', default=None,
                 help='tsv (participant_id, session_id) of the reference '
                      'sessions (default: every session with values is in '
                      'the reference)')
  p.add_argument('--ref_exclude_file', default=None,
                 help='tsv (participant_id, session_id, optional modality) '
                      'of the sessions left out of the references, which '
                      'are fit on every other session with values; a row '
                      'with a post QC modality excludes the session from '
                      'that modality\'s families only')
  p.add_argument('--ref_outdir', default=None,
                 help='dir to save the fitted references in, for --refdir '
                      '(default: not saved)')
  p.add_argument('--refdir', default=None,
                 help='dir of saved references (mahal_ref_<family>.json), '
                      'applied without a fit')
  p.add_argument('--scanner_flag', type=int, default=1, choices=[0, 1],
                 help='residualize the fitted references for manufacturer '
                      '(default: %(default)s)')
  p.add_argument('--n_draws', type=int, default=10,
                 help='random column draws; the distance is the median over '
                      'draws of the log distance (default: %(default)s)')
  p.add_argument('--families', nargs='+', default=None,
                 choices=FAMILY_NAMES_80, help='default all')
  p.add_argument('--verbose', type=int, default=1)
  return p.parse_args(argv)


def main(argv=None):
  args = parse_args(argv)
  ref_ids = read_ids(args.ref_file) if args.ref_file else None
  ref_exclude = read_exclude(args.ref_exclude_file) \
    if args.ref_exclude_file else None
  ref_source = args.ref_file or args.ref_exclude_file
  try:
    infos = run_families_80(args.tabulated_dir, args.outdir, ref_ids=ref_ids,
                            refdir=args.refdir, ref_exclude=ref_exclude,
                            ref_source=ref_source,
                            scanner_flag=args.scanner_flag,
                            n_draws=args.n_draws, families=args.families,
                            ref_outdir=args.ref_outdir,
                            verbose=bool(args.verbose))
  except (IOError, ValueError) as e:
    print('ERROR: %s' % e)
    return 1
  for name, info in infos.items():
    if info['error']:
      print('ERROR: %s: %s' % (name, info['error']))
  return int(any(i['error'] for i in infos.values()))


if __name__ == '__main__':
  sys.exit(main())
